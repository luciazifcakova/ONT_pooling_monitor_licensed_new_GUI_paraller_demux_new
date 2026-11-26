#!/usr/bin/env python3
import base64
import hashlib
import hmac
import json
import os
import platform
import subprocess
from state_lock import (
    interprocess_lock,
    atomic_write_text,
)
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey

PRODUCT_ID = "ont-pooling-monitor"
PRODUCT_NAME = "ONT Pooling Monitor"
PUBLIC_KEY_B64 = "8/rcViz6YQS9L8amLWRgtOfmU3h2UB6WrRqq0e+6giQ="

# Paid capabilities. Current commercial licences grant all of them unless a
# future licence payload explicitly contains a restricted "features" list.
CAP_FULL_INDEX_DETECTION = "full_index_detection"
CAP_ADVANCED_SETTINGS = "advanced_settings"
CAP_CSV_EXPORT = "csv_export"
CAP_UNEXPECTED_INDEX_DETECTION = "unexpected_index_detection"
CAP_ETA_REGEX = "eta_regex"
CAP_DEMUX_EXPORT = "demux_export"
ALL_PAID_CAPABILITIES = frozenset({
    CAP_FULL_INDEX_DETECTION,
    CAP_ADVANCED_SETTINGS,
    CAP_CSV_EXPORT,
    CAP_UNEXPECTED_INDEX_DETECTION,
    CAP_ETA_REGEX,
    CAP_DEMUX_EXPORT,
})

# This is not intended to be a server-side secret. It only makes casual edits
# of the local rollback-state records detectable. The real licence authenticity
# is provided by the Ed25519 signature.
_STATE_DOMAIN = b"SEQme-ONT-Pooling-Monitor-license-state-v1"

def get_license_lock_path():

    home = Path.home()

    if os.name == "nt":
        base = Path(
            os.getenv("LOCALAPPDATA", home)
        )
        return base / "sq" / "pm" / "licence.lock"

    return home / ".config" / "sq" / "pm" / "licence.lock"

def _utc_now():
    return datetime.now(timezone.utc)


def _parse_utc(value):
    parsed = datetime.fromisoformat(str(value).replace("Z", "+00:00"))
    if parsed.tzinfo is None:
        parsed = parsed.replace(tzinfo=timezone.utc)
    return parsed.astimezone(timezone.utc)


def _check_output_hidden(command):
    kwargs = {
        "text": True,
        "stderr": subprocess.DEVNULL,
    }
    if os.name == "nt" and hasattr(subprocess, "CREATE_NO_WINDOW"):
        kwargs["creationflags"] = subprocess.CREATE_NO_WINDOW
    return subprocess.check_output(command, **kwargs)


def _usable_hardware_value(value):
    if value is None:
        return None
    value = str(value).strip().strip('"').strip()
    if not value:
        return None
    lowered = value.lower()
    placeholders = {
        "none",
        "unknown",
        "default string",
        "to be filled by o.e.m.",
        "to be filled by oem",
        "system serial number",
        "not specified",
        "not applicable",
        "n/a",
        "na",
        "0",
        "00000000",
    }
    if lowered in placeholders:
        return None
    if set(lowered) <= {"0", "-", "_", " "}:
        return None
    return value


def get_config_dir():
    if os.name == "nt":
        base = Path(os.environ.get("APPDATA", Path.home() / "AppData" / "Roaming"))
    else:
        base = Path(os.environ.get("XDG_CONFIG_HOME", Path.home() / ".config"))
    return base / "sq" / "pm"


def get_license_path():
    return get_config_dir() / "license.sqlic"


def get_license_state_paths():
    """Redundant local records used to detect backwards clock changes."""
    home = Path.home()
    if os.name == "nt":
        appdata = Path(os.environ.get("APPDATA", home / "AppData" / "Roaming"))
        localappdata = Path(os.environ.get("LOCALAPPDATA", home / "AppData" / "Local"))
        programdata = Path(os.environ.get("PROGRAMDATA", home))
        return [
            appdata / "sq" / "pm" / "license_state.dat",
            localappdata / "sq" / "pm" / "license_cache.dat",
            programdata / "sq" / "pm" / "license_clock.dat",
            home / ".pm_license_state",
        ]
    return [
        home / ".config" / "sq" / "pm" / "license_state.dat",
        home / ".local" / "share" / "sq" / "pm" / "license_state.dat",
        home / ".pm_license_state",
    ]


def _get_windows_machine_guid():
    try:
        output = _check_output_hidden([
            "reg", "query",
            r"HKEY_LOCAL_MACHINE\SOFTWARE\Microsoft\Cryptography",
            "/v", "MachineGuid",
        ])
        for line in output.splitlines():
            if "MachineGuid" in line:
                return _usable_hardware_value(line.split()[-1])
    except Exception:
        pass
    return None


def _get_windows_board_serial():
    # PowerShell/CIM is preferred because WMIC is no longer guaranteed to be
    # installed on current Windows releases.
    commands = [
        [
            "powershell.exe", "-NoProfile", "-NonInteractive", "-Command",
            "(Get-CimInstance Win32_BaseBoard | Select-Object -First 1 -ExpandProperty SerialNumber)"
        ],
        ["wmic", "baseboard", "get", "serialnumber", "/value"],
    ]
    for command in commands:
        try:
            output = _check_output_hidden(command)
            for line in output.splitlines():
                if "=" in line:
                    candidate = line.split("=", 1)[1]
                else:
                    candidate = line
                candidate = _usable_hardware_value(candidate)
                if candidate and candidate.lower() != "serialnumber":
                    return candidate
        except Exception:
            continue
    return None


def _read_first_usable(paths):
    for path in paths:
        try:
            candidate = _usable_hardware_value(Path(path).read_text(encoding="utf-8"))
            if candidate:
                return candidate
        except OSError:
            continue
    return None


def get_machine_id():
    """
    Return a hashed node-locked fingerprint.

    The OS-level machine identifier is the primary component. A motherboard
    serial is added when the platform exposes a non-placeholder value. This
    makes simple cloning harder while still allowing machines that do not
    expose a usable board serial to work.
    """
    parts = []

    if os.name == "nt":
        machine_guid = _get_windows_machine_guid()
        if machine_guid:
            parts.append("machine_guid=" + machine_guid)

        board_serial = _get_windows_board_serial()
        if board_serial:
            parts.append("board_serial=" + board_serial)

    else:
        machine_id = _read_first_usable(["/etc/machine-id", "/var/lib/dbus/machine-id"])
        if machine_id:
            parts.append("machine_id=" + machine_id)

        if platform.system() == "Linux":
            board_serial = _read_first_usable([
                "/sys/class/dmi/id/board_serial",
                "/sys/devices/virtual/dmi/id/board_serial",
            ])
            if board_serial:
                parts.append("board_serial=" + board_serial)

        if platform.system() == "Darwin":
            try:
                output = _check_output_hidden(["ioreg", "-rd1", "-c", "IOPlatformExpertDevice"])
                for line in output.splitlines():
                    if "IOPlatformUUID" in line:
                        value = _usable_hardware_value(line.split("=")[-1])
                        if value:
                            parts.append("platform_uuid=" + value)
                        break
            except Exception:
                pass

    if not parts:
        hostname = _usable_hardware_value(platform.node())
        if hostname:
            parts.append("hostname=" + hostname)

    if not parts:
        raise RuntimeError("Could not obtain a stable machine identifier.")

    raw = "|".join(parts)
    return hashlib.sha256(raw.encode("utf-8")).hexdigest()


def format_machine_id(machine_id=None):
    machine_id = machine_id or get_machine_id()
    return "-".join(machine_id[i:i + 8] for i in range(0, len(machine_id), 8)).upper()


def create_activation_request(path, app_version):
    request = {
        "format_version": 1,
        "product": PRODUCT_ID,
        "product_name": PRODUCT_NAME,
        "machine_id": get_machine_id(),
        "app_version": app_version,
        "created_at_utc": _utc_now().isoformat(),
    }
    Path(path).write_text(json.dumps(request, indent=2, sort_keys=True), encoding="utf-8")


def _canonical_payload(payload):
    return json.dumps(
        payload,
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=False,
    ).encode("utf-8")


def _load_public_key():
    try:
        raw = base64.b64decode(PUBLIC_KEY_B64, validate=True)
    except Exception as exc:
        raise RuntimeError("Licence public key has not been configured correctly.") from exc
    if len(raw) != 32:
        raise RuntimeError("Licence public key has not been configured correctly.")
    return Ed25519PublicKey.from_public_bytes(raw)


def load_license(path=None):
    path = Path(path or get_license_path())
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


def _state_key(machine_id):
    material = _STATE_DOMAIN + b"|" + machine_id.encode("ascii") + b"|" + PUBLIC_KEY_B64.encode("ascii")
    return hashlib.sha256(material).digest()


def _sign_state_payload(payload, machine_id):
    return hmac.new(_state_key(machine_id), _canonical_payload(payload), hashlib.sha256).hexdigest()


def _encode_state(record):
    return base64.b64encode(json.dumps(record, sort_keys=True).encode("utf-8")).decode("ascii")


def _decode_state(text):
    return json.loads(base64.b64decode(text.encode("ascii"), validate=True).decode("utf-8"))


def _read_clock_state(machine_id):
    valid_payloads = []
    saw_existing = False

    for path in get_license_state_paths():
        if not path.exists():
            continue
        saw_existing = True
        try:
            record = _decode_state(path.read_text(encoding="utf-8").strip())
            payload = record.get("payload")
            signature = record.get("signature")
            if not isinstance(payload, dict) or not signature:
                raise ValueError("invalid state format")
            expected = _sign_state_payload(payload, machine_id)
            if not hmac.compare_digest(signature, expected):
                raise ValueError("state signature mismatch")
            if payload.get("machine_id") != machine_id:
                raise ValueError("state belongs to another machine")
            _parse_utc(payload["last_run_time"])
            valid_payloads.append(payload)
        except Exception as exc:
            return None, f"Licence clock state is corrupted or was modified: {path} ({exc})"

    if saw_existing and not valid_payloads:
        return None, "Licence clock state could not be validated."
    return valid_payloads, None


def _check_and_update_clock_state(
    machine_id,
    license_id,
    now,
):

    payloads, error = _read_clock_state(machine_id)

    if error:
        return False, error

    if payloads:

        newest = max(
            _parse_utc(item["last_run_time"])
            for item in payloads
        )

        tolerance_seconds = 300

        if (newest - now).total_seconds() > tolerance_seconds:

            return False, (
                "System clock rollback detected. "
                "The current time is earlier than "
                "the last validated licence use."
            )

        now = max(now, newest)

    return _write_clock_state(
        machine_id,
        now,
        license_id,
    )

def _write_clock_state(machine_id, now, license_id):
    payload = {
        "format_version": 1,
        "machine_id": machine_id,
        "license_id": license_id or "",
        "last_run_time": now.isoformat(),
    }

    record = {
        "payload": payload,
        "signature": _sign_state_payload(payload, machine_id),
    }

    encoded = _encode_state(record)

    successes = 0

    for path in get_license_state_paths():
        try:
            atomic_write_text(path, encoded)
            successes += 1

        except OSError:
            # Some system locations may not be writable.
            pass

    if successes == 0:
        return False, "Cannot save local licence clock state."

    return True, None

def _clear_clock_state():
    for path in get_license_state_paths():
        try:
            path.unlink(missing_ok=True)
        except OSError:
            pass

def _check_and_update_clock_state(machine_id, license_id, now):
    payloads, error = _read_clock_state(machine_id)
    if error:
        return False, error

    if payloads:
        newest = max(_parse_utc(item["last_run_time"]) for item in payloads)
        # A small tolerance avoids false positives caused by filesystem/time
        # granularity while still rejecting meaningful backwards clock changes.
        tolerance_seconds = 300
        if (newest - now).total_seconds() > tolerance_seconds:
            return False, (
                "System clock rollback detected. The current time is earlier than "
                "the last validated licence use."
            )

    return _write_clock_state(machine_id, now, license_id)


def _capabilities_from_payload(payload):
    requested = payload.get("features")
    if requested is None:
        return ALL_PAID_CAPABILITIES
    if not isinstance(requested, list):
        return frozenset()
    return frozenset(str(item) for item in requested if str(item) in ALL_PAID_CAPABILITIES)


def verify_license_record(record, update_clock_state=True):
    if not isinstance(record, dict):
        return False, None, "Invalid licence format."

    payload = record.get("payload")
    signature_b64 = record.get("signature")
    if not isinstance(payload, dict):
        return False, None, "Licence payload is missing."
    if not signature_b64:
        return False, payload, "Licence signature is missing."

    try:
        signature = base64.b64decode(signature_b64, validate=True)
        _load_public_key().verify(signature, _canonical_payload(payload))
    except Exception as exc:
        if "public key has not been configured" in str(exc):
            return False, payload, str(exc)
        return False, payload, "Licence signature is invalid."

    if payload.get("product") != PRODUCT_ID:
        return False, payload, "Licence belongs to a different product."

    try:
        current_machine = get_machine_id()
    except Exception as exc:
        return False, payload, f"Cannot determine machine ID: {exc}"

    if payload.get("machine_id") != current_machine:
        return False, payload, "Licence is not valid for this computer."

    now = _utc_now()
    expires_at = payload.get("expires_at_utc")
    if expires_at:
        try:
            expires = _parse_utc(expires_at)
            if now > expires:
                return False, payload, "Licence has expired."
        except (ValueError, TypeError):
            return False, payload, "Licence expiration date is invalid."

    if update_clock_state:
        state_ok, state_message = _check_and_update_clock_state(
            current_machine,
            payload.get("license_id", ""),
            now,
        )
        if not state_ok:
            return False, payload, state_message

    return True, payload, "ok"

def verify_installed_license():

    try:

        with interprocess_lock(
            get_license_lock_path(),
            timeout=30.0,
        ):

            record = load_license()

            if record is None:
                return False, None, "No licence installed."

            return verify_license_record(
                record,
                update_clock_state=True,
            )

    except (OSError, TimeoutError) as exc:

        return (
            False,
            None,
            f"Cannot access licence state: {exc}",
        )

@dataclass(frozen=True)
class LicenceContext:
    mode: str
    payload: dict | None
    capabilities: frozenset
    message: str

    @property
    def is_licensed(self):
        return self.mode == "licensed"

    def allows(self, capability):
        return self.is_licensed and capability in self.capabilities

    def require(self, capability, feature_name=None):
        """
        Re-verify the installed licence at the point where a paid capability
        is used. This intentionally avoids making one startup boolean the only
        security boundary for all commercial features.
        """
        valid, payload, message = verify_installed_license()
        if not valid:
            raise PermissionError(message)
        capabilities = _capabilities_from_payload(payload)
        if capability not in capabilities:
            raise PermissionError(
                f"{feature_name or capability} is not enabled by this licence."
            )
        return payload


def get_license_context():
    valid, payload, message = verify_installed_license()
    if not valid:
        return LicenceContext("trial", payload, frozenset(), message)
    return LicenceContext(
        "licensed",
        payload,
        _capabilities_from_payload(payload),
        "ok",
    )

def _install_license_locked(source_path):
    source_path = Path(source_path)
    record = load_license(source_path)

    if record is None:
        return False, None, "Cannot read licence file."

    # Verify the signed licence without modifying local clock state.
    valid, payload, message = verify_license_record(
        record,
        update_clock_state=False,
    )

    if not valid:
        return False, payload, message

    previous = load_license(get_license_path())
    previous_id = None

    if isinstance(previous, dict) and isinstance(
        previous.get("payload"), dict
    ):
        previous_id = previous["payload"].get("license_id")

    new_id = payload.get("license_id")

    # Reset clock state only for a genuinely new licence.
    # Re-importing the same licence must not reset the state.
    if previous_id != new_id:
        _clear_clock_state()

    state_ok, state_message = _check_and_update_clock_state(
        payload["machine_id"],
        new_id or "",
        _utc_now(),
    )

    if not state_ok:
        return False, payload, state_message

    destination = get_license_path()

    atomic_write_text(
        destination,
        json.dumps(record, indent=2, sort_keys=True),
    )

    return True, payload, "Licence installed."

def _install_license(source_path):
    source_path = Path(source_path)
    record = load_license(source_path)
    if record is None:
        return False, None, "Cannot read licence file."

    # First verify the signed licence, machine binding and expiry without changing
    # local rollback state. This allows a legitimately reissued licence for new
    # hardware to replace an older machine-bound licence.
    valid, payload, message = verify_license_record(record, update_clock_state=False)
    if not valid:
        return False, payload, message

    previous = load_license(get_license_path())
    previous_id = None
    if isinstance(previous, dict) and isinstance(previous.get("payload"), dict):
        previous_id = previous["payload"].get("license_id")
    new_id = payload.get("license_id")

    # A genuinely new/reissued licence gets a fresh redundant clock state.
    # Re-importing the same licence does not reset the state.
    if previous_id != new_id:
        _clear_clock_state()

    state_ok, state_message = _check_and_update_clock_state(
        payload["machine_id"],
        new_id or "",
        _utc_now(),
    )
    if not state_ok:
        return False, payload, state_message

    atomic_write_text(
        get_license_path(),
        json.dumps(
            record,
            indent=2,
            sort_keys=True,
        ),
    )
    return True, payload, "Licence installed."

def install_license(source_path):

    try:

        with interprocess_lock(
            get_license_lock_path(),
            timeout=30.0,
        ):

            return _install_license_locked(source_path)

    except (OSError, TimeoutError) as exc:

        return (
            False,
            None,
            f"Cannot install licence: {exc}",
        )
