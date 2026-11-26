import base64
import hashlib
import json
import os
import platform
import subprocess
import sys
import hmac
from state_lock import (
    interprocess_lock,
    atomic_write_text,
)
from datetime import datetime, timezone, timedelta
from pathlib import Path

TRIAL_DAYS = 30
APP_NAME = "pm"

SECRET = "KARLOVKA_2026_OIST_25_SEQME_12"

def get_trial_lock_path():

    home = Path.home()

    if os.name == "nt":
        base = Path(
            os.getenv("LOCALAPPDATA", home)
        )
        return base / APP_NAME / "trial.lock"

    return home / ".config" / APP_NAME / "trial.lock"

def get_machine_id():
    parts = []

    if os.name == "nt":
        # Windows machine GUID from registry
        try:
            output = subprocess.check_output(
                [
                    "reg",
                    "query",
                    r"HKEY_LOCAL_MACHINE\SOFTWARE\Microsoft\Cryptography",
                    "/v",
                    "MachineGuid",
                ],
                text=True,
                stderr=subprocess.DEVNULL,
            )

            for line in output.splitlines():
                if "MachineGuid" in line:
                    parts.append(line.split()[-1].strip())
                    break
        except Exception:
            pass

    else:
        # Linux / Unix machine ID
        machine_id_file = Path("/etc/machine-id")
        if machine_id_file.exists():
            parts.append(machine_id_file.read_text().strip())

        # macOS fallback, useful if you ever test there
        try:
            output = subprocess.check_output(
                ["ioreg", "-rd1", "-c", "IOPlatformExpertDevice"],
                text=True,
                stderr=subprocess.DEVNULL,
            )
            for line in output.splitlines():
                if "IOPlatformUUID" in line:
                    parts.append(line.split("=")[-1].strip().strip('"'))
                    break
        except Exception:
            pass

    # Hostname fallback / extra binding
    parts.append(platform.node())

    raw = "|".join(x for x in parts if x)

    if not raw:
        raw = "unknown-machine"

    return hashlib.sha256(raw.encode()).hexdigest()


def get_trial_paths():
    home = Path.home()

    if os.name == "nt":
        appdata = Path(os.getenv("APPDATA", home))
        localappdata = Path(os.getenv("LOCALAPPDATA", home))
        programdata = Path(os.getenv("PROGRAMDATA", home))

        return [
            appdata / APP_NAME / "trial.dat",
            localappdata / APP_NAME / "cache.dat",
            programdata / APP_NAME / "system.dat",
            home / f".{APP_NAME}_trial",
        ]

    return [
        home / f".{APP_NAME}_trial",
        home / ".config" / APP_NAME / "trial.dat",
        home / ".local" / "share" / f".{APP_NAME}_sys.dat",
    ]


def sign_payload(payload):
    raw = json.dumps(payload, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256((raw + SECRET).encode()).hexdigest()


def encode_record(record):
    raw = json.dumps(record, sort_keys=True).encode()
    return base64.b64encode(raw).decode()


def decode_record(text):
    raw = base64.b64decode(text.encode())
    return json.loads(raw.decode())

def verify_record(record):

    if not isinstance(record, dict):
        return False

    payload = record.get("payload")
    signature = record.get("signature")

    if not isinstance(payload, dict):
        return False

    if not isinstance(signature, str):
        return False

    return hmac.compare_digest(
        signature,
        sign_payload(payload),
    )

def write_record_to_all_paths(record, paths):

    encoded = encode_record(record)
    successes = 0

    for path in paths:

        try:
            atomic_write_text(path, encoded)
            successes += 1

        except OSError:
            # Some system locations may not be writable.
            continue

    if successes == 0:
        print(
            "Cannot save trial state.",
            flush=True,
        )
        sys.exit(1)

def check_trial():

    try:

        with interprocess_lock(
            get_trial_lock_path(),
            timeout=30.0,
        ):

            return _check_trial_locked()

    except (OSError, TimeoutError) as exc:

        print(
            f"Cannot verify trial state: {exc}",
            flush=True,
        )

        sys.exit(1)

def _check_trial_locked():
    now = datetime.now(timezone.utc)
    machine_id = get_machine_id()
    paths = get_trial_paths()

    valid_payloads = []

    for path in paths:
        if path.exists():
            try:
                record = decode_record(path.read_text().strip())
            except Exception:
                print("Trial data corrupted.")
                sys.exit(1)

            if not verify_record(record):
                print("Trial data was modified.")
                sys.exit(1)

            payload = record["payload"]

            if payload["machine_id"] != machine_id:
                print("This trial is not valid for this machine.")
                sys.exit(1)

            valid_payloads.append(payload)

    if not valid_payloads:
        payload = {
            "install_time": now.isoformat(),
            "last_run_time": now.isoformat(),
            "machine_id": machine_id,
        }

        record = {
            "payload": payload,
            "signature": sign_payload(payload),
        }

        write_record_to_all_paths(record, paths)
        return

    oldest_install_time = min(
        datetime.fromisoformat(p["install_time"])
        for p in valid_payloads
    )

    newest_last_run_time = max(
        datetime.fromisoformat(p["last_run_time"])
        for p in valid_payloads
    )

    if now < newest_last_run_time:
        print("System clock manipulation detected.")
        sys.exit(1)

    if now > oldest_install_time + timedelta(days=TRIAL_DAYS):
        print("Trial expired. To purchase a valid licence, please contact SeqMe: info@seqme.eu.")
        sys.exit(1)

    recovered_payload = {
        "install_time": oldest_install_time.isoformat(),
        "last_run_time": now.isoformat(),
        "machine_id": machine_id,
    }

    recovered_record = {
        "payload": recovered_payload,
        "signature": sign_payload(recovered_payload),
    }

    write_record_to_all_paths(recovered_record, paths)
