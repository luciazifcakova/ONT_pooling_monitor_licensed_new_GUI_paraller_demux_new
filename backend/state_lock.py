import os
import time
import tempfile
from contextlib import contextmanager
from pathlib import Path

if os.name == "nt":
    import msvcrt
else:
    import fcntl

#take out
@contextmanager
def interprocess_lock(path, timeout=30.0):

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    deadline = time.monotonic() + timeout

    with open(path, "a+b") as handle:

        # Windows requires a lockable byte.
        handle.seek(0, os.SEEK_END)

        if handle.tell() == 0:
            handle.write(b"\0")
            handle.flush()

        acquired = False

        while not acquired:

            try:
                handle.seek(0)

                if os.name == "nt":
                    msvcrt.locking(
                        handle.fileno(),
                        msvcrt.LK_NBLCK,
                        1,
                    )
                else:
                    fcntl.flock(
                        handle.fileno(),
                        fcntl.LOCK_EX | fcntl.LOCK_NB,
                    )

                acquired = True

            except OSError as exc:

                if time.monotonic() >= deadline:
                    raise TimeoutError(
                        f"Cannot acquire state lock: {path}"
                    ) from exc

                time.sleep(0.05)

        try:
            yield

        finally:
            handle.seek(0)

            if os.name == "nt":
                msvcrt.locking(
                    handle.fileno(),
                    msvcrt.LK_UNLCK,
                    1,
                )
            else:
                fcntl.flock(
                    handle.fileno(),
                    fcntl.LOCK_UN,
                )


def atomic_write_text(path, text):

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    temporary_path = None

    try:

        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            dir=path.parent,
            prefix=f".{path.name}.",
            suffix=".tmp",
            delete=False,
        ) as handle:

            temporary_path = Path(handle.name)

            handle.write(text)
            handle.flush()
            os.fsync(handle.fileno())

        os.replace(temporary_path, path)

    finally:

        if temporary_path is not None:
            temporary_path.unlink(missing_ok=True)
