"""Files next to a run, local or on an SSH host (``host:/path``): EWALD hands hooks either."""
from __future__ import annotations

import os

from ewald.plugin_api import open_binary


def is_remote(path) -> bool:
    from ewald.io import remote

    return remote.is_remote(str(path))


def join(folder, name: str) -> str:
    folder = str(folder)
    return folder.rstrip("/") + "/" + name if is_remote(folder) else os.path.join(folder, name)


def parent(path) -> str:
    path = str(path)
    return path.rsplit("/", 1)[0] if is_remote(path) else os.path.dirname(os.path.abspath(path))


def basename(path) -> str:
    path = str(path)
    return path.rsplit("/", 1)[-1] if is_remote(path) else os.path.basename(path)


def files_in(folder) -> list[str]:
    """Names of the files (not folders) in ``folder``, sorted; [] when it cannot be listed."""
    try:
        if is_remote(folder):
            from ewald.io import remote

            return sorted(name for name, is_dir, *_ in remote.listdir(str(folder)) if not is_dir)
        with os.scandir(folder) as it:
            return sorted(e.name for e in it if e.is_file())
    except OSError:
        return []


def head(path, size: int = 1 << 14) -> bytes:
    try:
        with open_binary(str(path)) as fh:
            return fh.read(size)
    except OSError:
        return b""


def tail(path, size: int = 1 << 15) -> bytes:
    try:
        with open_binary(str(path)) as fh:
            try:
                fh.seek(0, 2)
                fh.seek(max(0, fh.tell() - size))
            except (OSError, ValueError):
                pass
            return fh.read()
    except OSError:
        return b""


def text(path, limit: int = 64 << 20) -> str:
    """The file as text (UTF-8, bad bytes replaced; CRLF read like LF)."""
    with open_binary(str(path)) as fh:
        data = fh.read(limit)
    return data.decode("utf-8", "replace").replace("\r\n", "\n").replace("\r", "\n")


#: CODATA 2018, as ASE's units
HARTREE_EV = 27.211386245988
RY_EV = HARTREE_EV / 2
