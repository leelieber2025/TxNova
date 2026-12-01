"""Atomic output publishing with process-specific staging directories.

Staging directories from stopped processes are removed on the next run. A
directory owned by a live process is preserved, and a failed run removes its
own temporary directory before returning.
"""

from __future__ import annotations

import os
import shutil
import socket
import uuid
from pathlib import Path

from txnova.logging import get_logger

STAGING_PREFIX = ".txnova_staging_"
log = get_logger("txnova.staging")


def _local_host() -> str:
    return socket.gethostname().replace("/", "_").replace(" ", "_")


def process_is_alive(pid: int) -> bool:
    if pid <= 0:
        return True
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


def _parse_staging_owner(suffix: str) -> tuple[str | None, int] | None:
    # Legacy format: "<pid>"
    if suffix.isdigit():
        return None, int(suffix)
    # Current format: "<host>_<pid>_<token>"
    parts = suffix.rsplit("_", 2)
    if len(parts) == 3 and parts[1].isdigit():
        return parts[0], int(parts[1])
    return None


def remove_orphan_staging(outdir: Path) -> list[str]:
    removed: list[str] = []
    if not outdir.is_dir():
        return removed
    local_host = _local_host()
    for child in outdir.iterdir():
        if not child.is_dir() or not child.name.startswith(STAGING_PREFIX):
            continue
        suffix = child.name[len(STAGING_PREFIX) :]
        parsed = _parse_staging_owner(suffix)
        if parsed is None:
            log.warning("skipping unrecognized staging directory %s", child)
            continue
        host, pid = parsed
        if host is not None and host != local_host:
            log.warning("keeping staging %s owned by remote host %s", child, host)
            continue
        if process_is_alive(pid):
            log.warning("keeping staging %s owned by running pid %s", child, pid)
            continue
        shutil.rmtree(child, ignore_errors=True)
        log.warning("removed orphan staging %s (pid %s no longer alive)", child, pid)
        removed.append(child.name)
    return removed


class StagingDir:
    def __init__(self, outdir: Path) -> None:
        self.outdir = outdir
        token = uuid.uuid4().hex[:8]
        self.path = outdir / f"{STAGING_PREFIX}{_local_host()}_{os.getpid()}_{token}"

    def __enter__(self) -> StagingDir:
        self.outdir.mkdir(parents=True, exist_ok=True)
        remove_orphan_staging(self.outdir)
        if self.path.exists():
            shutil.rmtree(self.path)
        self.path.mkdir(parents=True)
        return self

    def write_text(self, rel: str, text: str) -> Path:
        dest = self.path / rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(text, encoding="utf-8")
        return dest

    def publish(self, names: list[str]) -> None:
        for name in names:
            src = self.path / name
            dst = self.outdir / name
            dst.parent.mkdir(parents=True, exist_ok=True)
            os.replace(src, dst)

    def __exit__(self, exc_type, exc, tb) -> None:
        shutil.rmtree(self.path, ignore_errors=True)
