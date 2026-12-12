"""Docker Desktop Linux Engine health check and automatic startup helper (shared by M2 & M6)."""

from __future__ import annotations

import subprocess
import time
from pathlib import Path
from typing import Any

from .io_utils import is_wsl


def check_docker_daemon(docker_exe: str = "docker") -> tuple[bool, str]:
    try:
        proc = subprocess.run(
            [docker_exe, "version", "--format", "{{.Server.Version}}"],
            capture_output=True,
            text=True,
            timeout=12,
            check=False,
        )
        ver = proc.stdout.strip()
        if proc.returncode == 0 and ver:
            return True, ver
        return False, (proc.stderr or proc.stdout).strip()
    except Exception as exc:
        return False, str(exc)


def ensure_docker_ready(
    *,
    docker_exe: str = "docker",
    image: str = "stcmz/mccs",
    auto_start: bool = True,
    timeout_seconds: int = 120,
) -> dict[str, Any]:
    ready, detail = check_docker_daemon(docker_exe)
    started_desktop = False

    if not ready and auto_start:
        started_desktop = _try_launch_docker_desktop()
        deadline = time.monotonic() + timeout_seconds
        while time.monotonic() < deadline:
            time.sleep(3.0)
            ready, detail = check_docker_daemon(docker_exe)
            if ready:
                break

    if not ready:
        return {
            "status": "DOCKER_UNAVAILABLE",
            "ready": False,
            "server_version": None,
            "image_present": False,
            "auto_started": started_desktop,
            "detail": detail,
        }

    img_proc = subprocess.run(
        [docker_exe, "image", "inspect", image, "--format", "{{.Id}}"],
        capture_output=True,
        text=True,
        timeout=15,
        check=False,
    )
    image_id = img_proc.stdout.strip() if img_proc.returncode == 0 else None
    return {
        "status": "READY" if image_id else "IMAGE_MISSING",
        "ready": bool(image_id),
        "server_version": detail,
        "image": image,
        "image_id": image_id,
        "image_present": bool(image_id),
        "auto_started": started_desktop,
    }


def _try_launch_docker_desktop() -> bool:
    win_candidates = [
        Path("/mnt/c/Program Files/Docker/Docker/Docker Desktop.exe"),
        Path("C:/Program Files/Docker/Docker/Docker Desktop.exe"),
    ]
    if is_wsl():
        ps_exe = Path("/mnt/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe")
        if ps_exe.is_file() and win_candidates[0].is_file():
            subprocess.run(
                [
                    str(ps_exe),
                    "-NoProfile",
                    "-Command",
                    "Start-Process -FilePath 'C:\\Program Files\\Docker\\Docker\\Docker Desktop.exe'",
                ],
                capture_output=True,
                timeout=15,
                check=False,
            )
            return True
    elif win_candidates[1].is_file():
        subprocess.Popen(
            [str(win_candidates[1])],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        return True
    return False
