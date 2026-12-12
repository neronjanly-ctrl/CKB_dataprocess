"""Deterministic I/O, hashing, WSL/Windows path conversion, and HTTP helpers."""

from __future__ import annotations

import hashlib
import json
import os
import platform
import shutil
import subprocess
import tempfile
import time
import tomllib
import urllib.error
import urllib.request
from datetime import UTC, datetime
from pathlib import Path
from typing import Any


def utc_now() -> str:
    return datetime.now(UTC).isoformat()


def compact_ts() -> str:
    return datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")


def project_root() -> Path:
    return Path(__file__).resolve().parents[1]


def is_inside_project_root(path: Path) -> bool:
    pkg_root = project_root().resolve()
    resolved = path.resolve()
    return resolved == pkg_root or pkg_root in resolved.parents


def ensure_external_path(path: Path, label: str = "path") -> Path:
    """Ensure runtime workspaces, caches, and generated workloads stay outside CKB_process_v2 and v1 dirs."""
    resolved = path.resolve()
    pkg_root = project_root().resolve()
    v1_code_root = (pkg_root.parent / "CKB_DataProcess").resolve()
    v1_exp_root = (pkg_root.parent / "ExpA").resolve()
    for forbidden_root, desc in (
        (pkg_root, "CKB_process_v2 package directory"),
        (v1_code_root, "v1 CKB_DataProcess directory"),
        (v1_exp_root, "v1 ExpA directory"),
    ):
        if resolved == forbidden_root or forbidden_root in resolved.parents:
            raise ValueError(
                f"{label} ({resolved}) must not reside inside the protected "
                f"{desc} ({forbidden_root}). Please specify an isolated v2 path."
            )
    return resolved


def ensure_v2_writable_path(path: Path, label: str = "path") -> Path:
    """Strictly forbid writing to CKB_process_v2, v1 CKB_DataProcess, v1 ExpA, or v1 CKB_RuntimeData."""
    resolved = ensure_external_path(path, label)
    v1_runtime_root = (project_root().resolve().parent / "CKB_RuntimeData").resolve()
    if resolved == v1_runtime_root or v1_runtime_root in resolved.parents:
        raise ValueError(
            f"{label} ({resolved}) must not write inside v1 CKB_RuntimeData ({v1_runtime_root}). "
            f"Use an isolated v2 runtime/cache path."
        )
    return resolved


def default_external_runtime_root() -> Path:
    """Return an external runtime/cache root outside CKB_process_v2 and v1 roots."""
    env_override = os.environ.get("CKB_RUNTIME_ROOT", "").strip()
    if env_override:
        return ensure_v2_writable_path(to_host_path(env_override), "CKB_RUNTIME_ROOT")
    if is_wsl():
        cmd_exe = Path("/mnt/c/Windows/System32/cmd.exe")
        if cmd_exe.is_file():
            proc = subprocess.run(
                [str(cmd_exe), "/d", "/c", "echo %TEMP%"],
                cwd="/tmp",
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
                timeout=10,
                check=False,
            )
            win_temp = (proc.stdout or "").strip()
            if proc.returncode == 0 and len(win_temp) >= 3 and win_temp[1] == ":":
                return ensure_v2_writable_path(
                    to_host_path(win_temp) / "ckb_process_v2",
                    "default_external_runtime_root",
                )
    return ensure_v2_writable_path(
        Path(tempfile.gettempdir()) / "ckb_process_v2",
        "default_external_runtime_root",
    )


def load_config(config_path: Path | None = None) -> dict[str, Any]:
    target = config_path or (project_root() / "configs" / "default.toml")
    with target.open("rb") as fh:
        return tomllib.load(fh)


def is_wsl() -> bool:
    if os.name != "posix":
        return False
    rel = platform.release().lower()
    return "microsoft" in rel or "wsl" in rel


def to_host_path(path_str: str | Path) -> Path:
    raw = str(path_str).strip()
    if is_wsl() and len(raw) >= 3 and raw[1] == ":" and raw[2] in ("/", "\\"):
        drive = raw[0].lower()
        tail = raw[3:].replace("\\", "/")
        return Path(f"/mnt/{drive}/{tail}")
    return Path(raw)


def to_windows_path(path: Path) -> str:
    resolved = path.resolve()
    posix = resolved.as_posix()
    if posix.startswith("/mnt/") and len(posix) > 6 and posix[6] == "/":
        drive = posix[5].upper()
        tail = posix[7:].replace("/", "\\")
        return f"{drive}:\\{tail}"
    if is_wsl():
        proc = subprocess.run(
            ["wslpath", "-w", str(resolved)],
            capture_output=True,
            text=True,
            check=True,
        )
        return proc.stdout.strip()
    return str(resolved)


def to_docker_mount_source(path: Path) -> str:
    resolved = path.resolve()
    if is_wsl():
        return resolved.as_posix()
    return str(resolved)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def write_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(data, ensure_ascii=False, indent=2) + "\n"
    fd, tmp_name = tempfile.mkstemp(dir=str(path.parent), prefix=f".{path.name}.", suffix=".tmp")
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        Path(tmp_name).replace(path)
    except Exception:
        Path(tmp_name).unlink(missing_ok=True)
        raise


def read_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def atomic_write_text(path: Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(dir=str(path.parent), prefix=f".{path.name}.", suffix=".tmp")
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(content)
        Path(tmp_name).replace(path)
    except Exception:
        Path(tmp_name).unlink(missing_ok=True)
        raise


def atomic_copy(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst)


def http_get_bytes(
    url: str,
    *,
    cache_dir: Path | None = None,
    cache_key: str | None = None,
    readonly_fallback_cache_dirs: list[Path] | None = None,
    timeout: int = 25,
    retries: int = 5,
    backoff: float = 1.5,
) -> tuple[bytes, bool]:
    """Thread/process-safe cached HTTP GET with exponential backoff and read-only cache fallback."""
    cache_path: Path | None = None
    key = cache_key or hashlib.sha256(url.encode("utf-8")).hexdigest()
    if cache_dir is not None:
        cache_dir.mkdir(parents=True, exist_ok=True)
        cache_path = cache_dir / key
        if cache_path.is_file() and cache_path.stat().st_size > 0:
            return cache_path.read_bytes(), True

    if readonly_fallback_cache_dirs:
        for fb_dir in readonly_fallback_cache_dirs:
            fb_path = fb_dir / key
            if fb_path.is_file() and fb_path.stat().st_size > 0:
                payload = fb_path.read_bytes()
                if cache_path is not None and payload:
                    atomic_copy(fb_path, cache_path)
                return payload, True

    last_exc: Exception | None = None
    for attempt in range(1, retries + 1):
        req = urllib.request.Request(
            url,
            headers={
                "User-Agent": "CKB-Process-v2/2.0 (Scientific Workload Pipeline)",
                "Connection": "close",
            },
        )
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                payload = resp.read()
            if cache_path is not None and payload:
                fd, tmp_name = tempfile.mkstemp(
                    dir=str(cache_dir),
                    prefix=f".cache_{os.getpid()}_",
                    suffix=".tmp",
                )
                try:
                    with os.fdopen(fd, "wb") as fh:
                        fh.write(payload)
                    Path(tmp_name).replace(cache_path)
                except Exception:
                    Path(tmp_name).unlink(missing_ok=True)
            return payload, False
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                raise
            last_exc = exc
        except Exception as exc:
            last_exc = exc
        if attempt < retries:
            time.sleep(backoff * attempt)
    assert last_exc is not None
    raise last_exc


def http_get_json(
    url: str,
    *,
    cache_dir: Path | None = None,
    cache_key: str | None = None,
    readonly_fallback_cache_dirs: list[Path] | None = None,
    timeout: int = 25,
    retries: int = 5,
) -> tuple[dict[str, Any], bool]:
    raw, cached = http_get_bytes(
        url,
        cache_dir=cache_dir,
        cache_key=cache_key,
        readonly_fallback_cache_dirs=readonly_fallback_cache_dirs,
        timeout=timeout,
        retries=retries,
    )
    return json.loads(raw.decode("utf-8")), cached


def http_post_json(
    url: str,
    payload: dict[str, Any],
    *,
    cache_dir: Path | None = None,
    cache_key: str | None = None,
    timeout: int = 30,
    retries: int = 3,
    backoff: float = 1.5,
) -> tuple[dict[str, Any], bool, int]:
    """Cached HTTP POST JSON with retries; returns (data, from_cache, attempts_made)."""
    body_bytes = json.dumps(payload, sort_keys=True, ensure_ascii=False).encode("utf-8")
    key = cache_key or (hashlib.sha256(url.encode("utf-8") + b"\0" + body_bytes).hexdigest() + ".json")
    cache_path: Path | None = None
    if cache_dir is not None:
        cache_dir.mkdir(parents=True, exist_ok=True)
        cache_path = cache_dir / key
        if cache_path.is_file() and cache_path.stat().st_size > 0:
            return json.loads(cache_path.read_text(encoding="utf-8")), True, 0

    last_exc: Exception | None = None
    for attempt in range(1, retries + 1):
        req = urllib.request.Request(
            url,
            data=body_bytes,
            method="POST",
            headers={
                "Content-Type": "application/json",
                "Accept": "application/json",
                "User-Agent": "CKB-Process-v2/2.0 (Scientific Workload Pipeline)",
                "Connection": "close",
            },
        )
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                raw = resp.read()
            parsed = json.loads(raw.decode("utf-8"))
            if cache_path is not None and raw:
                fd, tmp_name = tempfile.mkstemp(
                    dir=str(cache_dir),
                    prefix=f".cache_{os.getpid()}_",
                    suffix=".tmp",
                )
                try:
                    with os.fdopen(fd, "wb") as fh:
                        fh.write(raw)
                    Path(tmp_name).replace(cache_path)
                except Exception:
                    Path(tmp_name).unlink(missing_ok=True)
            return parsed, False, attempt
        except urllib.error.HTTPError as exc:
            if exc.code in (400, 404):
                raise
            last_exc = exc
        except Exception as exc:
            last_exc = exc
        if attempt < retries:
            time.sleep(backoff * attempt)
    assert last_exc is not None
    raise last_exc
