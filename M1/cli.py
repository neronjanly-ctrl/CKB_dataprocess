"""CLI for M1 target TXT parsing."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from common.io_utils import ensure_external_path

from .parser import run_m1


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m M1.cli")
    ap.add_argument("--input", type=Path, required=True, help="Target TXT file")
    ap.add_argument("--output-dir", type=Path, required=True, help="M1 stage output directory")
    args = ap.parse_args(argv)
    out_dir = ensure_external_path(args.output_dir, "output_dir")
    res = run_m1(args.input, out_dir)
    print(json.dumps(res, ensure_ascii=False, indent=2))
    return 0 if res["status"] == "PASS" else 2


if __name__ == "__main__":
    raise SystemExit(main())
