"""CLI for M2 MCCS pdbget structure download and split."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from common.io_utils import ensure_external_path, load_config

from .mccs_downloader import run_m2_for_target


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m M2.cli")
    ap.add_argument("--target-label", required=True)
    ap.add_argument("--identifiers", nargs="+", required=True, help="PDB IDs or UniProt ID")
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--config", type=Path, default=None)
    args = ap.parse_args(argv)
    out_dir = ensure_external_path(args.output_dir, "output_dir")
    cfg = load_config(args.config)
    res = run_m2_for_target(
        target_label=args.target_label,
        identifiers=args.identifiers,
        stage_dir=out_dir,
        config=cfg,
    )
    print(json.dumps(res, ensure_ascii=False, indent=2))
    return 0 if res["status"].startswith("COMPLETED") else 2


if __name__ == "__main__":
    raise SystemExit(main())
