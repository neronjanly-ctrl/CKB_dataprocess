"""CLI for M5 SYBYL-X Protomol Pocket.mol2 generation."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from common.io_utils import ensure_external_path, load_config, read_json

from .protomol import run_m5_for_target


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m M5.cli")
    ap.add_argument("--m4-manifest", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--config", type=Path, default=None)
    args = ap.parse_args(argv)

    out_dir = ensure_external_path(args.output_dir, "output_dir")
    cfg = load_config(args.config)
    m4_man = read_json(args.m4_manifest)
    res = run_m5_for_target(
        target_label=m4_man["target_label"],
        uniprot_id=m4_man.get("uniprot_id"),
        m4_manifest=m4_man,
        stage_dir=out_dir,
        config=cfg,
    )
    print(json.dumps(res, ensure_ascii=False, indent=2))
    return 0 if res["status"] == "COMPLETED" else 2


if __name__ == "__main__":
    raise SystemExit(main())
