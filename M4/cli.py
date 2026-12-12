"""CLI for M4 structure curation."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from common.io_utils import ensure_external_path, load_config, read_json

from .curator import run_m4_for_target


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m M4.cli")
    ap.add_argument("--m3-selection", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--cache-dir", type=Path, required=True)
    ap.add_argument("--config", type=Path, default=None)
    args = ap.parse_args(argv)

    out_dir = ensure_external_path(args.output_dir, "output_dir")
    cache_dir = ensure_external_path(args.cache_dir, "cache_dir")
    cfg = load_config(args.config)
    sel = read_json(args.m3_selection)
    res = run_m4_for_target(
        target_label=sel["target_label"],
        uniprot_id=sel.get("uniprot_id"),
        m3_selection=sel,
        stage_dir=out_dir,
        cache_dir=cache_dir,
        min_domain_residues=int(cfg.get("pipeline", {}).get("min_domain_residues", 50)),
    )
    print(json.dumps(res, ensure_ascii=False, indent=2))
    return 0 if res["status"] == "COMPLETED" else 2


if __name__ == "__main__":
    raise SystemExit(main())
