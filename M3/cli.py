"""CLI for M3 metadata discovery & structure selection."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from common.io_utils import ensure_external_path, load_config, read_json

from .selector import discover_candidate_pool, finalize_m3_selection


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m M3.cli")
    sub = ap.add_subparsers(dest="cmd", required=True)

    disc = sub.add_parser("discover")
    disc.add_argument("--target-label", required=True)
    disc.add_argument("--uniprot-id", default=None)
    disc.add_argument("--explicit-pdbs", nargs="*", default=[])
    disc.add_argument("--output-dir", type=Path, required=True)
    disc.add_argument("--cache-dir", type=Path, required=True)
    disc.add_argument("--config", type=Path, default=None)

    fin = sub.add_parser("finalize")
    fin.add_argument("--target-label", required=True)
    fin.add_argument("--uniprot-id", default=None)
    fin.add_argument("--candidate-pool", type=Path, required=True)
    fin.add_argument("--m2-dir", type=Path, required=True)
    fin.add_argument("--output-dir", type=Path, required=True)
    fin.add_argument("--config", type=Path, default=None)

    args = ap.parse_args(argv)
    out_dir = ensure_external_path(args.output_dir, "output_dir")
    cfg = load_config(args.config)
    pipe_cfg = cfg.get("pipeline", {})

    if args.cmd == "discover":
        cache_dir = ensure_external_path(args.cache_dir, "cache_dir")
        res = discover_candidate_pool(
            target_label=args.target_label,
            uniprot_id=args.uniprot_id,
            explicit_pdb_ids=args.explicit_pdbs,
            stage_dir=out_dir,
            cache_dir=cache_dir,
            pool_limit=int(pipe_cfg.get("candidate_pool_limit", 6)),
            min_domain_residues=int(pipe_cfg.get("min_domain_residues", 50)),
        )
        print(json.dumps(res, ensure_ascii=False, indent=2))
        return 0 if res["status"] == "PASS" else 2

    m2_man = read_json(args.m2_dir / "m2_manifest.json")
    pool = read_json(args.candidate_pool)
    res = finalize_m3_selection(
        target_label=args.target_label,
        uniprot_id=args.uniprot_id,
        candidate_pool=pool,
        m2_manifest=m2_man,
        m2_dir=args.m2_dir,
        stage_dir=out_dir,
        max_models=int(pipe_cfg.get("max_models_per_target", 3)),
    )
    print(json.dumps(res, ensure_ascii=False, indent=2))
    return 0 if res["status"] == "COMPLETED" else 2


if __name__ == "__main__":
    raise SystemExit(main())
