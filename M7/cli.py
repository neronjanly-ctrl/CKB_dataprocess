"""CLI for M7 WF0-WF5 chemical bioactivity & FP2 pipeline."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from common.io_utils import ensure_external_path, load_config

from .wf_runner import run_m7_for_target


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m M7.cli")
    ap.add_argument("--target-label", required=True)
    ap.add_argument("--uniprot-id", required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--config", type=Path, default=None)
    args = ap.parse_args(argv)

    out_dir = ensure_external_path(args.output_dir, "output_dir")
    cfg = load_config(args.config)
    res = run_m7_for_target(
        target_label=args.target_label,
        uniprot_id=args.uniprot_id,
        stage_dir=out_dir,
        config=cfg,
    )
    print(json.dumps(res, ensure_ascii=False, indent=2))
    return 0 if res["status"] in {"CHEMDATA_VALIDATED", "NO_DATA"} else 2


if __name__ == "__main__":
    raise SystemExit(main())
