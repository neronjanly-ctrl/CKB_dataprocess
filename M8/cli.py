"""CLI for M8 gcp_workloads integrity evaluation."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from .workload_assembler import evaluate_workload_integrity


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m M8.cli")
    ap.add_argument("--workloads-dir", type=Path, required=True)
    args = ap.parse_args(argv)
    rep = evaluate_workload_integrity(args.workloads_dir)
    print(json.dumps(rep, ensure_ascii=False, indent=2))
    return 0 if rep["all_targets_ready_for_docking"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
