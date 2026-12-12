"""M1 target TXT parsing with full-width colon normalization and multi-target batch support."""

from __future__ import annotations

import re
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

from common.io_utils import atomic_write_text, sha256_file, utc_now, write_json

_UNIPROT_RE = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$"
)
_PDB_RE = re.compile(r"^[0-9][A-Za-z0-9]{3}$")


@dataclass(frozen=True)
class ParsedTarget:
    line_number: int
    target_label: str
    uniprot_id: str | None
    explicit_pdb_ids: tuple[str, ...]
    raw_line: str
    normalized_line: str


def parse_targets_file(input_path: Path) -> dict[str, Any]:
    """Parse target TXT file supporting both ASCII ':' and full-width Chinese '：'."""
    raw_text = input_path.read_text(encoding="utf-8-sig")
    targets: list[ParsedTarget] = []
    issues: list[dict[str, Any]] = []
    seen_labels: set[str] = set()

    for idx, raw_line in enumerate(raw_text.splitlines(), start=1):
        stripped = raw_line.strip()
        if not stripped or stripped.startswith("#"):
            continue

        # Normalize full-width colon (U+FF1A) and full-width spaces
        normalized = stripped.replace("：", ":").replace("\u3000", " ")
        if ":" not in normalized:
            issues.append(
                {
                    "line_number": idx,
                    "code": "MISSING_SEPARATOR",
                    "message": f"Line {idx} lacks ':' or '：' separator: {stripped!r}",
                }
            )
            continue

        label_part, rhs_part = normalized.split(":", 1)
        label = re.sub(r"\s+", "_", label_part.strip())
        tokens = [
            tok.strip().upper() for tok in re.split(r"[\s,;]+", rhs_part.strip()) if tok.strip()
        ]
        if not label or not tokens:
            issues.append(
                {
                    "line_number": idx,
                    "code": "EMPTY_TARGET_OR_IDENTIFIERS",
                    "message": f"Line {idx} has empty label or identifier list.",
                }
            )
            continue

        if label.upper() in seen_labels:
            issues.append(
                {
                    "line_number": idx,
                    "code": "DUPLICATE_TARGET_LABEL",
                    "message": f"Duplicate target label {label!r} on line {idx}.",
                }
            )
            continue
        seen_labels.add(label.upper())

        uniprot_id: str | None = None
        explicit_pdbs: list[str] = []
        for tok in tokens:
            if _PDB_RE.match(tok):
                if tok not in explicit_pdbs:
                    explicit_pdbs.append(tok)
            elif _UNIPROT_RE.match(tok):
                if uniprot_id is None:
                    uniprot_id = tok
                else:
                    issues.append(
                        {
                            "line_number": idx,
                            "code": "MULTIPLE_UNIPROT_IDS",
                            "message": f"Multiple UniProt IDs on line {idx}: keeping {uniprot_id}, ignoring {tok}.",
                        }
                    )
            else:
                issues.append(
                    {
                        "line_number": idx,
                        "code": "UNRECOGNIZED_IDENTIFIER",
                        "message": f"Token {tok!r} on line {idx} is neither a 4-char PDB ID nor UniProt accession.",
                    }
                )

        if uniprot_id is None and not explicit_pdbs:
            issues.append(
                {
                    "line_number": idx,
                    "code": "NO_VALID_IDENTIFIERS",
                    "message": f"Line {idx} ({label}) has no valid UniProt or PDB identifiers.",
                }
            )
            continue

        rhs_canon = " ".join(([uniprot_id] if uniprot_id else []) + explicit_pdbs)
        targets.append(
            ParsedTarget(
                line_number=idx,
                target_label=label,
                uniprot_id=uniprot_id,
                explicit_pdb_ids=tuple(explicit_pdbs),
                raw_line=stripped,
                normalized_line=f"{label}: {rhs_canon}",
            )
        )

    return {
        "input_path": str(input_path.resolve()),
        "input_sha256": sha256_file(input_path),
        "parsed_at": utc_now(),
        "target_count": len(targets),
        "targets": [asdict(t) for t in targets],
        "issues": issues,
        "status": "PASS" if targets else "FAILED",
    }


def run_m1(input_path: Path, stage_dir: Path) -> dict[str, Any]:
    stage_dir.mkdir(parents=True, exist_ok=True)
    parsed = parse_targets_file(input_path)
    norm_lines = [t["normalized_line"] for t in parsed["targets"]]
    atomic_write_text(
        stage_dir / "normalized_targets.txt", "\n".join(norm_lines) + ("\n" if norm_lines else "")
    )
    write_json(stage_dir / "m1_manifest.json", parsed)
    return parsed
