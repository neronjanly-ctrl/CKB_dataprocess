#!/usr/bin/env bash
# 一键执行封装版 CKB_process_v2 (M1 -> M8 Holo-priority) 并在指定外部路径生成 gcp_workloads 与 .zip
# 封装约束: CKB_process_v2 仅作为纯功能实现目录，严禁将输出载荷或中间工作区写入本目录或 v1 目录内部。
#
# 用法示例 (WSL Ubuntu 终端):
#   bash run_pipeline.sh /mnt/c/Users/14602/Desktop/RA_Study/CKB_MAS/test_CKB.txt \
#                        /mnt/c/Users/14602/Desktop/RA_Study/CKB_Outputs/gcp_workloads

set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"

if [[ $# -lt 2 ]]; then
  echo "用法: bash run_pipeline.sh <input_targets.txt> <external_output_workloads_dir> [external_workspace_dir]" >&2
  echo "注意: <external_output_workloads_dir> 必须显式指定在 ${SCRIPT_DIR} 之外。" >&2
  exit 1
fi

INPUT_TXT="$1"
OUTPUT_ROOT="$2"
WORKSPACE_ARG="${3:-}"

if [[ ! -f "$INPUT_TXT" ]]; then
  echo "[ERROR] 找不到输入靶点文件: $INPUT_TXT" >&2
  exit 1
fi

RESOLVED_OUT="$(./.venv/bin/python -B -c 'import sys; from pathlib import Path; print(Path(sys.argv[1]).resolve())' "$OUTPUT_ROOT")"
if [[ "$RESOLVED_OUT" == "$SCRIPT_DIR" || "$RESOLVED_OUT" == "$SCRIPT_DIR/"* ]]; then
  echo "[ERROR] 输出目录 ($RESOLVED_OUT) 不能位于功能封装目录 ($SCRIPT_DIR) 内部，请指定外部路径！" >&2
  exit 1
fi

EXTRA_ARGS=()
if [[ -n "$WORKSPACE_ARG" ]]; then
  RESOLVED_WS="$(./.venv/bin/python -B -c 'import sys; from pathlib import Path; print(Path(sys.argv[1]).resolve())' "$WORKSPACE_ARG")"
  if [[ "$RESOLVED_WS" == "$SCRIPT_DIR" || "$RESOLVED_WS" == "$SCRIPT_DIR/"* ]]; then
    echo "[ERROR] 中间工作区 ($RESOLVED_WS) 不能位于功能封装目录 ($SCRIPT_DIR) 内部，请指定外部路径！" >&2
    exit 1
  fi
  EXTRA_ARGS+=(--workspace "$RESOLVED_WS")
fi

ZIP_PATH="${RESOLVED_OUT}.zip"

echo "============================================================"
echo " CKB_DataProcess 一键自动化流水线 (M1 -> M8, 零内部产物封装模式)"
echo " 输入文件 : $INPUT_TXT"
echo " 输出目录 : $RESOLVED_OUT"
echo " 压缩包   : $ZIP_PATH"
echo "============================================================"

cd "$SCRIPT_DIR"
./.venv/bin/python -B pipeline.py \
  --input "$INPUT_TXT" \
  --output-workloads "$RESOLVED_OUT" \
  "${EXTRA_ARGS[@]}"

echo "[PACK] 正在打包 ${ZIP_PATH} ..."
./.venv/bin/python -B - "$RESOLVED_OUT" "$ZIP_PATH" <<'PY'
import sys
import zipfile
from pathlib import Path

src_dir = Path(sys.argv[1]).resolve()
zip_file = Path(sys.argv[2]).resolve()
if zip_file.exists():
    zip_file.unlink()

with zipfile.ZipFile(zip_file, "w", compression=zipfile.ZIP_DEFLATED) as zf:
    for path in sorted(src_dir.rglob("*")):
        if path.is_file():
            arcname = Path(src_dir.name) / path.relative_to(src_dir)
            zf.write(path, arcname.as_posix())

print(f"[DONE] 已生成压缩包: {zip_file} ({zip_file.stat().st_size:,} bytes)")
PY
