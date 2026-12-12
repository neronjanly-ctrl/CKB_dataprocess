# CKB_DataProcess — CKB-MAS 端到端自动化科研计算载荷构建引擎 (M1–M8)

本项目作为纯粹的功能实现模块封装了 CKB-MAS 第一阶段全部核心生产流水线（`M1`–`M8`），实现从靶点输入列表一键自动化生成可直接挂载至 GenericComputationPlatform (GCP) 的 `gcp_workloads` 目录体系。

## 封装与零内部产物原则

- **纯功能实现封装**：`CKB_DataProcess/` 仅承载 `M1`–`M8` 源代码、配置与运行环境（`.venv`），运行过程中**绝不在本目录内部写入任何平台载荷、中间工作区、API 缓存、`.pyc` 字节码或 `.NET` 编译产物**。
- **显式外部输出路径**：所有调用方（命令行、自动化脚本或前后端服务）必须显式传入位于 `CKB_DataProcess/` 之外的 `--output-workloads <外部目录>`；若传入路径位于 `CKB_DataProcess/` 内部，`common.io_utils.ensure_external_path` 将立即拦截并抛出 `ValueError`。
- **外部运行时与缓存目录**：中间工作区（`--workspace`）、跨任务 API 缓存（`--cache-dir`）与 `M7` `.NET` 宿主编译产物默认自动落盘于系统外部临时运行时目录（可通过环境变量 `CKB_RUNTIME_ROOT` 或命令行参数自定义到任意外部数据盘路径）。

## 目录架构

- `common/`：确定性原子 I/O、WSL/Windows 路径映射、外部路径边界守卫与 Docker 自检/唤醒。
- `M1/`：靶点 TXT 解析与归一化（兼容全角中文冒号 `：` 与半角 `:`，原生支持多靶点批处理）。
- `M2/`：Docker Desktop Linux Engine 自检/自启动与 `stcmz/mccs` (`pdbget`) 结构下载及蛋白/配体拆分。
- `M3/`：UniProt / RCSB / PDBe SIFTS 多源元数据检索、短肽片段过滤（`<50 aa`）与 Top-3 分辨率优选。
- `M4/`：mmCIF + SIFTS + CCD 精细化审查、同源多聚体代表链优选、融合蛋白剔除、`AminoAcids.pdb` 与条件性 `Ligand.pdb` 提取。
- `M5/`：Windows `SYBYL-X 2.1.1` / `Surflex-Dock v2.706` 无头自动生成 `Pocket.mol2`（支持 `LIGAND_GUIDED` 与 `AUTOMATIC_CAVITY_DETECTION`）及 `PyMOL2` 光线追踪渲染。
- `M6/`：Docker `stcmz/mccs` 计算载荷生成（Chimera 1.17.3、Open Babel 3.1.1、Vega ZZ 3.2.2、PROPKA 3.5.0、MCCS `pdbm` / `pdbqtf`）。
- `M7/`：C#/.NET 7 反射宿主 `CkbWfHost`（自动编译至外部缓存目录）串联调用既有 `WF0`–`WF5`（在线 ChEMBL 活性下载、清洗、化合物准备与 `FP2` 指纹预计算）。
- `M8/`：外部目标路径 `gcp_workloads/` 组装、全局 `Proteins.csv` 与 `CompoundFPDB_fp2.{data,idx}` 统一索引构建及 `TargetIntegrity` 完整性核验。
- `pipeline.py`：支持 CLI 与 Python 函数调用（含 `on_event` 实时进度回调钩子）的 M1→M8 编排入口。

## 快速运行

### 1. 命令行直接调用（WSL Ubuntu 环境）

```bash
./.venv/bin/python -B pipeline.py \
  --input /mnt/c/Users/14602/Desktop/RA_Study/CKB_MAS/test_CKB.txt \
  --output-workloads /mnt/c/Users/14602/Desktop/RA_Study/CKB_Outputs/gcp_workloads
```

### 2. 一键运行并自动打包 `.zip`

```bash
bash run_pipeline.sh \
  /mnt/c/Users/14602/Desktop/RA_Study/CKB_MAS/test_CKB.txt \
  /mnt/c/Users/14602/Desktop/RA_Study/CKB_Outputs/gcp_workloads
```

### 3. 前后端服务作为封装库调用

```python
from pathlib import Path
from pipeline import run_pipeline

summary = run_pipeline(
    input_txt=Path("/data/ckb_jobs/job_001/input_targets.txt"),
    output_workloads_dir=Path("/data/ckb_jobs/job_001/gcp_workloads"),
    workspace_dir=Path("/data/ckb_jobs/job_001/run_workspace"),
    cache_dir=Path("/data/ckb_runtime/shared_api_cache"),
    on_event=lambda evt: print(evt),
)
```
