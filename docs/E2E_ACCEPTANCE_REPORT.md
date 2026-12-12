# CKB-MAS 开发之 CKB_DataProcess (M1–M8) 验收记录

- **测试输入**：`C:\Users\14602\Desktop\RA_Study\CKB_MAS\test_CKB.txt`（`PTN22：Q9Y2R2`、`DRB1：P01911`、`HMR1：Q95460`、`PADI4：Q9UM07`）
- **MVP 审计脚本**：`C:\Users\14602\Desktop\RA_Study\CKB_MAS\MVP_Version\run_mvp_e2e_audit.py`
- **MVP 原始审计报告**：`C:\Users\14602\Desktop\RA_Study\CKB_MAS\MVP_Version\e2e_audit_test_ckb\e2e_audit_report.json`
- **全新集成项目**：`C:\Users\14602\Desktop\RA_Study\CKB_MAS\CKB_DataProcess`（含 `M1`–`M8` 独立子模块与 `pipeline.py`）
- **最终生成载荷**：`C:\Users\14602\Desktop\RA_Study\CKB_MAS\CKB_DataProcess\gcp_workloads`（Run ID：`run_20261128T051040Z`，全量耗时 `704.61s`，`all_targets_ready_for_docking = true`）

---

## 一、`CKB_DataProcess`（M1–M8）实机运行结果总览

### 1. 全局根级产物（`gcp_workloads/`）
- `Proteins.csv`（`1,065 bytes`，涵盖 `PTPN22`、`HLA-DRB1`、`MR1`、`PADI4` 完整 15 列元数据）
- `CompoundFPDB_fp2.data`（`508,415 bytes`）与 `CompoundFPDB_fp2.idx`（`37,584 bytes`）：跨靶点统一全局 FP2 指纹库
- `workload_manifest.json` 与 `integrity_report.json`

### 2. 四靶点结构载荷（M1–M6）与化学数据（M7）明细

| 输入靶点 | 工作目录 | ChEMBL ID | M7 化学流水线状态与统计 | Top-3 模型 (`orthosteric/model_1..3`) | 配体分支与口袋策略 | 对接就绪 (`IsReadyForDocking`) | 相似性筛选就绪 (`IsReadyForHunting`) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `PTN22：Q9Y2R2` | `PTN22_HUMAN` | `CHEMBL2889` | **`CHEMDATA_VALIDATED`**（原始 `1,318` → 清洗 `1,214` → 入库 **`700`** 化合物，FP2 `140,195 B`） | `model_1`: `2P6X` (1.90 Å, chain A)<br>`model_2`: `9YG3` (1.96 Å, chain A)<br>`model_3`: `3BRH` (2.20 Å, chain B) | 3 个均为 Apo 结构 → `AUTOMATIC_CAVITY_DETECTION`（未伪造 `Ligand.*`） | **True** | **True** |
| `DRB1：P01911` | `DRB1_HUMAN` | `CHEMBL3831291` | **`CHEMDATA_VALIDATED`**（原始 `121` → 清洗 `116` → 入库 **`55`** 化合物，FP2 `14,499 B`） | `model_1`: `5NI9` (chain B)<br>`model_2`: `4X5W` (chain B)<br>`model_3`: `5NIG` (chain B) | 3 个均为多肽-MHC 复合物（无小分子配体） → `AUTOMATIC_CAVITY_DETECTION` | **True** | **True** |
| `HMR1：Q95460` | `HMR1_HUMAN` | `CHEMBL5465401` | **`NO_DATA`**（在线下载 `13` 条原始记录，经既有 `WF2` 活性阈值规则清洗后为 `0` 条，忠实记录 `NO_QUALIFYING_ACTIVITY_AFTER_WF2`） | `model_1`: `6PUD` (chain C)<br>`model_2`: `6PUG` (chain C)<br>`model_3`: `6PUL` (chain C) | 3 个均确认小分子共晶配体 → `LIGAND_GUIDED`（均生成完整 `Ligand.pdb/.pdbqt/.pka`） | **True** | **False** (`NO_DATA`) |
| `PADI4：Q9UM07` | `PADI4_HUMAN` | `CHEMBL6111` | **`CHEMDATA_VALIDATED`**（原始 `4,925` → 清洗 `1,841` → 入库 **`1,593`** 化合物，FP2 `358,699 B`） | `model_1`: `2DEW` (chain X, Apo)<br>`model_2`: `2DEX` (chain X, Apo)<br>`model_3`: `3B1U` (chain A, Holo) | `model_1/2`: `AUTOMATIC_CAVITY_DETECTION`<br>`model_3`: `LIGAND_GUIDED`（含 `Ligand.pdb/.pdbqt/.pka`） | **True** | **True** |

