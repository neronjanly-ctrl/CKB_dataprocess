# CKB_DataProcess LLM 辅助 M4 结构整理与多模型对照基准实验验收报告

- **验收状态：** **`SPRINT_COMPLETE`**（全部 7 天里程碑、门禁 G0–G7、344 次正式保留测试集调用、16/16 真实 M5/M6 端到端兼容验证、最小生产回写与 23/23 全量离线回归测试全部通过）
- **生成时间：** 2026-12-09（UTC+8）
- **依据设计文档：** `CKB_DataProcess_LLM.md`（v0.3，2026-12-08）
- **冻结评测协议：** [docs/M4_BENCHMARK_PROTOCOL.md](M4_BENCHMARK_PROTOCOL.md)（Prompt v1.0 / Schema v1.0 / Validator / GT 均在保留测试集运行前冻结并留存 SHA-256 指纹）
- **权威数据归档（外部目录 `CKB_RuntimeData/llm_benchmark/`）：**
  - 全量 344 单元离线评测结果：`metrics/evaluation_holdout_test_final_344.json`
  - 核心 192 单元快照：`metrics/evaluation_holdout_test_core192.json`
  - Mode A-Native 32 单元独立快照：`metrics/evaluation_holdout_test_mode_a_native32.json`
  - 真实 M5/M6 端到端验证档案：`runs/downstream_verify_qwen4_max/downstream_verification_summary.json`
  - 权威调用与成本账本：`llm_usage_ledger.jsonl`

---

## 1. 执行摘要与核心结论

本研究针对 `CKB_DataProcess` 既定管线中 **M4 结构整理与结合位点判定** 在复杂 PDB 结构（异源多聚体、催化突变/肽段假 Apo、必需有机辅因子与催化金属、多配体竞争、嵌合融合与共价复合物）上的结构性短板，设计并工程化落地了**“零坐标确定性证据包（Evidence Package）+ LLM 语义决策（Mode B）+ 确定性白名单校验器 + 确定性 PDB 结构合成器”**的混合架构，并在 20 例 100% 人源、可被 `SYBYL-X 2.1.1` / `Docker stcmz/mccs` 处理的复杂 PDB 分层基准集（4 开发集 + 16 保留测试集）上，完成了严格受控的 **3 家族 × 2 档位对称六模型** 对照实验与消融验证。

在本研究构建的 20 例复杂 PDB 基准集与指定 API 版本条件下，核心实证结论如下：

1. **架构价值（RQ1 / 消融结论）：** 在 16 例保留测试集上，冻结原确定性规则基线（**Baseline 0**）的全部核心正确率仅为 **43.75%（7/16）**，假阳性配体率高达 **25.00%（4/16，将 `FAD`/`HEM`/`SAM`/`ANP` 辅因子误判为药理学配体）**。引入 LLM 后，仅给开放检索片段的 **Mode A** 将 6 模型平均核心正确率提升至 **76.04%（73/96）**，但仍存在 **6.25%** 假阳性配体率与 **1.04%** 幻觉率；采用零坐标结构化证据包与白名单校验的 **Mode B** 将 6 模型平均核心正确率进一步推升至 **89.58%（86/96，相对 Baseline 0 提升 `+45.83 pp`，相对 Mode A 提升 `+13.54 pp`）**，并将**假阳性配体率与白名单幻觉率双双降至 `0.00%`**。在全部 87 个成功返回并解析的 Mode B 有效响应中，**86/87（98.85%）全部核心科学指标完全正确**（5 个百炼模型在所有非超时/非截断有效 Mode B 响应上达到 **100.0% 科学正确**）。
2. **盲搜反例验证（Mode A-Native 专项对照）：** 在 4 个经实测支持百炼原生 `enable_search` 的正式模型 × 8 例高难度保留测试集（`n = 32`）的严格同案例配对比较中，盲目启用联网搜索（**Mode A-Native**）导致单次均值 Token 飙升至 **11,267**（成功响应 13k–24k，约为 Mode B 的 **1.5–2 倍**）、中位延迟恶化至 **44.24 s**、超时/截断失败率高达 **31.25%（10/32）**，而全部核心正确率骤降至 **59.38%（19/32）**、突变/共价识别率仅 **46.88%**（显著劣于同子集同模型 Mode B 的 **90.63% 核心正确率**、**0.00% 假阳性**与 **27.04 s** 中位延迟）。这从科学与工程双维度证实：**高质量确定性结构/文献证据包远优于高噪声无约束联网盲搜**。
3. **透明六模型横向评估与生产主选（RQ3）：** 在对称 3 家族 × 2 档位正式六模型中，**`qwen4_max`（百炼 `qwen4-max`）在 Mode B 下取得全满贯表现**：16/16（**100.0%**）全部核心科学正确、**0.0%** 假阳性、**0.0%** 幻觉、**100.0%** Schema/白名单通过、**5/5（100.0%）** 3 轮独立重复性、**18.46 s** 中位延迟（P95 **34.87 s**）、仅 **590** 均值思考 Token（思考最克制），并在真实 `SYBYL-X 2.1.1`（M5）+ `Docker stcmz/mccs` & `PyMOL2`（M6）全链路上实现 **16/16（100.0%）端到端可执行率**。轻量档位中，**`deepseek_v41_flash`** 综合表现突出（Mode B **93.75%** 核心正确、**100.0%** 重复性、最快中位耗时 **15.56 s**），可作为低延迟备选。
4. **混合门控与最小生产回写：** 简单单链 Holo 对照组（`cat1_clean_holo`：`1M17`/`3ERT`/`2VTI`）在 Baseline 0 上即达 **100%（3/3）**，且 `evidence_collector.py` 的 `is_simple_single_chain_holo` 精准区分 3 例简单结构与 17 例复杂结构。生产版 [M4/curator.py](../M4/curator.py) 已按“简单结构零 Token 直走原规则、复杂结构走 Mode B + 白名单校验 + 确定性合成、异常自动安全降级为 `NEEDS_REVIEW`、支持 `HUMAN_OVERRIDE` 零 Token 消费”落地，[M8/workload_assembler.py](../M8/workload_assembler.py) 以非破坏方式附加科学置信度元数据并支持单靶点增量合并，全量 **23 / 23** 离线测试与 `ruff check` 零报错通过。

---

## 2. 系统架构与安全隔离设计

```mermaid
flowchart LR
    M2["M2 MCCS 拆分文件\n(*_AminoAcids.pdb + 非水组分)"] --> EC["M4/evidence_collector.py\n零坐标证据包 (gemmi + SIFTS + CCD + Europe PMC)"]
    EC --> GATE{"混合复杂度门控\nis_simple_single_chain_holo?"}
    GATE -- "Yes (简单单链 Holo, 0 Token)" --> DET["既有确定性规则快路径\nM4/curator.py (Baseline 0)"]
    GATE -- "No (复杂/歧义结构)" --> LLM["common/llm_router.py\nMode B 结构化推理 (默认 qwen4_max)"]
    HO["未来 CKB_WebPlatform\nHUMAN_OVERRIDE JSON (0 Token)"] --> VAL
    LLM --> VAL["M4/decision_validator.py\nJSON Schema v1.0 + 文件/CCD/PMID 白名单 + 辅因子防线"]
    VAL -- "ACCEPT / NEEDS_REVIEW" --> SYN["M4/structure_synthesizer.py\n确定性多链 TER + SIFTS 融合剥离 + 辅因子保留"]
    VAL -- "REJECT / API 异常" --> FB["安全降级确定性路径\n显式标记 NEEDS_REVIEW + 审计日志"]
    DET --> M5["M5 SYBYL-X 2.1.1\nSurflex-Dock Protomol (Pocket.mol2)"]
    SYN --> M5
    FB --> M5
    M5 --> M6["M6 Docker stcmz/mccs + PyMOL2\nChimera / OpenBabel / Vega / PROPKA / Rendering.png"]
    M6 --> M8["M8/workload_assembler.py\ngcp_workloads + curation_metadata.json + 增量合并"]
```

### 合规与工程防线核查
- **零原子坐标入 LLM：** `Evidence Package` 仅包含链/组分文件名、SIFTS 映射、5 Å 接触残基统计、CCD 化学属性、`_struct_conn` 共价键、`_struct_ref_seq_dif` 突变与原文献锚定摘录；最终 `AminoAcids.pdb` 与 `Ligand.pdb` 100% 由确定性代码从已验证 M2 文件逐行合成。
- **密钥隔离与零内部产物：** API 密钥严格隔离于 WSL2 原生路径 `~/.ckb_runtime/secrets.env`（`0600`），代码仓 `CKB_DataProcess` 内经自动化回归测试 `test_zero_internal_artifacts_in_ckb_dataprocess` 强断言**零 `__pycache__`、零 `.pytest_cache`、零 `.ruff_cache`、零 `gcp_workloads`、零密钥文件**。
- **开发沙盒与正式矩阵隔离：** `SCNet-Max`（`scnet_max`，`include_in_formal_benchmark = false`）仅用于 Day 1 探针与 Day 4 开发集调优（8/8 有效），严格未进入任何论文正式六模型主表或生产选型。

---

## 3. 实验结果详表

### 3.1 表 1：Baseline 0 vs. Mode A vs. Mode B 配对受控消融（16 例保留测试集）

> 聚合口径：严格对称 6 个正式模型（`qwen4_max`、`qwen38_flash`、`deepseek_v4_pro`、`deepseek_v41_flash`、`glm_54`、`glm_flash`）在 16 例 Holdout Test Set 上的 `r1` 主评测（每模式 `n = 96`，不含 `SCNet-Max`，不含 `Mode A-Native`）。

| 实验方案 | 样本数 | 受体链精确匹配 | 平均链 F1 | 配体精确匹配 | 假阳性配体率 (↓) | 辅因子/探针准确 | 证据支持率 | 白名单幻觉率 (↓) | 突变/共价识别 | **全部核心正确** | Schema / 白名单通过 | 中位耗时 | 均值 Token/例 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Baseline 0（原规则脚本）** | 16 | 75.00% | — | 75.00% | **25.00%** | 56.25%* | — | 0.00% | 75.00% | **43.75%** | — | — | 0 |
| **Mode A（开放文献对照）** | 96 | 82.29% | 0.8542 | 85.42% | 6.25% | 85.42% | 90.62% | 1.04% | 77.08% | **76.04%** | 88.54% / 90.62% | 34.56 s | 4,596.8 |
| **Mode B（零坐标证据 + 白名单）** | 96 | **90.62%** | **0.9132** | **91.67%** | **0.00%** | **91.67%** | **91.67%** | **0.00%** | **91.67%** | **89.58%** | **90.62% / 91.67%** | **32.30 s** | 7,432.2 |
| *Mode B（仅统计有效解析响应）* | *87* | *98.85%* | *0.9923* | *100.0%* | *0.00%* | *100.0%* | *100.0%* | *0.00%* | *100.0%* | ***98.85%*** | *100% / 100%* | *32.30 s* | — |

> \*注：Baseline 0 栏为 `cofactor_retained_match`（9/16）；Mode B 全部 96 次调用中未达“全部核心正确”的 10 例里，**8 例为工程超时或思考截断（4 次 `AMBIGUOUS_BILLING` + 4 次 `PARSE_ERROR`），1 例为 Schema 缺字段（`glm_flash` on `1FIN`），仅 1 例为科学链选择误差（`glm_flash` on `2V5Z`）**。

---

### 3.2 表 2：正式对称 3 家族 × 2 档位六模型横向基准表（16 例 Holdout Test）

#### (A) Mode B（推荐主架构：结构化零坐标 Evidence Package + 确定性白名单校验）

| 家族 | 档位 | Profile（API 模型） | 受体链 EM | 配体 EM | FP 配体 | 辅因子/探针 | 突变/共价 | **全部核心正确** | Schema / 白名单 | 中位 / P95 耗时 | 均值 Token（思考） | 3 轮重复性 (5 例) | 失分归因 |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| Qwen | 旗舰 | `qwen4_max` (`qwen4-max`) | **100.0%** | **100.0%** | **0.0%** | **100.0%** | **100.0%** | **100.0% (16/16)** | **100% / 100%** | **18.46 / 34.87 s** | 6,492 (**590**) | **100% (5/5)** | 无（全满贯） |
| Qwen | 轻量 | `qwen38_flash` (`qwen3.8-flash`) | 93.75% | 93.75% | 0.0% | 93.75% | 93.75% | **93.75% (15/16)** | 93.75% / 93.75% | 36.60 / 105.08 s | 8,344 (3,144) | **100% (5/5)** | 1 超时 (`5D41`) |
| DeepSeek | 旗舰 | `deepseek_v4_pro` (`deepseek-v4-pro-0813`) | 87.50% | 87.50% | 0.0% | 87.50% | 87.50% | **87.50% (14/16)** | 87.50% / 87.50% | 70.11 / 100.60 s | 8,158 (3,025) | 80% (4/5) | 1 超时 (`5MO4`), 1 截断 (`4G5J`) |
| DeepSeek | 轻量 | `deepseek_v41_flash` (`deepseek-v4.1-flash`) | 93.75% | 93.75% | 0.0% | 93.75% | 93.75% | **93.75% (15/16)** | 93.75% / 93.75% | **15.56 / 27.04 s** | 7,435 (2,013) | **100% (5/5)** | 1 截断 (`5D41`) |
| GLM | 旗舰 (百炼) | `glm_54` (`glm-5.4`) | 87.50% | 87.50% | 0.0% | 87.50% | 87.50% | **87.50% (14/16)** | 87.50% / 87.50% | 46.81 / 76.67 s | **5,959** (1,291) | 80% (4/5) | 2 超时 (`2V5Z`, `5MO4`) |
| GLM | 轻量 (SCNet)* | `glm_flash` (`GLM-5.3-Flash`) | 81.25% | 87.50% | 0.0% | 87.50% | 87.50% | **75.00% (12/16)** | 81.25% / 87.50% | 53.97 / 107.08 s | 8,205 (2,750) | 80% (4/5) | 1 Schema (`1FIN`), 1 链误判 (`2V5Z`), 2 截断 |
| **六模型均值** | — | **`_FORMAL_MEAN` (`n = 96`)** | **90.62%** | **91.67%** | **0.0%** | **91.67%** | **91.67%** | **89.58% (86/96)** | **90.62% / 91.67%** | **32.30 / 98.79 s** | **7,432 (2,135)** | **90.0% (27/30)** | 9 工程事件 + 1 科学误判 |

> \*注：GLM 家族中 `glm_54` 运行于百炼、`glm_flash`（`GLM-5.3-Flash`）运行于 SCNet，存在跨平台与跨小版本（5.4 vs 5.3）混杂因素，详见第 7 节局限性说明。

#### (B) Mode A（无结构化证据包对照：统一开放检索片段 + 原始组分清单）

| Profile | 受体链 EM | 配体 EM | FP 配体 | 幻觉率 | 辅因子/探针 | 突变/共价 | **全部核心正确** | Schema / 白名单 | 中位 / P95 耗时 | 均值 Token（思考） | 3 轮重复性 (5 例) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `qwen4_max` | 87.50% | 87.50% | 12.50% | 6.25% | 93.75% | 81.25% | **81.25% (13/16)** | 93.75% / 93.75% | 18.72 / 30.40 s | 3,549 (722) | 100% (5/5) |
| `qwen38_flash` | 75.00% | 75.00% | 6.25% | 0.00% | 75.00% | 68.75% | **68.75% (11/16)** | 81.25% / 81.25% | 40.37 / 107.41 s | 5,401 (3,302) | 80% (4/5) |
| `deepseek_v4_pro` | 81.25% | 81.25% | 0.00% | 0.00% | 75.00% | 68.75% | **75.00% (12/16)** | 75.00% / 81.25% | 73.80 / 152.26 s | 5,030 (2,845) | 80% (4/5) |
| `deepseek_v41_flash` | 87.50% | 93.75% | 6.25% | 0.00% | 100.0% | 81.25% | **81.25% (13/16)** | 100.0% / 100.0% | 13.59 / 53.44 s | 4,739 (2,354) | 100% (5/5) |
| `glm_54` | 81.25% | 87.50% | 6.25% | 0.00% | 81.25% | 81.25% | **68.75% (11/16)** | 87.50% / 93.75% | 27.44 / 83.89 s | 3,230 (1,049) | 100% (5/5) |
| `glm_flash` | 81.25% | 87.50% | 6.25% | 0.00% | 87.50% | 81.25% | **81.25% (13/16)** | 93.75% / 93.75% | 57.45 / 144.98 s | 5,631 (3,164) | 100% (5/5) |
| **`_FORMAL_MEAN` (`n = 96`)** | **82.29%** | **85.42%** | **6.25%** | **1.04%** | **85.42%** | **77.08%** | **76.04% (73/96)** | **88.54% / 90.62%** | **34.56 / 113.72 s** | **4,597 (2,239)** | **93.3% (28/30)** |

---

### 3.3 表 3：Mode A-Native 免费盲搜专项对照（独立成表，不混入六模型主均值）

> 测试范围：仅在 Day 1 能力快照中实测支持百炼原生 `enable_search` 的 4 个正式模型（`qwen4_max`、`qwen38_flash`、`deepseek_v4_pro`、`deepseek_v41_flash`），于 8 例高难度保留测试集（`4X5W, 5NIG, 2DEW, 1TQN, 3BWM, 5MO4, 5D41, 6OIM`，每模式 `n = 32`）开展同案例同模型三模式配对比较。

#### (A) 同 8 案例 × 同 4 模型三模式配对汇总（`n = 32`）

| 模式 | 全部核心正确 | 假阳性配体率 | 突变/共价识别 | 白名单有效率 | 均值 Token/例 | 中位耗时 | 核心发现 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **Mode A（统一开放文献）** | 81.25% (26/32) | 3.12% (1/32) | 62.50% (20/32) | 93.75% (30/32) | 5,072.6 | 29.43 s | 缺 mmCIF 突变/共价精确锚定 |
| **Mode A-Native（原生盲搜）** | **59.38% (19/32)** | 3.12% (1/32) | **46.88% (15/32)** | **68.75% (22/32)** | **11,267.3** | **44.24 s** | 噪声网页注入导致 Token 翻倍、超时激增且突变识别崩塌 |
| **Mode B（零坐标证据包）** | **90.63% (29/32)** | **0.00% (0/32)** | **90.63% (29/32)** | **90.63% (29/32)** | 7,764.0 | **27.04 s** | 精度最高、耗时最低、零假阳性（有效响应 29/29 = 100%） |

#### (B) Mode A-Native 分模型明细（8 例高难度子集）

| Profile | 受体链 EM | 配体 EM | 假阳性配体 | 突变/共价识别 | **全部核心正确** | 白名单通过 | 中位耗时 | 均值 Token | 账本搜索次数 | 异常记录 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `qwen4_max` | 87.5% | 100.0% | 0.0% | 50.0% | **87.5% (7/8)** | 100% (8/8) | 31.52 s | 13,838 | 8 | 4 例降级 `NEEDS_REVIEW` |
| `qwen38_flash` | 75.0% | 62.5% | 12.5% | 62.5% | **62.5% (5/8)** | 75.0% (6/8) | 75.36 s | 13,345 | 8 | 2 超时 (`5NIG`, `2DEW`) |
| `deepseek_v41_flash` | 75.0% | 75.0% | 0.0% | 50.0% | **62.5% (5/8)** | 75.0% (6/8) | 17.11 s | 14,686 | 8 | 2 思考截断 (`2DEW`, `5MO4`) |
| `deepseek_v4_pro` | 25.0% | 25.0% | 0.0% | 25.0% | **25.0% (2/8)** | 25.0% (2/8) | 96.51 s | 3,201* | 8 | **6/8 超时** (`AMBIGUOUS_BILLING`) |

> \*注：`deepseek_v4_pro` 因 6/8 次请求在 120s 前超时无 usage 回传，均值分母按 8 计故表观均值偏低；其成功完成的 2 例实际单次消耗高达 `9,701` 与 `15,903` tokens。

---

### 3.4 表 4：按 6 类结构复杂度分层表现（六模型聚合）

| 复杂度类别（Holdout 案例） | 样本数 (6 模型) | Baseline 0 核心正确 | Mode A 核心正确 | Mode B 核心正确 | Mode A → Mode B 关键机制变化 |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **Cat 1 Clean Holo** (`1M17, 3ERT, 2VTI`) | 18 | **100.0% (3/3)** | 100.0% (18/18) | 100.0% (18/18) | 证实混合门控对简单单链 Holo 零 Token 走原规则完全无损 |
| **Cat 2 异源多聚体/等位型** (`4X5W, 5NIG, 1FIN`) | 18 | 0.0% (0/3) | 61.11% (11/18) | **94.44% (17/18)** | 链精确匹配 `66.67% → 100.0%`，FP 配体 `16.67% → 0.0%` |
| **Cat 3 真 Apo / 催化突变假 Apo** (`2P6X, 2DEW`) | 12 | 50.0% (1/2) | 58.33% (7/12) | **100.0% (12/12)** | 突变/肽段识别 `41.67% → 100.0%`，零漏报 |
| **Cat 4 有机辅因子/金属** (`2V5Z, 1TQN, 3BWM`) | 18 | 0.0% (0/3) | 94.44% (17/18) | 88.89% (16/18) | 较 Baseline 0（0%，全误判为配体）质变；Mode B 仅 1 超时 + 1 链误判 |
| **Cat 5 多配体竞争** (`5MO4, 5D41`) | 12 | 50.0% (1/2) | 66.67% (8/12) | 58.33% (7/12) | **Mode B 5 例失分 100% 为工程超时/截断**；7/7 有效返回全部正确，FP 配体 `0.0%` |
| **Cat 6 共价与嵌合融合** (`3EML, 4G5J, 6OIM`) | 18 | 66.7% (2/3) | 66.67% (12/18) | **88.89% (16/18)** | 共价/融合识别 `50.0% → 88.89%`，FP 配体 `11.11% → 0.0%` |

---

### 3.5 表 5：5 例高难度结构 3 轮独立重复性审计（`r1 / r2 / r3`，`--no-cache`）

测试子集：`test_04_4X5W`、`test_05_5NIG`、`test_10_1TQN`、`test_12_5MO4`、`test_16_6OIM`。

| Profile | Mode A 3 轮完全一致率 | Mode B 3 轮完全一致率 | Mode B 非一致案例归因 |
| :--- | :---: | :---: | :--- |
| `qwen4_max` | **100% (5/5)** | **100% (5/5)** | 零漂移、零超时 |
| `qwen38_flash` | 80% (4/5) | **100% (5/5)** | Mode A 存在 1 次 `1TQN` 传输异常；Mode B 5/5 全稳定 |
| `deepseek_v41_flash` | **100% (5/5)** | **100% (5/5)** | 零漂移、零超时 |
| `deepseek_v4_pro` | 80% (4/5) | 80% (4/5) | 仅 `5MO4` 出现 1 次超时 + 1 次截断 + 1 次 `REJECT` |
| `glm_54` | **100% (5/5)** | 80% (4/5) | 仅 `5MO4` 在 r1/r3 超时、r2 正常 `ACCEPT` |
| `glm_flash` | **100% (5/5)** | 80% (4/5) | 仅 `5MO4` 在 r2/r3 思考截断、r1 正常 `ACCEPT` |

**重要发现：** 在全部 30 个 Mode B 模型-案例组中，**凡是成功返回有效决策的重复运行，未出现任何 1 例科学决策漂移**；所有 3 处 Mode B 非一致事件均集中在双位点多配体最复杂案例 `5MO4` 的工程超时/截断上。

---

### 3.6 表 6：真实下游 M5（SYBYL-X 2.1.1）与 M6（Docker MCCS + PyMOL2）端到端可执行率

基于主选透明模型 `qwen4_max` Mode B 的全部 **16 例 Holdout Test** 决策，驱动真实本地 `SYBYL-X 2.1.1 / Surflex-Dock 2.706`、`Docker stcmz/mccs`（Chimera + OpenBabel + Vega ZZ + `pdbqtf` + `pdbm` + PROPKA）与 `PyMOL2`，并核查最终 `AminoAcids_fixed.pdbqt` 的链与辅因子保留情况：

| 案例 | 类别 | M4 合成链 | M4 配体 (`Ligand.pdb`) | M5 策略 / 口袋原子数 | M6 / PyMOL 状态 | 最终 `AminoAcids_fixed.pdbqt` 保真审计 | E2E 通过 |
| :--- | :--- | :---: | :---: | :--- | :---: | :--- | :---: |
| `test_01_1M17` | Clean Holo | `['A']` | `AQ4` | `LIGAND_GUIDED` / 609 | `PAYLOAD_VALIDATED` / `RENDERED` | `chains=[A]` | PASS |
| `test_02_3ERT` | Clean Holo | `['A']` | `OHT` | `LIGAND_GUIDED` / 487 | `PAYLOAD_VALIDATED` / `RENDERED` | `chains=[A]` | PASS |
| `test_03_2VTI` | Clean Holo | `['A']` | `LZ3` | `LIGAND_GUIDED` / 378 | `PAYLOAD_VALIDATED` / `RENDERED` | `chains=[A]` | PASS |
| `test_04_4X5W` | 异源多聚体 | `['A','B']` | `None` | `AUTO_CAVITY` / 848 | `PAYLOAD_VALIDATED` / `RENDERED` | `chains=[A,B]` 双链完整保留 | PASS |
| `test_05_5NIG` | 异源多聚体 | `['A','B']` | `None` | `AUTO_CAVITY` / 1468 | `PAYLOAD_VALIDATED` / `RENDERED` | `chains=[A,B]` 双链完整保留 | PASS |
| `test_06_1FIN` | 异源多聚体 | `['A','B']` | `None` | `AUTO_CAVITY` / 939 | `PAYLOAD_VALIDATED` / `RENDERED` | `chains=[A,B]` + **`ATP:35`** 无损保留 | PASS |
| `test_07_2P6X` | 真 Apo | `['A']` | `None` | `AUTO_CAVITY` / 153 | `PAYLOAD_VALIDATED` / `RENDERED` | `chains=[A]` | PASS |
| `test_08_2DEW` | 催化突变假 Apo | `['X']` | `None` | `AUTO_CAVITY` / 549 | `PAYLOAD_VALIDATED` / `RENDERED` | `chains=[X]` + **`CA:5`** 无损保留 | PASS |
| `test_09_2V5Z` | 辅因子 | `['A']` | `SAG` | `LIGAND_GUIDED` / 362 | `PAYLOAD_VALIDATED` / `RENDERED` | `chains=[A]` + **`FAD:62`** 无损保留 | PASS |
| `test_10_1TQN` | 辅因子 | `['A']` | `None` | `AUTO_CAVITY` / 699 | `PAYLOAD_VALIDATED` / `RENDERED` | `chains=[A]` + **`HEM:43`** 无损保留 | PASS |
| `test_11_3BWM` | 辅因子+金属 | `['A']` | `DNC` | `LIGAND_GUIDED` / 106 | `PAYLOAD_VALIDATED` / `RENDERED` | `chains=[A]` + **`SAM:33, MG:1, K:1`** 无损保留 | PASS |
| `test_12_5MO4` | 多配体竞争 | `['A']` | `NIL` | `LIGAND_GUIDED` / 518 | `PAYLOAD_VALIDATED` / `RENDERED` | `chains=[A]`（正构 NIL，别构 AY7 归探针） | PASS |
| `test_13_5D41` | 多配体+辅因子 | `['A']` | `57N` | `LIGAND_GUIDED` / 358 | `PAYLOAD_VALIDATED` / `RENDERED` | `chains=[A]` + **`ANP:36, MG:1`** 无损保留 | PASS |
| `test_14_3EML` | 嵌合 GPCR 融合 | `['A']` | `ZMA` | `LIGAND_GUIDED` / 494 | `PAYLOAD_VALIDATED` / `RENDERED` | `chains=[A]`（T4L 融合标签经 SIFTS 剥离） | PASS |
| `test_15_4G5J` | 共价复合物 | `['A']` | `0WN` | `LIGAND_GUIDED` / 629 | `PAYLOAD_VALIDATED` / `RENDERED` | `chains=[A]`（保留共价告警） | PASS |
| `test_16_6OIM` | 共价+辅因子 | `['A']` | `MOV` | `LIGAND_GUIDED` / 619 | `PAYLOAD_VALIDATED` / `RENDERED` | `chains=[A]` + **`GDP:33, MG:1`** 无损保留 | PASS |

- **端到端 M5/M6 可执行率：** **`16 / 16（100.0%）`**（加上 Day 3 开发集 5/5 对照冒烟测试——其中 `1U72` 保留 `NDP` 辅因子使 Surflex 口袋由 `661` 原子精准收缩至 `591` 原子且 Chimera/Vega 完整保留 `NDP` 55 行——累计 **21 / 21 真实下游执行零失败**）。

---

## 4. 典型修正与失败案例深度剖析

1. **异源多聚体 + 辅因子双陷阱（`test_06_1FIN`，人源 CDK2 + Cyclin A + ATP）：**
   - **Baseline 0：** 因仅保留目标 UniProt `P24941`（CDK2）单链，直接丢弃激活必需伴侣链 Cyclin A（`B`），同时因无辅因子识别规则将 `ATP` 误当药理学配体（假阳性）。
   - **Mode A：** 6 个模型中有 **5 个失败**（3 例截断 Cyclin A 链并误将 ATP 当配体，1 例 `qwen4_max` 发生幻觉/Schema 报错，1 例 `deepseek_v4_pro` 传输报错）。
   - **Mode B：** 零坐标证据包明确呈现生物组装体 `A+B` 界面接触与 `ATP` 的 `ORGANIC_COFACTOR` 属性后，**5/6 模型完全正确**（保留 `A+B` 双链与 `ATP` 于受体、`Ligand.pdb = None`），仅 `glm_flash` 出现 1 次 Schema 缺字段。
2. **催化失活突变体 + 底物肽段假 Apo（`test_08_2DEW`，PADI4 C645A + H3 肽 + 5 Ca²⁺）：**
   - **Baseline 0：** 未识别 `C645A` 催化位点突变，也未保留 5 个必需结构钙离子。
   - **Mode A & Mode A-Native：** 因开放摘要未显式列出残基编号突变，4/6 模型在 Mode A 下漏报 `C645A` 突变告警或错误纳入肽段链；Mode A-Native 下突变识别率更是跌至 46.88%。
   - **Mode B：** mmCIF `_struct_ref_seq_dif` 直接锚定 `C645A` 突变与 5 个 `CA` 离子，**6/6（100%）正式模型全部精准识别并输出 `ACTIVE_SITE_MUTANT` 告警**。
3. **辅因子假阳性根除（`2V5Z` FAD、`1TQN` HEM、`3BWM` SAM+MG、`5D41` ANP+MG）：**
   - **Baseline 0** 在上述 4 例上 100% 产生假阳性配体（`FP = 25.0%`）；**Mode B** 联合确定性辅因子防线在全部 96 次调用中将 **FP 配体率压至 `0.00%`**，并在真实 M6 产物中证实 `FAD`/`HEM`/`SAM`/`ANP`/`GDP` 均可无损保留于 `AminoAcids_fixed.pdbqt`。
4. **长思考模型的工程边界（`test_12_5MO4` 与 `test_13_5D41`）：**
   - 本批实测的全部 7 个模型均为默认开启隐式思维链（`reasoning_content`）的思考模型。面对双位点竞争（`5MO4`：正构 `NIL` vs 别构 `AY7`）与多组分激酶（`5D41`：`ANP` + `MG` + `57N`），轻量或深度思考模型（`qwen38_flash`、`deepseek_v4_pro`、`glm_flash`）的思考 Token 常飙升至 **3,000–7,000**，触发 120s 客户端超时或 8192 `max_tokens` 截断；而旗舰 `qwen4_max` 平均仅用 **590** 思考 Token 即精准收敛，揭示了**思考效率（Reasoning Efficiency）**是工业级结构生物信息管线选型的核心工程维度。

---

## 5. 最终调用账本与成本对账（`llm_usage_ledger.jsonl`）

统计覆盖自 Day 1 能力探针、Day 4 沙盒开发调优至 Day 5 全部 344 次正式保留测试集调用的完整全生命周期（对账时间：2026-12-09 13:15 UTC+8）：

| Profile | 平台 | 角色 | 累计调用 | 实际总 Token | 超时预留 Token | 有效已用 Token | 本地软熔断上限 | 剩余额度 | 账本搜索次数 | 熔断/切换事件 |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `qwen4_max` | 百炼 | 正式主矩阵（**生产主选**） | 65 | 371,321 | 0 | 371,321 | 800,000 | **428,679** | 8 / 40 | 0 |
| `qwen38_flash` | 百炼 | 正式主矩阵 | 62 | 485,623 | 60,000 | 545,623 | 800,000 | **254,377** | 8 / 40 | 0 |
| `deepseek_v4_pro` | 百炼 | 正式主矩阵 | 62 | 385,574 | 90,000 | 475,574 | 800,000 | **324,426** | 8 / 20 | 0 |
| `deepseek_v41_flash` | 百炼 | 正式主矩阵（**低延迟备选**） | 66 | 447,506 | 0 | 447,506 | 800,000 | **352,494** | 8 / 20 | 0 |
| `glm_54` | 百炼 | 正式主矩阵 | 55 | 250,747 | 40,000 | 290,747 | 800,000 | **509,253** | 0 / 0 | 0 |
| `glm_flash` | SCNet | 正式主矩阵 | 63 | 400,306 | 30,000 | 430,306 | 80,000,000 | **79,569,694** | 0 / 0 | 0 |
| `scnet_max` | SCNet | 开发沙盒（不入主表） | 21 | 112,812 | 0 | 112,812 | 25,000,000 | **24,887,188** | 0 / 0 | 0 |
| `kimi_k31_pro` | 百炼 | 可选扩展（未启用） | 0 | 0 | 0 | 0 | 800,000 | **800,000** | 0 / 0 | 0 |

- **预算合规性：** 全部 5 个百炼正式模型有效已用 Token 处于 `291k–546k`（占 800k 软件红线的 **36%–68%**），全周期**零熔断、零付费溢出、零静默切换模型**。

---

## 6. 生产回写与回归测试验收

- **[configs/default.toml](../configs/default.toml)：** 新增 `[m4_llm]` 配置节，默认 `curation_mode = "deterministic"` 保证既有脚本 100% 零改动向后兼容；启用 `hybrid` 模式时默认指向实证最优透明模型 `default_profile = "qwen4_max"`。
- **[M4/curator.py](../M4/curator.py)：** 落地混合门控（`is_simple_single_chain_holo` 零 Token 走快路径）、复杂结构 Mode B + 白名单校验 + 确定性合成、API/校验失败自动安全降级至确定性路径并打标 `NEEDS_REVIEW` + `llm_fallback_audit.json`，以及零 Token `HUMAN_OVERRIDE` 消费接口。
- **[M8/workload_assembler.py](../M8/workload_assembler.py) 与 [pipeline.py](../pipeline.py)：** 完整保留既有 GCP 布尔门禁（`IsReadyForComputation` / `IsReadyForVisualization` / `IsReadyForDocking`），非破坏式落盘 `curation_metadata.json` 与 `has_models_needing_review` 科学置信度元数据，新增 `--incremental-merge` 单靶点非破坏更新能力及 `--m4-mode` / `--m4-profile` / `--secrets-file` / `--human-override-dir` 命令行选项。
- **全量质检：** `ruff check` **All checks passed**；`pytest` **23 / 23 PASSED**（涵盖路由器熔断与账本、Schema/白名单防幻觉、无 Holdout 泄露检查、20 例 GT 自洽性、混合门控快路径、Mode B 多链合成与失败降级、`HUMAN_OVERRIDE`、M8 增量合并及零内部产物强断言）。

---

## 7. 局限性、方法学边界与后续演进

1. **学术断言边界：** 本报告所有模型排名与定量指标均严格限定于“在本研究构建的 20 例复杂人源 PDB 基准集、Protocol v1.0 提示词与 2026-12 实测 API 版本条件下”，不外推为通用大语言模型能力排序。
2. **GLM 家族跨平台与跨版本混杂：** 对称六模型矩阵中，GLM 旗舰档（`glm-5.4`）运行于阿里云百炼平台，而轻量档（`GLM-5.3-Flash`）运行于 SCNet 平台，同时存在跨推理基础设施（延迟/流控）与跨小代际（5.4 vs 5.3）两项混杂因素；论文讨论档位缩放效应（Flagship vs. Flash）时以同平台同代际的 Qwen 与 DeepSeek 家族为主论证，GLM 家族显式标注平台差异。
3. **沙盒模型隔离：** `SCNet-Max` 因聚合路由透明度限制，仅作为开发阶段零成本沙盒使用，严格排除在论文主表与生产选型之外。
4. **后续演进方向：**
   - **M5 `resproto` 肽段/探针锚定口袋生成：** 当前 `structure_synthesizer.py` 已输出标准 `pocket_evidence.json`（保留肽段与探针路径），`Surflex-Dock v2.706` 亦已验证支持 `resproto` 命令，后续可为 `TIER2_PEPTIDE_OR_PROBE_ANCHORED` 结构直接生成残基列表锚定口袋，替代盲搜空腔；
   - **`CKB_WebPlatform` 3D 复核闭环：** 对接 `curation_metadata.json`（`needs_human_review`）与 `--human-override-dir` + `--incremental-merge`，实现“复杂结构自动初筛 → 3D 界面人工一键复核 → 单靶点无损回写 `gcp_workloads`”的完整人机协同工作流。
