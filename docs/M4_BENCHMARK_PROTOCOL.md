# CKB_DataProcess M4 基准评测协议冻结文档（M4_BENCHMARK_PROTOCOL v1.0）

- **冻结日期：** 2026-12-08
- **依据说明书：** `CKB_DataProcess_LLM.md`（v0.3）
- **门禁状态：** **G4 PASS（Protocol v1.0 已在沙盒开发集完成调优并冻结；此后严禁依据 16 个保留测试集回改 Prompt、Schema 或 Validator）**

---

## 1. 冻结资产与 SHA-256 校验码

| 资产路径 | 角色 | SHA-256 |
|---|---|---|
| `configs/models.toml` | 统一模型注册表（3×2 正式对称矩阵 + 沙盒隔离） | `938fe5a785af3b822a0b4b186fd028b83f581156a610aeeac8ad82a6e22c369f` |
| `common/llm_router.py` | 零依赖加固路由器与预留式熔断账本 | `49aefbdfed0587d4678f7122bfdd65ee557f527c4af4aeba9934b906cfcfbf15` |
| `M4/evidence_collector.py` | `gemmi 0.7.5` 零坐标确定性 Evidence Package 采集器 | `b4bb86e79cdd7f88cd96ab9d8059b3cfeb579cc0679323de74d1186fd46b86c4` |
| `M4/decision_validator.py` | JSON Schema v1.0 + 确定性白名单与业务规则校验器 | `da5437f2db3d5183139f4183f00f0c806874756acd679e113bb031b541869c1e` |
| `M4/structure_synthesizer.py` | 确定性多链/融合剥离/辅因子 PDB 合成器 | `2449ccdecbf2596f454d311c1a3ea03ff78b9b025d7dec8478f6e74bd215272f` |
| `benchmark/schemas/m4_decision.schema.json` | 统一决策契约 JSON Schema v1.0（19 键） | `16a0f7dc891f894631a6ba27ba5737d893031f9531f2338db5ee37b0166ff4fc` |
| `benchmark/prompts/mode_a_v1.0.md` | Mode A（统一开放检索）基础提示词 | `35ec33fb0697728e047b080fe715ddd8177af7f5c1ec388c95d3ef9613b81f6a` |
| `benchmark/prompts/mode_b_v1.0.md` | Mode B（原文献锚定 + 通用领域协议，零测试集泄漏） | `38dab0e2d798a937d3ca03da76ef4236eb51fbb07282b1bb9d7f0b8bdad21f3c` |
| `benchmark/prompts/mode_a_native_v1.0.md` | Mode A-Native（原生联网盲搜专项对照）提示词 | `304b2a772a604dd4beb22731c39fcb66fd844c167931841f1ab2006881518c91` |
| `benchmark/dataset/benchmark_manifest.json` | 20 案例分层清单（4 Dev + 16 Holdout） | `486c7b240bdc38f0cb127dd6e90b69c4eebdcd486a0871f78e9337fee0a4840d` |
| `benchmark/dataset/benchmark_gt.json` | 20 案例独立权威 Ground Truth | `70255a3cd1d5a0d1afb10a0f117a8f17d078f8d31d84cec8a7aa949534cb099c` |

---

## 2. 统一控制变量（所有模式与模型严格一致）

- **采样参数：** `temperature = 0.0`、`max_tokens = 8192`（经 Day 1 与 Day 4 沙盒实测，7 个模型均默认开启思考模式，设置 `8192` 避免推理阶段 `finish_reason=length` 截断）；
- **输出约束：** 全部三套模式使用**完全一致的 19 键嵌套 JSON Schema v1.0**（`response_format={"type":"json_object"}`）与同一份 `M4/decision_validator.py`；
- **执行策略：** 严格串行调度、预留式预算熔断（百炼 5 模型软熔断线 `800,000` Token）、先落盘原始响应与账本再解析 JSON、超时记 `AMBIGUOUS_BILLING` 不盲目重发；
- **防泄漏检查：** 单元测试 `test_mode_b_prompt_has_no_holdout_pdb_leakage` 已强制验证 `mode_b_v1.0.md` 不包含 16 个保留测试集 PDB ID；
- **重复实验隔离：** `replicate_id = 1, 2, 3` 纳入缓存指纹，且 `replicate_id > 1` 强制 `use_cache = False`。

---

## 3. 正式实验矩阵与预算规划（Day 5）

| 实验轨道 | 参与模型 | 案例范围 | 单元数 | 备注 |
|---|---|---|---:|---|
| **Baseline 0（已冻结）** | 未改动 `M4/curator.py` | 4 Dev + 16 Holdout | 20（0 Token） | Holdout 核心全对率 `43.75%`（7/16），误报配体率 `25.0%`（4/16） |
| **主矩阵 Core** | 正式 6 模型（Qwen / DeepSeek / GLM × 旗舰/轻量） | 16 Holdout × 2 模式（Mode A / Mode B） | **192** | `scnet_max` 严格排除 |
| **高难子集重复性** | 正式 6 模型 | 5 高难 Holdout（`4X5W`,`5NIG`,`1TQN`,`5MO4`,`6OIM`）× 2 模式 × 2 额外轮次（`r2, r3`） | **120** | 禁用缓存独立运行 |
| **Mode A-Native 专项对照** | 4 个已验证支持原生 `enable_search` 的百炼模型（`qwen4_max`, `qwen38_flash`, `deepseek_v4_pro`, `deepseek_v41_flash`） | 8 高难 Holdout 子集（`4X5W`,`5NIG`,`2DEW`,`1TQN`,`3BWM`,`5MO4`,`5D41`,`6OIM`） | **32** | 独立列表报告，不混入 6 模型主表均分 |

---

## 4. Day 3–4 门禁实测依据摘要

- **G3（M5/M6 下游实机冒烟）：** 5/5（100%）通过 `SYBYL-X 2.1.1 / Surflex-Dock 2.706` + `Docker stcmz/mccs`（Chimera/OpenBabel/Vega ZZ/`pdbqtf`/`pdbm`/PROPKA）+ `PyMOL2` 渲染；证实双链异源二聚体 `5NI9`（`['A','B']`）与受体保留有机辅因子 `1U72`（`NDP` 完整保留至最终 `AminoAcids_fixed.pdbqt`，55 行含极性氢原子，且 `Pocket.mol2` 从 661 原子收束至 591 原子）均零报错兼容下游载荷链路。
- **G4（沙盒开发集调优）：** 在零百炼额度消耗下，于 `scnet_max`（8/8 全部 `valid=True`，Mode B 核心准确率 `100%`、突变检测 `100%`、思考 Token `-46%`、中位延迟 `-57%`）与 `glm_flash` 上验证闭环，并将 `glm_flash` 超时上调至 `240s` 以适配 SCNet 响应延迟。
