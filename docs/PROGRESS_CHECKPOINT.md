# CKB_DataProcess LLM-M4 项目阶段进度检查点（Progress Checkpoint）

- **记录时间：** 2026-12-09 13:20（UTC+8）
- **依据说明书：** `CKB_DataProcess_LLM.md`（v0.3）
- **当前状态：** **`SPRINT_COMPLETE`（全部 7 天里程碑与门禁 G0–G7 全部验收通过）**
- **终版实验与验收报告：** [docs/EXPERIMENT_ACCEPTANCE_REPORT.md](EXPERIMENT_ACCEPTANCE_REPORT.md)

---

## 全部里程碑完成清单

| 阶段 / 门禁 | 状态 | 核心交付物与实证结果 |
| :--- | :---: | :--- |
| **密钥隔离与零内部产物** | PASS | WSL2 原生 `~/.ckb_runtime/secrets.env`（`0600`）；`CKB_DataProcess` 经自动化测试强断言零缓存、零密钥、零 `gcp_workloads` |
| **Day 1（G0 / G1）** | PASS | [LOCAL_REPO_AUDIT.md](LOCAL_REPO_AUDIT.md)、[models.toml](../configs/models.toml)、[llm_router.py](../common/llm_router.py)、`capabilities_snapshot.json`（7/7 连通） |
| **Day 2（G2）** | PASS | 20 例 100% 人源分层基准 [benchmark_manifest.json](../benchmark/dataset/benchmark_manifest.json)、独立 [benchmark_gt.json](../benchmark/dataset/benchmark_gt.json)、冻结 Baseline 0（43.75% 核心正确，25.0% FP 配体） |
| **Day 3（G3）** | PASS | [m4_decision.schema.json](../benchmark/schemas/m4_decision.schema.json)、[evidence_collector.py](../M4/evidence_collector.py)、[decision_validator.py](../M4/decision_validator.py)、[structure_synthesizer.py](../M4/structure_synthesizer.py)、真实 M5/M6 开发集冒烟 5/5 PASS |
| **Day 4（G4 协议冻结）** | PASS | [M4_BENCHMARK_PROTOCOL.md](M4_BENCHMARK_PROTOCOL.md)（全量 SHA-256 冻结）、`scnet_max` 沙盒 Dev 验证 8/8 `valid=True`、无 Holdout 泄露断言通过 |
| **Day 5（三批次全量 344 单元）** | PASS | Batch 1 核心对称六模型 192/192 + Batch 2 5 例高难度重复性 120/120 + Batch 3 Mode A-Native 32/32，**零熔断、零异常中断** |
| **Day 6（离线评测 + 真实下游）** | PASS | Mode B 六模型均值 **89.58%** 核心正确（**0.0% FP / 0.0% 幻觉**，有效响应 **98.85%** 正确）；`qwen4_max` Mode B **16/16（100%）** + 真实 M5/M6 端到端 **16/16（100%）** |
| **Day 7（生产回写 + 回归 + 报告）** | PASS | [default.toml](../configs/default.toml)、[M4/curator.py](../M4/curator.py)、[M8/workload_assembler.py](../M8/workload_assembler.py)、[pipeline.py](../pipeline.py)、[test_production_integration.py](../tests/test_production_integration.py)（`ruff` 0 错、`pytest` 23/23 PASS）、[EXPERIMENT_ACCEPTANCE_REPORT.md](EXPERIMENT_ACCEPTANCE_REPORT.md) |
