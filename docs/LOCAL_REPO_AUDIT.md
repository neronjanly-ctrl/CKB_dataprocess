# CKB_DataProcess 本地仓库只读审计报告（LOCAL_REPO_AUDIT）

- **审计日期：** 2026-12-08
- **依据说明书：** `CKB_DataProcess_LLM.md`（v0.3，2026-12-08）
- **审计范围：** `C:\Users\14602\Desktop\RA_Study\CKB_MAS\CKB_DataProcess` 全部源码、配置、运行环境、依赖、测试基线与历史运行记录（只读核查，未重构 M4，未修改 M5/M6/M7/M8，未发起任何正式批量模型调用）

---

## 1. 仓库根目录、模块目录与运行入口

| 项目 | 实证结果 |
|---|---|
| Windows 根目录 | `C:\Users\14602\Desktop\RA_Study\CKB_MAS\CKB_DataProcess` |
| WSL2 根目录 | `/mnt/c/Users/14602/Desktop/RA_Study/CKB_MAS/CKB_DataProcess` |
| Git 状态 | **非 Git 仓库**（根目录无 `.git` 目录；后续实验 run manifest 需以源码内容 SHA-256 或显式初始化 Git 固化代码版本） |
| 模块目录 | `common/`（`io_utils.py`, `docker_engine.py`, `llm_router.py`）、`configs/`（`default.toml`, `models.toml`）、`M1/`–`M8/`、`docs/`、`.venv/` |
| 主运行入口 | `pipeline.py`（`run_pipeline()` + CLI `main()`；`pyproject.toml` 声明入口 `ckb-dataprocess = "pipeline:main"`）；`run_pipeline.sh`（外部路径校验 → `./.venv/bin/python -B pipeline.py` → 自动打包 `.zip`） |
| 子模块独立 CLI | `python -m M1.cli` … `python -m M8.cli`、`python -m common.llm_router` |

---

## 2. `pipeline.py` 真实执行顺序、`on_event` 回调与产出清单

### 2.1 执行顺序（已逐行核实 `pipeline.py`）

1. **全局预热：** `ensure_host_built(cfg, runtime_root=ext_runtime)`（在外部运行时目录预编译 M7 `.NET 7` 宿主 `CkbWfHost.dll`）。
2. **输入解析（`M1`）：** `run_m1(input_txt, run_root / "M1")` → 产出 `normalized_targets.txt`、`m1_manifest.json`。
3. **逐靶点串行流水线：**
   - **`M7`：** `run_m7_for_target(...)`（`WF0`–`WF5`）→ 产出 `wf_workdir/<Protein>_<Organism>/{Properties.txt, *_Bioactivities.{txt,csv}, *_ProvisionedCompounds.csv, *_ChemblCompounds.fp2}`、`fpdb/`、`m7_manifest.json`；优先获取权威 `ProteinSymbol` 与 `OrganismSymbol`。
   - **`M3(A: discover)`：** `discover_candidate_pool(...)` → 查 UniProt / RCSB / PDBe SIFTS（缓存至 `<cache_dir>/{uniprot,rcsb,pdbe}/`），产出 `raw_api/`、`candidate_pool.json`。
   - **`M2`：** `run_m2_for_target(...)` → Docker `stcmz/mccs` 运行 `pdbget -s -f ... -O inplace`，产出 `environment_audit.json`、`input/download_list.txt`、`downloaded_raw/<label>/<PDB>/{<PDB>.pdb, <Chain>_AminoAcids.pdb, <Chain>_<Comp>.pdb}`、`logs/`、`m2_manifest.json`。
   - **`M3(B: finalize)`：** `finalize_m3_selection(...)` → 核对 M2 成功结构并锁定 Top-3（可配置 `max_models_per_target`），产出 `selected_structures.json`、`m3_manifest.json`。
   - **`M4`：** `run_m4_for_target(...)` → 产出 `structures/<PDB>/{decisions/, output/}` 与 `m4_manifest.json`。
   - **`M5`：** `run_m5_for_target(...)` → Windows 无头 `SYBYL-X 2.1.1` / `Surflex-Dock 2.706`，产出 `structures/<PDB>/{workdir/, output/Pocket.mol2, logs/, m5_structure_manifest.json}` 与 `m5_manifest.json`。
   - **`M6`：** `run_m6_for_target(...)` → Docker `stcmz/mccs`（Chimera + OpenBabel + Vega ZZ + `pdbqtf` + `pdbm` + PROPKA）+ 本机 PyMOL2 渲染，产出 `structures/<PDB>/{staging/, payload/, logs/, m6_structure_manifest.json}` 与 `m6_manifest.json`。
4. **全局组装（`M8`）：** `assemble_gcp_workloads(...)` → 组装外部 `gcp_workloads/`（`<Protein>_<Organism>/<cavity>/model_1..N`、`Proteins.csv`、全局 `CompoundFPDB_fp2.{data,idx}`、`integrity_report.json`、`workload_manifest.json`），并在未启用 `--clean-workspace` 时落盘 `run_root/pipeline_summary.json`。

### 2.2 `on_event` 回调钩子

- 签名：`on_event: Callable[[dict[str, Any]], None] | None = None`，经 `_emit()` 自动注入 `timestamp = utc_now()`。
- 实际触发点：`PIPELINE_STARTED`、`STAGE_COMPLETED`（`M1`、`M7`、`M2`、`M3`、`M4`、`M5`、`M6`）、`PIPELINE_COMPLETED`。
- 备注：`M3(A: discover)` 完成后暂未单独发射事件，仅在 `M3(B: finalize)` 后发射 `stage="M3"`。

---

## 3. `common/io_utils.py` 核心函数真实行为

| 函数 | 真实实现与行为 |
|---|---|
| `project_root()` | 返回 `Path(__file__).resolve().parents[1]`，即 `CKB_DataProcess` 根目录。 |
| `ensure_external_path(path, label)` | 解析 `path.resolve()`，若等于或位于 `project_root().resolve()` 之内，立即抛出 `ValueError`；封装边界严格生效。 |
| `default_external_runtime_root()` | ① 若环境变量 `CKB_RUNTIME_ROOT` 非空，经 `to_host_path()` 与 `ensure_external_path()` 返回；② 否则在 WSL 环境下调用 `/mnt/c/Windows/System32/cmd.exe /d /c "echo %TEMP%"`（`cwd="/tmp"`）取得 Windows `%TEMP%/ckb_dataprocess`（本机实测为 `/mnt/c/Users/14602/AppData/Local/Temp/ckb_dataprocess`，当前仅含 `dotnet_host`）；③ 其余平台退回 `Path(tempfile.gettempdir()) / "ckb_dataprocess"`。 |
| `read_json(path)` | `json.loads(path.read_text(encoding="utf-8"))`。 |
| `write_json(path, data)` | 自动创建父目录，UTF-8 + `indent=2` + LF，通过 `tempfile.mkstemp` + `Path.replace()` 实现同目录原子落盘。 |
| `http_get_json(...)` | 封装 `http_get_bytes()`：支持 `cache_dir` / `cache_key` 原子写缓存（命中直接返回 `(data, True)`）、`User-Agent: CKB-DataProcess/1.0`、默认 `timeout=25s`、`retries=3`、退避 `backoff * attempt`（`HTTP 404` 不重试直接抛出）。 |
| `utc_now()` | 返回 `datetime.now(UTC).isoformat()`。 |

---

## 4. 当前 `M4/curator.py` 契约与硬编码限制

### 4.1 输入 / 输出契约

- **输入：** `m3_selection`（含 `selected_structures[].{pdb_id, rank, resolution_angstrom, m2_root, m2_files.{protein_chain_files, component_files}}`）、缓存或拉取的 `mmcif/{pdb_id}.cif`、`pdbe/{pdb_id}.json`（PDBe SIFTS v2）、`ccd/{comp_id}.json`（RCSB ChemComp）。
- **输出：**
  - `structures/<PDB>/decisions/{receptor_decision.json, ligand_decision.json, structure_decision.json}`
  - `structures/<PDB>/output/{AminoAcids.pdb, [Ligand.pdb, ligand_metadata.json]}`
  - `m4_manifest.json`（下游关键字段：`structures[].status == "COMPLETED"`、`amino_acids_pdb.{path, sha256, size_bytes}`、条件性 `ligand_pdb.{path, sha256, size_bytes, component_id, ccd_name}`、`rank`、`pdb_id`）。

### 4.2 已核实的硬编码限制（本子项目改造焦点）

1. **强制单链择优与异源伙伴链过早丢弃：** 第 414–415 行 `if target_acc and len(explicit_target_res) == 0: continue` 直接跳过非目标 UniProt 链；第 467–475 行仅取 `pool_chains[0]` 单链写出 `AminoAcids.pdb`。对于异源多聚体界面口袋（如 MHC-II `DRB1` 的 `5NI9`/`4X5W` 需 DRA + DRB1 双链），另一半结合槽被截断。
2. **`EXCLUDED_COMP_IDS` 缺少有机辅因子：** 黑名单包含水、金属、无机离子（含 `PO4`/`SO4`）、结晶缓冲/溶剂、聚糖与脂类，但未收录常见有机辅因子（`NAD`/`NAP`/`NDP`/`FAD`/`FMN`/`HEM`/`HEC`/`ATP`/`ADP`/`GTP`/`GDP`/`SAM`/`SAH`/`COA`/`PLP` 等），导致有机辅因子易被误判为 `PHARMACOLOGICAL_LIGAND` 写入 `Ligand.pdb`，且无法并入 `AminoAcids.pdb`。
3. **过早丢弃定位探针与多肽证据：** `PO4` 被黑名单直接剔除，短肽链被 `explicit_target_res == 0` 跳过，未保留为 `pocket_evidence`（例如 `PTN22` `3BRH` 的 Lck 活性位点肽与 $\text{PO}_4^{3-}$ 均丢失）。
4. **缺少突变与共价键解析：** 未读取 mmCIF `_struct_ref_seq_dif`（如 `3BRH` 催化突变 `D195A`/`C227S`）与 `_struct_conn`（共价抑制剂键合），也未读取 Biological Assembly（`_pdbx_struct_assembly_gen`）。
5. **启发式配体打分单一：** 仅依据重原子数 $\ge 10$、碳原子 $>0$、4.5 Å 接触残基 $\ge 4$、最近距离 $\le 4.2$ Å 及接触残基数排序，无法消解正构 vs. 变构/辅因子/共价配体歧义。
6. **PDB 写出无多链映射表：** 仅拼接原始行 + `TER` + `END`，无链间 `TER` 规范与 `chain_res_map.json`。

---

## 5. `M5/protomol.py` 消费契约与本机 `SYBYL-X 2.1.1` / `Surflex-Dock` 兼容性

- **输入消费：** 读取 `m4_manifest["structures"]` 中 `status == "COMPLETED"` 条目的 `amino_acids_pdb.path` 与可选 `ligand_pdb.path`。有 `ligand_pdb` 时执行 `LIGAND_GUIDED`（`proto Ligand.mol2`），无则执行 `AUTOMATIC_CAVITY_DETECTION`（`proto none`）。
- **本机实测状态：**
  - `C:\Users\14602\SYBYL-X2\sybylx2.1.1\sybyl_win.bat` **存在且可执行**；
  - `surflex-dock.exe` 实测版本为 **`Surflex-Dock v2.706.13294`**；
  - 实测命令行帮助确认同时原生支持 **`proto sitemol protein protomol`** 与 **`resproto reslist protein protomol`**（均支持 `-proto_thresh` 与 `-proto_bloat`）。
- **多链 / 含辅因子待实测风险（Day 3 门禁 G3 必须实机验证）：**
  - `M5/protomol.py` 通过 `sybyl.exe` 执行 `pdb in M1 "AminoAcids.pdb"` → `biopolymer addh M1 ALL` → `mol out M1 "AminoAcids_H.mol2"`。
  - 多链 `AminoAcids.pdb`（含链间 `TER` 及不同链重叠残基编号）与并入 `AminoAcids.pdb` 的 `HETATM` 有机辅因子/催化金属在 `sybyl.exe` 加氢、MOL2 导出及 `surflex-dock.exe` 寻腔时的真实表现尚未实测，必须在 Day 3 以 `5NI9`（双链）与辅因子样例冒烟确认。

---

## 6. `M6/payload_prep.py` 消费契约与多链 / 含辅因子兼容性

- **输入消费：** 联合消费 `m4_manifest`（`amino_acids_pdb.path`、可选 `ligand_pdb.path`）与 `m5_manifest`（`status == "POCKET_MOL2_VALIDATED"` 下的 `pocket_mol2.path`）。
- **容器与跨模块工具链：**
  1. Docker `stcmz/mccs` 内运行 `chimera --nogui AminoAcids.pdb incompleteSideChains.py` → `AminoAcids_fixed.pdb`。源码核实 `incompleteSideChains.py` 遍历全部模型和残基，遇到无标准氨基酸模板或无 `CA`/`CB` 的非标准 `HETATM` 会安全跳过修补，但随 `Midas.write` 一并写出；
  2. `obabel /work/AminoAcids.pdb -O /work/AminoAcids.mol2`；
  3. `vega /work/AminoAcids_fixed.pdb -o /work/AminoAcids_fixed.raw.pdbqt -f VINA -c Gasteiger -p VINA -l GEN -r APOLAR -w` + `pdbqtf`；
  4. `pdbm -CL -l15 /work/Pocket.mol2 > /work/Pocket.conf`；
  5. 条件性配体 `vega ... -j FLEX` + `pdbqtf` + `propka3`/`propka31`（PROPKA 失败仅输出 `WARN` 不中断）；
  6. 跨模块调用 `M5/pymol_renderer.py::render_structure_png` 调用 Windows 本机 `C:/Users/14602/AppData/Local/Schrodinger/PyMOL2/Scripts/pymol.exe`（已确认存在）渲染 `Rendering.png`。
- **多链 / 含辅因子待实测风险（Day 3 门禁 G3）：** `vega` 在 `AminoAcids_fixed.pdb` 中包含多链或含金属/有机辅因子 `HETATM` 时，可能因 Gasteiger 电荷或 VINA 原子类型分配报错（甚至触发 `skipped failed file` 拦截），需 Day 3 实机验证容器日志与产出 `AminoAcids_fixed.pdbqt`。
- **当前 Docker 状态：** `wsl -l -v` 核实 `docker-desktop` 当前处于 `Stopped` 状态（M2/M6 运行时将由 `ensure_docker_ready(auto_start=True)` 唤醒或需手动启动）。

---

## 7. `M7/wf_runner.py` 与 `CkbWfHost/Program.cs` 只读反射机制

- `ensure_host_built()` 对 `CkbWfHost.csproj` 与 `Program.cs` 取 SHA-256 前 12 位，将源码复制并 `dotnet build -c Release` 到 `<runtime_root>/dotnet_host/CkbWfHost_<hash>/bin/CkbWfHost.dll`，`CKB_DataProcess` 内无编译产物。
- `Program.cs` 以只读方式经 `AssemblyLoadContext.Default.LoadFromAssemblyPath` 加载 `C:\RA-KDP\GenericComputationPlatform` 下既有 `.NET 7` `WF0`–`WF5` DLL，自动向进程 `PATH` 注入 `C:\Program Files\OpenBabel-2.4.1`，所有 WSL 子进程调用均锁定 `cwd="/tmp"`。
- 已确认本机 `C:/Program Files/dotnet/dotnet.exe` 与 `C:/RA-KDP/GenericComputationPlatform` 均存在；本子项目**严禁修改或重写 M7 及既有化学数据流程**。

---

## 8. `M8/workload_assembler.py` 与 `orthosteric` 现状

- **`evaluate_structure_integrity()`：** 仅检查 `AminoAcids.*`、`Ligand.*`、`Pocket.*`、`Rendering.png`、`Properties.txt` 是否存在，以 `HasStructurePdbqt and HasPocketConf` 判定 `IsReadyForComputation`，缺乏科学置信度分层、`NEEDS_REVIEW` 标记或活性位点突变警告字段。
- **全清重建行为：** `assemble_gcp_workloads()` 第 166–167 行在组装前无条件 `shutil.rmtree(output_workloads_dir)`，无法直接支持未来 Web 平台单靶点局部重跑（须在后续集成中保持默认兼容的同时注意增量改造边界）。
- **`orthosteric` 默认写入：** `configs/default.toml`（`default_binding_cavity = "orthosteric"`）与 `pipeline.py`（第 70 行）默认将所有靶点模型写入 `orthosteric/model_1..N` 及 `Properties.txt` 的 `BindingCavity=orthosteric`。

---

## 9. `.venv` 与 `gemmi` 依赖实证

- `pyproject.toml` 声明唯一第三方依赖 `gemmi>=0.6.5`。
- WSL `.venv` 实测版本：
  - **Python：** `3.12.3`（`/usr/bin/python3.12`）
  - **`gemmi`：** **`0.7.5`**
  - 同环境可用工具包：`jsonschema 4.26.0`、`pytest 9.2.0`、`ruff 0.17.6`、`biopython 1.88`、`numpy 2.5.5`、`pyyaml 6.0.4`
- **关键工程发现（跨目录依赖）：** `.venv/lib/python3.12/site-packages/` 自身仅含 `pip 24.0`，核心依赖通过 `shared_deps.pth` 指向 `/mnt/c/Users/14602/Desktop/RA_Study/CKB_MAS/MVP_Version/CKB-MAS_M4_Starter_v0.1/.venv/lib/python3.12/site-packages`。若未来移动或清理 `MVP_Version`，将导致 `CKB_DataProcess/.venv` 失效（记录为环境风险项）。
- **当前 `M4` 对 `gemmi` 的调用范围：** 仅限 `_sifts_residue_uniprot_map()` 内通过 `gemmi.cif.read_file` 读取 `_pdbx_poly_seq_scheme.`，尚未发挥 `gemmi` 在组装体解析、零坐标接触计算、共价键与突变提取方面的能力。

---

## 10. 测试基线、历史运行记录与既有 LLM 草案差距

### 10.1 测试与静态检查基线

- **自动化测试：** `CKB_DataProcess/tests/` 目录**尚未建立**（零单元/回归测试用例）。
- **Ruff 静态检查：** 运行 `.venv/bin/python -B -m ruff check` 仅检出 1 处错误：`common/llm_router.py:213` 使用已弃用别名 `EnvironmentError`（规则 `UP024`，应改为 `OSError`）。

### 10.2 最近一次真实运行记录与本地可用数据

- `docs/E2E_ACCEPTANCE_REPORT.md` 记录 Run ID `run_20261128T051040Z`（输入 `test_CKB.txt` 4 靶点 `PTN22/DRB1/HMR1/PADI4`，耗时 `704.61s`，`all_targets_ready_for_docking = true`；历史遗留路径 `CKB_DataProcess\gcp_workloads` 在封装化后已清除）。
- `MVP_Version/e2e_audit_test_ckb/m1m2_runs/` 保留了 4 个靶点已下载拆分的 M2 结构缓存（PTN22 10 个含 `3BRH`/`2P6X`/`9YG3`、DRB1 104 个含 `5NI9`/`4X5W`/`5NIG`、HMR1 80 个含 `6PUD`/`6PUG`/`6PUL`、PADI4 26 个含 `2DEW`/`2DEX`/`3B1U`），可作为基准集构建参考来源（实际基准集缓存仍须统一落盘到外部 `CKB_RuntimeData`）。

### 10.3 仓库中已有 LLM 初版文件与 v0.3 说明书的差距清单

仓库内存在 2026-12-08 16:17–16:18 创建的初版 `configs/models.toml` 与 `common/llm_router.py`，经逐行对照 `CKB_DataProcess_LLM.md` v0.3，存在以下必须补齐的缺口：

| 文件 | 当前现状（初版） | v0.3 说明书要求（Day 1 必改） |
|---|---|---|
| `configs/models.toml` | 缺少 `deepseek_v41_flash`；无 `role` / `include_in_formal_benchmark` / `family` / `tier`；静态硬编码 `supports_json_mode` 与 `supports_native_search` 布尔值 | 按 3 家族 × 2 档位补齐 `deepseek_v41_flash`（`deepseek-v4.1-flash`）；显式隔离 `scnet_max` 沙盒（`include_in_formal_benchmark = false`）与 6 正式模型；移除静态臆测能力布尔值，改为外部实测能力快照 |
| `common/llm_router.py` | ① 先 `extract_json_object()` 后写账本（解析抛错会漏记 Token）；② 任意异常无差别重试（含 401/403/404 与超时）；③ 预算检查仅看 `used >= cap` 而非预留检查；④ 未拦截不支持 `enable_search` 的静默降级；⑤ 账本缺少 `response_model_id`、`reasoning_tokens`、`http_status`、`request_id` 与搜索独立计费字段，且未落盘 `raw_responses/`；⑥ 缓存键缺少 `replicate_id` / Prompt 版本 / Schema 版本；⑦ 存在 `ruff UP024` 报错 | 完整落实 v0.3 第 9.3 节 6 项加固项与第 12 节预算熔断硬停止规则，并支持 Day 1 能力探测快照与 `SCNet-Max` vs `deepseek-v4.1-flash` 探针 |

### 10.4 密钥与环境隔离审计

- Windows 源密钥 `C:\Users\14602\Desktop\RA_Study\CKB_MAS\CKB_RuntimeData\secrets.env` 经 `icacls` 核查 ACL 仅授予 `SYSTEM`、`Administrators` 与当前用户 `YUANONE011\14602` 完全控制（无 `Users`/`Everyone` 读权限）。
- 已将密钥隔离复制至 WSL2 原生路径 `/home/neron/.ckb_runtime/secrets.env`（目录 `0700`，文件 `0600`），且仅通过变量名核验确认存在 `SCNET_API_KEY` 与 `BAILIAN_API_KEY`，全程未在终端、代码或文档中输出任何密钥值。
- WSL2 NAT 模式提示检测到 Windows `localhost` 代理未镜像至 WSL；Day 1 连通性探测需直接实测 WSL2 访问阿里云百炼与国家超算互联网 API 端点的可达性。

---

## 11. G0 门禁结论

- **状态：** **PASS（只读审计完成）**
- **下一步：** 进入 Day 1 第二阶段（按 v0.3 升级 `configs/models.toml`、加固 `common/llm_router.py`、补齐 router 单元测试，并执行低消耗短请求能力探测与 `SCNet-Max` 行为探针以关闭门禁 G1）。
