# CKB_DataProcess 本地 Web 前后端系统开发实施说明书 (v1.0)

- **文档版本**：`v1.0`
- **依托基线项目**：`C:\Users\14602\Desktop\RA_Study\CKB_MAS\CKB_DataProcess`（`M1`–`M8` 全链路自动化科研计算载荷系统）
- **核心交付目标**：构建一套运行于本地的轻量级 Web 前后端系统，支持科研人员通过浏览器上传或编辑靶点 `.txt` 文件，实时监控 `M1`–`M8` 跨平面执行进度，在线预览结构口袋渲染图与完整性报告，并一键下载可直接投入 GCP 计算的 `gcp_workloads.zip` 压缩包。

---

## 1. 本地运行环境现状与核心架构约束

结合本机已实测跑通的工程现状，Web 系统设计必须严格适配以下四项物理与许可证约束：

1. **三平面混合调用**：`M1/M3/M4/M8` 运行于 **WSL2 Ubuntu (`Python 3.12`)**；`M2/M6` 运行于 **Docker Desktop Linux 容器 (`stcmz/mccs`)**；`M5 (SYBYL-X 2.1.1)`、**PyMOL2 (`Rendering.png`)** 与 `M7 (.NET 7 WF0–WF5 + OpenBabel 2.4.1)` 运行于 **Windows 宿主机 `.exe`**。因此，**Web 后端必须部署在 WSL2 Ubuntu 内（复用 `CKB_DataProcess/.venv`）**，监听 `0.0.0.0:8000`，由 Windows 浏览器通过 `http://localhost:8000` 直接访问。
2. **长耗时异步作业**：4 个靶点全流程（含在线 ChEMBL 下载、12 次 SYBYL 建模、12 次 Chimera/Vega 容器计算、12 张 `2000×2000` 光线追踪出图及全局 FP2 建库）实测耗时约 **8–12 分钟**，严禁使用同步阻塞 HTTP 请求处理任务执行。
3. **单席位许可证与全局库互斥**：`SYBYL-X 2.1.1`（`AdminTools11.6`）并发启动易争抢许可证，且 `M8` 全局 `WF4` 构建 `CompoundFPDB_fp2` 存在目录写锁。后台任务执行器必须采用 **FIFO 单 Worker 串行队列（`max_workers = 1`）**，支持多任务排队等待而绝不并发冲突。
4. **只读上游红线与 WSL 句柄隔离**：继续保持对 `C:\RA-KDP` 的 100% 只读反射调用；所有从 WSL 拉起 Windows `.exe`（`dotnet.exe`、`pymol.exe`、`cmd.exe`）的子进程统一固定 `cwd="/tmp"`，防止 `/mnt/c` 9P 缓存句柄失效。

---

## 2. 总体系统架构设计

### 技术栈选型（兼顾零运维负担与科研交互体验）
- **后端框架**：`FastAPI` + `Uvicorn`（直接安装于现有 `CKB_DataProcess/.venv`，仅增加 `fastapi`、`uvicorn`、`python-multipart` 三个纯 Python 轻量包）。
- **状态存储**：外部数据目录 JSON 原子状态库（`<CKB_DATA_ROOT>/web_jobs/<job_id>/job_state.json`）+ 追加式事件流日志（`events.jsonl`）。无需额外部署 Redis / MySQL，且与 `CKB_DataProcess` 引擎代码目录完全物理隔离，重启服务后可直接从外部数据盘恢复全部历史作业与下载包。
- **前端架构**：采用 **独立 Web 工程托管模式**——前后端工程与运行时产物统一置于 `CKB_DataProcess` 之外的独立目录（如 `CKB_WebPlatform/` 与外部数据目录 `CKB_RuntimeData/`），后端通过 Python 包导入只读调用 `CKB_DataProcess.pipeline.run_pipeline()`，确保引擎目录内部永远保持零运行产物。

---

## 3. 目录结构演进规划（核心引擎严格封装、前后端与数据外置）

遵循**功能实现与生成数据严格解耦**的架构准则，`CKB_DataProcess` 作为纯只读功能引擎封装保留，绝不在其内部存放 Web 作业状态、缓存或 `gcp_workloads` 产物；Web 前后端与用户指定的数据输出目录均在外部独立组织：

```text
C:\Users\14602\Desktop\RA_Study\CKB_MAS\
├── CKB_DataProcess\                # [只读封装引擎] 纯 M1–M8 功能实现（严禁写入任何运行产物）
│   ├── common/                     # 共享 I/O、哈希、WSL 路径转换、外部路径边界守卫与 Docker 自启动
│   ├── configs/                    # 默认工具链配置
│   ├── M1/ ... M8/                 # M1–M8 八个独立核心子模块（含 M7 CkbWfHost 纯源码）
│   ├── pipeline.py                 # 核心编排 API（含 on_event 回调钩子，强制校验外部输出路径）
│   └── run_pipeline.sh             # 命令行外部路径执行与打包脚本
│
├── CKB_WebPlatform\                # [未来新增] 独立前后端应用工程（只读引用 CKB_DataProcess）
│   ├── start_web.sh                # WSL Web 服务一键启动脚本
│   ├── 启动CKB网页系统.bat          # Windows 桌面双击启动器
│   └── web/
│       ├── app.py                  # FastAPI 主入口、路由挂载与静态资源服务
│       ├── schemas.py              # Pydantic 请求/响应数据契约模型（支持用户自定义外部输出路径）
│       ├── doctor.py               # 四大执行平面（Docker/SYBYL/.NET/PyMOL）实时体检服务
│       ├── job_manager.py          # FIFO 单 Worker 队列、任务生命周期管理、SSE 广播与 ZIP 流式打包
│       └── static/                 # 前端静态资源目录（Vue 3 + Tailwind CSS + 3Dmol.js）
│
└── CKB_RuntimeData\                # [外部数据根] 可由环境变量 CKB_DATA_ROOT 或前端表单指定任意磁盘路径
    ├── shared_api_cache/           # 跨任务共享 UniProt/RCSB/PDBe/mmCIF/CCD 缓存
    ├── dotnet_host/                # M7 CkbWfHost 外部自动编译缓存
    └── web_jobs/                   # 每个 Web 作业的独立持久化目录
        └── job_20261130_001/
            ├── input_targets.txt
            ├── job_state.json
            ├── events.jsonl
            ├── run_workspace/      # M1–M7 中间产物与审计证据
            ├── gcp_workloads/      # M8 组装完成的完整目录（亦可直接输出至用户指定的任意外部目录）
            └── gcp_workloads.zip
```

---

## 4. 后端设计详述（API 契约与核心机制）

### 4.1 核心流水线回调解耦（`pipeline.py` 扩展点）
在现有 `pipeline.py` 的 `run_pipeline()` 函数签名中增加一个非侵入式可选参数 `on_event: Callable[[dict[str, Any]], None] | None = None`。
每当进入或完成 `M1`、`M7`、`M3_DISCOVER`、`M2`、`M3_FINALIZE`、`M4`、`M5`、`M6`、`M8` 任一子阶段时，调用 `on_event({...})` 发射结构化进度事件：
- 命令行调用时 `on_event=None`，行为保持 100% 不变；
- Web Worker 调用时，回调函数实时更新 `job_state.json` 并唤醒所有监听该任务的 SSE 前端连接。

### 4.2 RESTful & SSE 接口清单

| 方法与路径 | 功能职责 | 关键输入 / 响应结构 |
| :--- | :--- | :--- |
| `GET /api/system/doctor` | 环境自检 | 检查 WSL `gemmi`、Docker 守护进程与 `stcmz/mccs` 镜像、`SYBYL-X 2.1.1` 及许可证、`.NET 7` + `CkbWfHost.dll` + `OpenBabel 2.4.1`、`Schrodinger\PyMOL2`，返回每项 `PASS/FAIL` 与版本号。 |
| `POST /api/system/start-docker` | 一键唤醒 Docker | 调用 `common.docker_engine.ensure_docker_ready(auto_start=True)` 自动启动 Windows `Docker Desktop.exe` 并轮询就绪。 |
| `POST /api/jobs/validate` | 提交前秒级预检 | 接收上传的 `.txt` 文件或纯文本字符串，直接调用 `M1.parse_targets_file()`（不入队），返回识别出的靶点列表、全角冒号自动修正预览及行级语法告警（`< 50 ms`）。 |
| `POST /api/jobs` | 创建并入队作业 | 接收 `.txt` 文件（或文本）+ 可选任务备注名 + 参数覆盖（如 `max_models_per_target`），落盘 `input_targets.txt`，返回 `job_id` 与排队位置。 |
| `GET /api/jobs` | 历史作业列表 | 按创建时间倒序返回所有历史作业摘要（`job_id`、靶点列表、状态、耗时、ZIP 大小、下载就绪标志）。 |
| `GET /api/jobs/{job_id}` | 作业完整详情 | 返回当前作业总状态、各靶点 `M1`–`M8` 阶段矩阵、已完成的 `integrity_report.json` 与 `Proteins.csv` 解析数据。 |
| `GET /api/jobs/{job_id}/events` | **SSE 实时进度流** | `text/event-stream` 长连接，实时推送阶段切换事件、靶点化合物计数、模型验证结果与实时日志行。 |
| `DELETE /api/jobs/{job_id}` | 取消排队作业 | 若处于 `QUEUED` 状态则立即移除并标为 `CANCELLED`。 |
| `GET /api/jobs/{job_id}/download` | **下载结果压缩包** | `FileResponse` 流式下载 `gcp_workloads_<job_id>.zip`（附带 `Content-Disposition` 文件名与 SHA-256 响应头）。 |
| `GET /api/jobs/{job_id}/artifacts/{rel_path:path}` | 产物预览安全读取 | 经严格路径逃逸校验（限制在 `gcp_workloads/` 内）后，向前端返回 `Rendering.png`、`AminoAcids.mol2`、`Pocket.mol2`、`Ligand.pdb`、`Pocket.conf` 等文件，供图片画廊与 `3Dmol.js` 渲染。 |

---

## 5. 前端界面与交互设计详述（四大功能视图）

1. **顶部全局环境健康栏（Environment Status Bar）**：常驻展示 `WSL Python`、`Docker (stcmz/mccs)`、`SYBYL-X 2.1.1`、`.NET 7 WF0-5`、`PyMOL2 Ray` 5 个状态徽章，支持一键唤醒未启动的 Docker Desktop。
2. **任务提交与实时语法预检区（Submission & Dry-Run Panel）**：支持拖拽上传 `.txt` 或在线文本编辑，秒级反馈全角冒号归一化预览与行级语法校验，支持折叠调整模型数与结构域阈值。
3. **实时流水线监控看板（Live Pipeline Execution Board）**：全局进度条 + 分靶点 `M1`–`M8` 步骤状态卡片 + 实时终端日志流抽屉。
4. **结果交付与三维载荷检视中心（Workload Delivery & 3D Inspector）**：
   - 一键下载 `gcp_workloads.zip` 主按钮（带文件大小与 SHA-256）；
   - `TargetIntegrity` 验收矩阵表（清晰区分 `CHEMDATA_VALIDATED` 与 `NO_DATA`）；
   - `model_1..3` 渲染图画廊（直接浏览 `2000×2000` `Rendering.png` 与 `Pocket.conf` 参数，并支持点击弹出 `3Dmol.js` 三维交互旋转查看受体、口袋与配体）。

---

## 6. 分阶段开发实施路线图（`W0`–`W4`）

| 增量阶段 | 开发内容 | 验收门禁（Definition of Done） |
| :--- | :--- | :--- |
| **W0：依赖与回调底座** | 在 `.venv` 安装 `fastapi`、`uvicorn`、`python-multipart`；为 `pipeline.py` 增加 `on_event` 回调钩子并保持原有 CLI 测试全绿。 | `ruff check` 全通过；原有 CLI `pytest` 全绿；`run_pipeline.sh` 行为零回归。 |
| **W1：环境体检与 M1 预检 API** | 实现 `web/doctor.py`、`GET /api/system/doctor`、`POST /api/system/start-docker` 与 `POST /api/jobs/validate`。 | 接口单元测试通过；传入含全角冒号与错误行的 `.txt` 能准确返回行级解析结果。 |
| **W2：异步队列、SSE 流与 ZIP 下载** | 实现 `web/job_manager.py`（FIFO 单 Worker 线程、`job_state.json` 持久化、SSE 事件广播、ZIP 原子打包与安全产物读取路由）。 | 通过 API 提交单靶点任务，SSE 能连续收到 `M1`–`M8` 事件，`GET /download` 下载的 `.zip` 解压结构与 `integrity_report.json` 100% 完整。 |
| **W3：前端四大视图与 3D 预览** | 实现 `web/static/` 单页应用（环境体检栏、拖拽/编辑提交区、实时阶段看板、高清 `Rendering.png` 画廊与 `3Dmol.js` 弹窗）。 | 浏览器打开 `http://localhost:8000` 完成上传 `test_CKB.txt` → 实时看进度 → 预览 `Rendering.png` 与 3D 口袋 → 下载 `gcp_workloads.zip` 全闭环。 |
| **W4：一键启动器与异常加固** | 编写 WSL `start_web.sh` 与 Windows 双击脚本 `启动CKB网页系统.bat`；测试服务重启后的历史作业恢复与排队取消。 | Windows 双击启动脚本后自动拉起后台服务并弹出浏览器页面；刷新页面或重启服务后历史任务记录与下载链接依然有效。 |
