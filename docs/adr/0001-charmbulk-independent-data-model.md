# src_charmbulk 独立数据模型（Python 模块，title 驱动解析，解耦 src）— v2

> **v2（2026-11-30）**：在 v1 实现基础上收敛——preprocessed 与 raw 统一 title 驱动（preprocessed 保留 ndim 校验）、`apply_selections`/`apply_cutset` 缺轴分级处理、runner 回显简化为字面量 + 线程锁、`load_mc` 累加前校验 axes/ndim 一致性、`repo_context.md` 环境变量名修正。

## 背景与决策

`src_charmbulk` 曾通过 `sys.path` 寄生读取 `utils/data_model.py`（与 `src` 共享轴表）。上游 D0 稀疏 `hf-task-d0/hBdtScoreVsMassVsPtVsPtBVsYVsOriginVsD0Type` 从 12 轴变为 13 轴（Centrality↔NPvContr 换位、末尾新增 Interaction rate），共享 dict 未同步，导致 `centrality: [30,40]` 截断套到 NPvContr 轴、投影几乎全空。进一步实测发现上游存在**两套 Reco* 布局**（flook2023=11 轴、flook_25=13 轴，ScorePrompt/FD 与 Cent/NPvContr 均互换），硬编码单一布局必然顾此失彼。

决策：`src_charmbulk` 完全独立，自带 `utils_data_model.py`；Reco*/Gen* 原始稀疏轴字典**按轴 title 动态解析**（`resolve_axes_from_titles`），彻底消除 stale-dict 类 bug；预处理保留轴按 name 由 `derived_axes` 定义；`src` 侧不改。

## 核心决策

- **完全独立**：`src_charmbulk/utils_data_model.py` 不再 import `utils/data_model.py`；`get_tree_dict` / `get_corr_bkg_rename` / `FlowSP` / `CorrelMaps` 等 src 专属条目不搬。
- **Python 而非 META_SPARSE.yml，且 title 驱动而非硬编码**：MC 稀疏用 `AXIS_TITLE_RULES`（有序 title 子串→变量）动态解析轴索引；`get_sparse_dict` 仅保留非 MC 的 DATA 稀疏硬编码（`hCharmBulkCorrelations` / `hCharmBulk` / `hMeanPtTrkAllColls`，Dzero 专用）。
- **`derived_axes[name]`**：有序变量名列表，定义 `hSparse{name}` 保留哪些轴、顺序如何。`kept_axes = [原始axes[var] for var in derived_axes[name]]`（仅 `utils_prep` 投影用）。
- **preprocessed 与 raw 都 title 驱动，preprocessed 保留 ndim 校验**：`get_mc_sparse` 两条路径都按轴 title 解析（`THnSparse::Projection` 保留 TAxis title），不做 `enumerate(derived_axes[name])` 位置假设；preprocessed 分支额外校验 `ndim == len(derived_axes[name])` 以拦截旧缓存错轴。

## 两套上游布局（实测 title）

- Reco* 13 轴（flook_25 2026）：ScoreBkg=0, ScorePrompt=1, ScoreFD=2, Mass=3, Pt=4, Y=5, CandType=6, PtBMoth=7, Origin=8, Cent=9, NPvContr=10, Occ=11, InteractionRate=12
- Reco* 11 轴（flook 2023）：ScoreBkg=0, ScoreFD=1, ScorePrompt=2, Mass=3, Pt=4, Y=5, CandType=6, PtBMoth=7, Origin=8, NPvContr=9, Cent=10（无 Occ/InteractionRate）
- Gen* 已用轴两套一致：Pt=0, PtBMoth=1, Y=2, Origin=3, NPvContr=4, Cent=5（仅尾部 Occ 可选）

## derived_axes（保留轴）

- RecoPrompt / RecoRefl：`['ScoreBkg','ScoreFD','Mass','Pt','Y','Cent']`
- RecoFD：`['ScoreBkg','ScoreFD','Mass','Pt','Y','PtBMoth','Cent']`
- GenPrompt：`['Pt','Y','Cent']`
- GenFD：`['Pt','PtBMoth','Y','Cent']`

（ScorePrompt 不进保留轴：charmbulk cutset 只有 ScoreBkg/ScoreFD、`prompt_cuts` 为 no-op；PtBMoth 仅 `name.endswith('FD')` 需要。）

## Consequences

- 新模块 `utils_data_model.py`：`AXIS_TITLE_RULES`（有序 title 子串→变量，'non-prompt' 先于 'prompt'、'p}_{t}^{b}' 先于 'p}_{t}'、'y' 精确匹配）+ `resolve_axes_from_titles`（纯函数、重复轴进 unmatched）+ `derived_axes` + `BULK_3D_AXES` + DATA-only `get_sparse_dict`。
- `utils_thn.py`：删 `sys.path` 寄生；`get_mc_sparse` 入口校验 `name ∈ derived_axes`、显式元组分派、preprocessed 与 raw 都走 `resolve_axes_from_titles` + preprocessed ndim 校验 + 未识别轴去重 warning；移除 RecoReflPrompt/FD；`apply_selections` 对 score cuts 缺轴记 `logger.debug`（Gen*/Bulk 天然无 BDT 轴）、centrality/axis_ranges 缺轴记 `logger.warning`；`apply_cutset` 缺 ScoreBkg/ScoreFD 时 `raise`（缺 BDT 轴会静默无切选出产额）、ScorePrompt 缺轴按区间平凡性 warn/debug。
- `utils_prep.py`：`MC_SPARSES` 删 RecoReflPrompt/FD；MC 分支 `kept_axes=[axes[var] for var in derived_axes[name]]` + 缺变量显式 raise；`BULK_3D_AXES` 从 `utils_data_model` 导入。
- `utils_proj_mc.py`：RecoRefl 投影跳过 pT 加权（背景不加权）；`load_mc` raw 与 preprocessed 分支在累加前锁定首文件 `axes`、校验 `axes`/`ndim` 一致性，不兼容即 `raise`。
- 日志：logger 等级 `min(CAS_LOG_LEVEL, WARNING)`；stdout handler 过滤 `<WARNING`；新增 ≥WARNING stderr handler（WARNING+ 不随 CAS_LOG_LEVEL 过滤、不重复输出）。
- runner：`_run_cmd` 只回显 `| WARNING |` / `Traceback` / `Error in <`（字面量，无正则），log 全量写；ERROR 由 `[FAIL]` 的 log tail 兜底；告警 `print` 加 `threading.Lock` 原子输出并 `rstrip('\r\n')` 规范化换行；屏蔽 mass_fit 的 `plot_raw_residuals` tuple 警告。
- 测试：title 解析两套布局全集断言 + 重复轴回归 + `proj_data_bulk` mock 重写 + `apply_selections` 缺轴日志分级 + `apply_cutset` 缺轴 raise + `load_mc` 混入不兼容文件 raise + `_run_cmd` 回显过滤。
- `repo_context.md` §3：环境变量由 `DSH_LOG_LEVEL` 改为 `CAS_LOG_LEVEL`（与 `utils_log.py` 实际读取一致）。
- Dzero 专用，但接口保留 `dmeson` 分派签名。
