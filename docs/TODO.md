# dev-v0pT Development TODO

## Now

### 1. 命名输出端口（`task:port`）
- **状态**：待讨论定案（尚未拍板方案，请在新对话中先按 `dev` Stage 1 梳理具体痛点与改动边界）。
- **要点**：
  - 上游保留整目录 `outputs` 软链回 `main_dir`，下游仅绑定核心数据端口（如 `make_mean_pt_bins:edges`），隔离 `cdf.root` 时间戳与 QA 图像变动导致的连坐缓存失效。

## Next

1. **【待 Review】复核 2026-12-04 凌晨另一模型对 `dev-v0pT` 的批量改动（用户当前不认可，暂勿直接作为基线推进）**
   - **涉及文件**（2026-12-04 01:06–01:32 修改）：
     - 核心模型与投影：`src_charmbulk/utils_data_model.py`、`src_charmbulk/utils_thn.py`、`src_charmbulk/utils_prep.py`、`src_charmbulk/utils_proj_data.py`、`src_charmbulk/utils_tasks.py`
     - 分 bin 与效率脚本：`src_charmbulk/make_mean_pt_bins.py`、`src_charmbulk/deps/cal_mean_pT_bins.py`、`src_charmbulk/deps/trk_eff_map.py`、`src_charmbulk/deps/config_trk_eff_map.yaml`
     - 配置与测试：`configs/charmbulk/flook.yml`、`configs/charmbulk/flook_25.yml`、`tests/test_charmbulk.py`、`tests/test_trk_eff_map.py`
   - **Review 重点**：核对是否符合当前物理口径（尤其是 `Bulk`/`CharmBulk` 轴定义与向后兼容、同侧/异侧分 bin 逻辑、`trk_eff_map.py` 权重定义与 rebin 方式），再决定保留、修改或回退。
   - **O2 接口最新约定（2026-12-04）**：O2 `taskPtFlucCharmHadrons.cxx` 已将 7 张 MC 效率图迁至 `MC/hEff*` 子目录且默认网格改为 `{600, 0., 6.0} × {160, -0.8, 0.8}`（0.01 × 0.01），后续 review `trk_eff_map.py` 时需对应按 `f"{task}/MC/{name}"` 读取。
2. **外部输入文件统一纳入指纹 & 支持复用外部 `edges.yml`**
   - 扩展 `Fingerprinter._external_input_stats()` 覆盖 `PtWeightsFile`（`proj_mc*`）、外部 `SigmaFile`（注意其 `{side}/{mean_label}` 模板路径展开与 `_prefit_needed` 交互）、以及未来外部 `mean_pt_bins/edges.yml`。
2. **`flook_25` 预处理 `bulk` 小分片合并策略优化**
   - 改进 `utils_prep.py` 中对 `bulk` 无条件跳过 `hadd` 的策略：小文件按较小 `MAX_BULK_BINS`（100–200 万 bin）合并为 ~30–50 个中等文件，大文件保持直拷。
3. **CAS 与 `tag` / `stale` 整体精简重构**
   - 审视并简化 `runner.py` / `utils_runner.py`：降低 `CAS_RUNNER_ROOT` 隐式劫持与三层软链的心智负担、改进过敏感的 `code_hash`、重新评估 `tag` 与 `stale` 的实际定位与存在意义。
4. **路径解析与目录管理收口（排最后，待再讨论定案）**
   - 暂不定死方案，届时重新权衡：分散小函数（`run_directory`/`preprocess_dir` + 外部文件各写 3 行解析） vs `run_directory(config, kind=...)` vs 轻量 `RunPaths`。
   - 一并纳入待讨论边界：CAS 专属目录（`.cache/`、`_test/`、`tags/`、`logs/`）隔离、`main_dir`（`cutvar_<suffix>`）3 处重复拼接、相对路径的 CWD 错位坑、`SigmaFile` 类模板路径。

## Ideas

- `.dsh/domain_gates.sh` 已核实：可正常执行且会调 `HFA_skills/general_physics_gates.sh`，但未配 env 基线时通用门禁全部跳过，且第 3 段仓库专属校验目前仅是占位 `print`（尚未接入 `pytest`/`ruff`）；后续可决定补实或清理。
- 评估 `preprocess.outdir` 是否改名为更具语义的键名（如 `results_path` / `base_dir`）。
- `utils_prep.py` 中 `MergeShard` ~ `merge_groups` 瘦身（拆成单目录合并函数 + 外层并发，去掉状态机和自动降级 retry），并同步把 Bulk 3D 小文件纳入分片 merge（小文件时仍需合并）。
- 读文件时将 raw 读取与 preprocessed 读取提炼成一个统一入口函数。
- `preprocess.py` 碎小函数合并精简（保持主流程扁平直读），并审视 `<target>/config.yaml` 与 `<target>/meta.yaml` 的职责重合是否精简。
- `make_mean_pt_bins.py` 清理：顶部未使用的 `ThreadPoolExecutor`/`as_completed` 导入与中部 `import`（ruff F401/E402）；并评估是否在允许刷新下游 9 个任务 `code_hash` 时，把其 `'bulk'` / `'Bulk/hMeanPtAxB'` 字面量改为读取 `get_sparse_spec('Bulk')`。
- 未来扩展 `pv_contrib`（`NPvContr`）shape weight 时的物理验证与提取清单（接入 `deps/compute_eff_weights.py` 时逐项核查）：
  - **组合背景与信号 `NPvContr` 区别**：候选者级 `THnSparse` 每条记录对应一个 $K\pi$ 候选者，真信号产额大致 $\propto N_{\text{coll}} \sim N_{\mathrm{PV}}$，而 2-prong 组合背景对数大致 $\propto N_{\mathrm{PV}}^2$（3-prong $\propto N_{\mathrm{PV}}^3$），直接用未扣背景的 Data 会导致高多重度右偏。
  - **Data 端诊断与纯信号提取**：① 先做 `ScoreBkg` 扫描（仅作诊断，看随 BDT 背景切选变紧 `NPvContr` 形状是否左移/变化）；② 用不变质量边带扣除提取纯信号 `NPvContr`：投 2D `(Mass, NPvContr)` → 对 `Mass` 做 1D 拟合得到峰区（如 $\mu \pm 2\sigma$）峰下背景与左右边带（如 $\mu \pm [3\sigma, 6\sigma]$）背景面积比 $\alpha = B_{\text{sig}} / B_{\text{SB}}$ → 分别投影到 `NPvContr` 后作差 $H_{\text{signal}}(N_{\mathrm{PV}}) = H_{\text{peak}}(N_{\mathrm{PV}}) - \alpha \cdot H_{\text{SB}}(N_{\mathrm{PV}})$。
  - **MC 端 Prompt vs FD 一致性检验**：画 `RecoPrompt/RecoFD` 与 `GenPrompt/GenFD` 的 `NPvContr` 比值图确认在窄中心度内是否平坦为 1（合理共用事件级权重；必要时用高低 `ScoreFD` 子样本交叉验证或将差异计入系统误差）。
  - **Injected MC 与关联检验**：注意 injected MC 缺失 $N_{\text{coll}}$ 标度（`Data_sig / RecoMC` 可同时补齐），并按需通过 `pre_weights` 检查/消除 `NPvContr` 与 $p_{\mathrm{T}}$ 的关联漂移。

## Done

- 2026-12-03：完成 Sparse 轴问题梳理与改造（`SparseSpec.datatype` 收口为 `prep` 并导入期同源校验 `PREP_TARGETS`、`derived` 统一重命名为 `preprocessed`、`utils_thn` 砍掉 8 个碎函数且 `preprocessed=True` 升级为 `_validate_axes(strict=True)` 维度+标题+重复轴严格校验（精确豁免 2023 D0 Reco `ScoreFD` 的 `'BDT score prompt.'` 历史错标）、新增 `pinned_axes` 修正 2023 pass4 O2 D0 MC 轴标题互换、`utils_prep.process_file` 单循环声明式合并）。
- 2026-12-03：完成 `preprocess` 脱离 CAS 与极简化改造（保留在 `TASKS_BASE` 为 `cached=False`、切至 `preprocess/<target>/[pt_*/]` 新目录结构、统一 `.yaml` 与轴名键 `meta.yaml`/`_meta_preprocess.yaml`/`config.yaml`/`inputs.txt` 按 target 独立存放、`.tmp/<target>/` 分阶段跑完按 target 原子转正 + `--merge-only` 断点续合并/重合并、下游通过 `preprocessed_files()` 统一支持单 bin/多 bin 合并/大 bin 细分与 cut warning、`Task.prep` 驱动三路 `Fingerprinter` 隔离、`[cmd]`/`[repro:test]` 日志与 `--only`）。
- 2026-12-03：完成 `preprocess` 脱离 CAS 的架构评审与设计定案，建立并更新全局 `dev` skill（纳入改了哪些文件前置 + 显式/隐式改动完整披露规则）。
