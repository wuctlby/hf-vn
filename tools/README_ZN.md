# CharmBulk 性能分析与硬件标定工具（`tools/`）

本目录包含两个零侵入工具（均不修改 `src_charmbulk/` 源码、不触发 CAS `code_hash` 失效）：

| 工具 | 定位 | 是否需要真实数据 |
| :--- | :--- | :--- |
| `tools/bench_perf.py` | 对 `runner.py` 或任意子脚本进行全流程 OS 级性能采集与 A/B 对比 | 需要（用于实测流程） |
| `tools/bench_preprocess.py` | 换新机器/换数据集时，用虚拟数据（+可选单文件实测）标定 `preprocess.py` 并发与回收参数 | 可选（默认纯虚拟数据即可跑） |

## 前置准备

在**本地 WSL 主终端**（避免在受 cgroup 内存限制的后台作用域中运行）激活环境并进入仓库根目录：

```bash
conda activate alice
cd /home/wuct/ALICE/reps/hf-vn-dev/dev-v0pT
```

---

## 一、全流程性能压测工具（`tools/bench_perf.py`）

### 核心能力

* **启动前环境体检**：自动检查当前终端的 `cgroup memory.max`、可用内存、Swap 占用、`vm.swappiness` 以及 Conda 环境（`CONDA_BUILD_SYSROOT`），提前拦截隐形内存限制与 ACLiC 编译环境缺失。
* **进程树全量采样**：每秒扫描 `/proc` 整棵进程树，精确统计**整树峰值 RSS**、**整树 `VmSwap`**、Swap 换页速率（`si/so`）、有效忙碌核数、CPU `%iowait`、`D` 状态阻塞进程数及真实磁盘读写量。
* **原生进度条与断点续跑兼容**：直接继承终端 TTY，不截断 `alive_bar` 实时输出；单次 Ctrl-C 不重复发送信号，确保 `runner.py` 正常落盘 per-cutset 断点（`_cutset_done.json`）。
* **分阶段汇总与 A/B 对比**：自动对齐 `logs/runner.log` 与 `logs/mass_fit.log`（识别 `resume:done` 与跳过的 cutset 数），导出 `perf_reports/<tag>.json` 与时间序列 `perf_reports/<tag>.csv`；`--compare` 在检测到续跑阶段时会自动提示，避免拿半程续跑误算加速比。

### 5 种常用跑法

1. **安全单测指定阶段（最常用，默认 `--mode test`，零污染缓存）**
   上游直接复用主目录已有软链，新产物写入 `cutvar_<suffix>/_test/`，不写入 `.cache/`、不覆盖主目录软链。`--only` 会自动生成临时 YAML，跑完自动清理：
   ```bash
   python3 tools/bench_perf.py configs/charmbulk/flook.yml --only mass_fit -w 12 --tag fit_w12
   ```
   > 注：`pre_fit` 与 `mass_fit` 共用 `operation: mass_fit`，因此 `--only mass_fit` 会完整覆盖并分段记录 `pre_fit`（内部并行）与 `mass_fit`（41 cutset 外层并行）。

2. **并发度调优 / 改代码前后 A/B 对比**
   ```bash
   python3 tools/bench_perf.py configs/charmbulk/flook.yml --only mass_fit -w 8 --tag fit_w8
   python3 tools/bench_perf.py --compare perf_reports/fit_w12.json perf_reports/fit_w8.json
   ```

3. **全链路缓存模式压测与结果打 Tag**
   `--tag` 是性能报告名，`--run-tag` 透传给 `runner.py --tag` 将实体结果快照到 `cutvar_<suffix>/tags/<name>/`（默认跳过 `preprocess/` 与 `projs/`）：
   ```bash
   python3 tools/bench_perf.py configs/charmbulk/flook.yml --mode cache -w 12 \
     --tag full_cache_w12 --run-tag fit_r1

   # 测冷跑耗时且担心残留断点干扰时，加 --no-resume 强制从零重跑未命中阶段
   python3 tools/bench_perf.py configs/charmbulk/flook.yml --mode cache --no-resume -w 12 \
     --tag fit_cold_w12
   ```

4. **中断后续跑监控（`--mode cache`）**
   ```bash
   python3 tools/bench_perf.py configs/charmbulk/flook.yml --mode cache -w 12 --tag resume_part2
   ```

5. **压测任意独立子脚本（绕过 `runner.py`）**
   建议通过 `CAS_RUNNER_ROOT` 隔离输出，避免裸跑脚本穿透主目录软链改写 `.cache/` 原件：
   ```bash
   CAS_RUNNER_ROOT=/tmp/bench_prefit python3 tools/bench_perf.py --tag prefit_w10 --cmd \
     python3 src_charmbulk/mass_fit.py configs/charmbulk/flook.yml \
     validation/flook/cutvar_new_projs_prep/projs/proj_data/proj_00.root \
     --model charm_bulk --prefit-sigma -w 10
   ```

### 常用参数速查

| 参数 | 默认值 | 说明 |
| :--- | :--- | :--- |
| `config` | 无 | 传给 `runner.py` 的 YAML 配置文件路径（使用 `--cmd` 或 `--compare` 时省略） |
| `-w, --workers` | `12` | 透传给 `runner.py` 的并发数 |
| `--mode` | `test` | 运行模式：`test`（隔离试跑）/ `cache`（缓存复用+续跑）/ `direct`（强制重跑） |
| `--only` | 无 | 仅启用指定的 `operations`（空格分隔，如 `--only proj_data mass_fit`） |
| `--tag` | 时间戳 | **性能报告**文件前缀（输出 `perf_reports/<tag>.json` 与 `.csv`） |
| `--run-tag` | 无 | 透传 `runner.py --tag NAME`，拷贝实体结果到 `cutvar_*/tags/NAME/`（不可用于 `test`） |
| `--no-resume` | 关 | 透传 `runner.py --no-resume`，在 `cache` 模式下忽略断点强制从零跑 |
| `--reuse-any-code` | 关 | 透传 `runner.py --reuse-any-code`，按 `data_hash` 复用最新缓存 |
| `--interval` | `1.0` | `/proc` 采样周期（秒） |
| `--out-dir` | `perf_reports` | 性能报告输出目录 |
| `--compare A B` | 无 | 对比两份已保存的 JSON 报告（若含续跑阶段会自动告警） |
| `--cmd ...` | 无 | 压测任意自定义命令（放在参数末尾） |

### 报告健康红线（24 核 / 47 GiB WSL 基准）

| 指标 | 正常表现 | 异常信号与排查方向 |
| :--- | :--- | :--- |
| `Cgroup memory.max` | `unlimited` | 出现具体上限（如 `4.00 GiB`）→ 当前 shell 处于受限 scope，切换到普通终端重跑 |
| `CONDA_BUILD_SYSROOT` | `OK` | `MISSING` → 未执行 `conda activate alice`，触发 ACLiC 编译时会失败 |
| `Peak Swap I/O` / `PeakSwp` | `0.0 MB/s` / `0.00 G` | 持续 `> 10 MB/s` → 发生 Swap 抖动，检查 `.wslconfig`（建议 `autoMemoryReclaim=dropCache`）或降低 `-w` |
| `Peak IOWait` / `max D-state` | `< 5%` / `0–1` | `> 15%` 且 `D-state >= 3` → 磁盘或虚拟盘 I/O 阻塞 |
| `avg busy cores` | 接近 `-w` | 远低于 `-w` → 卡 I/O 或锁等待；远高于 `-w` → 内部库多线程抢核 |
| `Stage Status` | `done` / `test:done` / `hit` | 出现 `resume:done` → 跳过了已完成 cutset，耗时不可直接用于全量 A/B 对比 |

---

## 二、预处理硬件标定与参数推荐工具（`tools/bench_preprocess.py`）

用于在**新机器**或**新数据集**上快速评估 `src_charmbulk/preprocess.py`（`HEAVY_MAX_WORKERS`、`HEAVY_TASKS_PER_CHILD`、`LIGHT_TASKS_PER_CHILD`、CLI `-w`）与 `src_charmbulk/utils_prep.py`（`MAX_MERGE_WORKERS`）的安全最优值。

### 常用跑法

1. **纯虚拟数据体检（新机器开箱即测，约 30–60 秒，无需真实数据）**
   ```bash
   python3 tools/bench_preprocess.py
   ```
   若已知目标机器上最大单个原始 DATA 文件约 600 MiB，可传入估算大小：
   ```bash
   python3 tools/bench_preprocess.py --est-heavy-mb 600
   ```

2. **真实单文件校准模式（最准，强烈推荐在真实分析机上运行一次）**
   自动从 YAML 配置中挑出**最大的 1 个真实输入 `.root` 文件**跑一次 `utils_prep.process_file_job`，用实测单核峰值 RSS 替代压缩膨胀估算：
   ```bash
   python3 tools/bench_preprocess.py --config configs/charmbulk/flook.yml
   ```

### 参数推荐计算公式

脚本在检测到物理/逻辑核数、宿主机 `MemAvailable` 及 `cgroup v2 memory.max` 后，按以下公式逐项推导推荐值：

* **有效内存预算**：
  `ram_eff = min(host_MemAvailable, cg_memory_max - cg_memory_current)`，取 `ram_budget = 0.70 × ram_eff`（预留 30% 给 OS 页缓存与 ROOT 临时缓冲）。
* **`LIGHT_TASKS_PER_CHILD`（$K_{\text{light}}$）**：
  扫小文件（6D）`K ∈ {1, 4, 8, 16, 32, 64}`，取距最快耗时 $\le 5\%$ 的最小 $K$（抑制 `spawn` + `import ROOT` 冷启动开销）。
* **CLI `-w`（$W_{\text{light}}$）**：
  在 $K_{\text{light}}$ 下扫并发数，过滤掉 `Swap 增量 ≥ 0.05 GiB` 或 `整树峰值 RSS > ram_budget` 的档位，取安全集合内距最快耗时 $\le 5\%$ 的最小并发数。
* **`HEAVY_TASKS_PER_CHILD`（$K_{\text{heavy}}$）**：
  在大文件（9D）上测复用膨胀比 `rss_growth = PeakSingleRSS(K=4) / PeakSingleRSS(K=1)`；若 `rss_growth > 1.15`，说明本机 glibc 会滞留已释放的 `THnSparse` 堆内存，强制 `K_heavy = 1`，否则取 `2`。
* **`HEAVY_MAX_WORKERS`（$W_{\text{heavy}}$）**：
  `W_heavy = clamp(floor(ram_budget / max(P_heavy, 0.5)), 1, W_light)`，其中 `P_heavy` 在传入 `--config` 时为最大真实文件实测峰值 RSS，纯虚拟模式下按 `max(1.5 GiB, est_heavy_mb / 1024 × 15.0)` 保守估算。
* **`MAX_MERGE_WORKERS`（$W_{\text{merge}}$）**：
  终轮压缩 `hadd` 单进程按 ~3.0 GiB 预算，并受限于半数物理核与磁盘 I/O 上限 6：
  `W_merge = max(1, min(W_light, 6, physical_cores // 2, floor(ram_budget / 3.0)))`。

### CLI 参数速查

| 参数 | 默认值 | 说明 |
| :--- | :--- | :--- |
| `--config` | 无 | 可选：真实 YAML 配置，启用最大真实文件峰值 RSS 标定 |
| `--light-files` | `64` | 虚拟 MC 类小文件数量（6D，15k entries） |
| `--heavy-files` | `12` | 虚拟 DATA 类大文件数量（9D） |
| `--heavy-entries` | `400000` | 每个虚拟大文件的填充条数 |
| `--est-heavy-mb` | `450.0` | 无 `--config` 时假设的最大真实 DATA 文件体积（MiB） |
   若已知目标机器上最大单个原始 DATA 文件约 600 MiB，可传入估算大小：
   ```bash
   python3 tools/bench_preprocess.py --est-heavy-mb 600
   ```

2. **真实单文件校准模式（最准，强烈推荐在真实分析机上运行一次）**
   自动从 YAML 配置中挑出**最大的 1 个真实输入 `.root` 文件**跑一次 `utils_prep.process_file_job`，用实测单核峰值 RSS 替代压缩膨胀估算：
   ```bash
   python3 tools/bench_preprocess.py --config configs/charmbulk/flook.yml
   ```

### 参数推荐计算公式

脚本在检测到物理/逻辑核数、宿主机 `MemAvailable` 及 `cgroup v2 memory.max` 后，按以下公式逐项推导推荐值：

* **有效内存预算**：
  `ram_eff = min(host_MemAvailable, cg_memory_max - cg_memory_current)`，取 `ram_budget = 0.70 × ram_eff`（预留 30% 给 OS 页缓存与 ROOT 临时缓冲）。
* **`LIGHT_TASKS_PER_CHILD`（$K_{\text{light}}$）**：
  扫小文件（6D）`K ∈ {1, 4, 8, 16, 32, 64}`，取距最快耗时 $\le 5\%$ 的最小 $K$（抑制 `spawn` + `import ROOT` 冷启动开销）。
* **CLI `-w`（$W_{\text{light}}$）**：
  在 $K_{\text{light}}$ 下扫并发数，过滤掉 `Swap 增量 ≥ 0.05 GiB` 或 `整树峰值 RSS > ram_budget` 的档位，取安全集合内距最快耗时 $\le 5\%$ 的最小并发数。
* **`HEAVY_TASKS_PER_CHILD`（$K_{\text{heavy}}$）**：
  在大文件（9D）上测复用膨胀比 `rss_growth = PeakSingleRSS(K=4) / PeakSingleRSS(K=1)`；若 `rss_growth > 1.15`，说明本机 glibc 会滞留已释放的 `THnSparse` 堆内存，强制 `K_heavy = 1`，否则取 `2`。
* **`HEAVY_MAX_WORKERS`（$W_{\text{heavy}}$）**：
  `W_heavy = clamp(floor(ram_budget / max(P_heavy, 0.5)), 1, W_light)`，其中 `P_heavy` 在传入 `--config` 时为最大真实文件实测峰值 RSS，纯虚拟模式下按 `max(1.5 GiB, est_heavy_mb / 1024 × 15.0)` 保守估算。
* **`MAX_MERGE_WORKERS`（$W_{\text{merge}}$）**：
  终轮压缩 `hadd` 单进程按 ~3.0 GiB 预算，并受限于半数物理核与磁盘 I/O 上限 6：
  `W_merge = max(1, min(W_light, 6, physical_cores // 2, floor(ram_budget / 3.0)))`。

### CLI 参数速查

| 参数 | 默认值 | 说明 |
| :--- | :--- | :--- |
| `--config` | 无 | 可选：真实 YAML 配置，启用最大真实文件峰值 RSS 标定 |
| `--light-files` | `64` | 虚拟 MC 类小文件数量（6D，15k entries） |
| `--heavy-files` | `12` | 虚拟 DATA 类大文件数量（9D） |
| `--heavy-entries` | `400000` | 每个虚拟大文件的填充条数 |
| `--est-heavy-mb` | `450.0` | 无 `--config` 时假设的最大真实 DATA 文件体积（MiB） |