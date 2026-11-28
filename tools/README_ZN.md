# CharmBulk 性能压测工具（`tools/bench_perf.py`）

用于在不修改 `src_charmbulk/` 源码、不触发 CAS `code_hash` 失效的前提下，对 `runner.py` 或任意独立子脚本进行全流程性能采集与 A/B 对比。

## 核心能力

* **启动前环境体检**：自动检查当前终端的 `cgroup memory.max`、可用内存、Swap 占用、`vm.swappiness` 以及 Conda 环境（`CONDA_BUILD_SYSROOT`），提前拦截隐形内存限制与 ACLiC 编译环境缺失。
* **进程树全量采样**：每秒扫描 `/proc` 整棵进程树，精确统计**整树峰值 RSS**、**整树 `VmSwap`**、Swap 换页速率（`si/so`）、有效忙碌核数、CPU `%iowait`、`D` 状态阻塞进程数及真实磁盘读写量。
* **原生进度条兼容**：直接继承终端 TTY，不截断 `alive_bar` 的实时进度输出。
* **分阶段汇总与 A/B 对比**：自动对齐 `logs/runner.log` 与 `logs/mass_fit.log`，导出 `perf_reports/<tag>.json` 与时间序列 `perf_reports/<tag>.csv`，内置 `--compare` 支持横向对比两次运行。

---

## 前置准备

在**本地 WSL 主终端**（避免在受 cgroup 内存限制的后台作用域中运行）激活环境并进入仓库根目录：

```bash
conda activate alice
cd /home/wuct/ALICE/reps/hf-vn-dev/dev-v0pT
```

---

## 4 种常用跑法

### 1. 安全单测指定阶段（最常用，零污染缓存）

默认 `--mode test`：上游直接复用主目录已有软链，新产物写入 `cutvar_<suffix>/_test/`，**不写入 `.cache/`、不覆盖主目录软链**。`--only` 会自动生成临时 YAML，跑完自动清理。

```bash
python3 tools/bench_perf.py configs/charmbulk/flook.yml --only mass_fit -w 12 --tag fit_w12
```

> 注：`pre_fit` 与 `mass_fit` 共用 `operation: mass_fit`，因此 `--only mass_fit` 会完整覆盖并分段记录 `pre_fit`（内部并行）与 `mass_fit`（41 cutset 外层并行）。

### 2. 并发度调优 / 改代码前后 A/B 对比

用不同 `--tag` 分别跑完两组测试后，直接用 `--compare` 输出总指标比率与各阶段加速比：

```bash
python3 tools/bench_perf.py configs/charmbulk/flook.yml --only mass_fit -w 8 --tag fit_w8
python3 tools/bench_perf.py --compare perf_reports/fit_w12.json perf_reports/fit_w8.json
```

### 3. 全链路缓存模式压测（冷跑 / 热跑落盘）

使用 `--mode cache` 跑完整流水线，已命中的上游阶段直接跳过，未命中阶段跑完正常提交进 `.cache/` 并更新主目录软链：

```bash
python3 tools/bench_perf.py configs/charmbulk/flook.yml --mode cache -w 12 --tag full_cache_w12
```

### 4. 压测任意独立子脚本（绕过 `runner.py`）

使用 `--cmd` 直接包裹单条命令，适合快速单测 `pre_fit`、`preprocess.py` 或单个 cutset 投影：

```bash
python3 tools/bench_perf.py --tag prefit_w10 --cmd \
  python3 src_charmbulk/mass_fit.py configs/charmbulk/flook.yml \
  validation/flook/cutvar_new_projs_prep/projs/proj_data/proj_00.root \
  --model charm_bulk --prefit-sigma -w 10
```

---

## 常用参数速查

| 参数 | 默认值 | 说明 |
| :--- | :--- | :--- |
| `config` | 无 | 传给 `runner.py` 的 YAML 配置文件路径（使用 `--cmd` 或 `--compare` 时省略） |
| `-w, --workers` | `12` | 透传给 `runner.py` 的并发数 |
| `--mode` | `test` | `runner.py` 运行模式：`test`（隔离试跑）/ `cache`（缓存复用）/ `direct`（强制重跑） |
| `--only` | 无 | 仅启用指定的 `operations` 列表（空格分隔，如 `--only proj_data mass_fit`） |
| `--tag` | 时间戳 | 报告文件前缀，输出为 `perf_reports/<tag>.json` 和 `.csv` |
| `--interval` | `1.0` | `/proc` 采样周期（秒） |
| `--out-dir` | `perf_reports` | 性能报告输出目录 |
| `--compare A B` | 无 | 对比两份已保存的 JSON 性能报告 |
| `--cmd ...` | 无 | 压测任意自定义命令行（放在参数最后） |

---

## 报告健康红线（24 核 / 47 GiB WSL 基准）

| 指标 | 正常表现 | 异常信号与排查方向 |
| :--- | :--- | :--- |
| `Cgroup memory.max` | `unlimited` | 出现具体上限（如 `4.00 GiB`）→ 当前 shell 处于受限 scope，切换到普通终端重跑 |
| `CONDA_BUILD_SYSROOT` | `OK` | `MISSING` → 未执行 `conda activate alice`，触发 ACLiC 编译时会失败 |
| `Peak Swap I/O` / `PeakSwp` | `0.0 MB/s` / `0.00 G` | 持续 `> 10 MB/s` → 发生 Swap 抖动，检查 `.wslconfig`（建议 `autoMemoryReclaim=dropCache`）或降低 `-w` |
| `Peak IOWait` / `max D-state` | `< 5%` / `0–1` | `> 15%` 且 `D-state >= 3` → 磁盘或虚拟盘 I/O 阻塞 |
| `avg busy cores` | 接近 `-w` | 远低于 `-w` → 进程卡在 I/O 或锁等待；远高于 `-w` → 子进程内部存在未受控的多线程抢核 |