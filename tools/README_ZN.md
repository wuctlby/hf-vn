# CharmBulk 性能压测工具（`tools/bench_perf.py`）

用于在不修改 `src_charmbulk/` 源码、不触发 CAS `code_hash` 失效的前提下，对 `runner.py` 或任意独立子脚本进行全流程性能采集与 A/B 对比。

## 核心能力

* **启动前环境体检**：自动检查当前终端的 `cgroup memory.max`、可用内存、Swap 占用、`vm.swappiness` 以及 Conda 环境（`CONDA_BUILD_SYSROOT`），提前拦截隐形内存限制与 ACLiC 编译环境缺失。
* **进程树全量采样**：每秒扫描 `/proc` 整棵进程树，精确统计**整树峰值 RSS**、**整树 `VmSwap`**、Swap 换页速率（`si/so`）、有效忙碌核数、CPU `%iowait`、`D` 状态阻塞进程数及真实磁盘读写量。
* **原生进度条与断点续跑兼容**：直接继承终端 TTY，不截断 `alive_bar` 实时输出；单次 Ctrl-C 不重复发送信号，确保 `runner.py` 正常落盘 per-cutset 断点（`_cutset_done.json`）。
* **分阶段汇总与 A/B 对比**：自动对齐 `logs/runner.log` 与 `logs/mass_fit.log`（可识别 `resume:done` 与跳过的 cutset 数），导出 `perf_reports/<tag>.json` 与时间序列 `perf_reports/<tag>.csv`；`--compare` 在检测到续跑阶段时会自动提示，避免拿半程续跑误算加速比。

---

## 前置准备

在**本地 WSL 主终端**（避免在受 cgroup 内存限制的后台作用域中运行）激活环境并进入仓库根目录：

```bash
conda activate alice
cd /home/wuct/ALICE/reps/hf-vn-dev/dev-v0pT
```

---

## 5 种常用跑法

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

### 3. 全链路缓存模式压测与结果打 Tag

使用 `--mode cache` 跑完整流水线，已命中的上游阶段直接跳过，未命中阶段跑完提交进 `.cache/` 并更新主目录软链；加上 `--run-tag` 可在跑完后将实体结果快照到 `cutvar_<suffix>/tags/<name>/`（跳过 `preprocess/` 与 `projs/`）：

```bash
# 完整落盘 + 自动给物理结果打 tag（--tag 为性能报告名，--run-tag 为结果快照名）
python3 tools/bench_perf.py configs/charmbulk/flook.yml --mode cache -w 12 \
  --tag full_cache_w12 --run-tag fit_r1

# 若测冷跑耗时且担心残留断点影响统计，加 --no-resume 强制从零重跑未命中阶段
python3 tools/bench_perf.py configs/charmbulk/flook.yml --mode cache --no-resume -w 12 \
  --tag fit_cold_w12
```

### 4. 中断后续跑验证（`--mode cache`）

在 `direct` 或 `cache` 模式下按一次 Ctrl-C 中断后，`runner.py` 会将已完成的 cutset 记入 `_cutset_done.json`；不改配置直接用 `--mode cache` 重跑即可续跑，`bench_perf.py` 会在报表中标注 `resume:done` 与跳过的 cutset 数：

```bash
python3 tools/bench_perf.py configs/charmbulk/flook.yml --mode cache -w 12 --tag resume_part2
```

### 5. 压测任意独立子脚本（绕过 `runner.py`）

使用 `--cmd` 直接包裹单条命令，适合快速单测 `pre_fit`、`preprocess.py` 或单个 cutset 投影。建议显式设置 `CAS_RUNNER_ROOT` 指向临时目录，避免裸跑脚本穿透主目录软链改写 `.cache/` 原件：

```bash
CAS_RUNNER_ROOT=/tmp/bench_prefit python3 tools/bench_perf.py --tag prefit_w10 --cmd \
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
| `--mode` | `test` | `runner.py` 运行模式：`test`（隔离试跑）/ `cache`（缓存复用+续跑）/ `direct`（强制重跑） |
| `--only` | 无 | 仅启用指定的 `operations` 列表（空格分隔，如 `--only proj_data mass_fit`） |
| `--tag` | 时间戳 | **性能报告**文件前缀，输出为 `perf_reports/<tag>.json` 和 `.csv` |
| `--run-tag` | 无 | 透传 `runner.py --tag NAME`，跑完拷贝实体结果到 `cutvar_*/tags/NAME/`（不可用于 `--mode test`） |
| `--no-resume` | 关 | 透传 `runner.py --no-resume`，在 `cache` 模式下忽略断点强制从零跑（保证压测耗时可比） |
| `--reuse-any-code` | 关 | 透传 `runner.py --reuse-any-code`，在 `cache` 模式下按 `data_hash` 复用最新缓存 |
| `--interval` | `1.0` | `/proc` 采样周期（秒） |
| `--out-dir` | `perf_reports` | 性能报告输出目录 |
| `--compare A B` | 无 | 对比两份已保存的 JSON 性能报告（若含续跑阶段会自动告警） |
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
| `Stage Status` | `done` / `test:done` / `hit` | 出现 `resume:done` → 该阶段跳过了已完成的 cutset，墙钟耗时不可直接用于全量 A/B 对比 |