# CharmBulk Performance & Calibration Tools (`tools/`)

Non-invasive utilities for `runner.py` and `preprocess.py` (zero edits to `src_charmbulk/`, preserving CAS `code_hash`). Run from a standard terminal with the environment activated:

```bash
conda activate alice
```

---

## 1. Pipeline Performance Profiler (`tools/bench_perf.py`)

Monitors full process-tree RSS, swap I/O, CPU cores, and stage/resume timings via `/proc`, saving JSON + CSV reports for A/B comparison.

### Common Usage

1. **Benchmark a specific stage safely (default `--mode test`, no `.cache` pollution)**
   ```bash
   python3 tools/bench_perf.py configs/charmbulk/flook.yml --only mass_fit -w 12 --tag fit_w12
   ```

2. **Compare concurrency or before/after changes (A/B diff)**
   ```bash
   python3 tools/bench_perf.py configs/charmbulk/flook.yml --only mass_fit -w 8 --tag fit_w8
   python3 tools/bench_perf.py --compare perf_reports/fit_w12.json perf_reports/fit_w8.json
   ```

3. **Benchmark the full pipeline with CAS caching (optional result snapshot & cold check)**
   ```bash
   python3 tools/bench_perf.py configs/charmbulk/flook.yml --mode cache -w 12 \
     --tag full_cache_w12 --run-tag fit_r1
   # Pass --no-resume to ignore partial checkpoints when measuring full-stage wall time
   ```

4. **Profile any standalone script directly (isolate outputs via `CAS_RUNNER_ROOT`)**
   ```bash
   CAS_RUNNER_ROOT=/tmp/bench_prefit python3 tools/bench_perf.py --tag prefit_w10 --cmd \
     python3 src_charmbulk/mass_fit.py configs/charmbulk/flook.yml \
     validation/flook/cutvar_new_projs_prep/projs/proj_data/proj_00.root \
     --model charm_bulk --prefit-sigma -w 10
   ```

### CLI Options

| Option | Default | Description |
| :--- | :--- | :--- |
| `config` | — | YAML config for `runner.py` (omit for `--cmd` / `--compare`) |
| `-w, --workers` | `12` | Number of workers passed to `runner.py` |
| `--mode` | `test` | Runner mode: `test` (isolated `_test/`), `cache`, or `direct` |
| `--only` | — | Space-separated operations to enable (e.g. `--only proj_data mass_fit`) |
| `--tag` | timestamp | Perf report label (`perf_reports/<tag>.json` and `.csv`) |
| `--run-tag` | — | Forward `--tag NAME` to `runner.py` to copy real outputs into `cutvar_*/tags/NAME/` |
| `--no-resume` | `false` | Forward `--no-resume` to `runner.py` (disable per-cutset resume in `cache` mode) |
| `--reuse-any-code` | `false` | Forward `--reuse-any-code` to `runner.py` in `cache` mode |
| `--interval` | `1.0` | `/proc` sampling interval in seconds |
| `--out-dir` | `perf_reports` | Output directory for JSON/CSV reports |
| `--compare A B` | — | Compare two saved JSON benchmark reports (warns if resumed stages exist) |
| `--cmd ...` | — | Profile an arbitrary command (place at the end) |

---

## 2. Preprocess Hardware Calibrator (`tools/bench_preprocess.py`)

Benchmarks synthetic 6D/9D `THnSparseF` workloads (plus an optional single real-file probe) under host and `cgroup v2` memory limits to recommend `preprocess.py` / `utils_prep.py` pool settings (`-w`, `HEAVY_MAX_WORKERS`, `HEAVY_TASKS_PER_CHILD`, `LIGHT_TASKS_PER_CHILD`, `MAX_MERGE_WORKERS`).

### Common Usage

1. **Synthetic benchmark on any new host (no real data needed)**
   ```bash
   python3 tools/bench_preprocess.py
   ```

2. **Calibrate against the largest real input file from your YAML config**
   ```bash
   python3 tools/bench_preprocess.py --config configs/charmbulk/flook.yml
   ```

### CLI Options

| Option | Default | Description |
| :--- | :--- | :--- |
| `--config` | — | Optional YAML config to measure exact peak RSS on the largest real ROOT file |
| `--light-files` | `64` | Number of synthetic 6D MC-like files |
| `--heavy-files` | `12` | Number of synthetic 9D DATA-like files |
| `--heavy-entries` | `400000` | Entries per synthetic heavy file |
| `--est-heavy-mb` | `450.0` | Assumed max real DATA file size in MiB (only used without `--config`) |