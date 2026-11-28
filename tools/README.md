## Performance Benchmarking (`tools/bench_perf.py`)

Non-invasive profiler for `runner.py` and standalone scripts (monitors full process-tree RSS, swap I/O, CPU cores, and stage/resume timings without modifying `src_charmbulk/`). Run from a standard terminal with the environment activated:

```bash
conda activate alice
```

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