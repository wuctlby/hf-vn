#!/usr/bin/env python3
"""
tools/bench_preprocess.py — Hardware & preprocess parameter profiler.

Two modes:
  1. Pure synthetic mode (default, zero real data required):
     Generates synthetic 6D (MC-like) and 9D (DATA-like) THnSparseF files in a
     temp directory, runs preprocess-like sweeps, and recommends parameters.
  2. Real-file calibrated mode (--config configs/charmbulk/flook.yml):
     Additionally runs utils_prep.process_file_job once on the largest real
     input ROOT file to replace the synthetic expansion estimate with the exact
     measured peak RSS.

Zero third-party Python dependencies beyond ROOT (+ PyYAML when using --config).
"""
import argparse
from array import array
import multiprocessing as mp
import os
from pathlib import Path
import sys
import tempfile
import time

REPO_ROOT = Path(__file__).resolve().parent.parent
REPO_SRC = REPO_ROOT / 'src_charmbulk'
if REPO_SRC.is_dir() and str(REPO_SRC) not in sys.path:
    sys.path.insert(0, str(REPO_SRC))


# ── 1. Hardware, cgroup v2 & /proc helpers ────────────────────────────────────

def _get_root_version():
    import ROOT
    return ROOT.gROOT.GetVersion()


def _physical_cores():
    """Count unique (physical id, core id) pairs from /proc/cpuinfo; fallback to logical count."""
    cores = set()
    phys_id = core_id = None
    try:
        for line in Path('/proc/cpuinfo').read_text(encoding='utf-8').splitlines():
            if not line.strip():
                if phys_id is not None and core_id is not None:
                    cores.add((phys_id, core_id))
                phys_id = core_id = None
            elif line.startswith('physical id'):
                phys_id = line.split(':', 1)[1].strip()
            elif line.startswith('core id'):
                core_id = line.split(':', 1)[1].strip()
        if phys_id is not None and core_id is not None:
            cores.add((phys_id, core_id))
    except OSError:
        pass
    return len(cores) if cores else (os.cpu_count() or 1)


def _read_meminfo():
    """Return key /proc/meminfo fields in bytes."""
    data = {}
    for line in Path('/proc/meminfo').read_text(encoding='utf-8').splitlines():
        parts = line.split()
        if len(parts) >= 2:
            data[parts[0].rstrip(':')] = int(parts[1]) * 1024
    return data


def _read_cgroup_mem_limit():
    """Walk cgroup v2 ancestors to find the tightest numeric memory.max and its available headroom."""
    cg_rel = ''
    try:
        for line in Path('/proc/self/cgroup').read_text(encoding='utf-8').splitlines():
            if line.startswith('0::'):
                cg_rel = line.split('0::', 1)[1].strip('/')
                break
    except OSError:
        pass

    root = Path('/sys/fs/cgroup')
    cur = root / cg_rel if cg_rel else root
    best_max = None
    best_avail = None

    while True:
        max_f = cur / 'memory.max'
        if max_f.is_file():
            try:
                raw = max_f.read_text(encoding='utf-8').strip()
                if raw != 'max':
                    lim = int(raw)
                    cur_f = cur / 'memory.current'
                    used = int(cur_f.read_text(encoding='utf-8').strip()) if cur_f.is_file() else 0
                    avail = max(0, lim - used)
                    if best_max is None or lim < best_max:
                        best_max = lim
                    if best_avail is None or avail < best_avail:
                        best_avail = avail
            except (OSError, ValueError):
                pass
        if cur == root or cur == cur.parent:
            break
        cur = cur.parent

    return {
        'cgroup': '/' + cg_rel,
        'cg_max_gb': (best_max / (1 << 30)) if best_max is not None else None,
        'cg_avail_gb': (best_avail / (1 << 30)) if best_avail is not None else None,
    }


def inspect_hardware():
    """Collect host CPU, RAM, swap, cgroup v2 limits, and ROOT version."""
    mem = _read_meminfo()
    cg = _read_cgroup_mem_limit()
    ctx = mp.get_context('spawn')
    with ctx.Pool(1) as pool:
        root_ver = pool.apply(_get_root_version)

    ram_avail_gb = mem.get('MemAvailable', 0) / (1 << 30)
    # Effective available RAM is bounded by both host MemAvailable and cgroup v2 headroom:
    #   ram_eff = min(host_ram_avail, cg_max - cg_current)   if cgroup memory.max is set
    #           = host_ram_avail                              otherwise
    ram_eff_gb = min(ram_avail_gb, cg['cg_avail_gb']) if cg['cg_avail_gb'] is not None else ram_avail_gb

    return {
        'physical_cores': _physical_cores(),
        'logical_cores': os.cpu_count() or 1,
        'ram_total_gb': mem.get('MemTotal', 0) / (1 << 30),
        'ram_avail_gb': ram_avail_gb,
        'ram_eff_gb': ram_eff_gb,
        'swap_used_gb': max(0, mem.get('SwapTotal', 0) - mem.get('SwapFree', 0)) / (1 << 30),
        'root_version': root_ver,
        **cg,
    }


def _descendant_pids(root_pid):
    """Return all live descendant PIDs under root_pid (excluding root_pid itself)."""
    children = {}
    for entry in os.scandir('/proc'):
        if not entry.name.isdigit():
            continue
        pid = int(entry.name)
        try:
            raw = Path(f'/proc/{pid}/stat').read_text(encoding='utf-8')
            ppid = int(raw[raw.rfind(')') + 2:].split()[1])
            children.setdefault(ppid, []).append(pid)
        except (OSError, ValueError, IndexError):
            continue

    descendants = []
    stack = list(children.get(root_pid, ()))
    while stack:
        p = stack.pop()
        descendants.append(p)
        stack.extend(children.get(p, ()))
    return descendants


def _sample_workers_rss(root_pid):
    """Return (tree_rss_bytes, max_single_worker_rss_bytes) across all worker descendants."""
    tree_rss = 0
    max_single = 0
    for pid in _descendant_pids(root_pid):
        try:
            for line in Path(f'/proc/{pid}/status').read_text(encoding='utf-8').splitlines():
                if line.startswith('VmRSS:'):
                    rss = int(line.split()[1]) * 1024
                    tree_rss += rss
                    max_single = max(max_single, rss)
                    break
        except (OSError, ValueError, IndexError):
            continue
    return tree_rss, max_single


def _swap_used_bytes():
    mem = _read_meminfo()
    return max(0, mem.get('SwapTotal', 0) - mem.get('SwapFree', 0))


# ── 2. Synthetic dataset & preprocess-like worker ─────────────────────────────

def _generate_synthetic_worker(out_dir, n_files, ndim, n_fill):
    """Generate synthetic THnSparseF ROOT files rapidly using an inline C++ loop."""
    import ROOT

    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    ROOT.gInterpreter.Declare(r"""
    #include <vector>
    #include "THnSparse.h"
    #include "TRandom3.h"
    void fill_synth_sparse(THnSparse* h, Long64_t n_fill, UInt_t seed) {
        const int ndim = h->GetNdimensions();
        TRandom3 rng(seed);
        std::vector<double> x(ndim);
        for (Long64_t i = 0; i < n_fill; ++i) {
            x[0] = rng.Uniform(0.2, 12.0);   // Pt
            x[1] = rng.Uniform(30.0, 40.0);  // Cent
            x[2] = rng.Uniform(0.0, 0.05);   // ScoreBkg
            for (int d = 3; d < ndim; ++d) x[d] = rng.Uniform(0.0, 1.0);
            h->Fill(x.data());
        }
    }
    """)
    nbins = array('i', [120, 100, 100] + [100] * (ndim - 3))
    xmin = array('d', [0.0] * ndim)
    xmax = array('d', [12.0, 100.0, 1.0] + [1.0] * (ndim - 3))
    out_dir = Path(out_dir)

    paths = []
    for idx in range(n_files):
        fpath = out_dir / f'synth_{idx:04d}.root'
        h = ROOT.THnSparseF('hSynth', '', ndim, nbins, xmin, xmax)
        h.Sumw2()
        ROOT.fill_synth_sparse(h, n_fill, 1000 + idx)
        f = ROOT.TFile.Open(str(fpath), 'RECREATE')
        f.WriteTObject(h, 'hSynth')
        f.Close()
        h.Reset()
        ROOT.SetOwnership(h, True)
        del h
        paths.append(str(fpath))
    return paths


def _synth_job(args):
    """Mirror utils_prep.process_file: open, project 8 pT bins with 'EO', write, release."""
    in_path, out_path, pt_edges = args
    import ROOT

    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)

    fin = ROOT.TFile.Open(in_path, 'READ')
    sparse = fin.Get('hSynth')
    ROOT.SetOwnership(sparse, True)
    fin.Close()

    ndim = sparse.GetNdimensions()
    kept = array('i', range(ndim))
    fout = ROOT.TFile.Open(out_path, 'RECREATE')
    try:
        pt_axis = sparse.GetAxis(0)
        for lo, hi in zip(pt_edges[:-1], pt_edges[1:]):
            pt_axis.SetRange(
                max(1, pt_axis.FindFixBin(lo + 1e-9)),
                min(pt_axis.GetNbins(), pt_axis.FindFixBin(hi - 1e-9)),
            )
            reduced = sparse.Projection(ndim, kept, 'EO')
            ROOT.SetOwnership(reduced, True)
            fout.WriteTObject(reduced, f'h_{lo:g}_{hi:g}')
            reduced.Reset()
            del reduced
        pt_axis.SetRange(0, 0)
    finally:
        fout.Close()
        sparse.Reset()
        del sparse
    return 1


# ── 3. Monitored spawn pool & real-file probe ─────────────────────────────────

def _run_monitored_pool(worker_fn, jobs, workers, max_tasks, interval=0.08):
    ctx = mp.get_context('spawn')
    my_pid = os.getpid()
    swap_before = _swap_used_bytes()
    peak_tree_rss = 0
    peak_single_rss = 0
    peak_swap_delta = 0

    t0 = time.monotonic()
    with ctx.Pool(processes=workers, maxtasksperchild=max_tasks) as pool:
        async_res = pool.map_async(worker_fn, jobs, chunksize=1)
        while not async_res.ready():
            tree_rss, single_rss = _sample_workers_rss(my_pid)
            peak_tree_rss = max(peak_tree_rss, tree_rss)
            peak_single_rss = max(peak_single_rss, single_rss)
            peak_swap_delta = max(peak_swap_delta, _swap_used_bytes() - swap_before)
            time.sleep(interval)
        async_res.get()
    wall = time.monotonic() - t0
    return {
        'workers': workers,
        'k': max_tasks,
        'wall': wall,
        'tree_gb': peak_tree_rss / (1 << 30),
        'single_gb': peak_single_rss / (1 << 30),
        'swap_delta_gb': max(0, peak_swap_delta) / (1 << 30),
    }


def _probe_real_heavy(config_path):
    """Run 1 real largest input file via utils_prep.process_file_job to measure exact peak RSS."""
    import yaml
    from utils_list import list_files
    from utils_prep import process_file_job

    with open(config_path, 'r', encoding='utf-8') as f:
        cfg = yaml.safe_load(f)

    candidates = []
    for inp_idx, inp_cfg in enumerate(cfg['preprocess']['inputs']):
        for fpath in list_files(inp_cfg['files'], suffix='.root'):
            candidates.append((os.path.getsize(fpath), inp_idx, inp_cfg, fpath))
    candidates.sort(key=lambda x: x[0], reverse=True)
    size_bytes, _, top_inp, top_file = candidates[0]

    print('\n=== Real Heavy-File Probe ===')
    print(f'  Largest file: {Path(top_file).name} ({size_bytes / (1 << 20):.1f} MiB, sparses={top_inp["sparses"]})')
    with tempfile.TemporaryDirectory(prefix='probe_real_') as tmp:
        job = (cfg, top_inp, top_file, 'probe_0', Path(tmp))
        rec = _run_monitored_pool(process_file_job, [job], workers=1, max_tasks=1)
    # Disk-to-RAM expansion ratio:
    #   expansion_ratio = measured_peak_RSS_bytes / compressed_file_bytes
    ratio = (rec['single_gb'] * (1 << 30)) / max(size_bytes, 1)
    print(
        f'  Result: wall={rec["wall"]:.1f}s | peak_RSS={rec["single_gb"]:.2f} GiB '
        f'(~{ratio:.1f}x disk size) | swap_delta={rec["swap_delta_gb"]:.2f} GiB'
    )
    return rec['single_gb'], size_bytes / (1 << 20), ratio


# ── 4. Sweeps & formula-driven recommendations ────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', help='Optional real YAML config to calibrate heavy-file peak RSS')
    parser.add_argument('--light-files', type=int, default=64, help='Synthetic MC-like small files (default: 64)')
    parser.add_argument('--heavy-files', type=int, default=12, help='Synthetic DATA-like heavy files (default: 12)')
    parser.add_argument('--heavy-entries', type=int, default=400_000, help='Entries per synthetic heavy file')
    parser.add_argument('--est-heavy-mb', type=float, default=450.0,
                        help='Expected max real DATA file size in MiB (used only without --config)')
    args = parser.parse_args()

    hw = inspect_hardware()
    cg_note = (
        f'cgroup memory.max={hw["cg_max_gb"]:.2f} GiB (avail {hw["cg_avail_gb"]:.2f} GiB)'
        if hw['cg_max_gb'] is not None else 'cgroup memory.max=unlimited'
    )
    print(
        f'Hardware: {hw["physical_cores"]} physical / {hw["logical_cores"]} logical cores | '
        f'RAM {hw["ram_avail_gb"]:.1f} / {hw["ram_total_gb"]:.1f} GiB avail | '
        f'Swap used {hw["swap_used_gb"]:.1f} GiB | ROOT {hw["root_version"]}'
    )
    print(f'Cgroup  : {hw["cgroup"]} | {cg_note} -> effective avail={hw["ram_eff_gb"]:.2f} GiB')
    if hw['cg_max_gb'] is not None and hw['cg_max_gb'] < 16.0:
        print(f'  [!] WARNING: cgroup memory.max is only {hw["cg_max_gb"]:.2f} GiB — '
              'recommendations will be capped to this container/scope limit!')

    pt_edges = [0.2, 1, 2, 3, 4, 5, 6, 8, 12]
    ctx = mp.get_context('spawn')

    # ==========================================================================
    # Parameter Calculation Formulas (Summary)
    # --------------------------------------------------------------------------
    # 1. Effective RAM Budget:
    #      ram_eff    = min(host_MemAvailable, cg_memory_max - cg_memory_current)
    #      ram_budget = 0.70 * ram_eff
    #      (30% safety headroom reserved for OS page cache & transient ROOT buffers)
    #
    # 2. LIGHT_TASKS_PER_CHILD (K_light):
    #      Spawn restart cost scales as T_spawn ~= (N_files / (W * K)) * T_import.
    #      Choose the knee point:
    #        K_light = min { K in Sweep1 | Wall(K) <= 1.05 * min(Wall) }
    #
    # 3. CLI workers (-w / W_light):
    #      At K = K_light, filter out any worker count that swaps or exceeds budget:
    #        Safe = { W in Sweep2 | SwapDelta(W) < 0.05 GiB and TreeRSS(W) <= ram_budget }
    #      Choose the knee point (smallest W within 5% of fastest safe wall time):
    #        W_light = min { W in Safe | Wall(W) <= 1.05 * min_{Safe}(Wall) }
    #
    # 4. HEAVY_TASKS_PER_CHILD (K_heavy):
    #      Measure glibc/ROOT heap retention across reused heavy workers:
    #        rss_growth = PeakSingleRSS(K=4) / PeakSingleRSS(K=1)
    #        K_heavy    = 1   if rss_growth > 1.15   else 2
    #
    # 5. Single-Worker Heavy Peak RSS (P_heavy) & HEAVY_MAX_WORKERS (W_heavy):
    #      With --config : P_heavy = measured PeakSingleRSS on largest real file
    #      Without       : P_heavy = max(1.5 GiB, (est_heavy_mb / 1024) * 15.0)
    #                      (~15x compressed-ROOT-to-RAM expansion for 6D-9D THnSparse)
    #      W_heavy       = clamp(floor(ram_budget / max(P_heavy, 0.5)), 1, W_light)
    #
    # 6. MAX_MERGE_WORKERS (W_merge):
    #      Final compressed hadd merges take ~3.0 GiB/worker and saturate disk I/O
    #      around half physical cores (hard cap 6):
    #        W_merge = max(1, min(W_light, 6, physical_cores // 2, floor(ram_budget / 3.0)))
    # ==========================================================================
    ram_budget_gb = 0.70 * hw['ram_eff_gb']

    with tempfile.TemporaryDirectory(prefix='bench_prep_') as tmp:
        light_dir, heavy_dir = Path(tmp) / 'light', Path(tmp) / 'heavy'
        light_dir.mkdir()
        heavy_dir.mkdir()

        print('\nGenerating synthetic datasets...', flush=True)
        with ctx.Pool(1) as pool:
            light_files = pool.apply(_generate_synthetic_worker, (str(light_dir), args.light_files, 6, 15_000))
            heavy_files = pool.apply(_generate_synthetic_worker, (str(heavy_dir), args.heavy_files, 9, args.heavy_entries))

        # --- Sweep 1: Light/MC reuse (K) -> LIGHT_TASKS_PER_CHILD ---
        test_w = max(2, min(hw['physical_cores'], 12))
        print(f'\n=== Sweep 1: Light/MC reuse (workers={test_w}, {len(light_files)} files) ===')
        print(f'{"K":>4s} | {"Wall":>8s} | {"Speedup":>7s} | {"Tree RSS":>10s} | {"1-Worker":>10s}')
        print('-' * 52)
        light_k_res = []
        for k in (1, 4, 8, 16, 32, 64):
            with tempfile.TemporaryDirectory() as out:
                jobs = [(f, str(Path(out) / f'o_{i}.root'), pt_edges) for i, f in enumerate(light_files)]
                r = _run_monitored_pool(_synth_job, jobs, workers=test_w, max_tasks=k)
            base = light_k_res[0]['wall'] if light_k_res else r['wall']
            light_k_res.append(r)
            print(f'{k:4d} | {r["wall"]:7.2f}s | {base/r["wall"]:6.2f}x | {r["tree_gb"]:7.2f} GB | {r["single_gb"]:7.2f} GB')

        # Formula (2): smallest K within 5% of fastest wall time
        best_light_wall = min(r['wall'] for r in light_k_res)
        rec_light_k = next(r['k'] for r in light_k_res if r['wall'] <= best_light_wall * 1.05)

        # --- Sweep 2: Light/MC worker scaling (W) -> CLI -w ---
        w_candidates = sorted({
            w for w in (1, 2, 4, 8, 12, 16, hw['physical_cores'], hw['logical_cores'])
            if 1 <= w <= hw['logical_cores']
        })
        if len(w_candidates) > 1 and 1 in w_candidates:
            w_candidates.remove(1)
        print(f'\n=== Sweep 2: Light/MC worker scaling (K={rec_light_k}) ===')
        print(f'{"W":>4s} | {"Wall":>8s} | {"Speedup":>7s} | {"Tree RSS":>10s} | {"Swap +":>8s}')
        print('-' * 50)
        light_w_res = []
        for w in w_candidates:
            with tempfile.TemporaryDirectory() as out:
                jobs = [(f, str(Path(out) / f'o_{i}.root'), pt_edges) for i, f in enumerate(light_files)]
                r = _run_monitored_pool(_synth_job, jobs, workers=w, max_tasks=rec_light_k)
            base = light_w_res[0]['wall'] if light_w_res else r['wall']
            light_w_res.append(r)
            flag = ' SWAP!' if r['swap_delta_gb'] >= 0.05 else ''
            print(
                f'{w:4d} | {r["wall"]:7.2f}s | {base/r["wall"]:6.2f}x | '
                f'{r["tree_gb"]:7.2f} GB | {r["swap_delta_gb"]:5.2f} GB{flag}'
            )

        # Formula (3): smallest W with <0.05 GiB swap & TreeRSS <= ram_budget, within 5% of fastest
        safe_light_w = [
            r for r in light_w_res
            if r['swap_delta_gb'] < 0.05 and r['tree_gb'] <= ram_budget_gb
        ] or light_w_res
        best_lw = min(r['wall'] for r in safe_light_w)
        rec_light_w = next(r['workers'] for r in safe_light_w if r['wall'] <= best_lw * 1.05)

        # --- Sweep 3: Heavy/DATA glibc RSS retention (K=1 vs K=4) -> HEAVY_TASKS_PER_CHILD ---
        hw_test = max(1, min(4, hw['physical_cores']))
        print(f'\n=== Sweep 3: Heavy/DATA glibc RSS retention (workers={hw_test}, {len(heavy_files)} files) ===')
        print(f'{"K":>4s} | {"Wall":>8s} | {"Tree RSS":>10s} | {"1-Worker":>10s} | {"Swap +":>8s}')
        print('-' * 52)
        heavy_k_res = {}
        for k in (1, 4):
            with tempfile.TemporaryDirectory() as out:
                jobs = [(f, str(Path(out) / f'o_{i}.root'), pt_edges) for i, f in enumerate(heavy_files)]
                r = _run_monitored_pool(_synth_job, jobs, workers=hw_test, max_tasks=k)
            heavy_k_res[k] = r
            print(f'{k:4d} | {r["wall"]:7.2f}s | {r["tree_gb"]:7.2f} GB | {r["single_gb"]:7.2f} GB | {r["swap_delta_gb"]:5.2f} GB')

    # Formula (4): recycle after every heavy file if reuse grows single-worker RSS by >15%
    rss_growth = heavy_k_res[4]['single_gb'] / max(heavy_k_res[1]['single_gb'], 1e-3)
    rec_heavy_k = 1 if rss_growth > 1.15 else 2

    # Formula (5): heavy peak RSS (real probe or 15x compressed-size estimate) -> HEAVY_MAX_WORKERS
    if args.config:
        heavy_peak_gb, _, _ = _probe_real_heavy(args.config)
        source_note = 'measured on largest real file'
    else:
        heavy_peak_gb = max(1.5, (args.est_heavy_mb / 1024.0) * 15.0)
        source_note = f'estimated for ~{args.est_heavy_mb:.0f} MiB compressed DATA file (15x)'

    rec_heavy_w = max(1, min(rec_light_w, int(ram_budget_gb / max(heavy_peak_gb, 0.5))))

    # Formula (6): MAX_MERGE_WORKERS bounded by RAM (~3 GiB/hadd), half physical cores, and cap 6
    rec_merge_w = max(1, min(rec_light_w, 6, hw['physical_cores'] // 2, int(ram_budget_gb / 3.0)))

    print('\n' + '=' * 66)
    print('Recommended preprocess settings for this machine:')
    print(f'  Effective RAM budget (70%): {ram_budget_gb:.1f} GiB  '
          f'(heavy peak ~{heavy_peak_gb:.2f} GiB/worker, {source_note})')
    print(f'  CLI workers (-w)          : {rec_light_w}')
    print(f'  HEAVY_MAX_WORKERS         : {rec_heavy_w}')
    print(f'  HEAVY_TASKS_PER_CHILD     : {rec_heavy_k}  (K=4 vs K=1 worker RSS growth = {rss_growth:.2f}x)')
    print(f'  LIGHT_TASKS_PER_CHILD     : {rec_light_k}')
    print(f'  MAX_MERGE_WORKERS         : {rec_merge_w}')
    print('=' * 66)


if __name__ == '__main__':
    main()