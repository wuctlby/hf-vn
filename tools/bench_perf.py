#!/usr/bin/env python3
"""
tools/bench_perf.py — Non-invasive performance profiler for charmbulk runner & scripts.

Zero edits to src_charmbulk/ (preserves CAS code_hash and native alive_bar TTY output).
Monitors the entire process tree via /proc, audits cgroup/conda/swap before launch,
aligns samples with runner.log stages (including per-cutset resume), and saves
JSON + CSV reports for A/B comparison.
"""
import argparse
import csv
import datetime as dt
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import tempfile
import time
import yaml

CLK_TCK = os.sysconf('SC_CLK_TCK')
PAGE_SIZE = os.sysconf('SC_PAGE_SIZE')
REPO_ROOT = Path(__file__).resolve().parent.parent


# ── 1. Pre-flight environment audit ───────────────────────────────────────────

def read_cgroup_limits():
    """Read current process cgroup v2 memory limits."""
    cg_rel = ''
    try:
        for line in Path('/proc/self/cgroup').read_text().splitlines():
            if line.startswith('0::'):
                cg_rel = line.split('0::', 1)[1].strip('/')
                break
    except OSError:
        pass

    cg_dir = Path('/sys/fs/cgroup') / cg_rel if cg_rel else Path('/sys/fs/cgroup')
    info = {'cgroup': '/' + cg_rel, 'memory_max': 'unknown', 'memory_high': 'unknown'}
    for key, fname in (('memory_max', 'memory.max'), ('memory_high', 'memory.high')):
        p = cg_dir / fname
        if p.is_file():
            raw = p.read_text().strip()
            info[key] = 'unlimited' if raw == 'max' else f'{int(raw) / (1 << 30):.2f} GiB'
            if raw != 'max':
                info[key + '_bytes'] = int(raw)
    return info


def read_meminfo():
    data = {}
    for line in Path('/proc/meminfo').read_text().splitlines():
        parts = line.split()
        if len(parts) >= 2:
            data[parts[0].rstrip(':')] = int(parts[1]) * 1024  # bytes
    return data


def preflight_audit():
    mem = read_meminfo()
    cg = read_cgroup_limits()
    swappiness = Path('/proc/sys/vm/swappiness').read_text().strip()
    audit = {
        'host_cpus': os.cpu_count(),
        'ram_total_gib': round(mem.get('MemTotal', 0) / (1 << 30), 2),
        'ram_avail_gib': round(mem.get('MemAvailable', 0) / (1 << 30), 2),
        'swap_used_gib': round((mem.get('SwapTotal', 0) - mem.get('SwapFree', 0)) / (1 << 30), 2),
        'swappiness': int(swappiness),
        'conda_env': os.environ.get('CONDA_DEFAULT_ENV', '(none)'),
        'conda_sysroot': bool(os.environ.get('CONDA_BUILD_SYSROOT')),
        **cg,
    }
    print('=' * 76)
    print('[PRE-FLIGHT] Environment Audit')
    print(f"  CPU: {audit['host_cpus']} threads | RAM avail: {audit['ram_avail_gib']}/{audit['ram_total_gib']} GiB "
          f"| Swap used: {audit['swap_used_gib']} GiB | swappiness: {audit['swappiness']}")
    print(f"  Conda: {audit['conda_env']} (CONDA_BUILD_SYSROOT={'OK' if audit['conda_sysroot'] else 'MISSING'})")
    print(f"  Cgroup: {audit['cgroup']} | memory.max={audit['memory_max']} | memory.high={audit['memory_high']}")
    if audit.get('memory_max_bytes', 1 << 60) < (16 << 30):
        print(f"  [!] WARNING: cgroup memory.max is only {audit['memory_max']} — high risk of OOM/swap thrashing!")
    if audit['conda_env'] == '(none)' or not audit['conda_sysroot']:
        print('  [!] WARNING: Conda env not properly activated (ACLiC rootcling may fail if compiling).')
    print('=' * 76, flush=True)
    return audit


# ── 2. /proc process-tree & system sampler ────────────────────────────────────

def _read_sys_cpu():
    fields = [int(x) for x in Path('/proc/stat').read_text().splitlines()[0].split()[1:]]
    total = sum(fields)
    iowait = fields[4] if len(fields) > 4 else 0
    return total, iowait


def _read_vmstat_swap():
    pswpin = pswpout = 0
    for line in Path('/proc/vmstat').read_text().splitlines():
        if line.startswith('pswpin '):
            pswpin = int(line.split()[1])
        elif line.startswith('pswpout '):
            pswpout = int(line.split()[1])
    return pswpin, pswpout


def _scan_tree(root_pid):
    """Return all alive PIDs in the process tree rooted at root_pid."""
    children = {}
    for entry in os.scandir('/proc'):
        if not entry.name.isdigit():
            continue
        pid = int(entry.name)
        try:
            raw = Path(f'/proc/{pid}/stat').read_text()
            rparen = raw.rfind(')')
            ppid = int(raw[rparen + 2:].split()[1])
            children.setdefault(ppid, []).append(pid)
        except (OSError, ValueError, IndexError):
            continue

    tree, stack = [], [root_pid]
    while stack:
        p = stack.pop()
        tree.append(p)
        stack.extend(children.get(p, ()))
    return tree


def _sample_pids(pids):
    rss_b = swap_b = n_run = n_dstate = 0
    cpu_ticks = {}
    io_map = {}
    for pid in pids:
        try:
            st = Path(f'/proc/{pid}/status').read_text()
            for line in st.splitlines():
                if line.startswith('VmRSS:'):
                    rss_b += int(line.split()[1]) * 1024
                elif line.startswith('VmSwap:'):
                    swap_b += int(line.split()[1]) * 1024
            raw = Path(f'/proc/{pid}/stat').read_text()
            rparen = raw.rfind(')')
            parts = raw[rparen + 2:].split()
            state = parts[0]
            if state == 'R':
                n_run += 1
            elif state == 'D':
                n_dstate += 1
            cpu_ticks[pid] = int(parts[11]) + int(parts[12])  # utime + stime
        except (OSError, ValueError, IndexError):
            continue
        try:
            r_b = w_b = 0
            for line in Path(f'/proc/{pid}/io').read_text().splitlines():
                if line.startswith('read_bytes:'):
                    r_b = int(line.split()[1])
                elif line.startswith('write_bytes:'):
                    w_b = int(line.split()[1])
            io_map[pid] = (r_b, w_b)
        except OSError:
            pass
    return rss_b, swap_b, n_run, n_dstate, cpu_ticks, io_map


def run_and_monitor(cmd, cwd, interval=1.0, csv_path=None):
    """Run cmd inheriting native TTY, sampling process tree every `interval` seconds."""
    t_wall_start = time.time()
    t0 = time.monotonic()
    proc = subprocess.Popen(cmd, cwd=cwd)

    try:
        in_fg_tty = sys.stdin.isatty() and os.tcgetpgrp(sys.stdin.fileno()) == os.getpgrp()
    except OSError:
        in_fg_tty = False
    sigint_count = 0

    def _handle_sigint(signum, frame):
        nonlocal sigint_count
        sigint_count += 1
        # Foreground TTY Ctrl-C already signals the process group; avoid sending a second
        # SIGINT on the first press so runner.py can flush per-cutset resume checkpoints.
        if proc.poll() is None and (not in_fg_tty or sigint_count > 1):
            proc.send_signal(signal.SIGINT)

    old_handler = signal.signal(signal.SIGINT, _handle_sigint)

    prev_cpu = _read_sys_cpu()
    prev_swap = _read_vmstat_swap()
    prev_t = t0
    seen_cpu = {}
    seen_io = {}
    samples = []

    try:
        while True:
            alive = proc.poll() is None
            now_mono = time.monotonic()
            now_wall = time.time()
            dt_s = max(now_mono - prev_t, 1e-3)

            pids = _scan_tree(proc.pid) if alive else []
            rss_b, swap_b, n_run, n_dstate, pid_ticks, pid_io = _sample_pids(pids)

            # Accumulate per-PID CPU & I/O deltas (survives worker exit)
            d_cpu_ticks = 0
            for pid, ticks in pid_ticks.items():
                d_cpu_ticks += max(0, ticks - seen_cpu.get(pid, 0))
                seen_cpu[pid] = max(seen_cpu.get(pid, 0), ticks)
            d_read = d_write = 0
            for pid, (rb, wb) in pid_io.items():
                pr, pw = seen_io.get(pid, (0, 0))
                d_read += max(0, rb - pr)
                d_write += max(0, wb - pw)
                seen_io[pid] = (max(pr, rb), max(pw, wb))

            cur_cpu = _read_sys_cpu()
            d_tot = max(1, cur_cpu[0] - prev_cpu[0])
            iowait_pct = 100.0 * (cur_cpu[1] - prev_cpu[1]) / d_tot
            prev_cpu = cur_cpu

            cur_swap = _read_vmstat_swap()
            si_mbs = (cur_swap[0] - prev_swap[0]) * PAGE_SIZE / 1e6 / dt_s
            so_mbs = (cur_swap[1] - prev_swap[1]) * PAGE_SIZE / 1e6 / dt_s
            prev_swap = cur_swap
            prev_t = now_mono

            samples.append({
                'ts': round(now_wall, 2),
                'elapsed_s': round(now_mono - t0, 2),
                'n_procs': len(pids),
                'n_run': n_run,
                'n_dstate': n_dstate,
                'rss_gib': round(rss_b / (1 << 30), 3),
                'swap_gib': round(swap_b / (1 << 30), 3),
                'busy_cores': round((d_cpu_ticks / CLK_TCK) / dt_s, 2),
                'iowait_pct': round(iowait_pct, 1),
                'si_mbs': round(si_mbs, 2),
                'so_mbs': round(so_mbs, 2),
                'read_mbs': round(d_read / 1e6 / dt_s, 2),
                'write_mbs': round(d_write / 1e6 / dt_s, 2),
            })

            if not alive:
                break
            time.sleep(interval)
    finally:
        signal.signal(signal.SIGINT, old_handler)

    rc = proc.wait()
    wall_s = time.monotonic() - t0
    total_cpu_s = sum(seen_cpu.values()) / CLK_TCK
    total_read_gib = sum(v[0] for v in seen_io.values()) / (1 << 30)
    total_write_gib = sum(v[1] for v in seen_io.values()) / (1 << 30)

    if csv_path and samples:
        csv_path.parent.mkdir(parents=True, exist_ok=True)
        with csv_path.open('w', newline='', encoding='utf-8') as f:
            writer = csv.DictWriter(f, fieldnames=list(samples[0].keys()))
            writer.writeheader()
            writer.writerows(samples)

    summary = {
        'returncode': rc,
        'start_ts': t_wall_start,
        'end_ts': time.time(),
        'wall_s': round(wall_s, 2),
        'cpu_total_s': round(total_cpu_s, 2),
        'avg_busy_cores': round(total_cpu_s / max(wall_s, 1e-3), 2),
        'peak_tree_rss_gib': max((s['rss_gib'] for s in samples), default=0.0),
        'peak_tree_swap_gib': max((s['swap_gib'] for s in samples), default=0.0),
        'peak_iowait_pct': max((s['iowait_pct'] for s in samples), default=0.0),
        'peak_swap_io_mbs': max((s['si_mbs'] + s['so_mbs'] for s in samples), default=0.0),
        'max_dstate_procs': max((s['n_dstate'] for s in samples), default=0),
        'total_read_gib': round(total_read_gib, 3),
        'total_write_gib': round(total_write_gib, 3),
    }
    return summary, samples


# ── 3. Log alignment (runner.log & mass_fit.log) ──────────────────────────────

def _parse_dur(dur_str):
    parts = [int(x) for x in dur_str.split(':')]
    return parts[0] * 3600 + parts[1] * 60 + parts[2] if len(parts) == 3 else parts[0] * 60 + parts[1]


def _fmt_dur(sec):
    m, s = divmod(max(0, int(round(sec))), 60)
    h, m = divmod(m, 60)
    return f'{h:02d}:{m:02d}:{s:02d}' if h else f'{m:02d}:{s:02d}'


def parse_runner_stages(runner_log, start_ts, samples):
    if not runner_log.is_file():
        return []
    resume_pat = re.compile(
        r'^(\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2}) \| INFO\s+\| runner \| '
        r'\[\s*\d+/\s*\d+\] \[resume\] (\S+)'
    )
    stage_pat = re.compile(
        r'^(\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2}) \| INFO\s+\| runner \| '
        r'\[\s*\d+/\s*\d+\] \[(done|test:done|hit[^\]]*)\] (\S+)'
        r'(?:\s+(\d{2}:\d{2}(?::\d{2})?))?(?:.*\| warn:(\d+))?'
    )
    stages = []
    resumed = set()
    for line in runner_log.read_text(encoding='utf-8', errors='replace').splitlines():
        mr = resume_pat.match(line)
        if mr:
            ts = dt.datetime.strptime(mr.group(1), '%Y-%m-%d %H:%M:%S').timestamp()
            if ts >= start_ts - 2.0:
                resumed.add(mr.group(2))
            continue
        m = stage_pat.match(line)
        if not m:
            continue
        ts = dt.datetime.strptime(m.group(1), '%Y-%m-%d %H:%M:%S').timestamp()
        if ts < start_ts - 2.0:
            continue
        status, name, dur_str, warns = m.group(2), m.group(3), m.group(4), int(m.group(5) or 0)
        if status == 'done' and name in resumed:
            status = 'resume:done'
            resumed.discard(name)
        dur_s = _parse_dur(dur_str) if dur_str else 0
        win = [s for s in samples if (ts - dur_s - 1.0) <= s['ts'] <= (ts + 1.0)] if dur_s > 0 else []
        stages.append({
            'task': name,
            'status': status,
            'wall_s': dur_s,
            'warns': warns,
            'peak_rss_gib': max((s['rss_gib'] for s in win), default=0.0),
            'peak_swap_gib': max((s['swap_gib'] for s in win), default=0.0),
            'avg_cores': round(sum(s['busy_cores'] for s in win) / len(win), 2) if win else 0.0,
            'peak_iowait_pct': max((s['iowait_pct'] for s in win), default=0.0),
            'peak_swap_mbs': max((s['si_mbs'] + s['so_mbs'] for s in win), default=0.0),
        })
    return stages


def parse_mass_fit_log(mass_fit_log):
    if not mass_fit_log.is_file():
        return {}
    text = mass_fit_log.read_text(encoding='utf-8', errors='replace')
    cutsets = {}
    for m in re.finditer(r'Finished fitting (proj_\S+\.root) .* in (\d{2}:\d{2}(?::\d{2})?)', text):
        cutsets[m.group(1)] = _parse_dur(m.group(2))
    seeds = [float(x) for x in re.findall(r'Evaluated function and gradient in ([0-9.]+) s', text)]
    skipped = 0
    m_res = re.search(r'\[resume\] skipping (\d+) done cutsets, running (\d+)', text)
    if m_res:
        skipped = int(m_res.group(1))
    if not cutsets and not seeds and not skipped:
        return {}
    vals = sorted(cutsets.values())
    return {
        'n_cutsets': len(cutsets),
        'skipped_cutsets': skipped,
        'cutset_min_s': vals[0] if vals else 0,
        'cutset_median_s': vals[len(vals) // 2] if vals else 0,
        'cutset_max_s': vals[-1] if vals else 0,
        'proj_00_s': cutsets.get('proj_00.root'),
        'proj_20_s': cutsets.get('proj_20.root'),
        'proj_40_s': cutsets.get('proj_40.root'),
        'n_minuit_seeds': len(seeds),
        'seed_avg_s': round(sum(seeds) / len(seeds), 3) if seeds else 0.0,
        'seed_total_s': round(sum(seeds), 1),
    }


# ── 4. Reporting & comparison ─────────────────────────────────────────────────

def print_report(report):
    s = report['summary']
    print('\n' + '=' * 76)
    print(f"[RESULT] tag={report['tag']} | rc={s['returncode']} | wall={_fmt_dur(s['wall_s'])} ({s['wall_s']}s)")
    print(f"  CPU total: {_fmt_dur(s['cpu_total_s'])} | avg busy cores: {s['avg_busy_cores']} "
          f"| peak iowait: {s['peak_iowait_pct']}% | max D-state: {s['max_dstate_procs']}")
    print(f"  Peak Tree RSS: {s['peak_tree_rss_gib']:.2f} GiB | Peak Tree Swap: {s['peak_tree_swap_gib']:.2f} GiB "
          f"| Peak Swap I/O: {s['peak_swap_io_mbs']:.1f} MB/s")
    print(f"  Disk Read: {s['total_read_gib']:.2f} GiB | Disk Write: {s['total_write_gib']:.2f} GiB")

    if report['stages']:
        print('\n  Stage Breakdown:')
        print(f"  {'Task':<22} {'Status':<12} {'Wall':>8} {'PeakRSS':>8} {'PeakSwp':>8} {'Cores':>6} {'IOWait':>7} {'Warn':>5}")
        print('  ' + '-' * 80)
        for st in report['stages']:
            print(f"  {st['task']:<22} {st['status']:<12} {_fmt_dur(st['wall_s']):>8} "
                  f"{st['peak_rss_gib']:>7.2f}G {st['peak_swap_gib']:>7.2f}G "
                  f"{st['avg_cores']:>6.2f} {st['peak_iowait_pct']:>6.1f}% {st['warns']:>5}")

    mf = report.get('mass_fit_detail') or {}
    if mf:
        skip_note = f", resumed: skipped {mf['skipped_cutsets']}" if mf.get('skipped_cutsets') else ''
        print(f"\n  mass_fit Detail ({mf['n_cutsets']} cutsets{skip_note}): "
              f"min={_fmt_dur(mf['cutset_min_s'])}, med={_fmt_dur(mf['cutset_median_s'])}, "
              f"max={_fmt_dur(mf['cutset_max_s'])} | "
              f"proj_00={_fmt_dur(mf['proj_00_s']) if mf['proj_00_s'] is not None else '-'}, "
              f"proj_20={_fmt_dur(mf['proj_20_s']) if mf['proj_20_s'] is not None else '-'}, "
              f"proj_40={_fmt_dur(mf['proj_40_s']) if mf['proj_40_s'] is not None else '-'}")
        print(f"  Minuit seed (incl. TF trace): {mf['n_minuit_seeds']} calls, "
              f"avg={mf['seed_avg_s']}s, total={_fmt_dur(mf['seed_total_s'])}")
    print('=' * 76)


def compare_reports(path_a, path_b):
    a = json.loads(Path(path_a).read_text())
    b = json.loads(Path(path_b).read_text())
    sa, sb = a['summary'], b['summary']
    print(f"\nCompare: [A] {a['tag']}  vs  [B] {b['tag']}")
    print('-' * 72)
    resumed_a = [x['task'] for x in a.get('stages', []) if x.get('status') == 'resume:done']
    resumed_b = [x['task'] for x in b.get('stages', []) if x.get('status') == 'resume:done']
    if resumed_a or resumed_b:
        print(f"  [!] WARNING: resumed stages detected (A={resumed_a or 'none'}, B={resumed_b or 'none'}) "
              "— wall time may reflect a partial run!")
    rows = [
        ('Wall time (s)', sa['wall_s'], sb['wall_s']),
        ('CPU total (s)', sa['cpu_total_s'], sb['cpu_total_s']),
        ('Avg busy cores', sa['avg_busy_cores'], sb['avg_busy_cores']),
        ('Peak Tree RSS (GiB)', sa['peak_tree_rss_gib'], sb['peak_tree_rss_gib']),
        ('Peak Tree Swap (GiB)', sa['peak_tree_swap_gib'], sb['peak_tree_swap_gib']),
        ('Peak Swap I/O (MB/s)', sa['peak_swap_io_mbs'], sb['peak_swap_io_mbs']),
        ('Peak IOWait (%)', sa['peak_iowait_pct'], sb['peak_iowait_pct']),
        ('Disk Read (GiB)', sa['total_read_gib'], sb['total_read_gib']),
    ]
    print(f"{'Metric':<24} {'[A]':>12} {'[B]':>12} {'B/A ratio':>12}")
    for label, va, vb in rows:
        ratio = f'{vb / va:.2f}x' if va else '-'
        print(f"{label:<24} {va:>12.2f} {vb:>12.2f} {ratio:>12}")

    st_a = {x['task']: x for x in a.get('stages', [])}
    st_b = {x['task']: x for x in b.get('stages', [])}
    common = [t for t in st_a if t in st_b]
    if common:
        print(f"\n{'Stage':<22} {'Wall A':>10} {'Wall B':>10} {'Speedup':>9} {'RSS A':>8} {'RSS B':>8}")
        for t in common:
            wa, wb = st_a[t]['wall_s'], st_b[t]['wall_s']
            sp = f'{wa / wb:.2f}x' if wb > 0 else '-'
            print(f"{t:<22} {_fmt_dur(wa):>10} {_fmt_dur(wb):>10} {sp:>9} "
                  f"{st_a[t]['peak_rss_gib']:>7.2f}G {st_b[t]['peak_rss_gib']:>7.2f}G")


# ── 5. CLI entrypoint ─────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config', nargs='?', help='YAML config for runner.py (omit when using --compare or --cmd)')
    parser.add_argument('-w', '--workers', type=int, default=12)
    parser.add_argument('--mode', choices=('test', 'cache', 'direct'), default='test',
                        help='runner.py mode (default: test -> safe, writes to _test/ without touching .cache)')
    parser.add_argument('--only', nargs='+',
                        help='Run only these operations (e.g. --only mass_fit); builds a temp YAML automatically')
    parser.add_argument('--tag', default=None, help='Label for output perf report files (perf_reports/<tag>.json)')
    parser.add_argument('--run-tag', default=None,
                        help='Forward --tag NAME to runner.py to snapshot real outputs into cutvar_*/tags/NAME/')
    parser.add_argument('--no-resume', action='store_true',
                        help='Forward --no-resume to runner.py (force fresh run in cache mode)')
    parser.add_argument('--reuse-any-code', action='store_true',
                        help='Forward --reuse-any-code to runner.py in cache mode')
    parser.add_argument('--interval', type=float, default=1.0, help='Sampling interval in seconds')
    parser.add_argument('--out-dir', default=str(REPO_ROOT / 'perf_reports'), help='Directory for JSON/CSV reports')
    parser.add_argument('--compare', nargs=2, metavar=('JSON_A', 'JSON_B'), help='Compare two saved JSON reports')
    parser.add_argument('--cmd', nargs=argparse.REMAINDER, help='Benchmark an arbitrary command after --cmd')
    args = parser.parse_args()

    if args.compare:
        compare_reports(*args.compare)
        return

    if args.run_tag and args.mode == 'test':
        parser.error('--run-tag cannot be used with --mode test (use --mode cache or direct)')

    tag = args.tag or dt.datetime.now().strftime('%Y%m%d_%H%M%S')
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = out_dir / f'{tag}.csv'
    json_path = out_dir / f'{tag}.json'

    audit = preflight_audit()
    tmp_cfg_path = None
    logs_dir = None

    if args.cmd:
        cmd = args.cmd
    else:
        if not args.config:
            parser.error('Provide a config YAML, or use --cmd / --compare')
        cfg_path = Path(args.config).resolve()
        cfg = yaml.safe_load(cfg_path.read_text(encoding='utf-8'))
        main_dir = Path(cfg['outdir']) / f"cutvar_{cfg.get('suffix', '')}"
        logs_dir = (main_dir / '_test' / 'logs') if args.mode == 'test' else (main_dir / 'logs')

        run_cfg_path = cfg_path
        if args.only:
            ops = {k: (k in args.only) for k in cfg.get('operations', {})}
            unknown = set(args.only) - set(ops)
            if unknown:
                raise ValueError(f'Unknown operation(s) in --only: {sorted(unknown)}')
            cfg['operations'] = ops
            tmp = tempfile.NamedTemporaryFile('w', suffix='.yml', prefix='bench_cfg_', delete=False)
            yaml.safe_dump(cfg, tmp, sort_keys=False)
            tmp.close()
            tmp_cfg_path = Path(tmp.name)
            run_cfg_path = tmp_cfg_path
            print(f'[BENCH] Temp config -> {tmp_cfg_path} (only={args.only}, mode={args.mode})', flush=True)

        cmd = [
            sys.executable, str(REPO_ROOT / 'src_charmbulk' / 'runner.py'),
            str(run_cfg_path), '--mode', args.mode, '-w', str(args.workers),
        ]
        if args.reuse_any_code:
            cmd.append('--reuse-any-code')
        if args.no_resume:
            cmd.append('--no-resume')
        if args.run_tag:
            cmd += ['--tag', args.run_tag]

    try:
        summary, samples = run_and_monitor(cmd, cwd=REPO_ROOT, interval=args.interval, csv_path=csv_path)
    finally:
        if tmp_cfg_path:
            tmp_cfg_path.unlink(missing_ok=True)

    stages = parse_runner_stages(logs_dir / 'runner.log', summary['start_ts'], samples) if logs_dir else []
    mf_detail = parse_mass_fit_log(logs_dir / 'mass_fit.log') if logs_dir else {}

    report = {
        'tag': tag,
        'cmd': cmd,
        'audit': audit,
        'summary': summary,
        'stages': stages,
        'mass_fit_detail': mf_detail,
        'timeline_csv': str(csv_path),
    }
    json_path.write_text(json.dumps(report, indent=2), encoding='utf-8')
    print_report(report)
    print(f'Saved report: {json_path}\nSaved timeline: {csv_path}')


if __name__ == '__main__':
    main()