"""Per-file isolated preprocessing, pT splitting, pre-selection, and sharded merging."""
from pathlib import Path
from shutil import copyfile, rmtree
import argparse
import multiprocessing as mp
import os
import sys

from alive_progress import alive_bar
import yaml

from utils_common import open_yaml, preprocess_dir, save_yaml
from utils_data_model import get_sparse_spec
from utils_list import list_files
from utils_log import elapsed, logger
from utils_prep import MAX_MERGE_WORKERS, merge_groups, process_file_job

HEAVY_FILE_BYTES = 200 << 20   # >= 200 MiB: heavy DATA files (strict per-file OS reclamation)
HEAVY_MAX_WORKERS = 8          # Max concurrent heavy workers (verified ~9.1 GiB tree peak, 0 swap)
HEAVY_TASKS_PER_CHILD = 1      # Recycle heavy workers after every file (~2-3s total cost)
LIGHT_TASKS_PER_CHILD = 32     # Recycle light workers every N small files to amortize ROOT import


def _sparse_target(name, particle):
    """Map a configured sparse name to its preprocess target directory name."""
    return 'bulk' if name == 'Bulk' else get_sparse_spec(name, particle).datatype.lower()


def _config_targets(config):
    """Return ordered unique target names declared in ``preprocess.inputs``."""
    particle = config.get('Dmeson', 'Dzero')
    inputs = (config.get('preprocess') or {}).get('inputs') or []
    return list(dict.fromkeys(
        _sparse_target(name, particle)
        for input_cfg in inputs
        for name in input_cfg['sparses']
    ))


def _collect_jobs(config, staging_dir):
    """Build worker arguments and per-target input manifests from ``preprocess.inputs``."""
    inputs = (config.get('preprocess') or {}).get('inputs') or []
    if not inputs:
        raise ValueError("Config 'preprocess.inputs' is empty; nothing to preprocess")

    particle = config.get('Dmeson', 'Dzero')
    task_args, target_inputs = [], {}
    for input_index, input_cfg in enumerate(inputs):
        files = list_files(input_cfg['files'], suffix='.root')
        targets = list(dict.fromkeys(_sparse_target(name, particle) for name in input_cfg['sparses']))
        for target in targets:
            target_inputs.setdefault(target, []).extend(files)
        for file_index, filename in enumerate(files):
            job_name = f'AnalysisResults_{input_index}_{file_index}'
            task_args.append((config, input_cfg, filename, job_name, staging_dir))
    if not task_args:
        raise ValueError("No input ROOT files resolved from 'preprocess.inputs'")
    # Longest-processing-time first: start large DATA files immediately to avoid idle workers
    task_args.sort(key=lambda x: os.path.getsize(x[2]), reverse=True)
    return task_args, target_inputs


def _count_file_bins(path):
    """Fallback bin counter for kept jobs/ when ``_bins.yaml`` is absent."""
    import ROOT

    total = 0
    with ROOT.TFile.Open(str(path), 'READ') as f:
        if not f or f.IsZombie():
            raise OSError(f'Cannot open job ROOT file: {path}')
        stack = [f]
        while stack:
            cur = stack.pop()
            for key in cur.GetListOfKeys():
                obj = key.ReadObj()
                if isinstance(obj, ROOT.TDirectory):
                    stack.append(obj)
                elif isinstance(obj, ROOT.THnBase):
                    total += int(obj.GetNbins())
    return total


def _load_target_groups(target_dir, require_marker=False):
    """Return ``{prep_dir: [(job_path, nbins), ...]}`` for one target directory."""
    bins_file = target_dir / '_bins.yaml'
    if bins_file.is_file():
        rel_bins = open_yaml(bins_file) or {}
        groups = {}
        for rel, nbins in sorted(rel_bins.items()):
            job_path = target_dir / rel
            if not job_path.is_file():
                raise FileNotFoundError(f'Missing job file listed in {bins_file}: {job_path}')
            groups.setdefault(job_path.parent.parent, []).append((job_path, int(nbins)))
        return groups

    if require_marker:
        raise RuntimeError(
            f'Incomplete extract in {target_dir} (missing _bins.yaml); rerun preprocess without --merge-only'
        )

    groups = {}
    for job_path in sorted(target_dir.rglob('jobs/*.root')):
        groups.setdefault(job_path.parent.parent, []).append((job_path, _count_file_bins(job_path)))
    return groups


def _promote_target(tmp_target, final_target):
    """Replace ``final_target`` with ``tmp_target``, restoring the old dir on rename failure."""
    backup = None
    if final_target.exists():
        backup = final_target.with_name(f'.old_{final_target.name}_{os.getpid()}')
        rmtree(backup, ignore_errors=True)
        final_target.rename(backup)
    try:
        tmp_target.rename(final_target)
    except BaseException:
        if backup is not None and backup.exists() and not final_target.exists():
            backup.rename(final_target)
        raise
    if backup is not None:
        rmtree(backup, ignore_errors=True)


def _update_cross_meta(output_dir):
    """Cross-check shared keys (except ``ScoreBkg``) across all promoted targets."""
    all_metas = {
        meta_file.parent.name: (open_yaml(meta_file) or {})
        for meta_file in sorted(output_dir.glob('*/meta.yaml'))
        if not meta_file.parent.name.startswith('.')
    }
    mismatches = {}
    shared_keys = sorted({k for m in all_metas.values() for k in m if k != 'ScoreBkg'})
    for key in shared_keys:
        present = {name: m[key] for name, m in all_metas.items() if key in m}
        if len(present) < 2:
            continue
        first = next(iter(present.values()))
        if any(val != first for val in present.values()):
            mismatches[key] = present
            logger.warning('Preprocess selection mismatch on %r: %s', key, present)
    summary = {'status': 'unmatched', **mismatches} if mismatches else {'status': 'matched'}
    save_yaml(output_dir / '_meta_preprocess.yaml', summary)


def _merge_targets(target_entries, output_dir, merge_workers, keep_jobs):
    """Merge each ``(target, work_dir, groups)`` independently, promoting succeeded targets."""
    failed = []
    merged_groups = 0
    for target, work_dir, groups in target_entries:
        if not sys.stdout.isatty():
            print(f'[STATUS] merging {target} ({len(groups)} groups)', flush=True)
        try:
            merge_groups(groups, merge_workers=merge_workers)
        except RuntimeError as err:
            logger.error('Merge failed for target %r (staging preserved at %s): %s', target, work_dir, err)
            failed.append(target)
            continue

        if not keep_jobs:
            for prep_dir in groups:
                rmtree(prep_dir / 'jobs', ignore_errors=True)
            (work_dir / '_bins.yaml').unlink(missing_ok=True)

        final_dir = output_dir / target
        if work_dir != final_dir:
            _promote_target(work_dir, final_dir)
        merged_groups += len(groups)

    tmp_root = output_dir / '.tmp'
    if tmp_root.is_dir() and not any(tmp_root.iterdir()):
        tmp_root.rmdir()

    _update_cross_meta(output_dir)
    if failed:
        raise RuntimeError(
            f'Merge failed for target(s) {", ".join(failed)}; rerun with --merge-only to resume'
        )
    return merged_groups


def preprocess(config_path, workers=None, keep_jobs=False, merge_only=False):
    """Run per-file preprocessing in isolated processes and merge outputs by target."""
    if workers is None:
        workers = max(1, (os.cpu_count() or 1) // 2)
    merge_workers = max(1, min(workers, MAX_MERGE_WORKERS))

    with open(config_path, 'r', encoding='utf-8') as cfg:
        config = yaml.safe_load(cfg)

    output_dir = preprocess_dir(config)
    output_dir.mkdir(parents=True, exist_ok=True)
    tmp_root = output_dir / '.tmp'

    if merge_only:
        pending = sorted(d for d in tmp_root.iterdir() if d.is_dir()) if tmp_root.is_dir() else []
        if pending:
            # Priority 1: resume unfinished staged targets in .tmp/ without touching promoted targets
            entries = [(d.name, d, _load_target_groups(d, require_marker=True)) for d in pending]
        else:
            # Priority 2: re-merge already-promoted targets that kept jobs/ (--keep-jobs)
            candidates = _config_targets(config) or sorted(
                d.name for d in output_dir.iterdir() if d.is_dir() and not d.name.startswith('.')
            )
            entries = []
            for target in candidates:
                final_dir = output_dir / target
                if not final_dir.is_dir():
                    continue
                groups = _load_target_groups(final_dir, require_marker=False)
                if groups:
                    entries.append((target, final_dir, groups))
            if not entries:
                raise FileNotFoundError(f'No pending .tmp targets or kept jobs/ found under {output_dir}')

        logger.info('Merge-only (%s): targets=%s (merge_workers=%d)',
                    output_dir, [t for t, _, _ in entries], merge_workers)
        merged = _merge_targets(entries, output_dir, merge_workers=merge_workers, keep_jobs=keep_jobs)
        logger.info('Merged %d groups across %d target(s) in %s', merged, len(entries), elapsed())
        return

    task_args, target_inputs = _collect_jobs(config, tmp_root)
    for target in target_inputs:
        rmtree(tmp_root / target, ignore_errors=True)

    # Step 1: Isolate each input file in a fresh spawned process into .tmp/<target>/
    heavy_jobs = [job for job in task_args if os.path.getsize(job[2]) >= HEAVY_FILE_BYTES]
    light_jobs = [job for job in task_args if os.path.getsize(job[2]) < HEAVY_FILE_BYTES]
    heavy_workers = max(1, min(workers, HEAVY_MAX_WORKERS))
    logger.info(
        'Starting preprocess (-> %s): %d file jobs (%d heavy @ w=%d, %d light @ w=%d, merge_workers=%d)',
        output_dir, len(task_args), len(heavy_jobs), heavy_workers, len(light_jobs), workers, merge_workers,
    )
    produced_bins = {}
    target_meta = {}
    ctx = mp.get_context('spawn')
    done = 0
    with alive_bar(len(task_args), title='extract', receipt=False, disable=not sys.stdout.isatty()) as bar:
        for tag, jobs, pool_workers, max_tasks in (
            ('heavy', heavy_jobs, heavy_workers, HEAVY_TASKS_PER_CHILD),
            ('light', light_jobs, workers, LIGHT_TASKS_PER_CHILD),
        ):
            if not jobs:
                continue
            with ctx.Pool(processes=pool_workers, maxtasksperchild=max_tasks) as pool:
                for file_bins, file_meta in pool.imap_unordered(process_file_job, jobs, chunksize=1):
                    produced_bins.update(file_bins)
                    for target, meta in file_meta.items():
                        target_meta.setdefault(target, {}).update(meta)
                    done += 1
                    bar()
                    if not sys.stdout.isatty():
                        print(f'[STATUS] extract({tag}) {done}/{len(task_args)}', flush=True)

    # Record per-target metadata, provenance, and extract-complete marker (_bins.yaml last) in .tmp/<target>/
    entries = []
    cfg_src = Path(config_path).resolve()
    for target in target_inputs:
        if target not in target_meta:
            continue
        tmp_target = tmp_root / target
        rel_bins = {
            path.relative_to(tmp_target).as_posix(): int(nbins)
            for path, nbins in sorted(produced_bins.items())
            if path.is_relative_to(tmp_target)
        }
        save_yaml(tmp_target / 'meta.yaml', target_meta[target])
        (tmp_target / 'inputs.txt').write_text('\n'.join(target_inputs[target]) + '\n', encoding='utf-8')
        cfg_dst = tmp_target / 'config.yaml'
        if cfg_src != cfg_dst.resolve():
            copyfile(config_path, cfg_dst)
        save_yaml(tmp_target / '_bins.yaml', rel_bins, default_flow_style=False)
        entries.append((target, tmp_target, _load_target_groups(tmp_target, require_marker=True)))

    # Step 2: Merge each target independently and promote succeeded targets from .tmp/<target>/ -> <target>/
    merged = _merge_targets(entries, output_dir, merge_workers=merge_workers, keep_jobs=keep_jobs)
    logger.info('Preprocessed %d file jobs into %d merged groups in %s', len(task_args), merged, elapsed())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config', help='Path to YAML config file')
    parser.add_argument('-w', '--workers', type=int, help='Number of preprocessing worker processes')
    parser.add_argument('--keep-jobs', action='store_true', help='Keep intermediate per-file jobs/ dirs')
    parser.add_argument('--merge-only', action='store_true', help='Resume failed .tmp merges or re-merge kept jobs/')
    args = parser.parse_args()
    preprocess(args.config, workers=args.workers, keep_jobs=args.keep_jobs, merge_only=args.merge_only)
