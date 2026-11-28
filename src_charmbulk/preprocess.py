"""Per-file isolated preprocessing, pT splitting, pre-selection, and sharded merging."""
from pathlib import Path
from shutil import copyfile, rmtree
import argparse
import multiprocessing as mp
import os
import sys

from alive_progress import alive_bar
import yaml

from utils_common import run_directory
from utils_list import list_files
from utils_log import elapsed, logger
from utils_prep import MAX_MERGE_WORKERS, merge_groups, process_file_job

HEAVY_FILE_BYTES = 200 << 20   # >= 200 MiB: heavy DATA files (strict per-file OS reclamation)
HEAVY_MAX_WORKERS = 8          # Max concurrent heavy workers (verified ~9.1 GiB tree peak, 0 swap)
HEAVY_TASKS_PER_CHILD = 1      # Recycle heavy workers after every file (~2-3s total cost)
LIGHT_TASKS_PER_CHILD = 32     # Recycle light workers every N small files to amortize ROOT import

def _collect_jobs(config, output_dir):
    """Build worker arguments and input file manifest from config."""
    task_args, manifest = [], []
    for input_index, input_cfg in enumerate(config['preprocess']['inputs']):
        files = list_files(input_cfg['files'], suffix='.root')
        manifest.extend(files)
        for file_index, filename in enumerate(files):
            job_name = f'AnalysisResults_{input_index}_{file_index}'
            task_args.append((config, input_cfg, filename, job_name, output_dir))
    # Longest-processing-time first: start large DATA files immediately to avoid idle workers
    task_args.sort(key=lambda x: os.path.getsize(x[2]), reverse=True)
    return task_args, manifest


def preprocess(config_path, workers=None, keep_jobs=False):
    """Run per-file preprocessing in isolated processes and merge outputs by group."""
    if workers is None:
        workers = max(1, (os.cpu_count() or 1) // 2)
    merge_workers = max(1, min(workers, MAX_MERGE_WORKERS))

    with open(config_path, 'r', encoding='utf-8') as cfg:
        config = yaml.safe_load(cfg)

    output_dir = run_directory(config) / 'preprocess'
    output_dir.mkdir(parents=True, exist_ok=True)

    # Step 1: Isolate each input file in a fresh spawned process for OS memory reclamation
    task_args, manifest = _collect_jobs(config, output_dir)
    heavy_jobs = [job for job in task_args if os.path.getsize(job[2]) >= HEAVY_FILE_BYTES]
    light_jobs = [job for job in task_args if os.path.getsize(job[2]) < HEAVY_FILE_BYTES]
    heavy_workers = max(1, min(workers, HEAVY_MAX_WORKERS))
    logger.info(
        'Starting preprocess: %d file jobs (%d heavy @ w=%d, %d light @ w=%d, merge_workers=%d)',
        len(task_args), len(heavy_jobs), heavy_workers, len(light_jobs), workers, merge_workers,
    )
    produced_bins = {}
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
                for file_bins in pool.imap_unordered(process_file_job, jobs, chunksize=1):
                    produced_bins.update(file_bins)
                    done += 1
                    bar()
                    if not sys.stdout.isatty():
                        print(f'[STATUS] extract({tag}) {done}/{len(task_args)}', flush=True)

    # Step 2: Group produced job files by <output>/<folder>/<DATA|MC> and run sharded tree merge
    groups = {}
    for path in sorted(produced_bins):
        groups.setdefault(path.parent.parent, []).append((path, produced_bins[path]))
    if not sys.stdout.isatty():
        print(f'[STATUS] merging {len(groups)} groups', flush=True)
    merge_groups(groups, merge_workers=merge_workers)

    # Remove intermediate per-file jobs/ after successful merge to save disk and inodes
    if not keep_jobs:
        for prep_dir in groups:
            rmtree(prep_dir / 'jobs', ignore_errors=True)

    # Step 3: Record provenance manifests
    (output_dir / 'inputs.txt').write_text('\n'.join(manifest) + '\n', encoding='utf-8')
    saved_config = output_dir / 'config.yaml'
    if Path(config_path).resolve() != saved_config.resolve():
        copyfile(config_path, saved_config)

    logger.info('Preprocessed %d file jobs into %d merged groups in %s', len(task_args), len(groups), elapsed())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config', help='Path to YAML config file')
    parser.add_argument('-w', '--workers', type=int, help='Number of preprocessing worker processes')
    parser.add_argument('--keep-jobs', action='store_true', help='Keep intermediate per-file jobs/ dirs')
    args = parser.parse_args()
    preprocess(args.config, workers=args.workers, keep_jobs=args.keep_jobs)
