"""runner.py — declarative DAG + content-addressed cache.

Turns ``utils_tasks.TASK_GROUPS`` into a DAG, hashes each task (code + config
slice + input files) and runs only the tasks whose hash is not already cached.

Storage layout:
  <outdir>/.cache/<task>/<hash>/    immutable per-task outputs
  <outdir>/.cache/hashes.json       (size, mtime) -> content hash cache

A task runs with ``DSH_RUN_ROOT`` pointing at its cache dir; upstream outputs
are symlinked in, so scripts keep using ``run_directory(config)``.

``workers`` parallelises the per-cutset loop of cutset-expanded tasks. Each
task is wrapped in a try/except: on failure its partial output is removed and
its hash is not recorded, so the next run re-runs it (resume).
"""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from datetime import datetime, timezone
from graphlib import TopologicalSorter
from pathlib import Path

from utils_common import REPO, open_yaml
from utils_runner import pick, task_fingerprint
from utils_tasks import TASK_GROUPS, TASKS_BASE


def config_id(config):
    """Short content hash identifying this config (used as the run id)."""
    return hashlib.blake2b(json.dumps(config, sort_keys=True, default=str).encode()).hexdigest()[:12]


# ── cache (content-addressed store) ───────────────────────────────────────────
class Cache:
    """Content-addressed store: one immutable dir per (task, hash)."""

    MARKER = '_meta.json'

    def __init__(self, config):
        self.root = Path(config['outdir']) / '.cache'
        self.root.mkdir(parents=True, exist_ok=True)
        self.path = self.root / 'hashes.json'
        self.hashes = json.loads(self.path.read_text()) if self.path.exists() else {}

    def dir(self, task_name, hash_):
        return self.root / task_name / hash_

    def hit(self, task_name, hash_, outputs):
        """Cache hit requires both the completion marker and all declared outputs."""
        d = self.dir(task_name, hash_)
        if not (d / self.MARKER).is_file():
            return False
        return all((d / o).exists() for o in outputs)

    def prepare(self, task_name, hash_):
        """Create a clean output dir, removing any partial or forced-rerun leftovers."""
        d = self.dir(task_name, hash_)
        if d.exists():
            shutil.rmtree(d)
        d.mkdir(parents=True, exist_ok=True)
        return d

    def commit(self, task_name, hash_, outputs, meta=None):
        """Verify declared outputs exist and atomically write the completion marker."""
        d = self.dir(task_name, hash_)
        missing = [o for o in outputs if not (d / o).exists()]
        if missing:
            raise FileNotFoundError(
                f"Task '{task_name}' finished without expected outputs: {missing}"
            )
        payload = {
            'task': task_name,
            'hash': hash_,
            'created_utc': datetime.now(timezone.utc).isoformat(timespec='seconds'),
            **(meta or {}),
        }
        tmp = d / f'{self.MARKER}.tmp'
        tmp.write_text(json.dumps(payload, indent=2, default=str))
        tmp.replace(d / self.MARKER)

    def save(self):
        """Atomically persist the file-hash lookup table."""
        tmp = self.path.with_suffix('.json.tmp')
        tmp.write_text(json.dumps(self.hashes, indent=2, sort_keys=True))
        tmp.replace(self.path)


# ── DAG order ─────────────────────────────────────────────────────────────────
def topo_order(tasks, done=()):
    """Return tasks ordered so every dependency runs before its dependents.

    ``done`` names tasks that already finished in an earlier phase; their
    dependency edges are skipped so they do not block the remaining tasks.
    """
    finished = set(done)
    tasks_by_name = {task.name: task for task in tasks}

    sorter = TopologicalSorter()
    for task in tasks:
        remaining_dependencies = [dep for dep in task.deps if dep not in finished]
        sorter.add(task.name, *remaining_dependencies)

    return [tasks_by_name[name] for name in sorter.static_order() if name in tasks_by_name]


# ── sandbox + invoke ──────────────────────────────────────────────────────────
def link_inputs(sandbox, task, tasks_by_name, manifest, cache):
    """Symlink all upstream outputs into the task sandbox."""
    for dep in task.deps:
        dep_hash = manifest.get(dep)
        if dep_hash is None:
            continue
        src_base = cache.dir(dep, dep_hash)
        for out in tasks_by_name[dep].outputs:
            src = src_base / out
            if not src.exists():
                continue
            dst = sandbox / out
            dst.parent.mkdir(parents=True, exist_ok=True)
            if src.is_dir():
                for f in src.rglob('*'):
                    if f.is_file():
                        rel = f.relative_to(src)
                        (dst / rel).parent.mkdir(parents=True, exist_ok=True)
                        os.symlink(f.resolve(), dst / rel)
            else:
                os.symlink(src.resolve(), dst)


def cutset_ids(d):
    """Extract cutset identifiers generated by make_yaml."""
    m = d / 'cutsets' / 'files.txt'
    if m.is_file():
        return [
            line.strip().removeprefix('cutset_').removesuffix('.yml')
            for line in m.read_text().splitlines()
            if line.strip()
        ]
    return sorted(f.stem.removeprefix('cutset_') for f in (d / 'cutsets').glob('cutset_*.yml'))


def invoke(task, config_path, sandbox, ids, workers, env, log):
    """Build and run the script command (script-specific wiring)."""
    script = task.script_path

    def run_cmd(cmd):
        subprocess.run(cmd, check=True, cwd=REPO, env=env, stdout=log, stderr=subprocess.STDOUT)

    if task.expand == 'cutset':
        cmds = []
        for cid in ids:
            cmd = [sys.executable, str(script), str(config_path)]
            inputs = [sandbox / p.format(cutset=cid) for p in task.inputs]
            if task.script == 'proj_thn.py':
                cmd += ['-cc', str(inputs[0])]
            else:
                cmd += [str(inputs[0])]          # positional projection per cutset
            cmd += list(task.args)
            cmds.append(cmd)
        if workers > 1:
            with ThreadPoolExecutor(max_workers=workers) as ex:
                list(ex.map(run_cmd, cmds))
        else:
            for cmd in cmds:
                run_cmd(cmd)
    else:
        cmd = [sys.executable, str(script), str(config_path)]
        if task.script in ('efficiencies.py', 'mass_fit.py'):
            cmd += [str(sandbox / task.inputs[0])]
        cmd += list(task.args)
        run_cmd(cmd)


# ── run one task ──────────────────────────────────────────────────────────────
def run_task(task, config, config_path, cache, manifest, tasks_by_name, ids, force, workers, logs_dir):
    """Execute a single task with caching, sandboxing, and failure cleanup."""
    try:
        task_hash = task_fingerprint(task, config, tasks_by_name, manifest, cache)
    except (RuntimeError, FileNotFoundError) as error:
        print(f'[skip] {task.name}: {error}', flush=True)
        return

    if not force and cache.hit(task.name, task_hash, task.outputs):
        manifest[task.name] = task_hash
        print(f'[skip] {task.name}', flush=True)
        return

    out = cache.prepare(task.name, task_hash)
    link_inputs(out, task, tasks_by_name, manifest, cache)
    env = {**os.environ, 'DSH_RUN_ROOT': str(out)}

    log_path = logs_dir / f'{task.name}.log'
    with log_path.open('w') as log:
        try:
            invoke(task, config_path, out, ids, workers, env, log)
            cache.commit(
                task.name,
                task_hash,
                task.outputs,
                meta={'config': pick(config, task.config_keys)},
            )
            log.write(f'[done] {task.name}\n')
        except BaseException as error:
            shutil.rmtree(out, ignore_errors=True)   # drop partial output -> re-run next time
            if isinstance(error, (KeyboardInterrupt, SystemExit)):
                raise
            log.write(f'[fail] {task.name}: {error}\n')
            print(f'[fail] {task.name}: {error}', flush=True)
            return

    manifest[task.name] = task_hash
    print(f'[done] {task.name}', flush=True)


def link_results(view, manifest, cache, tasks):
    """Symlink every task's declared outputs into the run view."""
    for task_name, task in tasks.items():
        task_hash = manifest.get(task_name)
        if not task_hash:
            continue
        src_base = cache.dir(task_name, task_hash)
        for out in task.outputs:
            src = src_base / out
            if not src.exists():
                continue
            dst = view / out
            dst.parent.mkdir(parents=True, exist_ok=True)
            if dst.is_symlink() or dst.is_file():
                dst.unlink()          # replace a stale link from an earlier run
            elif dst.is_dir():
                continue              # unexpected real dir at an output path
            dst.symlink_to(src, target_is_directory=src.is_dir())


# ── main ──────────────────────────────────────────────────────────────────────
def run(config_path, workers=1, force=False):
    config = open_yaml(config_path)
    cache = Cache(config)
    manifest = {}

    run_id = config_id(config)
    runs_dir = Path(config['outdir']) / '.cache' / 'runs' / f'rid_{run_id}'
    logs_dir = runs_dir / 'logs'
    logs_dir.mkdir(parents=True, exist_ok=True)

    # select workflow group (single group for now)
    group = config.get('groups', 'charmbulk')
    if group not in TASK_GROUPS:
        raise ValueError(f"Unknown groups: {group} (choose from {sorted(TASK_GROUPS)})")
    workflow = list(TASK_GROUPS[group])

    # drop tasks whose condition is false, and prune deps pointing at them
    original = list(workflow)
    workflow = [t for t in original if t.condition is None or t.condition(config)]
    dropped = {t.name for t in original} - {t.name for t in workflow}
    workflow = [replace(t, deps=tuple(d for d in t.deps if d not in dropped)) for t in workflow]

    tasks = {task.name: task for task in TASKS_BASE + workflow}

    # gate each task by its operation flag (default: enabled)
    ops = config.get('operations', {})
    enabled = {task.name: ops.get(task.operation, True) for task in tasks.values()}

    try:
        # Phase 1: base tasks (preprocess, make_yaml) so the cutset list exists
        for t in topo_order([tasks[n] for n in ('preprocess', 'make_yaml')]):
            if enabled.get(t.name, True):
                run_task(t, config, config_path, cache, manifest, tasks, [], force, workers, logs_dir)

        # Phase 2: workflow tasks (cutset-expanded tasks loop over the cutset list)
        if 'make_yaml' not in manifest:
            raise RuntimeError(
                'make_yaml did not produce cutsets (disabled or failed); cannot run the workflow'
            )
        ids = cutset_ids(cache.dir('make_yaml', manifest['make_yaml']))
        for t in topo_order(workflow, done={'preprocess', 'make_yaml'}):
            if enabled.get(t.name, True):
                run_task(t, config, config_path, cache, manifest, tasks, ids, force, workers, logs_dir)
    finally:
        cache.save()

    (runs_dir / 'config.yml').write_text(json.dumps(config, indent=2))
    manifest_path = runs_dir / 'manifest.json'
    tmp = manifest_path.with_suffix('.json.tmp')
    tmp.write_text(json.dumps(manifest, indent=2))
    tmp.replace(manifest_path)

    link_results(runs_dir, manifest, cache, tasks)

    runs_root = Path(config['outdir']) / '.cache' / 'runs'
    latest = runs_root / 'latest'
    if latest.is_symlink() or latest.exists():
        latest.unlink()
    latest.symlink_to(f'rid_{run_id}', target_is_directory=True)

    # cutvar_<suffix> is the "current results" view -> symlink to this run
    run_view = Path(config['outdir']) / f"cutvar_{config.get('suffix', '')}"
    if run_view.is_symlink() or run_view.is_file():
        run_view.unlink()
    elif run_view.is_dir():
        shutil.rmtree(run_view)
    run_view.symlink_to(Path('.cache') / 'runs' / f'rid_{run_id}', target_is_directory=True)

    print(f'run -> {runs_dir}', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config')
    parser.add_argument('-w', '--workers', type=int, default=1)
    parser.add_argument(
        '--force',
        action='store_true',
        help='Force re-run enabled tasks, ignoring cached results',
    )
    args = parser.parse_args()
    run(args.config, workers=args.workers, force=args.force)