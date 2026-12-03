"""runner.py — workflow orchestrator built on Fingerprinter, CacheStore, and TaskExecutor.

Modes (apply to tasks with operations.<op> == true; false always reuses main_dir):
  direct (default)  Always run, commit to .cache, and update symlinks in main_dir.
  cache             Lookup .cache/<task>/<data>/<code_hash>/; hit -> link, miss -> run.
                    Add --reuse-any-code to match data_hash with the latest code_hash.
                    Per-cutset resume skips cutsets recorded in _cutset_done.json
                    (disable with --no-resume).
  test              Read inputs from main_dir, write outputs to main_dir/_test/
                    without touching .cache or main_dir symlinks.

Tags: --tag NAME copies real result files (excluding preprocess/ and projs/) into
main_dir/tags/NAME/ (add --tag-only to tag main_dir directly without running).
"""
import argparse
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import replace
from pathlib import Path

import yaml
from alive_progress import alive_bar

from utils_common import REPO, open_yaml, preprocess_dir
from utils_log import elapsed, logger, read_tail, set_log_file, strip_ansi
from utils_runner import CHECKPOINT, CacheStore, Fingerprinter, MARKER, save_json
from utils_tasks import TASK_GROUPS, TASKS_BASE

_ECHO_LOCK = threading.Lock()
_TIMESTAMP_RE = re.compile(r'^\s*\d{4}-\d{2}-\d{2}[ T]\d{2}:\d{2}:\d{2}(?:\.\d+)?\s*')

TAG_SKIP = frozenset({'tags', '_test', 'preprocess', 'projs'})


def _echo_line(clean, seen_warns=None):
    """Echo one captured subprocess line, deduplicating warnings per task.

    ``| WARNING |`` lines are deduplicated on the text left after stripping the
    leading timestamp; ``Traceback`` and ``Error in <`` lines always echo. Pass
    ``seen_warns=None`` to disable deduplication for standalone calls.
    """
    body = _TIMESTAMP_RE.sub('', clean)
    with _ECHO_LOCK:
        if '| WARNING |' in clean:
            if seen_warns is not None:
                if body in seen_warns:
                    return
                seen_warns.add(body)
        elif not (clean.lstrip().startswith('Traceback') or 'Error in <' in clean):
            return
        print(clean.rstrip('\r\n'), flush=True)


def _repro_test_cmd(config_path, task_name, workers):
    """Build a copy-pasteable safe single-task test command via runner.py."""
    cmd = [
        sys.executable,
        str(Path(__file__).resolve()),
        str(config_path),
        '--mode', 'test',
        '--only', task_name,
    ]
    if workers > 1:
        cmd += ['-w', str(workers)]
    return shlex.join(cmd)


# ── Block 3: TaskExecutor (Sandbox Wiring, Subprocess & Parallelism) ──────────
class TaskExecutor:
    """Link upstream inputs into a sandbox and execute a task (with cutset parallelism)."""

    def __init__(self, config_path, logs_dir, workers=1):
        self.config_path = str(config_path)
        self.logs_dir = Path(logs_dir)
        self.workers = workers
        self.logs_dir.mkdir(parents=True, exist_ok=True)

    def link_inputs(self, sandbox, task, tasks_by_name, main_dir, skip_existing=False):
        """Symlink upstream outputs from main_dir into sandbox; return created symlink paths."""
        created = []
        for dep in task.deps:
            for out in tasks_by_name[dep].outputs:
                src = main_dir / out
                if not src.exists():
                    continue
                dst = sandbox / out
                dst.parent.mkdir(parents=True, exist_ok=True)
                if src.is_dir():
                    for f in src.rglob('*'):
                        if not f.is_file():
                            continue
                        target = dst / f.relative_to(src)
                        if skip_existing and (target.exists() or target.is_symlink()):
                            continue
                        target.parent.mkdir(parents=True, exist_ok=True)
                        if target.is_symlink() or target.is_file():
                            target.unlink()
                        os.symlink(f.resolve(), target)
                        created.append(target)
                else:
                    if skip_existing and (dst.exists() or dst.is_symlink()):
                        continue
                    if dst.is_symlink() or dst.is_file():
                        dst.unlink()
                    os.symlink(src.resolve(), dst)
                    created.append(dst)
        return created

    def execute(self, task, sandbox, cutset_source_dir, checkpoint=False, resume=False):
        """Run a task (in sandbox if provided, or directly for non-CAS tasks) with logs captured."""
        env = {k: v for k, v in os.environ.items() if k != 'CAS_RUNNER_ROOT'}
        env['PYTHONUNBUFFERED'] = '1'
        if sandbox is not None:
            env['CAS_RUNNER_ROOT'] = str(sandbox)
        log_path = self.logs_dir / f'{task.name}.log'
        t0 = time.monotonic()  # timer for this task
        seen_warns = set()  # shared by every cutset of this task, so one warning echoes once
        with log_path.open('w', encoding='utf-8', buffering=1) as log_file:
            if task.expand == 'cutset':
                warns, executed_cmds = self._run_cutsets(
                    task, sandbox, cutset_source_dir, env, log_file, log_path,
                    checkpoint=checkpoint, resume=resume, seen_warns=seen_warns,
                )
            else:
                cmd = [sys.executable, str(task.script_path), self.config_path]
                if task.script in ('efficiencies.py', 'mass_fit.py'):
                    cmd += [str(sandbox / task.inputs[0])]

                # parallelize task internally for preprocess.py, make_mean_pt_bins.py, and pre_fit
                if task.expand == 'inner' and self.workers > 1:
                    cmd += ['-w', str(self.workers)]
                cmd += list(task.args)
                cmd_str = shlex.join(cmd)
                executed_cmds = [cmd_str]
                log_file.write(f'[cmd] {cmd_str}\n')
                logger.info('  [cmd] %s', cmd_str)
                if task.cached:
                    logger.info('  [repro:test] %s', _repro_test_cmd(self.config_path, task.name, self.workers))
                try:
                    with alive_bar(title=task.name, receipt=False, disable=not sys.stdout.isatty()) as bar:
                        def _on_status(msg):
                            bar.text(msg)
                            bar()
                        warns = self._run_cmd(cmd, env, log_file, on_status=_on_status, seen_warns=seen_warns)
                except Exception:
                    log_file.flush()
                    logger.error('[FAIL] %s (log: %s)\n%s', task.name, log_path, read_tail(log_path).rstrip())
                    raise
        return elapsed(t0), warns, executed_cmds

    @staticmethod
    def _run_cmd(cmd, env, log_file, on_status=None, seen_warns=None) -> int:
        """Stream one subprocess: route [STATUS] to progress bar and clean text to log."""
        warns = 0
        last_status_log = 0.0
        last_phase = ''
        seen_warns = set() if seen_warns is None else seen_warns
        proc = subprocess.Popen(
            cmd, cwd=REPO, env=env,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            text=True, encoding='utf-8', errors='replace', bufsize=1,
        )
        for line in proc.stdout:
            if line.startswith('[STATUS]'):
                msg = line.removeprefix('[STATUS]').strip()
                if on_status:
                    on_status(msg)
                # Periodically snapshot status into log (every 10s or on phase change) without flooding
                phase = msg.split(' ', 1)[0]
                now = time.monotonic()
                if phase != last_phase or (now - last_status_log) >= 10.0:
                    log_file.write(f'[STATUS] {msg}\n')
                    last_phase, last_status_log = phase, now
            else:
                clean = strip_ansi(line) # maybe not, but safer to log clean text
                if '| WARNING |' in clean:
                    warns += 1
                log_file.write(clean)
                _echo_line(clean, seen_warns)
        if proc.wait() != 0:
            raise subprocess.CalledProcessError(proc.returncode, cmd)
        return warns

    def _run_cutsets(self, task, sandbox, cutset_source_dir, env, log_file, log_path, checkpoint=False, resume=False,
                     seen_warns=None) -> int:
        ids = self._cutset_ids(cutset_source_dir)
        if not ids:
            raise RuntimeError(f"Task '{task.name}' requires cutsets from make_yaml")

        checkpoint_path = sandbox / CHECKPOINT
        done = (set(json.loads(checkpoint_path.read_text(encoding='utf-8')))
                if resume and checkpoint_path.is_file() else set())

        cmds = []
        for cid in ids:
            if cid in done:
                continue
            cmd = [sys.executable, str(task.script_path), self.config_path]
            first_input = sandbox / task.inputs[0].format(cutset=cid)
            cmd += (['-cc', str(first_input)] if task.script == 'proj_thn.py' else [str(first_input)])
            cmd += list(task.args)
            cmds.append((cid, cmd))

        if not cmds:
            log_file.write(f'[resume] all {len(ids)} cutsets already done, skipped\n')
            return 0, []
        if done:
            log_file.write(f'[resume] skipping {len(done)} done cutsets, running {len(cmds)}\n')

        executed_cmds = [shlex.join(cmd) for _, cmd in cmds]
        extra = f' (+{len(cmds) - 1} cutsets)' if len(cmds) > 1 else ''
        logger.info('  [cmd] %s%s', executed_cmds[0], extra)
        logger.info('  [repro:test] %s', _repro_test_cmd(self.config_path, task.name, self.workers))
        for cid, cmd_str in zip((cid for cid, _ in cmds), executed_cmds):
            log_file.write(f'[cmd:{cid}] {cmd_str}\n')

        sub_logs = {cid: self.logs_dir / f'.{task.name}_{cid}.log' for cid, _ in cmds}
        warns = 0
        failed_cid = None

        def run_one(cid, cmd):
            with sub_logs[cid].open('w', encoding='utf-8') as f:
                return cid, self._run_cmd(cmd, env, f, seen_warns=seen_warns)

        futures = {}
        try:
            with alive_bar(len(cmds), title=task.name, receipt=False, disable=not sys.stdout.isatty()) as bar:
                pool = ThreadPoolExecutor(max_workers=max(1, self.workers))
                try:
                    futures = {pool.submit(run_one, cid, cmd): cid for cid, cmd in cmds}
                    for fut in as_completed(futures):
                        cid = futures[fut]
                        try:
                            _, w = fut.result()
                        except Exception:
                            failed_cid = cid
                            raise
                        warns += w
                        if checkpoint:
                            done.add(cid)
                            save_json(checkpoint_path, sorted(done))
                        bar.text(f'cutset {cid}' + (f' | warn:{warns}' if warns else ''))
                        bar()
                finally:
                    pool.shutdown(wait=True, cancel_futures=True)
                    if checkpoint:
                        late = [
                            cid for fut, cid in futures.items()
                            if cid not in done and fut.done() and not fut.cancelled() and fut.exception() is None
                        ]
                        if late:
                            done.update(late)
                            save_json(checkpoint_path, sorted(done))
        finally:
            if failed_cid is not None and sub_logs[failed_cid].is_file():
                logger.error('[FAIL] %s (cutset %s, log: %s)\n%s', task.name, failed_cid, log_path, read_tail(sub_logs[failed_cid]).rstrip())
            for cid, _ in cmds:
                if sub_logs[cid].is_file():
                    log_file.write(f'=== cutset {cid} ===\n')
                    log_file.write(sub_logs[cid].read_text(encoding='utf-8', errors='replace'))
                    sub_logs[cid].unlink(missing_ok=True)

        return warns, executed_cmds

    @staticmethod
    def _cutset_ids(base_dir):
        manifest = base_dir / 'cutsets' / 'files.txt'
        if manifest.is_file():
            return [
                line.strip().removeprefix('cutset_').removesuffix('.yml')
                for line in manifest.read_text(encoding='utf-8').splitlines()
                if line.strip()
            ]
        return sorted(f.stem.removeprefix('cutset_') for f in (base_dir / 'cutsets').glob('cutset_*.yml'))


# ── Block 4: Workflow Orchestration ───────────────────────────────────────────
def build_workflow(config):
    """Validate config operations, filter conditional tasks, and prune dropped deps."""
    group = config.get('groups', 'charmbulk')
    if group not in TASK_GROUPS:
        raise ValueError(f"Unknown groups: {group} (choose from {sorted(TASK_GROUPS)})")

    ops = config.get('operations') or {}
    raw_tasks = TASKS_BASE + list(TASK_GROUPS[group])
    unknown_ops = sorted(set(ops) - {t.operation for t in raw_tasks})
    if unknown_ops:
        raise ValueError(f"Unknown operations: {unknown_ops}")

    active = [t for t in raw_tasks if t.condition is None or t.condition(config)]
    dropped = {t.name for t in raw_tasks} - {t.name for t in active}
    return [replace(t, deps=tuple(d for d in t.deps if d not in dropped)) for t in active]


def _validate_tag(tag):
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9._-]*', tag):
        raise ValueError(f'Invalid tag name: {tag!r}')


def save_tag(main_dir, name, skip=TAG_SKIP):
    """Atomically copy real files from main_dir into main_dir/tags/<name>/."""
    _validate_tag(name)
    tag_dir = main_dir / 'tags' / name
    if tag_dir.exists():
        raise FileExistsError(f"Tag '{name}' already exists at {tag_dir}; remove it first")
    tag_dir.parent.mkdir(parents=True, exist_ok=True)
    tmp_dir = tag_dir.parent / f'.{name}.tmp_{os.getpid()}'
    if tmp_dir.exists():
        shutil.rmtree(tmp_dir)
    tmp_dir.mkdir()
    try:
        copied = 0
        for item in sorted(main_dir.iterdir()):
            if item.name in skip or item.name.startswith('.'):
                continue
            if item.is_symlink() and not item.exists():
                logger.warning('[tag] skipping broken symlink: %s', item)
                continue
            dst = tmp_dir / item.name
            if item.is_dir():
                shutil.copytree(item, dst, symlinks=False)
            elif item.is_file():
                shutil.copy2(item, dst)
            else:
                continue
            copied += 1
        if not copied:
            raise FileNotFoundError(f'No files to tag in {main_dir}')
        total = sum(f.stat().st_size for f in tmp_dir.rglob('*') if f.is_file())
        tmp_dir.replace(tag_dir)
        logger.info('[tag] %s: copied %d dirs/files (%.1f MiB); skipped: %s',
                    name, copied, total / (1 << 20), ', '.join(sorted(skip)) or 'none')
    except BaseException:
        shutil.rmtree(tmp_dir, ignore_errors=True)
        raise
    return tag_dir


def run(config_path, workers=1, mode='direct', reuse_any_code=False, tag=None, no_resume=False, only=None):
    config = open_yaml(config_path)
    outdir = Path(config['outdir'])
    main_dir = outdir / f"cutvar_{config.get('suffix', '')}"
    if tag:
        if mode == 'test':
            raise ValueError('--tag cannot be used with --mode test')
        _validate_tag(tag)
        if (main_dir / 'tags' / tag).exists():
            raise FileExistsError(f"Tag '{tag}' already exists at {main_dir / 'tags' / tag}; remove it first")
    main_dir.mkdir(parents=True, exist_ok=True)

    workflow = build_workflow(config)
    tasks_by_name = {t.name: t for t in workflow}
    ops = config.get('operations') or {}

    only_set = set(only) if only else None
    if only_set is not None:
        unknown = sorted(only_set - set(tasks_by_name))
        if unknown:
            raise ValueError(
                f"Unknown task(s) in --only: {unknown}; active tasks for group "
                f"'{config.get('groups', 'charmbulk')}': {sorted(tasks_by_name)}"
            )

    def _task_selected(task):
        if only_set is not None:
            return task.name in only_set
        return bool(ops.get(task.operation, False))

    store = CacheStore(outdir)
    fp = Fingerprinter(store.root)
    logs_dir = (main_dir / '_test' / 'logs') if mode == 'test' else (main_dir / 'logs')
    set_log_file(logs_dir / 'runner.log')
    executor = TaskExecutor(config_path, logs_dir, workers=workers)

    manifest_path = main_dir / 'manifest.json'
    manifest = json.loads(manifest_path.read_text(encoding='utf-8')) if manifest_path.is_file() else {}
    if mode != 'test':
        (main_dir / 'config_snapshot.yml').write_text(yaml.safe_dump(config, sort_keys=False), encoding='utf-8')

    logger.info('Start workflow: group=%s, mode=%s, workers=%d, config=%s', config.get('groups', 'charmbulk'), mode, workers, config_path)

    with store.lock():
        try:
            changed, stale = set(), []
            for idx, task in enumerate(workflow, 1):
                step = f'[{idx:2d}/{len(workflow):2d}]'
                if not _task_selected(task):
                    if any(d in changed for d in task.deps):
                        changed.add(task.name)
                        stale.append(task.name)
                    status_tag = 'skip' if only_set is not None else 'off'
                    logger.info('%s [%-4s] %s', step, status_tag, task.name)
                    continue

                if not task.cached:
                    if mode == 'test':
                        logger.info('%s [test:skip] %s (non-CAS; reusing %s)', step, task.name, preprocess_dir(config))
                        continue
                    dur, warns, _ = executor.execute(task, sandbox=None, cutset_source_dir=None)
                    warn_tag = f' | warn:{warns}' if warns else ''
                    logger.info('%s [done] %-20s %s (non-CAS)%s', step, task.name, dur, warn_tag)
                    continue

                if mode == 'test':
                    sandbox = main_dir / '_test'
                    sandbox.mkdir(parents=True, exist_ok=True)
                    executor.link_inputs(sandbox, task, tasks_by_name, main_dir, skip_existing=True)
                    cutset_dir = sandbox if (sandbox / 'cutsets').exists() else main_dir
                    dur, warns, _ = executor.execute(task, sandbox, cutset_dir)
                    warn_tag = f' | warn:{warns}' if warns else ''
                    logger.info('%s [test:done] %-20s %s -> %s%s', step, task.name, dur, sandbox, warn_tag)
                    continue

                data_h, code_h = fp.compute(task, config, tasks_by_name, main_dir)
                if mode == 'cache':
                    entry, status = store.lookup(task, data_h, code_h, reuse_any_code)
                    if entry is not None:
                        store.link_to_main(entry, main_dir, task.outputs)
                        new_ref = f'{data_h}/{entry.name}'
                        if manifest.get(task.name) != new_ref:
                            changed.add(task.name)
                        manifest[task.name] = new_ref
                        save_json(manifest_path, manifest)
                        logger.info('%s [%s] %s (%s/%s)', step, status, task.name, data_h, entry.name)
                        continue

                entry_dir = store.entry_dir(task.name, data_h, code_h)
                resume = (mode == 'cache' and not no_resume and task.expand == 'cutset'
                          and not (entry_dir / MARKER).is_file()
                          and (entry_dir / CHECKPOINT).is_file())
                entry = entry_dir if resume else store.prepare(task.name, data_h, code_h)
                if resume:
                    logger.info('%s [resume] %s (%s/%s)', step, task.name, data_h, code_h)
                checkpoint = (task.expand == 'cutset')
                try:
                    input_links = executor.link_inputs(entry, task, tasks_by_name, main_dir)
                    dur, warns, executed_cmds = executor.execute(
                        task, entry, main_dir, checkpoint=checkpoint, resume=resume,
                    )
                    deps_map = {d: manifest.get(d, 'external') for d in task.deps}
                    store.commit(entry, task, data_h, code_h, config, deps_map, input_links, commands=executed_cmds)
                    (entry / CHECKPOINT).unlink(missing_ok=True)
                except BaseException as err:
                    if resume and isinstance(err, FileNotFoundError):
                        logger.error(
                            '[resume] %s failed commit due to missing outputs despite checkpoint; '
                            'rerun with --no-resume to rebuild from scratch',
                            task.name,
                        )
                    if checkpoint and (entry / CHECKPOINT).is_file():
                        logger.warning('[partial] kept %s for --mode cache resume', entry)
                    else:
                        shutil.rmtree(entry, ignore_errors=True)
                    raise

                store.link_to_main(entry, main_dir, task.outputs)
                manifest[task.name] = f'{data_h}/{code_h}'
                save_json(manifest_path, manifest)
                changed.add(task.name)
                warn_tag = f' | warn:{warns}' if warns else ''
                logger.info('%s [done] %-20s %s (%s/%s)%s', step, task.name, dur, data_h, code_h, warn_tag)

            if tag:
                if stale:
                    logger.warning('Tag %r includes downstream tasks not rerun after upstream changes: %s', tag, stale)
                tag_dir = save_tag(main_dir, tag)
                logger.info('Tagged run as %r -> %s', tag, tag_dir)

            logger.info('Workflow finished in %s', elapsed())
        finally:
            fp.save()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config', help='Path to YAML config file')
    parser.add_argument('-w', '--workers', type=int, default=1)
    parser.add_argument('--mode', choices=('direct', 'cache', 'test'), default='direct')
    parser.add_argument('--only', nargs='+', metavar='TASK',
                        help='Run only the named task(s), overriding operations.<op>')
    parser.add_argument('--reuse-any-code', action='store_true',
                        help='In cache mode, reuse latest cached code_hash if data_hash matches')
    parser.add_argument('--tag', help='Copy real outputs (excl. preprocess/projs) into cutvar_*/tags/NAME/')
    parser.add_argument('--tag-only', action='store_true',
                        help='Tag the current main_dir directly without running tasks (requires --tag)')
    parser.add_argument('--no-resume', action='store_true',
                        help='Disable per-cutset resume in cache mode (force a fresh run)')
    parser.add_argument('--gc', action='store_true', help='Run cache garbage collection (dry-run by default)')
    parser.add_argument('--apply', action='store_true', help='Actually delete dead cache entries in --gc')
    parser.add_argument('--drop-partial', action='store_true',
                        help='Also remove uncommitted resume checkpoints in --gc')
    args = parser.parse_args()

    if args.gc:
        CacheStore(open_yaml(args.config)['outdir']).gc(apply=args.apply, drop_partial=args.drop_partial)
    elif args.tag_only:
        if not args.tag:
            parser.error('--tag-only requires --tag NAME')
        cfg = open_yaml(args.config)
        main_dir = Path(cfg['outdir']) / f"cutvar_{cfg.get('suffix', '')}"
        with CacheStore(Path(cfg['outdir'])).lock():
            tag_dir = save_tag(main_dir, args.tag)
        logger.info('Tagged existing outputs as %r -> %s', args.tag, tag_dir)
    else:
        run(args.config, workers=args.workers, mode=args.mode, reuse_any_code=args.reuse_any_code,
            tag=args.tag, no_resume=args.no_resume, only=args.only)