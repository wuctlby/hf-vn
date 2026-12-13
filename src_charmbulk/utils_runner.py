"""Core CAS infrastructure: two-level Fingerprinter and self-contained CacheStore."""
import ast
import fcntl
import hashlib
import json
import shutil
from contextlib import contextmanager
from datetime import datetime, timezone
from functools import lru_cache
from pathlib import Path

from utils_common import SRC_CHARMBULK, open_yaml, preprocess_dir, preprocessed_files, save_json
from utils_log import logger

CHUNK_SIZE = 4 << 20  # 4 MiB read buffer
HASH_LEN = 8          # 8 hex chars per hash level
MARKER = '_meta.json'
CHECKPOINT = '_cutset_done.json'
CODE_HASH_IGNORE = frozenset({
    # path relative to repo root
    'src_charmbulk/utils_log.py',
    'src_charmbulk/utils_list.py'}
)


def pick(config, keys):
    """Extract only the config keys a task depends on (dot-paths supported)."""
    out = {}
    for key in keys:
        parts, cur = key.split('.'), config
        for part in parts:
            cur = cur[part] if isinstance(cur, dict) and part in cur else None
            if cur is None:
                break
        if cur is None:
            continue
        node = out
        for part in parts[:-1]:
            node = node.setdefault(part, {})
        node[parts[-1]] = cur
    return out


# ── Block 1: Fingerprinter (Identity & Memoized Hashing) ──────────────────────
class Fingerprinter:
    """Compute (data_hash, code_hash) for tasks with memoized file hashing."""

    def __init__(self, cache_root, src_dir=SRC_CHARMBULK):
        self.src_dir = Path(src_dir)
        self.path = Path(cache_root) / 'hashes.json'
        self.hashes = json.loads(self.path.read_text(encoding='utf-8')) if self.path.exists() else {}

    def save(self):
        save_json(self.path, self.hashes)

    def prune(self):
        """Drop memoized entries whose backing files no longer exist on disk."""
        before = len(self.hashes)
        self.hashes = {k: v for k, v in self.hashes.items() if Path(k.rsplit(':', 2)[0]).exists()}
        self.save()
        return before, len(self.hashes)

    def compute(self, task, config, tasks_by_name, main_dir):
        """Return (data_hash, code_hash) where each is an 8-char hex digest."""
        h = hashlib.blake2b()

        def feed(label, value):
            h.update(label.encode())
            h.update(b'\0')
            h.update(value.encode())
            h.update(b'\0')

        feed('task', task.name)
        feed('spec', json.dumps({
            'args': list(task.args),
            'expand': task.expand,
            'inputs': list(task.inputs),
            'outputs': list(task.outputs),
        }, sort_keys=True))
        feed('config', json.dumps(pick(config, task.config_keys), sort_keys=True, default=str))

        for logical_key, filepath in self._upstream_files(task, tasks_by_name, main_dir):
            feed(f'dep:{logical_key}', self._file_hash(filepath))

        for stat_sig in self._external_input_stats(task, config):
            feed('ext', stat_sig)

        return h.hexdigest()[:HASH_LEN], self._code_hash(task)

    def _file_hash(self, path):
        resolved = Path(path).resolve()
        st = resolved.stat()
        key = f'{resolved}:{st.st_size}:{st.st_mtime_ns}'
        if key in self.hashes:
            return self.hashes[key]

        h = hashlib.blake2b()
        with resolved.open('rb') as f:
            while chunk := f.read(CHUNK_SIZE):
                h.update(chunk)
        digest = h.hexdigest()[:HASH_LEN]
        self.hashes[key] = digest
        return digest

    def _code_hash(self, task):
        """Hash the task script and its transitively imported local .py modules."""
        script_path = (self.src_dir / task.script).resolve()
        if not script_path.is_file():
            raise FileNotFoundError(f"Task script not found: '{script_path}'.")

        repo_root = self.src_dir.parent.resolve()
        search_dirs = (repo_root, self.src_dir, repo_root / 'utils', repo_root / 'src')
        visited, stack = set(), [script_path]
        while stack:
            current = stack.pop()
            if current in visited or not current.is_file():
                continue
            # skip files that are in the ignore list
            if current.relative_to(repo_root).as_posix() in CODE_HASH_IGNORE:
                continue
            visited.add(current)
            stack.extend(self._direct_local_imports(current, search_dirs) - visited)

        fast_proj_cpp = (self.src_dir / 'kernels' / 'fast_proj.C').resolve()
        if (self.src_dir / 'kernels' / 'utils_fast_proj.py').resolve() in visited and fast_proj_cpp.is_file():
            visited.add(fast_proj_cpp)

        h = hashlib.blake2b()
        for path in sorted(visited):
            h.update(path.relative_to(repo_root).as_posix().encode())
            h.update(path.read_bytes())
        return h.hexdigest()[:HASH_LEN]

    @staticmethod
    def _resolve_local_module(module_name, search_dirs):
        rel = Path(*module_name.split('.'))
        for base in search_dirs:
            for candidate in (base / f'{rel}.py', base / rel / '__init__.py'):
                if candidate.is_file():
                    return candidate.resolve()
        return None

    @classmethod
    @lru_cache(maxsize=None)
    def _direct_local_imports(cls, py_file, search_dirs):
        tree = ast.parse(py_file.read_text(encoding='utf-8'), filename=str(py_file))
        modules = set()
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                modules.update(alias.name for alias in node.names)
            elif isinstance(node, ast.ImportFrom):
                if node.level > 0:
                    if node.module:
                        resolved = cls._resolve_local_module(node.module, (py_file.parents[node.level - 1],))
                        if resolved:
                            modules.add(resolved)
                elif node.module:
                    modules.add(node.module)
                    modules.update(f'{node.module}.{alias.name}' for alias in node.names)

        deps = set()
        for item in modules:
            resolved = item if isinstance(item, Path) else cls._resolve_local_module(item, search_dirs)
            if resolved:
                deps.add(resolved)
        return frozenset(deps)

    @staticmethod
    def _upstream_files(task, tasks_by_name, main_dir):
        collected = {}
        for dep_name in task.deps:
            for rel_output in tasks_by_name[dep_name].outputs:
                output_path = main_dir / rel_output
                if not output_path.exists():
                    raise FileNotFoundError(
                        f"Missing upstream output '{output_path}' required by '{task.name}'."
                    )
                if output_path.is_dir():
                    for path in output_path.rglob('*'):
                        if path.is_symlink() and not path.exists():
                            raise FileNotFoundError(f"Broken symlink in upstream output: '{path}'.")
                        if path.is_file():
                            collected[f'{dep_name}/{path.relative_to(main_dir).as_posix()}'] = path
                elif output_path.is_file():
                    collected[f'{dep_name}/{output_path.relative_to(main_dir).as_posix()}'] = output_path
        return sorted(collected.items())

    @staticmethod
    def _external_input_stats(task, config):
        """Stat-based metadata signature for preprocessed targets and MC weight files."""
        if not task.prep:
            return []
        proc_keys = [k.split('.', 1)[1] for k in task.config_keys if k.startswith('projections.')]
        proc_cfg = (config.get('projections') or {}).get(proc_keys[0], {}) if proc_keys else {}

        files = []
        if not proc_keys or proc_cfg.get('preprocessed', False):
            target = task.prep
            target_dir = preprocess_dir(config) / target
            meta_path = target_dir / 'meta.yaml'
            meta = (open_yaml(meta_path) or {}) if meta_path.is_file() else {}
            is_pt_split = ('Pt' in meta) or any(target_dir.glob('pt_*'))
            if is_pt_split:
                ptbins = config['ptbins']
                files.extend(
                    f for low, high in zip(ptbins[:-1], ptbins[1:])
                    for f in preprocessed_files(config, target, pt_range=(low, high))
                )
            else:
                files.extend(preprocessed_files(config, target))

        if task.prep == 'mc':
            mc_weights = proc_cfg.get('mc_weights') or {}
            for block in mc_weights.values():
                if not isinstance(block, dict):
                    continue
                weight_file = block.get('file')
                active = block.get('apply_prompt') or block.get('apply_nonprompt') or block.get('enabled')
                if weight_file and active:
                    files.append(weight_file)

        stats = []
        for filepath in files:
            resolved = Path(filepath).resolve()
            st = resolved.stat()
            stats.append(f'{resolved}:{st.st_size}:{st.st_mtime_ns}')
        return sorted(set(stats))


# ── Block 2: CacheStore (Storage, Locking, Atomic Commit & GC) ────────────────
class CacheStore:
    """Two-level content-addressed store: .cache/<task>/<data_hash>/<code_hash>/."""

    def __init__(self, outdir):
        self.outdir = Path(outdir)
        self.root = self.outdir / '.cache'

    @contextmanager
    def lock(self):
        """Acquire an exclusive non-blocking process lock on .cache/.lock."""
        self.root.mkdir(parents=True, exist_ok=True)
        lock_file = (self.root / '.lock').open('w', encoding='utf-8')
        try:
            fcntl.flock(lock_file, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as err:
            lock_file.close()
            raise RuntimeError(f'Another runner or gc process holds {self.root / ".lock"}') from err
        try:
            yield
        finally:
            fcntl.flock(lock_file, fcntl.LOCK_UN)
            lock_file.close()

    def entry_dir(self, task_name, data_h, code_h):
        return self.root / task_name / data_h / code_h

    def is_valid(self, entry, outputs):
        return (entry / MARKER).is_file() and all(self._has_output(entry, o) for o in outputs)

    def lookup(self, task, data_h, code_h, reuse_any_code=False):
        """Return (entry_path, status) or (None, 'miss')."""
        exact = self.entry_dir(task.name, data_h, code_h)
        if self.is_valid(exact, task.outputs):
            return exact, 'hit'

        if reuse_any_code:
            data_dir = self.root / task.name / data_h
            if data_dir.is_dir():
                candidates = [d for d in data_dir.iterdir() if d.is_dir() and self.is_valid(d, task.outputs)]
                if candidates:
                    latest = max(candidates, key=lambda d: (d / MARKER).stat().st_mtime_ns)
                    return latest, f'hit:any-code({latest.name})'
        return None, 'miss'

    def prepare(self, task_name, data_h, code_h):
        """Create a clean sandbox directory for a task run."""
        entry = self.entry_dir(task_name, data_h, code_h)
        if entry.exists():
            shutil.rmtree(entry)
        entry.mkdir(parents=True, exist_ok=True)
        return entry

    def commit(self, entry, task, data_h, code_h, config, deps_map, input_links, commands=None):
        """Unlink temporary inputs, verify outputs, and atomically write _meta.json."""
        for link in input_links:
            if link.is_symlink():
                link.unlink(missing_ok=True)

        missing = [o for o in task.outputs if not self._has_output(entry, o)]
        if missing:
            raise FileNotFoundError(f"Task '{task.name}' finished without expected outputs: {missing}")

        payload = {
            'task': task.name,
            'data_hash': data_h,
            'code_hash': code_h,
            'created_utc': datetime.now(timezone.utc).isoformat(timespec='seconds'),
            'config': pick(config, task.config_keys),
            'deps': deps_map,
        }
        if commands is not None:
            payload['commands'] = commands
        save_json(entry / MARKER, payload)

    @staticmethod
    def link_to_main(entry, main_dir, outputs):
        """Point declared outputs in main_dir to the committed cache entry."""
        for out in outputs:
            src = entry / out
            if not src.exists():
                continue
            dst = main_dir / out
            dst.parent.mkdir(parents=True, exist_ok=True)
            if dst.is_symlink() or dst.is_file():
                dst.unlink()
            elif dst.is_dir():
                shutil.rmtree(dst)
            dst.symlink_to(src.resolve(), target_is_directory=src.is_dir())

    def gc(self, apply=False, drop_partial=False):
        """Mark-and-sweep GC using all <outdir>/cutvar_*/manifest.json as roots."""
        if not self.root.is_dir():
            logger.info('[gc] no .cache directory found')
            return

        with self.lock():
            keep = set()
            for manifest_path in sorted(self.outdir.glob('cutvar_*/manifest.json')):
                data = json.loads(manifest_path.read_text(encoding='utf-8'))
                keep.update(data.items())

            dead, partial, total_bytes = [], [], 0
            for task_dir in sorted(p for p in self.root.iterdir() if p.is_dir()):
                for data_dir in sorted(p for p in task_dir.iterdir() if p.is_dir()):
                    for code_dir in sorted(p for p in data_dir.iterdir() if p.is_dir()):
                        if (task_dir.name, f'{data_dir.name}/{code_dir.name}') in keep:
                            continue
                        if not (code_dir / MARKER).is_file() and (code_dir / CHECKPOINT).is_file() and not drop_partial:
                            partial.append((code_dir, self._dir_size(code_dir)))
                            continue
                        size = self._dir_size(code_dir)
                        dead.append((code_dir, size))
                        total_bytes += size

            tag = 'APPLY' if apply else 'DRY-RUN'
            logger.info('[gc:%s] keep=%d entries, partial=%d kept, dead=%d entries (%.2f GiB)',
                     tag, len(keep), len(partial), len(dead), total_bytes / (1 << 30))
            for path, size in partial:
                logger.info('  PARTIAL %s  (%.1f MiB, pass --drop-partial to remove)',
                            path.relative_to(self.root), size / (1 << 20))
            for path, size in dead:
                logger.info('  %-4s  %s  (%.1f MiB)', 'RM' if apply else 'DEAD', path.relative_to(self.root), size / (1 << 20))
                if apply:
                    shutil.rmtree(path, ignore_errors=True)

            if apply:
                for task_dir in self.root.iterdir():
                    if task_dir.is_dir():
                        for data_dir in task_dir.iterdir():
                            if data_dir.is_dir() and not any(data_dir.iterdir()):
                                data_dir.rmdir()
                before, after = Fingerprinter(self.root).prune()
                logger.info('[gc:APPLY] pruned hashes.json: %d -> %d entries', before, after)

    @staticmethod
    def _has_output(base_dir, rel_output):
        path = base_dir / rel_output
        if path.is_file():
            return True
        return path.is_dir() and any(p.is_file() for p in path.rglob('*'))

    @staticmethod
    def _dir_size(path):
        return sum(f.stat().st_size for f in path.rglob('*') if f.is_file() and not f.is_symlink())