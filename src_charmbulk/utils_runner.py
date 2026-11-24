import hashlib
import json
from pathlib import Path

from utils_common import SRC_CHARMBULK

CHUNK_SIZE = 4 << 20  # 4 MiB read buffer
HASH_LEN = 12         # hex chars kept for cache ids / fingerprints (48 bits)

# Runner infrastructure is not part of a task's computation: hashing these
# files would invalidate every task when the DAG or hashing code changes.
RUNNER_INFRA = {'utils_tasks.py', 'utils_runner.py'}

# ── fingerprint ───────────────────────────────────────────────────────────────
#### ── config slice ──────────────────────────────────────────────────────────────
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


def canonical(data):
    """Serialize a dict/list deterministically for hashing."""
    return json.dumps(data, sort_keys=True, default=str)


### ── file & code hashing ───────────────────────────────────────────────────────
def file_hash(path, hashes, chunk_size=CHUNK_SIZE):
    """Return the BLAKE2b hash of a file, using (path, size, mtime) as cache."""
    resolved = Path(path).resolve()
    st = resolved.stat()
    key = f'{resolved}:{st.st_size}:{st.st_mtime_ns}'
    if key in hashes:
        return hashes[key]

    h = hashlib.blake2b()
    with resolved.open('rb') as f:
        while chunk := f.read(chunk_size):
            h.update(chunk)

    digest = h.hexdigest()[:HASH_LEN]
    hashes[key] = digest
    return digest


def task_code_hash(task, src_dir=SRC_CHARMBULK):
    """Hash the task script together with shared utility modules."""
    script_path = src_dir / task.script
    if not script_path.is_file():
        raise FileNotFoundError(f"Task script not found: '{script_path}'.")

    files = [script_path, *(p for p in src_dir.glob('utils_*.py') if p.name not in RUNNER_INFRA)]
    h = hashlib.blake2b()
    for p in sorted(set(files)):
        h.update(p.name.encode())
        h.update(b'\0')
        h.update(p.read_bytes())
        h.update(b'\0')
    return h.hexdigest()


### ── upstream inputs & unified fingerprint ─────────────────────────────────────
def upstream_files(task, tasks_by_name, manifest, cache):
    """Collect upstream output files as sorted (logical_key, path) pairs.

    Raises:
        RuntimeError: If an upstream task has not finished (missing from manifest).
        FileNotFoundError: If a declared upstream output or symlink target is missing.
    """
    collected = {}

    for dep_name in task.deps:
        dep_hash = manifest.get(dep_name)
        if dep_hash is None:
            raise RuntimeError(
                f"Cannot resolve inputs for '{task.name}': "
                f"upstream task '{dep_name}' did not run or failed."
            )

        dep_task = tasks_by_name[dep_name]
        dep_cache_dir = cache.dir(dep_name, dep_hash)

        for rel_output in dep_task.outputs:
            output_path = dep_cache_dir / rel_output
            if not output_path.exists():
                raise FileNotFoundError(
                    f"Missing expected output '{output_path}' from upstream task '{dep_name}'."
                )

            if output_path.is_dir():
                for path in output_path.rglob('*'):
                    if path.is_symlink() and not path.exists():
                        raise FileNotFoundError(f"Broken symlink in upstream output: '{path}'.")
                    if path.is_file():
                        rel = path.relative_to(dep_cache_dir).as_posix()
                        collected[f'{dep_name}/{rel}'] = path
            elif output_path.is_file():
                rel = output_path.relative_to(dep_cache_dir).as_posix()
                collected[f'{dep_name}/{rel}'] = output_path

    return sorted(collected.items())


def task_fingerprint(task, config, tasks_by_name, manifest, cache, extra_files=()):
    """Compute the full content-addressed fingerprint for a task.

    Combines:
      1. Task itself: script + shared utils, task spec (args/expand/io), config slice.
      2. Upstream dependencies: logical relative paths and content hashes of outputs.
      3. Optional external input files outside the DAG.
    """
    h = hashlib.blake2b()

    def feed(label, value):
        h.update(label.encode())
        h.update(b'\0')
        h.update(value.encode())
        h.update(b'\0')

    # 1. Task itself (code + spec + relevant config)
    feed('task', task.name)
    feed('code', task_code_hash(task))
    feed('spec', canonical({
        'args': list(task.args),
        'expand': task.expand,
        'inputs': list(task.inputs),
        'outputs': list(task.outputs),
    }))
    feed('config', canonical(pick(config, task.config_keys)))

    # 2. Upstream outputs (keyed by dep/rel_path, independent of cache dir hash)
    for logical_key, path in upstream_files(task, tasks_by_name, manifest, cache):
        feed(f'dep:{logical_key}', file_hash(path, cache.hashes))

    # 3. Optional external inputs (e.g., raw data files for root tasks)
    for path in sorted(Path(p).resolve() for p in extra_files):
        feed(f'ext:{path}', file_hash(path, cache.hashes))

    return h.hexdigest()[:HASH_LEN]