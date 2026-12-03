"""Core helpers for isolated per-file preprocessing and sharded tree merging."""
from array import array
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field
from pathlib import Path
from shutil import copyfile, rmtree
import itertools
import subprocess
import time

from utils_common import bin_label
from utils_log import logger

CHUNK_SIZE = 16                # Max files per hadd batch in the initial pass
MAX_MERGE_WORKERS = 4          # Upper cap on concurrent hadd processes
MERGE_RETRIES = 2              # Sequential downgrade retries: chunk 16 -> 8 -> 4
MAX_FINAL_BINS = 16_000_000    # Per-shard non-zero bin ceiling (~1 GiB TBufferFile margin)

# ── Part 1: Isolated per-file sparse preprocessing ───────────────────────────

def _split_root_path(path):
    """Split ``<directory>/<object>`` into its two components."""
    directory, _, object_name = path.rpartition('/')
    return directory, object_name


def _load_sparse_spec(ar_file, name, particle):
    """Return (sparse, axes, spec) for one configured raw sparse."""
    from utils_data_model import get_sparse_spec
    from utils_thn import get_sparse

    spec = get_sparse_spec(name, particle)
    sparse, axes = get_sparse(ar_file, name=name, particle=particle, preprocessed=False)
    logger.debug('Loaded %s sparse %s: %d dimensions; axes=%s',
                 spec.datatype, name, sparse.GetNdimensions(), axes)
    return sparse, axes, spec


def _write_sparse(path, mode, destination, object_name, sparse):
    """Write one projected THnSparse into `destination` inside `path`."""
    import ROOT

    result = ROOT.TFile.Open(str(path), mode)
    if not result or result.IsZombie():
        raise OSError(f'Cannot open output ROOT file: {path}')
    try:
        target = result.GetDirectory(destination) or result.mkdir(destination)
        target.WriteTObject(sparse, object_name, 'Overwrite')
    finally:
        result.Close()


def _record_selections(axes, sels, pt_bins=None):
    """Return a flattened dict of non-trivial selections actually applied to ``axes``."""
    from utils_thn import SCORE_CUT_AXES, extend_pt_selection, pack_selections

    record = {}
    n_pt = len(pt_bins) - 1 if pt_bins is not None else 1
    if pt_bins is not None and 'Pt' in axes:
        record['Pt'] = [float(x) for x in pt_bins]
    for name, value in pack_selections(sels).items():
        if name in SCORE_CUT_AXES:
            axis_name = SCORE_CUT_AXES[name]
            if axis_name in axes and value:
                vals = [float(x) for x in extend_pt_selection(value, n_pt)]
                if any(v < 1.0 for v in vals):
                    record[axis_name] = vals
        elif name == 'centrality' and 'Cent' in axes:
            record['Cent'] = [float(value[0]), float(value[1])]
        elif name == 'axis_ranges':
            for var, limits in value.items():
                if var in axes:
                    record[var] = [float(limits[0]), float(limits[1])]
    return record


def process_file(config, input_cfg, filename, job_name, output_dir):
    """Process one input ROOT file and return ``(produced_bins, target_meta)``."""
    import ROOT
    from utils_thn import (
        apply_selections,
        preserve_ranges,
        release_thn,
        select_mc_category,
        set_range,
    )

    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)

    produced_bins = {}
    target_meta = {}
    pt_bins = config['ptbins']
    n_pt_bins = len(pt_bins) - 1
    particle = config.get('Dmeson', 'Dzero')

    ar_file = ROOT.TFile.Open(str(filename), 'READ')
    if not ar_file or ar_file.IsZombie():
        raise OSError(f'Cannot open input ROOT file: {filename}')

    try:
        for name in input_cfg['sparses']:
            sparse = None
            try:
                sparse, axes, spec = _load_sparse_spec(ar_file, name, particle)

                # === DIY process for bulk sparses ============================================================
                if name == 'Bulk':
                    target = 'bulk'
                    jobs_dir = output_dir / target / 'jobs'
                    jobs_dir.mkdir(parents=True, exist_ok=True)
                    out_path = jobs_dir / f'{job_name}.root'
                    with preserve_ranges(sparse):
                        apply_selections(sparse, axes, input_cfg.get('selections'), 0, n_pt_bins)
                        target_meta.setdefault(target, {}).update(
                            _record_selections(axes, input_cfg.get('selections'))
                        )

                        # Derived entries are written in declaration order; the 2D
                        # MeanPtA-vs-MeanPtB joint uses the TH2 projection, the rest are
                        # 3D THnSparse projections (axis-tuple length decides).
                        for dest_path, derived_axes in spec.derived.values():
                            dest_dir, obj_name = _split_root_path(dest_path)
                            missing = [var for var in derived_axes if var not in axes]
                            if missing:
                                raise ValueError(
                                    f'{name}: derived axes {missing} not resolved from sparse axes {sorted(axes)}')
                            reduced = None
                            try:
                                if len(derived_axes) == 2:  # ROOT two-axis projection takes (Y, X)
                                    reduced = sparse.Projection(axes[derived_axes[1]], axes[derived_axes[0]], 'E')
                                    reduced.SetDirectory(0)
                                    ROOT.SetOwnership(reduced, True)
                                else:
                                    kept_axes_arr = array('i', [axes[var] for var in derived_axes])
                                    reduced = sparse.Projection(len(kept_axes_arr), kept_axes_arr, 'EO')
                                mode = 'UPDATE' if out_path in produced_bins else 'RECREATE'
                                _write_sparse(out_path, mode, dest_dir, obj_name, reduced)
                                produced_bins[out_path] = (
                                    produced_bins.get(out_path, 0)
                                    + (int(reduced.GetNbins()) if len(derived_axes) > 2 else 0)
                                )
                            finally:
                                release_thn(reduced)
                                del reduced
                    continue  # skip the generic process for this sparse since we already handled it
                # ================================================================================================

                # === generic process for all other sparses ===================================================
                target = spec.datatype.lower()
                dest_path, derived_axes = spec.derived[name]
                dest_dir, obj_name = _split_root_path(dest_path)
                missing = [var for var in derived_axes if var not in axes]
                if missing:
                    raise ValueError(f'{name}: derived axes {missing} not resolved from sparse axes {sorted(axes)}')
                kept_axes_arr = array('i', [axes[var] for var in derived_axes])
                target_meta.setdefault(target, {}).update(
                    _record_selections(axes, input_cfg.get('selections'), pt_bins=pt_bins)
                )

                for index, (low, high) in enumerate(zip(pt_bins[:-1], pt_bins[1:])):
                    folder = bin_label(low, high)
                    jobs_dir = output_dir / target / folder / 'jobs'
                    jobs_dir.mkdir(parents=True, exist_ok=True)
                    out_path = jobs_dir / f'{job_name}.root'

                    reduced = None
                    try:
                        with preserve_ranges(sparse):
                            if spec.datatype == 'MC':
                                select_mc_category(sparse, axes, name, particle)
                            if 'Pt' in axes:
                                set_range(sparse, axes, 'Pt', [low, high])
                            apply_selections(sparse, axes, input_cfg.get('selections'), index, n_pt_bins)
                            reduced = sparse.Projection(len(kept_axes_arr), kept_axes_arr, 'EO')

                        mode = 'UPDATE' if out_path in produced_bins else 'RECREATE'
                        _write_sparse(out_path, mode, dest_dir, obj_name, reduced)
                        # Track total non-zero sparse bins in this job file for downstream sharding
                        produced_bins[out_path] = produced_bins.get(out_path, 0) + int(reduced.GetNbins())
                    finally:
                        release_thn(reduced)
                        del reduced

            finally:
                release_thn(sparse)
                del sparse
    finally:
        ar_file.Close()

    return produced_bins, target_meta


def process_file_job(args):
    """Picklable top-level entry point for multiprocessing.Pool."""
    return process_file(*args)


# ── Part 2: Sharded tree-merge engine with downgrade auto-retry ──────────────

@dataclass
class MergeShard:
    """State of a single merged ROOT output shard inside one `prep_dir`."""

    prep_dir: Path
    destination: Path
    tmp_dir: Path
    orig_rel_files: list[str]
    rel_files: list[str] = field(default_factory=list)
    logs: list[str] = field(default_factory=list)
    failed: bool = False
    completed: bool = False


def _chunks(seq, size):
    """Yield consecutive slices of at most `size` items."""
    it = iter(seq)
    while batch := list(itertools.islice(it, size)):
        yield batch


def pack_shards(file_bins, max_final_bins=MAX_FINAL_BINS):
    """Greedily pack (path, nbins) pairs into shards staying under `max_final_bins`."""
    shards, current, current_bins = [], [], 0
    for path, nbins in file_bins:
        if current and current_bins + nbins > max_final_bins:
            shards.append(current)
            current, current_bins = [], 0
        current.append(path)
        current_bins += nbins
    if current:
        shards.append(current)
    return shards


def _run_hadd(prep_dir, dst_rel, src_rels, compress, list_rel):
    """Run one hadd subprocess inside `prep_dir` via @filelist to avoid long CLI args."""
    filelist = prep_dir / list_rel
    filelist.write_text(''.join(f'{src}\n' for src in src_rels), encoding='utf-8')
    flag = '-f' if compress else '-f0'
    cmd = ['hadd', flag, dst_rel, f'@{list_rel}']
    try:
        proc = subprocess.run(
            cmd,
            cwd=prep_dir,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
        output = f'>>> (cd {prep_dir} && {" ".join(cmd)})\n{proc.stdout}'
        if proc.returncode != 0:
            (prep_dir / dst_rel).unlink(missing_ok=True)
            raise RuntimeError(f'[rc={proc.returncode}]\n{output}')
        return output
    finally:
        filelist.unlink(missing_ok=True)


def _prepare_shards(groups, max_final_bins):
    """Clean stale outputs, write manifests, fast-path 1-file shards, return active shards."""
    active_shards = []
    dir_logs = {}

    for prep_dir, file_bins in groups.items():
        folder = prep_dir.name
        dir_logs[prep_dir] = []

        # Remove stale merged shards from previous runs to prevent glob pollution
        for stale in prep_dir.glob(f'AnalysisResults_{folder}*.root'):
            stale.unlink(missing_ok=True)

        all_rels = [path.relative_to(prep_dir).as_posix() for path, _ in file_bins]
        (prep_dir / 'files_to_hadd.txt').write_text(
            ''.join(f'{rel}\n' for rel in all_rels), encoding='utf-8'
        )

        # Skip hadd for 3D Bulk sparses (ROOT THnSparse::Merge hits O(N^2) hash degradation)
        shards = [[p] for p, _ in file_bins] if folder == 'bulk' else pack_shards(file_bins, max_final_bins=max_final_bins)
        for shard_idx, shard_paths in enumerate(shards):
            suffix = '' if len(shards) == 1 else f'_{shard_idx}'
            destination = prep_dir / f'AnalysisResults_{folder}{suffix}.root'
            shard_rels = [path.relative_to(prep_dir).as_posix() for path in shard_paths]

            if len(shard_paths) == 1:
                partial = destination.with_suffix('.partial.root')
                copyfile(shard_paths[0], partial)
                partial.replace(destination)
                dir_logs[prep_dir].append(
                    f'--- {destination.name} ---\nSingle input file copied directly: {shard_rels[0]}\n'
                )
                continue

            active_shards.append(MergeShard(
                prep_dir=prep_dir,
                destination=destination,
                tmp_dir=prep_dir / f'.merge_tmp_{shard_idx}',
                orig_rel_files=shard_rels,
            ))

    return active_shards, dir_logs


def _execute_merge_pass(shards, merge_workers, chunk_size):
    """Execute one full tree-merge pass across `shards`, isolating per-shard failures."""
    for shard in shards:
        shard.failed = False
        shard.completed = False
        shard.rel_files = list(shard.orig_rel_files)
        rmtree(shard.tmp_dir, ignore_errors=True)
        shard.tmp_dir.mkdir(parents=True, exist_ok=True)
        shard.destination.with_suffix('.partial.root').unlink(missing_ok=True)

    try:
        round_idx = 0
        with ThreadPoolExecutor(max_workers=merge_workers) as pool:
            # Intermediate uncompressed rounds (-f0) until every active shard <= chunk_size
            while any(not s.failed and len(s.rel_files) > chunk_size for s in shards):
                futures = []
                consumed = []

                for shard in shards:
                    if shard.failed or len(shard.rel_files) <= chunk_size:
                        continue
                    tmp_prefix = f'{shard.tmp_dir.name}/'
                    next_rels = []

                    for part_idx, batch in enumerate(_chunks(shard.rel_files, chunk_size)):
                        if len(batch) == 1:
                            # Carry single leftover file untouched into the next round
                            next_rels.append(batch[0])
                            continue
                        dst_rel = f'{tmp_prefix}r{round_idx}_p{part_idx:03d}.root'
                        list_rel = f'{tmp_prefix}r{round_idx}_p{part_idx:03d}.txt'
                        fut = pool.submit(_run_hadd, shard.prep_dir, dst_rel, batch, False, list_rel)
                        futures.append((shard, fut))
                        next_rels.append(dst_rel)
                        # Only mark intermediates that were actually merged in this batch
                        consumed.extend(
                            shard.prep_dir / rel for rel in batch if rel.startswith(tmp_prefix)
                        )

                    shard.rel_files = next_rels

                done_r, total_r = 0, len(futures)
                fut_map = {fut: shard for shard, fut in futures}
                for fut in as_completed(fut_map):
                    shard = fut_map[fut]
                    try:
                        shard.logs.append(fut.result())
                    except RuntimeError as err:
                        shard.failed = True
                        shard.logs.append(str(err))
                    done_r += 1
                    print(f'[STATUS] merge r{round_idx} {done_r}/{total_r}', flush=True)

                for old_tmp in consumed:
                    old_tmp.unlink(missing_ok=True)
                round_idx += 1

            # Final compressed round (-f) with atomic replace
            final_futures = []
            for shard in shards:
                if shard.failed:
                    continue
                partial_rel = shard.destination.with_suffix('.partial.root').name
                list_rel = f'{shard.tmp_dir.name}/final.txt'
                fut = pool.submit(_run_hadd, shard.prep_dir, partial_rel, shard.rel_files, True, list_rel)
                final_futures.append((shard, partial_rel, fut))

            done_f, total_f = 0, len(final_futures)
            final_map = {fut: (shard, partial_rel) for shard, partial_rel, fut in final_futures}
            for fut in as_completed(final_map):
                shard, partial_rel = final_map[fut]
                try:
                    shard.logs.append(fut.result())
                    (shard.prep_dir / partial_rel).replace(shard.destination)
                    shard.completed = True
                except RuntimeError as err:
                    shard.failed = True
                    shard.logs.append(str(err))
                    (shard.prep_dir / partial_rel).unlink(missing_ok=True)
                done_f += 1
                print(f'[STATUS] merge final {done_f}/{total_f} ({shard.destination.name})', flush=True)
    finally:
        for shard in shards:
            rmtree(shard.tmp_dir, ignore_errors=True)


def _flush_merge_logs(groups, active_shards, dir_logs):
    """Aggregate all shard logs per `prep_dir` and write log_merge[_error].txt."""
    shards_by_dir = {prep_dir: [] for prep_dir in groups}
    for shard in active_shards:
        shards_by_dir[shard.prep_dir].append(shard)

    for prep_dir, dir_shards in shards_by_dir.items():
        entries = list(dir_logs.get(prep_dir, []))
        for shard in dir_shards:
            entries.append(f'--- {shard.destination.name} ---\n' + '\n'.join(shard.logs))
        all_ok = all(shard.completed for shard in dir_shards)

        if all_ok:
            (prep_dir / 'log_merge_error.txt').unlink(missing_ok=True)
            (prep_dir / 'log_merge.txt').write_text('\n'.join(entries), encoding='utf-8')
        else:
            (prep_dir / 'log_merge.txt').unlink(missing_ok=True)
            (prep_dir / 'log_merge_error.txt').write_text('\n'.join(entries), encoding='utf-8')


def merge_groups(
    groups,
    merge_workers,
    chunk_size=CHUNK_SIZE,
    max_retries=MERGE_RETRIES,
    max_final_bins=MAX_FINAL_BINS,
):
    """Merge per-directory job files into bin-bounded shards with auto-retry.

    Execution structure (per prep_dir = <output>/<target>/<folder>/ or <output>/<target>/):
      1. Prepare (_prepare_shards):
         - Remove stale outputs and write `files_to_hadd.txt`.
         - Pack jobs into shards whose summed non-zero bins <= `max_final_bins`.
         - Copy 1-file shards directly; enqueue multi-file shards as MergeShards.
      2. Initial pass (_execute_merge_pass):
         - Intermediate rounds use `hadd -f0` (uncompressed) under a shared pool.
         - Final round uses `hadd -f` (compressed) -> `.partial.root` -> atomic replace.
      3. Downgrade retries (attempt 1..max_retries):
         - Retry only incomplete shards sequentially (workers=1) with halving chunk size.
      4. Finalize (_flush_merge_logs):
         - Aggregate all shard logs per `prep_dir` into `log_merge.txt` or `log_merge_error.txt`.
    """
    active_shards, dir_logs = _prepare_shards(groups, max_final_bins=max_final_bins)
    try:
        if active_shards:
            _execute_merge_pass(active_shards, merge_workers=merge_workers, chunk_size=chunk_size)

            for attempt in range(1, max_retries + 1):
                incomplete = [s for s in active_shards if not s.completed]
                if not incomplete:
                    break
                retry_chunk = max(2, chunk_size // (2 ** attempt))
                time.sleep(2 * attempt)
                banner = (
                    f'\n=== Retry {attempt}/{max_retries} '
                    f'(merge_workers=1, chunk_size={retry_chunk}) ===\n'
                )
                for shard in incomplete:
                    shard.logs.append(banner)
                    logger.warning(
                        '[retry %d/%d] Re-merging %s (workers=1, chunk_size=%d)',
                        attempt, max_retries, shard.destination, retry_chunk,
                     )
                _execute_merge_pass(incomplete, merge_workers=1, chunk_size=retry_chunk)
    finally:
        _flush_merge_logs(groups, active_shards, dir_logs)

    still_failed = [str(s.destination) for s in active_shards if not s.completed]
    if still_failed:
        raise RuntimeError(
            f'Merge failed after {max_retries} retries for: {", ".join(still_failed)}'
        )