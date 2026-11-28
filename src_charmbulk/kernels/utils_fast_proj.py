"""Compile/load `kernels/fast_proj.C` and expose a 1D projector."""
from array import array
import fcntl
import hashlib
import math
from pathlib import Path
import sys

import numpy as np
import ROOT

# ==============================================================================
# 0. Paths, Global State & Local Package Imports
# ==============================================================================
KERNEL_DIR = Path(__file__).resolve().parent          # .../src_charmbulk/kernels
KERNEL_SOURCE = KERNEL_DIR / 'fast_proj.C'
BUILD_DIR = KERNEL_DIR / '.build'
_KERNEL_LOADED = False

SRC_DIR = str(KERNEL_DIR.parent)                      # .../src_charmbulk (where utils_thn.py lives)
if SRC_DIR not in sys.path:
    sys.path.append(SRC_DIR)
from utils_thn import preserve_ranges, set_range  # noqa: E402


# ==============================================================================
# 1. ACLiC Kernel Compilation & Process-Safe Loading
# ==============================================================================
def _ensure_kernel():
    """Compile `fast_proj.C` once into `kernels/.build/` (process-safe via flock) and load."""
    global _KERNEL_LOADED
    if _KERNEL_LOADED:
        return
    if not KERNEL_SOURCE.is_file():
        raise FileNotFoundError(f'Missing C++ kernel: {KERNEL_SOURCE}')

    # hash marks: kernel source + ROOT version
    source_bytes = KERNEL_SOURCE.read_bytes()
    digest = hashlib.sha256(ROOT.gROOT.GetVersion().encode() + b'\0' + source_bytes).hexdigest()[:12]

    # locker for process-safe ACLiC compilation
    BUILD_DIR.mkdir(parents=True, exist_ok=True)
    staged_src = BUILD_DIR / f'fast_proj_{digest}.C'
    lock_path = BUILD_DIR / f'fast_proj_{digest}.lock'

    with lock_path.open('w', encoding='utf-8') as lock_fp:
        fcntl.flock(lock_fp, fcntl.LOCK_EX)
        try:
            if not staged_src.is_file():
                tmp = staged_src.with_suffix('.C.tmp')
                tmp.write_bytes(source_bytes)
                tmp.replace(staged_src)
            if ROOT.gROOT.LoadMacro(f'{staged_src}+O') != 0:
                raise RuntimeError(f'Failed to compile/load ACLiC kernel: {staged_src}')
        finally:
            fcntl.flock(lock_fp, fcntl.LOCK_UN)

    _KERNEL_LOADED = True


# ==============================================================================
# 2. TAxis Snapshot & TH1D Materialization Helpers
# ==============================================================================
def _capture_axis_spec(axis):
    """Snapshot TAxis binning and active kAxisRange to match THnSparse::Projection('E')."""
    nb = axis.GetNbins()
    is_ranged = bool(axis.TestBit(ROOT.TAxis.kAxisRange))
    first_bin = axis.GetFirst() if is_ranged else 1  # ranged axis may have first bin > 1
    last_bin = axis.GetLast() if is_ranged else nb   # ranged axis may have last bin < nb
    xbins = axis.GetXbins()
    edges = [xbins[i] for i in range(xbins.GetSize())] if xbins and xbins.GetSize() > 0 else None
    return {
        'title': axis.GetTitle(),
        'nbins': nb,
        'xmin': axis.GetXmin(),
        'xmax': axis.GetXmax(),
        'edges': edges,
        'is_ranged': is_ranged,
        'first_bin': first_bin,
        'last_bin': last_bin,
        'range_lo': axis.GetBinLowEdge(first_bin),
        'range_hi': axis.GetBinUpEdge(last_bin),
    }


def _build_th1d(name, spec, vals, err2):
    """Build a standard ROOT TH1D from flat (0..nbins+1) numpy buffers
    - Manually set Sumw2()
    - Set entries to sum of bin contents (not sum of weights)
    """
    # projecting a ranged axis not original one (1..nbins+1)
    if spec['is_ranged']:
        first, last = spec['first_bin'], spec['last_bin']
        nbins = last - first + 1
        if spec['edges'] is not None:
            hist = ROOT.TH1D(name, f';{spec["title"]}', nbins, array('d', spec['edges'][first - 1:last + 1]))
        else:
            hist = ROOT.TH1D(name, f';{spec["title"]}', nbins, spec['range_lo'], spec['range_hi'])
        hist.SetDirectory(0)
        ROOT.SetOwnership(hist, True)
        hist.Sumw2()
        for ibin in range(first, last + 1):
            v, e2 = float(vals[ibin]), float(err2[ibin])
            if v != 0.0 or e2 != 0.0:
                hist.SetBinContent(ibin - first + 1, v)
                hist.SetBinError(ibin - first + 1, math.sqrt(max(e2, 0.0)))
        hist.SetEntries(float(vals[first:last + 1].sum()))
        return hist

    nb = spec['nbins']
    if spec['edges'] is not None:
        hist = ROOT.TH1D(name, f';{spec["title"]}', nb, array('d', spec['edges']))
    else:
        hist = ROOT.TH1D(name, f';{spec["title"]}', nb, spec['xmin'], spec['xmax'])
    hist.SetDirectory(0)
    ROOT.SetOwnership(hist, True)
    hist.Sumw2()
    for b in range(0, nb + 2):
        v, e2 = float(vals[b]), float(err2[b])
        if v != 0.0 or e2 != 0.0:
            hist.SetBinContent(b, v)
            hist.SetBinError(b, math.sqrt(max(e2, 0.0)))
    hist.SetEntries(float(vals[1:nb + 1].sum()))
    return hist


# ==============================================================================
# 3. 64-Bit Lookup Mask Table Builder (CORE)
# ==============================================================================
def _build_mask_tables(sparse, axes, axis_indices, cut_dicts, *, strict=True):
    """Build flattened per-axis 64-bit lookup tables for up to 64 `{var: [lo, hi]}` cut dicts."""
    if not axis_indices:
        return (
            np.zeros(1, dtype=np.int32),
            np.zeros(1, dtype=np.int32),
            np.zeros(1, dtype=np.uint64),
        )

    # flattened axes: [axis_idx0, axis_idx1, ...]
    offsets, total = [], 0
    for ax in axis_indices:
        # offsets: [axis0_offset, axis1_offset, ...]
        offsets.append(total)
        # offset is the starting index for each axis, over/underflow included
        total += sparse.GetAxis(ax).GetNbins() + 2
    # masks: array([0 (uint64), 0 (uint64), ...]) with length = sum(axis.GetNbins() + 2 for axis in axis_indices)
    masks = np.zeros(max(1, total), dtype=np.uint64)

    for bit_idx, cuts in enumerate(cut_dicts):
        bit = np.uint64(1 << bit_idx)
        with preserve_ranges(sparse):
            touched = set()
            for var, limits in cuts.items():
                if not strict and var not in axes:
                    continue
                set_range(sparse, axes, var, limits)
                touched.add(axes[var])
            for ax, off in zip(axis_indices, offsets):
                axis = sparse.GetAxis(ax)
                if ax in touched:
                    lo, hi = axis.GetFirst(), axis.GetLast()
                    masks[off + lo:off + hi + 1] |= bit
                else:
                    masks[off:off + axis.GetNbins() + 2] |= bit

    return (
        np.asarray(axis_indices, dtype=np.int32),
        np.asarray(offsets, dtype=np.int32),
        masks,
    )


# ==============================================================================
# 4. Single-Pass Multi-Scenario / Multi-Cutset 1D Projection Entry Point (CORE)
# ==============================================================================
def fast_projection(sparse, axes, scenarios, cutsets=None, global_sels=None):
    """Project one (sparse, axes) into 1D TH1Ds in a single C++ pass.

    Parameters
    ----------
    sparse : ROOT.THnSparse
        Input THnSparse (with any pre-applied global ranges on its TAxes).
    axes : dict[str, int]
        Mapping from axis name to axis index.
    scenarios : list[dict]
        Each item defines one projection scenario:         (different sides, mean-pT bins, etc.)
        - 'sels': {axis_name: [low, high], ...}          (optional, default {}, eta or mean pT selections)
        - 'proj_vars': {hist_name: axis_name, ...}       (axes to project into 1D histograms, variable count allowed)
    cutsets : list[ dict[axis_name, list[cuts]] ] | None
        Optional orthogonal list of `{axis_name: [low, high]}` cutset selections.
        Defaults to `[{}]` (single pass with no extra cutset splitting).
    global_sels : dict[str, list[float]] | None
        Optional global selections to apply to all scenarios and cutsets.

    Returns
    -------
    list[list[dict[str, ROOT.TH1D]]]
        Nested `result[cut_idx][scen_idx][hist_name] -> TH1D`.
    """
    _ensure_kernel()
    cutsets = [{}] if cutsets is None else cutsets
    if not scenarios or not cutsets:
        return []

    # === 4A. Flatten variable-length scenario projection specs via prefix-sum offsets ===
    proj_specs = [list(scen.get('proj_vars', {}).items()) for scen in scenarios]  # list of [(hist_name, axis_name), ...]
    scen_hist_start = [0]
    flat_targets = []
    for spec in proj_specs:
        flat_targets.extend(spec)
        scen_hist_start.append(len(flat_targets))

    proj_var_names = {proj_var for _, proj_var in flat_targets}
    n_scens, n_cutsets = len(scenarios), len(cutsets)
    n_hists_per_cut = len(flat_targets)
    if n_hists_per_cut == 0:
        return [[{} for _ in range(n_scens)] for _ in range(n_cutsets)]

    with preserve_ranges(sparse):
        # Optional explicit global cuts (merged on top of any ranges already set on sparse)
        for var, limits in (global_sels or {}).items():
            set_range(sparse, axes, var, limits)

        # === 4B. Capture active global ranges & allocate flat output buffers ===
        g_ax, g_lo, g_hi = [], [], []
        for d in range(sparse.GetNdimensions()):
            axis = sparse.GetAxis(d)
            if axis.TestBit(ROOT.TAxis.kAxisRange):
                g_ax.append(d)
                g_lo.append(axis.GetFirst())
                g_hi.append(axis.GetLast())
        global_axes = np.asarray(g_ax or [0], dtype=np.int32)
        global_lo = np.asarray(g_lo or [0], dtype=np.int32)
        global_hi = np.asarray(g_hi or [0], dtype=np.int32)

        axis_specs = {var: _capture_axis_spec(sparse.GetAxis(axes[var])) for var in proj_var_names}
        hist_sizes = [axis_specs[var]['nbins'] + 2 for _, var in flat_targets]
        offsets, cursor = [], 0
        for _ in range(n_cutsets):
            for sz in hist_sizes:
                offsets.append(cursor)
                cursor += sz
        hist_offsets_full = np.asarray(offsets, dtype=np.int64)
        out_val = np.zeros(max(1, cursor), dtype=np.float64)
        out_err2 = np.zeros(max(1, cursor), dtype=np.float64)

        scen_axis_indices = sorted({axes[var] for scen in scenarios for var in scen.get('sels', {})})
        cut_axis_indices = sorted({axes[var] for cs in cutsets for var in cs if var in axes})
        proj_axes_all = np.asarray([axes[var] for _, var in flat_targets], dtype=np.int32)

        # === 4C. Run C++ kernel in <=64 x <=64 bitmask batches (multi-page pagination) ===
        for s0 in range(0, n_scens, 64):
            s_batch = scenarios[s0:s0 + 64]
            ns = len(s_batch)
            h_beg, h_end = scen_hist_start[s0], scen_hist_start[s0 + ns]
            n_batch_hists = h_end - h_beg
            if n_batch_hists == 0:
                continue

            batch_scen_start = np.asarray(
                [scen_hist_start[s0 + s] - h_beg for s in range(ns + 1)], dtype=np.int32
            )
            scen_ax_arr, scen_off_arr, scen_masks_arr = _build_mask_tables(
                sparse, axes, scen_axis_indices, [scen.get('sels', {}) for scen in s_batch], strict=True
            )
            batch_proj_axes = np.ascontiguousarray(proj_axes_all[h_beg:h_end])

            for k0 in range(0, n_cutsets, 64):
                c_batch = cutsets[k0:k0 + 64]
                nc = len(c_batch)
                cut_ax_arr, cut_off_arr, cut_masks_arr = _build_mask_tables(
                    sparse, axes, cut_axis_indices, c_batch, strict=False
                )
                batch_offsets = np.asarray(
                    [
                        hist_offsets_full[(k0 + k) * n_hists_per_cut + (h_beg + h)]
                        for k in range(nc)
                        for h in range(n_batch_hists)
                    ],
                    dtype=np.int64,
                )
                ROOT.fast_proj(
                    sparse,
                    len(g_ax), global_axes, global_lo, global_hi,
                    ns, len(scen_axis_indices), scen_ax_arr, scen_off_arr, scen_masks_arr,
                    nc, len(cut_axis_indices), cut_ax_arr, cut_off_arr, cut_masks_arr,
                    n_batch_hists, batch_scen_start, batch_proj_axes,
                    batch_offsets, out_val, out_err2,
                )

    # === 4D. Materialize TH1D objects from accumulated flat buffers ===
    results = []
    for k in range(n_cutsets):
        cut_res = []
        for s_idx, spec in enumerate(proj_specs):
            scen_res = {}
            h_base = scen_hist_start[s_idx]
            for local_i, (hist_name, var) in enumerate(spec):
                h_global = h_base + local_i
                start = int(hist_offsets_full[k * n_hists_per_cut + h_global])
                end = start + hist_sizes[h_global]
                scen_res[hist_name] = _build_th1d(
                    hist_name, axis_specs[var], out_val[start:end], out_err2[start:end]
                )
            cut_res.append(scen_res)
        results.append(cut_res)
    return results