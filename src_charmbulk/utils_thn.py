import math

from utils_data_model import (
    CORE_AXES,
    diff_axes,
    get_sparse_spec,
    resolve_axes_from_titles,
)
from utils_log import logger
import ROOT

_unmatched_warned = set()
_layout_warned = set()


def release_thn(obj):
    """Free THnSparse chunks immediately and transfer C++ ownership to Python."""
    if not obj:
        return
    if isinstance(obj, dict):
        for val in obj.values():
            if isinstance(val, ROOT.THnBase):
                release_thn(val)
        return
    if isinstance(obj, ROOT.THnBase):
        obj.Reset()
    ROOT.SetOwnership(obj, True)


def set_range(sparse, axes, variable, selected_range):
    """Set the range of the specified axis in the sparse
    Args:
        sparse (ROOT.THnSparse): The input sparse.
        axes (dict): Dictionary mapping variable names to axis indices.
        variable (str): The variable for which to set the range.
        range (list): A list of two floats representing the lower and upper bounds of the range.
    """
    if variable not in axes:
        raise ValueError(f'Axis {variable} not found in sparse axes: {list(axes.keys())}')
    low, high = map(float, selected_range)
    if not math.isfinite(low) or not math.isfinite(high) or high <= low:
        raise ValueError(f'Invalid {variable} interval: {selected_range}')
    axis = sparse.GetAxis(axes[variable])
    first = max(1, axis.FindFixBin(low + 1e-9), axis.GetFirst())
    last = min(axis.GetNbins(), axis.FindFixBin(high - 1e-9), axis.GetLast())
    if last < first:
        raise ValueError(f'Empty {variable} interval {selected_range} in {sparse.GetName()}')
    axis.SetRange(first, last)


def pack_selections(sels):
    """Pack the YAML selection entries into a dictionary."""
    if isinstance(sels, dict):
        return dict(sels)
    result = {}
    for entry in sels or []:
        if not isinstance(entry, dict) or len(entry) != 1:
            raise ValueError(f'Selection {entry} is not a single-key dictionary')
        if result.keys() & entry.keys():
            raise ValueError(f'Duplicate selection: {entry}')
        result.update(entry)
    return result


SCORE_CUT_AXES = {
    'bkg_cuts': 'ScoreBkg',
    'prompt_cuts': 'ScorePrompt',
    'fd_cuts': 'ScoreFD',
    'non-prompt_cuts': 'ScoreFD',
}


def extend_pt_selection(sels, n_pt):
    """Extend a pT-dependent selection list to ``n_pt`` entries (repeat last, trim extras)."""
    if not sels:
        raise ValueError('Empty pT-dependent selection')
    return (list(sels) + [sels[-1]] * n_pt)[:n_pt]


def apply_selections(sparse, axes, sels, pt_index, nPtbins):
    """Apply configured cuts on the axes available in this sparse."""
    if isinstance(sparse, dict):
        for key, sub_axes in axes.items():
            if key in sparse and isinstance(sparse[key], ROOT.THnBase):
                apply_selections(sparse[key], sub_axes, sels, pt_index, nPtbins)
        return

    selected = pack_selections(sels)
    if 'fd_cuts' in selected and 'non-prompt_cuts' in selected:
        raise ValueError('Specify fd_cuts or non-prompt_cuts, not both')
    for name, value in selected.items():
        if name in SCORE_CUT_AXES:  # pt-dependent cuts
            variable = SCORE_CUT_AXES[name]
            if variable in axes:
                value = extend_pt_selection(value, nPtbins)
                set_range(sparse, axes, variable, [0, value[pt_index]])
            else:
                logger.debug('%s: %s not in sparse %s axes (%s); skipping', name, variable, sparse.GetName(), sorted(axes))
        elif name == 'centrality':
            if 'Cent' in axes:
                set_range(sparse, axes, 'Cent', value)
            else:
                logger.warning('centrality: Cent not in sparse %s axes (%s); skipping', sparse.GetName(), sorted(axes))
        elif name == 'axis_ranges':
            for variable, limits in value.items():
                if variable in axes:
                    set_range(sparse, axes, variable, limits)
                else:
                    logger.warning(
                        'axis_ranges: %s not in sparse %s axes (%s); skipping',
                        variable, sparse.GetName(), sorted(axes),
                    )
        elif name in ('y_ranges', 'meanPtBins', 'centrality_bins', 'Resolution', 'inv_mass_bins'):
            # 'meanPtBins' kept for legacy compatibility; canonical location is proj_data_bulk.meanPtBins
            continue  # these are used by the corresponding projection process
        else:
            raise ValueError(f'Unknown selection: {name}')


def apply_cutset(sparse, axes, cutset, pt_index):
    if not cutset:
        return
    for variable in ('ScoreBkg', 'ScoreFD'):
        if variable in cutset:
            if variable not in axes:
                raise ValueError(
                    f'{variable} requested in cutset but not in sparse {sparse.GetName()} axes ({sorted(axes)})')
            set_range(sparse, axes, variable, [cutset[variable]['min'][pt_index], cutset[variable]['max'][pt_index]])
    if 'ScorePrompt' in cutset:
        if 'ScorePrompt' in axes:
            set_range(sparse, axes, 'ScorePrompt', [cutset['ScorePrompt']['min'][pt_index], cutset['ScorePrompt']['max'][pt_index]])
        else:
            low = cutset['ScorePrompt']['min'][pt_index]
            high = cutset['ScorePrompt']['max'][pt_index]
            if low > 0 or high < 1.0:  # 非平凡区间
                logger.warning('ScorePrompt cut requested but not in sparse %s axes (%s); skipping', sparse.GetName(), sorted(axes))
            else:
                logger.debug('ScorePrompt cut trivial and axis absent in sparse %s; skipping', sparse.GetName())


def select_mc_category(sparse, axes, name, particle='Dzero'):
    """Restrict the sparse to the requested MC category.

    Args:
        sparse (ROOT.THnSparse): The input sparse.
        axes (dict): Dictionary mapping variable names to axis indices.
        name (str): The MC sparse name, e.g. 'RecoPrompt', 'RecoFD', 'GenFD'.
        particle (str): Particle species alias; selects the SparseSpec.

    The fixed-bin ranges come from ``spec.category_cuts``; particles that store
    Prompt and FD as separate objects have no cuts and this becomes a no-op.
    """
    spec = get_sparse_spec(name, particle)
    for variable, (first, last) in spec.category_cuts.items():
        if variable not in axes:
            raise ValueError(
                f'{name}: category cut axis {variable} not in sparse {sparse.GetName()} axes ({sorted(axes)})')
        sparse.GetAxis(axes[variable]).SetRange(first, last)


from contextlib import contextmanager
@contextmanager
def preserve_ranges(sparse):
    """Save the current ranges of all axes in the sparse, and restore them after the context."""
    ranges = [(sparse.GetAxis(i).TestBit(ROOT.TAxis.kAxisRange),
               sparse.GetAxis(i).GetFirst(), sparse.GetAxis(i).GetLast())
              for i in range(sparse.GetNdimensions())]
    try:
        yield
    finally:
        for index, (selected, first, last) in enumerate(ranges):
            # reset the range with SetRange(0, 0) if it was not selected before, underflow is not considered
            sparse.GetAxis(index).SetRange(first, last) if selected else sparse.GetAxis(index).SetRange(0, 0)


def _resolve_mc_axes(sparse, spec, name):
    """Adopt title-resolved MC axes, warning once per layout; raise on required gaps."""
    titles = [sparse.GetAxis(index).GetTitle() for index in range(sparse.GetNdimensions())]
    resolved, unmatched = resolve_axes_from_titles(titles)
    required = set(spec.category_cuts).union(*(ax for _, ax in spec.preprocessed.values()))
    for index, title in unmatched:
        dup = next(iter(resolve_axes_from_titles([title])[0]), None)
        if dup in required:
            raise ValueError(
                f'{name}: axis title {title!r} at index {index} in {sparse.GetName()} ambiguously '
                f'duplicates required axis {dup!r}')
        key = (sparse.GetName(), index, title)
        if key not in _unmatched_warned:
            _unmatched_warned.add(key)
            logger.warning('Unrecognized axis title %r at index %d in %s', title, index, sparse.GetName())

    if spec.pinned_axes:
        pinned_overrides = []
        ndim = sparse.GetNdimensions()
        for variable in spec.pinned_axes:
            pinned_idx = spec.raw_axes.index(variable)
            if pinned_idx >= ndim:
                raise ValueError(
                    f'{name}: pinned axis {variable!r} index {pinned_idx} out of range for '
                    f'{sparse.GetName()} ({ndim} dims)')
            prev = resolved.get(variable)
            if prev != pinned_idx:
                pinned_overrides.append(f'{variable}:title={prev}->pinned={pinned_idx}')
            for other, idx in list(resolved.items()):
                if idx == pinned_idx and other != variable and other not in spec.pinned_axes:
                    del resolved[other]
            resolved[variable] = pinned_idx
        if pinned_overrides:
            key = (name, 'pinned', tuple(pinned_overrides))
            if key not in _layout_warned:
                _layout_warned.add(key)
                logger.warning('%s: pinned raw_axes override mismatched titles (%s)',
                               name, ', '.join(pinned_overrides))

    missing = sorted(required - set(resolved))
    if missing:
        raise ValueError(
            f'{name}: required axes {missing} missing from resolved raw axes {sorted(resolved)} '
            f'(diff: {diff_axes(spec.raw_axes, resolved)})')

    differences = diff_axes(spec.raw_axes, resolved)
    if differences:
        key = (name, tuple(differences))
        if key not in _layout_warned:
            _layout_warned.add(key)
            logger.warning('%s: raw axis layout differs from spec.raw_axes (%s); using resolved indices',
                           name, ', '.join(differences))
    return resolved


def _resolve_data_axes(obj, expected_axes):
    """Use O2 axis names, or the physical titles of older ROOT files."""
    if isinstance(obj, ROOT.TH1):
        axis_objects = (obj.GetXaxis(), obj.GetYaxis(), obj.GetZaxis())[:obj.GetDimension()]
    else:
        axis_objects = [obj.GetAxis(i) for i in range(obj.GetNdimensions())]
    axes = {}
    for index, axis in enumerate(axis_objects):
        variable = axis.GetName()
        if variable not in expected_axes:
            title = axis.GetTitle()
            variable = title if title in expected_axes else next(iter(resolve_axes_from_titles([title])[0]), None)
        if variable not in expected_axes:  # Older files may also contain a pT-product axis.
            continue
        if variable in axes:
            raise ValueError(
                f'{obj.GetName()}: duplicate axis {variable} at {axes[variable]} '
                f'({axis_objects[axes[variable]].GetTitle()!r}) and {index} ({axis.GetTitle()!r})'
            )
        axes[variable] = index
    missing = set(expected_axes) - axes.keys()
    if missing:
        titles = [axis.GetTitle() for axis in axis_objects]
        raise ValueError(f'{obj.GetName()}: missing required axes {sorted(missing)} (titles={titles})')
    if isinstance(obj, ROOT.TH1) and tuple(axes) != expected_axes:
        # The joint TH2 is also consumed directly via ProjectionX/Y by the CDF stage.
        raise ValueError(f'{obj.GetName()}: expected TH2 axes {expected_axes}, got {tuple(axes)}')
    return axes


def _validate_axes(obj, expected_axes, name, *, strict=False, pinned_axes=()):
    """Cross-check an object's axis titles against ``expected_axes`` and return ``{variable: index}``."""
    if isinstance(obj, ROOT.TH1):
        ndim = obj.GetDimension()
        titles = [obj.GetXaxis().GetTitle(), obj.GetYaxis().GetTitle(), obj.GetZaxis().GetTitle()][:ndim]
    else:
        ndim = obj.GetNdimensions()
        titles = [obj.GetAxis(index).GetTitle() for index in range(ndim)]
    if ndim != len(expected_axes):
        raise ValueError(
            f'{name}: sparse {obj.GetName()} has {ndim} axes, expected {len(expected_axes)} '
            f'from expected axes {list(expected_axes)}')

    axes = {variable: index for index, variable in enumerate(expected_axes)}
    resolved, unmatched = resolve_axes_from_titles(titles)
    for index, title in unmatched:
        dup = next(iter(resolve_axes_from_titles([title])[0]), None)
        if dup is None:
            continue
        msg = f'{name}: duplicate axis title {title!r} ({dup}) at index {index} in {obj.GetName()} ({titles})'
        if strict or dup in CORE_AXES or expected_axes[index] in CORE_AXES:
            raise ValueError(msg)
        logger.warning(msg)

    for variable, index in resolved.items():
        if axes.get(variable) == index:
            continue
        if (strict and expected_axes[index] == 'ScoreFD' and variable == 'ScorePrompt'
                and 'ScoreFD' in pinned_axes and 'ScorePrompt' in pinned_axes
                and 'ScorePrompt' not in axes):
            # 2023 pass4 O2 D0 Reco: ScoreFD holds the 'BDT score prompt.' slot by design.
            continue
        if variable not in axes:
            msg = (f'{name}: resolved axis {variable!r} at index {index} is not declared in expected axes '
                   f'{list(expected_axes)} in {obj.GetName()}')
            if strict or variable in CORE_AXES or expected_axes[index] in CORE_AXES:
                raise ValueError(msg)
            logger.warning('%s; ignoring', msg)
            continue
        msg = (f'{name}: axis title for {variable} at index {index} disagrees with expected index '
               f'{axes[variable]} in {obj.GetName()} ({titles})')
        if strict or variable in CORE_AXES or expected_axes[index] in CORE_AXES:
            raise ValueError(msg)
        logger.warning(msg)
    return axes


def get_sparse(source, name='CharmBulk', particle='Dzero', preprocessed=False):
    """Return ``(sparse, axes)`` for a declared sparse, raw or preprocessed."""
    spec = get_sparse_spec(name, particle)
    if preprocessed:
        bundle, axes_map = {}, {}
        try:
            for key, (path, prep_axes) in spec.preprocessed.items():
                obj = source.Get(path)
                if not obj:
                    raise KeyError(
                        f'{key} missing from {source.GetName()} (preprocessed=True); probed {[path]}')
                if isinstance(obj, ROOT.TH1):
                    obj.SetDirectory(0)
                if isinstance(obj, ROOT.TObject):
                    ROOT.SetOwnership(obj, True)
                bundle[key] = obj
                if spec.prep in ('data', 'bulk'):
                    axes_map[key] = _resolve_data_axes(obj, prep_axes)
                else:
                    axes_map[key] = _validate_axes(obj, prep_axes, key, strict=True, pinned_axes=spec.pinned_axes)
        except BaseException:
            release_thn(bundle)
            raise
        if len(spec.preprocessed) == 1:
            only_key = next(iter(spec.preprocessed))
            return bundle[only_key], axes_map[only_key]
        return bundle, axes_map

    sparse = None
    for path in spec.raw_paths:
        candidate = source.Get(path)
        if candidate:
            sparse = candidate
            break
    if not sparse:
        raise KeyError(
            f'{name} missing from {source.GetName()} (preprocessed=False); probed {list(spec.raw_paths)}')
    if isinstance(sparse, ROOT.TH1):
        sparse.SetDirectory(0)
    if isinstance(sparse, ROOT.TObject):
        ROOT.SetOwnership(sparse, True)
    if spec.prep in ('data', 'bulk'):
        return sparse, _resolve_data_axes(sparse, spec.raw_axes)
    if spec.auto_resolve:
        return sparse, _resolve_mc_axes(sparse, spec, name)
    return sparse, _validate_axes(sparse, spec.raw_axes, name, strict=False, pinned_axes=spec.pinned_axes)
