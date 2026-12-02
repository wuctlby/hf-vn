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


def apply_selections(sparse, axes, sels, pt_index, nPtbins):
    """Apply configured cuts on the axes available in this sparse."""
    if isinstance(sparse, dict):
        for key, sub_axes in axes.items():
            if key in sparse and isinstance(sparse[key], ROOT.THnBase):
                apply_selections(sparse[key], sub_axes, sels, pt_index, nPtbins)
        return

    def _extend_sel(sels, nPtBins):
        """Extend the selection with given nPtBins
        
        Extension rules:
            - if `len(sel) == 1`, extend it to nPtBins;
            - if `len(sel) < nPtBins`, extend it with the last value to nPtBins;
            - if `len(sel) > nPtBins`, nothing to do.
        """
        if not sels:
            raise ValueError('Empty pT-dependent selection')
        if len(sels) == 1:
            sels = [sels[0]] * nPtBins
        elif len(sels) < nPtBins:
            sels = list(sels) + [sels[-1]] * (nPtBins - len(sels))
        return sels

    selected = pack_selections(sels)
    if 'fd_cuts' in selected and 'non-prompt_cuts' in selected:
        raise ValueError('Specify fd_cuts or non-prompt_cuts, not both')
    for name, value in selected.items():
        if name in ('bkg_cuts', 'prompt_cuts', 'fd_cuts', 'non-prompt_cuts'): # pt-dependent cuts
            variable = {'bkg_cuts': 'ScoreBkg', 
                        'prompt_cuts': 'ScorePrompt',
                        'fd_cuts': 'ScoreFD',
                        'non-prompt_cuts': 'ScoreFD'}[name] # map to sparse axis
            if variable in axes:
                value = _extend_sel(value, nPtbins)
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


def _probe(source, paths, name, preprocessed):
    """Return the first non-empty object among ``paths`` (ordered candidates)."""
    for path in paths:
        sparse = source.Get(path)
        if sparse:
            return sparse
    raise KeyError(
        f'{name} missing from {source.GetName()} (preprocessed={preprocessed}); probed {list(paths)}')


def _axis_titles(sparse):
    return [sparse.GetAxis(index).GetTitle() for index in range(sparse.GetNdimensions())]


def _required_axes(spec):
    required = set(spec.category_cuts)
    for _, derived_axes in spec.derived.values():
        required.update(derived_axes)
    return required


def _single_title_variable(title):
    """Variable name a single axis title maps to, or None (duplicates cannot occur)."""
    axes, _ = resolve_axes_from_titles([title])
    return next(iter(axes), None)


def _derived_axes(spec, name):
    entry = spec.derived.get(name)
    if entry is None:
        raise ValueError(f'{name}: no derived output declared for this sparse (declared: {sorted(spec.derived)})')
    return entry


def _resolve_mc_axes(sparse, spec, name):
    """Adopt title-resolved MC axes, warning once per layout; raise on required gaps."""
    titles = _axis_titles(sparse)
    resolved, unmatched = resolve_axes_from_titles(titles)
    required = _required_axes(spec)
    for index, title in unmatched:
        variable = _single_title_variable(title)
        if variable in required:
            raise ValueError(
                f'{name}: axis title {title!r} at index {index} in {sparse.GetName()} ambiguously '
                f'duplicates required axis {variable!r}')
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


def _validate_data_axes(sparse, spec, name):
    """Trust ``raw_axes`` for DATA and cross-check the titles that can be recognized."""
    ndim = sparse.GetNdimensions()
    if ndim != len(spec.raw_axes):
        raise ValueError(
            f'{name}: raw sparse {sparse.GetName()} has {ndim} axes, expected {len(spec.raw_axes)} '
            f'from raw_axes {list(spec.raw_axes)}')
    axes = {variable: index for index, variable in enumerate(spec.raw_axes)}
    titles = _axis_titles(sparse)
    resolved, _ = resolve_axes_from_titles(titles)
    for variable, index in resolved.items():
        if variable not in axes:
            logger.warning('%s: resolved axis %r at index %d is not declared in raw_axes %s; ignoring',
                           name, variable, index, list(spec.raw_axes))
            continue
        if axes[variable] == index:
            continue
        message = (f'{name}: axis title for {variable} at index {index} disagrees with raw_axes index '
                   f'{axes[variable]} in {sparse.GetName()} ({titles})')
        if variable in CORE_AXES:
            raise ValueError(message)
        logger.warning(message)
    return axes


def _validate_preprocessed_axes(sparse, spec, name):
    _, derived_axes = _derived_axes(spec, name)
    axes = {variable: index for index, variable in enumerate(derived_axes)}
    if sparse.GetNdimensions() != len(axes):
        raise ValueError(
            f'{name}: preprocessed sparse {sparse.GetName()} has {sparse.GetNdimensions()} axes, '
            f'expected {len(axes)} from derived axes {list(derived_axes)}')
    return axes


def _get_preprocessed_bundle(source, spec, name):
    """Load every derived object of a multi-output spec (Bulk), with its own axes."""
    bundle, axes = {}, {}
    for key, (path, derived_axes) in spec.derived.items():
        obj = _probe(source, (path,), key, preprocessed=True)
        if isinstance(obj, ROOT.THnBase):
            ROOT.SetOwnership(obj, True)
        else:
            obj.SetDirectory(0)
            ROOT.SetOwnership(obj, True)
        bundle[key] = obj
        axes[key] = {variable: index for index, variable in enumerate(derived_axes)}
    return bundle, axes


def get_sparse(source, name='CharmBulk', particle='Dzero', preprocessed=False):
    """Return ``(sparse, axes)`` for a declared sparse, raw or preprocessed."""
    spec = get_sparse_spec(name, particle)
    if preprocessed:
        if len(spec.derived) > 1:
            return _get_preprocessed_bundle(source, spec, name)
        path, _ = _derived_axes(spec, name)
        sparse = _probe(source, (path,), name, preprocessed=True)
        return sparse, _validate_preprocessed_axes(sparse, spec, name)

    sparse = _probe(source, spec.raw_paths, name, preprocessed=False)
    if spec.auto_resolve:
        return sparse, _resolve_mc_axes(sparse, spec, name)
    return sparse, _validate_data_axes(sparse, spec, name)
