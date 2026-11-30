import math
from utils_data_model import get_sparse_dict, BULK_3D_AXES, derived_axes, resolve_axes_from_titles
from utils_log import logger
import ROOT

#TODO: using META.yaml to store the axis order for each sparse type

_unmatched_warned = set()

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

def select_mc_category(sparse, axes, name):
    """Restrict the sparse to the requested MC category, using the given axes order.
    Args:
        sparse (ROOT.THnSparse): The input sparse.
        axes (dict): Dictionary mapping variable names to axis indices.
        name (str): The MC category name, e.g., 'RecoPrompt', 'RecoFD', 'RecoRefl', 'GenPrompt', 'GenFD'.
    Returns:
        None
    """
    if name == "RecoPrompt":
        sparse.GetAxis(axes['Origin']).SetRange(2, 2)       # select prompt
        sparse.GetAxis(axes['CandType']).SetRange(1, 2)     # select signal
    elif name == "RecoFD":
        sparse.GetAxis(axes['Origin']).SetRange(3, 3)       # select non-prompt
        sparse.GetAxis(axes['CandType']).SetRange(1, 2)     # select signal
    elif name == "RecoRefl":
        sparse.GetAxis(axes['CandType']).SetRange(3, 4)     # select reflection
    elif name == "GenPrompt":
        sparse.GetAxis(axes['Origin']).SetRange(2, 2)       # select prompt
    elif name == "GenFD":
        sparse.GetAxis(axes['Origin']).SetRange(3, 3)       # select non-prompt
    else:
        raise ValueError(f'Unknown MC category: {name}')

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

def get_sparse(source, name='CharmBulk', particle='Dzero', preprocessed=False):
    """Return sparse and axes dictionary, master function for all sparse types"""
    if name == 'CharmBulk':
        sparse, axes = get_charmbulk(source, particle, preprocessed)
    elif name == 'Bulk':
        sparse, axes = get_bulk(source, particle, preprocessed)
    elif name in ('RecoPrompt', 'RecoFD', 'RecoRefl', 'GenPrompt', 'GenFD'):
        sparse, axes = get_mc_sparse(source, name, particle, preprocessed)
    else:
        raise ValueError(f'Unsupported sparse name: {name}')
    # if sparse.GetNdimensions() != len(axes):
    #     raise ValueError(f'{name} axes do not match get_sparse_dict')
    return sparse, axes

def get_charmbulk(source, particle='Dzero', preprocessed=False):
    """Return CharmBulk sparse and axes dictionary"""
    if preprocessed:
        sparse = source.Get('CharmBulk/hCharmBulk')
        axes = get_sparse_dict('hCharmBulk', particle)
    else:
        sparse = source.Get('hf-task-pt-fluc-charm-hadrons/hCharmBulkCorrelations')
        axes = get_sparse_dict('hCharmBulkCorrelations', particle)
    if not sparse:
        raise KeyError(f'CharmBulk missing from {source.GetName()} (preprocessed={preprocessed})')
    return sparse, axes


def get_bulk(source, particle='Dzero', preprocessed=False):
    """Return Bulk sparse(s) and axes dictionary."""
    if preprocessed:
        haxb = source.Get('Bulk/hMeanPtAxB')
        if not haxb:
            raise KeyError(f'Bulk/hMeanPtAxB missing from {source.GetName()}')
        haxb.SetDirectory(0)
        ROOT.SetOwnership(haxb, True)

        sparses, axes = {'hMeanPtAxB': haxb}, {}
        for side, (sparse_name, axes_names) in BULK_3D_AXES.items():
            sparse = source.Get(f'Bulk/{sparse_name}')
            if not sparse:
                raise KeyError(f'Bulk/{sparse_name} missing from {source.GetName()}')
            ROOT.SetOwnership(sparse, True)
            sparses[side] = sparse
            axes[side] = {name: i for i, name in enumerate(axes_names)}
        return sparses, axes

    sparse = source.Get('hf-task-pt-fluc-charm-hadrons/hMeanPtTrkAllColls')
    if not sparse:
        raise KeyError(f'Bulk missing from {source.GetName()} (preprocessed={preprocessed})')
    return sparse, get_sparse_dict('hMeanPtTrkAllColls', particle)


def get_mc_sparse(source, name, particle='Dzero', preprocessed=False):
    """Return MC sparse and axes dictionary"""
    if particle not in ('Dzero', 'D0'):
        raise ValueError(f'Configure the path for this {particle} species before using it')
    if name not in derived_axes:
        raise ValueError(f'Unknown MC sparse: {name}')
    if preprocessed:
        sparse = source.Get(f'{name}/hSparse{name}')
    elif name in ('RecoPrompt', 'RecoFD', 'RecoRefl'):
        sparse = source.Get('hf-task-d0/hBdtScoreVsMassVsPtVsPtBVsYVsOriginVsD0Type')
    elif name in ('GenPrompt', 'GenFD'):
        sparse = source.Get('hf-task-d0/hSparseAcc')

    if not sparse:
        raise KeyError(f'{name} missing from {source.GetName()} (preprocessed={preprocessed})')

    if preprocessed and sparse.GetNdimensions() != len(derived_axes[name]):
        raise ValueError(
            f'{name} preprocessed sparse has {sparse.GetNdimensions()} axes, '
            f'expected {len(derived_axes[name])} from derived_axes {derived_axes[name]}')

    titles = [sparse.GetAxis(i).GetTitle() for i in range(sparse.GetNdimensions())]
    axes, unmatched = resolve_axes_from_titles(titles)
    for index, title in unmatched:
        key = (sparse.GetName(), index, title)
        if key not in _unmatched_warned:
            _unmatched_warned.add(key)
            logger.warning('Unrecognized axis title %r at index %d in %s', title, index, sparse.GetName())
    return sparse, axes
