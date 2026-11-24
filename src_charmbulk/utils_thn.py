import math
import sys
from pathlib import Path
SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR.parent / "utils"))
from data_model import get_sparse_dict
import ROOT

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
        elif name == 'centrality':
            if 'Cent' in axes:
                set_range(sparse, axes, 'Cent', value)
        elif name == 'axis_ranges':
            for variable, limits in value.items():
                set_range(sparse, axes, variable, limits)
        elif name in ('y_ranges', 'meanPtBins', 'centrality_bins', 'Resolution', 'inv_mass_bins'):
            continue  # these are used by the corresponding projection process
        else:
            raise ValueError(f'Unknown selection: {name}')

def apply_cutset(sparse, axes, cutset, pt_index):
    if cutset:
        for variable in ('ScoreBkg', 'ScorePrompt', 'ScoreFD'):
            if variable in cutset and variable in axes:
                set_range(sparse, axes, variable,
                          [cutset[variable]['min'][pt_index], cutset[variable]['max'][pt_index]])

def select_mc_category(sparse, axes, name):
    """Restrict the sparse to the requested MC category, using the given axes order.
    Args:
        sparse (ROOT.THnSparse): The input sparse.
        axes (dict): Dictionary mapping variable names to axis indices.
        name (str): The MC category name, e.g., 'RecoPrompt', 'RecoFD', 'RecoRefl', 'RecoReflPrompt', 'RecoReflFD', 'GenPrompt', 'GenFD'.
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
    elif name == "RecoReflPrompt":
        sparse.GetAxis(axes['CandType']).SetRange(3, 4)     # select reflection
        sparse.GetAxis(axes['Origin']).SetRange(2, 2)       # select prompt
    elif name == "RecoReflFD":
        sparse.GetAxis(axes['CandType']).SetRange(3, 4)     # select reflection
        sparse.GetAxis(axes['Origin']).SetRange(3, 3)       # select FD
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
    elif name in ('RecoPrompt', 'RecoFD', 'RecoRefl', 'RecoReflPrompt', 'RecoReflFD', 'GenPrompt', 'GenFD'):
        sparse, axes = get_mc_sparse(source, name, particle, preprocessed)
    else:
        raise ValueError(f'Unsupported sparse name: {name}')
    if sparse.GetNdimensions() != len(axes):
        raise ValueError(f'{name} axes do not match get_sparse_dict')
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
    """Return Bulk sparse and axes dictionary"""
    if preprocessed:
        sparse = source.Get('Bulk/hBulk')
        axes = get_sparse_dict('hBulk', particle)
    else:
        sparse = source.Get('hf-task-pt-fluc-charm-hadrons/hMeanPtTrkAllColls')
        axes = get_sparse_dict('hMeanPtTrkAllColls', particle)
    if not sparse:
        raise KeyError(f'Bulk missing from {source.GetName()} (preprocessed={preprocessed})')
    return sparse, axes

def get_mc_sparse(source, name, particle='Dzero', preprocessed=False):
    """Return MC sparse and axes dictionary"""
    if particle not in ('Dzero', 'D0'):
        raise ValueError(f'Configure the path for this {particle} species before using it')
    if preprocessed:
        sparse = source.Get(f'{name}/hSparse{name}')
    elif name in ('RecoPrompt', 'RecoFD', 'RecoRefl', 'RecoReflPrompt', 'RecoReflFD'):
        sparse = source.Get('hf-task-d0/hBdtScoreVsMassVsPtVsPtBVsYVsOriginVsD0Type')
    elif name in ('GenPrompt', 'GenFD'):
        sparse = source.Get('hf-task-d0/hSparseAcc')
    else:
        raise ValueError(f'Unknown MC sparse: {name}')

    if not sparse:
        raise KeyError(f'{name} missing from {source.GetName()} (preprocessed={preprocessed})')
    axes = get_sparse_dict(name, particle)
    if axes.get('Occ') == sparse.GetNdimensions(): # flook MC does not have the trailing Occ axis
        axes.pop('Occ')
    if name.startswith('Reco'): #TODO: check for the bdt score axes considering the recent changes, to be removed after the next release
        prompt_title = sparse.GetAxis(axes['ScorePrompt']).GetTitle().lower()
        feeddown_title = sparse.GetAxis(axes['ScoreFD']).GetTitle().lower()
        if 'non-prompt' in prompt_title or 'non-prompt' not in feeddown_title:
            raise ValueError(f'{name} score axis titles disagree with get_sparse_dict, check the tiles in {sparse.GetName()}')
    return sparse, axes
