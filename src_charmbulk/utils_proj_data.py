"""DATA projections for candidate and all-collision charm-bulk sparses."""
from array import array
from pathlib import Path
import warnings
import ROOT

from utils_common import bin_label, mean_pt_bins, run_directory
from utils_label import SIDES
from utils_list import list_files
from utils_thn import get_sparse, set_range, preserve_ranges, pack_selections, apply_selections, apply_cutset


def load_sparse(config, process, name, pt_index=None):
    """Load one sparse by name and apply its selections.

    ``name`` selects the sparse.  Bulk is event-level (no D-meson pT splitting),
    while candidate sparses are restricted to ``ptbins[pt_index:pt_index+2]``.
    """
    particle = config.get('Dmeson', 'Dzero')
    nPtBins = len(config['ptbins']) - 1
    is_bulk = name == 'Bulk'
    low, high = (None, None) if is_bulk else config['ptbins'][pt_index:pt_index + 2]
    folder = 'bulk' if is_bulk else bin_label(low, high)

    ### LOAD PREPROCESSED ###
    if process.get('preprocessed', False):
        directory = run_directory(config) / 'preprocess'
        filename = directory / folder / 'DATA' / f'AnalysisResults_{folder}.root'
        with ROOT.TFile.Open(str(filename), 'READ') as AR:
            sparse, axes = get_sparse(AR, name=name, particle=particle, preprocessed=True)
            return sparse.Clone(), axes

    ### LOAD AND MERGE RAW ###
    if process.get('files'):
        inputs = [dict(files=process['files'], selections=process.get('input_selections'))]
    else:
        inputs = [entry for entry in config['preprocess']['inputs'] if name in entry['sparses']]
        if not inputs and is_bulk:  # bulk shares the candidate AnalysisResults file
            inputs = [entry for entry in config['preprocess']['inputs'] if 'CharmBulk' in entry['sparses']]
    if not inputs:
        raise ValueError(f'No {name} input configured')

    sparse = None
    for entry in inputs:
        for filename in list_files(entry['files'], suffix='.root'):
            with ROOT.TFile.Open(str(filename), 'READ') as AR:
                current, axes = get_sparse(AR, name=name, particle=particle, preprocessed=False)
                if not is_bulk:
                    set_range(current, axes, 'Pt', [low, high])
                apply_selections(current, axes, entry.get('selections'), 0 if is_bulk else pt_index, nPtBins)
                # Add ignores axis ranges: project each selected input before merging.
                kept_axes = array('i', range(current.GetNdimensions()))
                selected = current.Projection(len(kept_axes), kept_axes, 'EO')
                if sparse is None:
                    sparse = selected
                else:
                    sparse.Add(selected)
    return sparse, axes

def proj_data(config, process, cutset, output):
    """Standard candidate projection: one histogram per requested variable and D pT bin."""
    nPtBins = len(config['ptbins']) - 1
    for index, (low, high) in enumerate(zip(config['ptbins'][:-1], config['ptbins'][1:])):
        sparse, axes = load_sparse(config, process, 'CharmBulk', index)
        set_range(sparse, axes, 'Pt', [low, high])
        apply_selections(sparse, axes, process.get('selections'), index, nPtBins)
        apply_cutset(sparse, axes, cutset, index)

        label = bin_label(low, high)
        target = output.GetDirectory(label) or output.mkdir(label)
        for variable in process.get('ProjVars', ['Mass', 'Pt']):
            target.WriteTObject(sparse.Projection(axes[variable], 'E'), f'h{variable}Data', 'Overwrite')


def proj_data_charmbulk(config, process, cutset, output):
    """Project candidate mass, pT and opposite-side mean pT for each side/range."""
    nPtBins = len(config['ptbins']) - 1
    sels = pack_selections(process.get('selections'))
    side_ranges, mean_edges = sels['y_ranges'], sels['meanPtBins']
    if len(side_ranges) != 2:
        raise ValueError('Charm-bulk data requires two y_ranges')

    for index, (low, high) in enumerate(zip(config['ptbins'][:-1], config['ptbins'][1:])):
        ### LOAD SPARSE AND APPLY CANDIDATE SELECTIONS ###
        sparse, axes = load_sparse(config, process, 'CharmBulk', index)
        set_range(sparse, axes, 'Pt', [low, high])
        apply_selections(sparse, axes, sels, index, nPtBins)
        apply_cutset(sparse, axes, cutset, index)
        label = bin_label(low, high)
        pt_directory = output.GetDirectory(label) or output.mkdir(label)

        ### PROJECT EACH SIDE AND MEAN PT RANGE ###
        for side_index, side in enumerate(SIDES):
            same = ('MeanPtA', 'MeanPtB')[side_index]
            opposite = ('MeanPtB', 'MeanPtA')[side_index]
            side_directory = pt_directory.GetDirectory(side) or pt_directory.mkdir(side)
            for mean_low, mean_high in zip(mean_edges[:-1], mean_edges[1:]):
                mean_label = bin_label(mean_low, mean_high, 100)
                target = side_directory.GetDirectory(mean_label) or side_directory.mkdir(mean_label)
                with preserve_ranges(sparse):
                    set_range(sparse, axes, 'Eta', side_ranges[side_index])
                    set_range(sparse, axes, same, [mean_low, mean_high])
                    target.WriteTObject(sparse.Projection(axes['Mass'], 'E'), 'hMassData', 'Overwrite')
                    target.WriteTObject(sparse.Projection(axes['Pt'], 'E'), 'hPtData', 'Overwrite')
                    target.WriteTObject(sparse.Projection(axes[opposite], 'E'), 'hMeanPtOpposite', 'Overwrite')


def proj_data_sp(config, process, cutset, output):
    warnings.warn('TODO: proj_data_sp is not implemented; no SP result is produced')


def project_bulk(sparse, axes, process, output, config):
    """Project the per-range opposite-side mean pT vs NTracks, plus the full-sample joint."""
    sels = pack_selections(process.get('selections'))
    candidate_edges = mean_pt_bins(config)
    mean_edges = sels.get('meanPtBins', candidate_edges)
    if mean_edges != candidate_edges:
        raise ValueError('Bulk and candidate mean-pT interval edges must match')
    for index, side in enumerate(SIDES):
        selection_axis = process.get('range_axes', ['MeanPtA', 'MeanPtB'])[index]
        mean_axis = process.get('mean_axes', ['MeanPtB', 'MeanPtA'])[index]
        track_axis = process.get('track_axes', ['NTracksB', 'NTracksA'])[index]
        side_directory = output.GetDirectory(side) or output.mkdir(side)
        for low, high in zip(mean_edges[:-1], mean_edges[1:]):
            label = bin_label(low, high, 100)
            target = side_directory.GetDirectory(label) or side_directory.mkdir(label)
            with preserve_ranges(sparse):
                set_range(sparse, axes, selection_axis, [low, high])
                # ROOT two-axis projection takes (Y, X): X = mean pT, Y = NTracks.
                distribution = sparse.Projection(axes[track_axis], axes[mean_axis], 'E')
                target.WriteTObject(distribution, 'hMeanPtVsNTrk', 'Overwrite')

    # full-sample MeanPtA x MeanPtB joint for the exact global sigma
    output.WriteTObject(sparse.Projection(axes['MeanPtB'], axes['MeanPtA'], 'E'),
                        'hMeanPtAxB', 'Overwrite')
    output.WriteTObject(sparse.Projection(axes['MeanPtA'], 'E'), 'hMeanPtA', 'Overwrite')
    output.WriteTObject(sparse.Projection(axes['MeanPtB'], 'E'), 'hMeanPtB', 'Overwrite')


def proj_data_bulk(config, process):
    """Bulk is an event-level process: run once, outside the candidate pT/cutset loops."""
    ROOT.TH1.AddDirectory(False)
    sparse, axes = load_sparse(config, process, 'Bulk')
    apply_selections(sparse, axes, process.get('selections'), 0, len(config['ptbins']) - 1)
    directory = run_directory(config) / 'projs' / 'proj_bulk'
    directory.mkdir(parents=True, exist_ok=True)
    with ROOT.TFile.Open(str(directory / 'proj_bulk.root'), 'RECREATE') as output:
        project_bulk(sparse, axes, process, output, config)
