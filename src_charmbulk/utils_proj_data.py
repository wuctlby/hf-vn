"""DATA projections for candidate and all-collision charm-bulk sparses."""
import warnings
import ROOT

from utils_common import bin_label, mean_pt_bins, run_directory, write_object
from utils_label import SIDES
from utils_list import list_files
from utils_thn import (
    apply_cutset,
    apply_selections,
    get_sparse,
    pack_selections,
    preserve_ranges,
    release_thn,
    set_range,
)
from kernels.utils_fast_proj import fast_projection


def _accumulate_hist(store, key, hist):
    """Accumulate projected TH1/TH2 across files with Python ownership."""
    hist.SetDirectory(0)
    ROOT.SetOwnership(hist, True)
    if key not in store:
        store[key] = hist
    else:
        store[key].Add(hist)


def load_sparse(config, process, name, pt_index=None):
    """Stream (sparse, axes) one input file at a time and release after each file.

    ``name`` selects the sparse. Bulk is event-level (no D-meson pT splitting),
    while candidate sparses are restricted to ``ptbins[pt_index:pt_index+2]``.
    """
    particle = config.get('Dmeson', 'Dzero')
    n_pt_bins = len(config['ptbins']) - 1
    is_bulk = name == 'Bulk'
    low, high = (None, None) if is_bulk else config['ptbins'][pt_index:pt_index + 2]
    folder = 'bulk' if is_bulk else bin_label(low, high)
    preprocessed = bool(process.get('preprocessed', False))

    # Resolve (filename, input_selections) pairs upfront
    if preprocessed:
        directory = run_directory(config) / 'preprocess' / folder / 'DATA'
        files = sorted(
            p for p in directory.glob(f'AnalysisResults_{folder}*.root')
            if not p.name.endswith('.partial.root')
        )
        if not files:
            raise FileNotFoundError(f'No preprocessed {name} sparse under {directory}')
        items = [(filename, None) for filename in files]
    else:
        if process.get('files'):
            inputs = [dict(files=process['files'], selections=process.get('input_selections'))]
        else:
            inputs = [entry for entry in config['preprocess']['inputs'] if name in entry['sparses']]
            if not inputs and is_bulk:  # bulk shares the candidate AnalysisResults file
                inputs = [entry for entry in config['preprocess']['inputs'] if 'CharmBulk' in entry['sparses']]
        if not inputs:
            raise ValueError(f'No {name} input configured')
        items = [
            (filename, entry.get('selections'))
            for entry in inputs
            for filename in list_files(entry['files'], suffix='.root')
        ]
        if not items:
            raise ValueError(f'No {name} input loaded')

    # Stream one file at a time and release its THnSparse immediately after use
    for filename, input_selections in items:
        sparse = None
        try:
            ar_file = ROOT.TFile.Open(str(filename), 'READ')
            if not ar_file or ar_file.IsZombie():
                raise OSError(f'Cannot open ROOT file: {filename}')
            try:
                sparse, axes = get_sparse(ar_file, name=name, particle=particle, preprocessed=preprocessed)
                if not isinstance(sparse, dict):
                    ROOT.SetOwnership(sparse, True)
            finally:
                ar_file.Close()

            if not preprocessed:
                if not is_bulk:
                    set_range(sparse, axes, 'Pt', [low, high])
                apply_selections(sparse, axes, input_selections, 0 if is_bulk else pt_index, n_pt_bins)
            yield sparse, axes
        finally:
            release_thn(sparse)
            del sparse


def proj_data(config, process, cutset, output):
    """Standard candidate projection: one histogram per requested variable and D pT bin."""
    n_pt_bins = len(config['ptbins']) - 1
    proj_vars = process.get('ProjVars', ['Mass', 'Pt'])
    for index, (low, high) in enumerate(zip(config['ptbins'][:-1], config['ptbins'][1:])):
        label = bin_label(low, high)
        store = {}
        for sparse, axes in load_sparse(config, process, 'CharmBulk', index):
            set_range(sparse, axes, 'Pt', [low, high])
            apply_selections(sparse, axes, process.get('selections'), index, n_pt_bins)
            apply_cutset(sparse, axes, cutset, index)
            for variable in proj_vars:
                _accumulate_hist(store, f'h{variable}Data', sparse.Projection(axes[variable], 'E'))
        for hist_name, hist in store.items():
            write_object(output, label, hist, hist_name)


def proj_data_charmbulk(config, process, cutset, output):
    """Project candidate mass, pT and opposite-side mean pT for each side/range."""
    n_pt_bins = len(config['ptbins']) - 1
    sels = pack_selections(process.get('selections'))
    side_ranges, mean_edges = sels['y_ranges'], sels['meanPtBins']
    if len(side_ranges) != 2:
        raise ValueError('Charm-bulk data requires two y_ranges')

    # for index, (low, high) in enumerate(zip(config['ptbins'][:-1], config['ptbins'][1:])):
    #     label = bin_label(low, high)
    #     store = {}
    #     for sparse, axes in load_sparse(config, process, 'CharmBulk', index):
    #         set_range(sparse, axes, 'Pt', [low, high])
    #         apply_selections(sparse, axes, sels, index, n_pt_bins)
    #         apply_cutset(sparse, axes, cutset, index)

    #         for side_index, side in enumerate(SIDES):
    #             same = ('MeanPtA', 'MeanPtB')[side_index]
    #             opposite = ('MeanPtB', 'MeanPtA')[side_index]
    #             for mean_low, mean_high in zip(mean_edges[:-1], mean_edges[1:]):
    #                 subdir = f'{label}/{side}/{bin_label(mean_low, mean_high, 100)}'
    #                 with preserve_ranges(sparse):
    #                     set_range(sparse, axes, 'Eta', side_ranges[side_index])
    #                     set_range(sparse, axes, same, [mean_low, mean_high])
    #                     _accumulate_hist(store, (subdir, 'hMassData'), sparse.Projection(axes['Mass'], 'E'))
    #                     _accumulate_hist(store, (subdir, 'hPtData'), sparse.Projection(axes['Pt'], 'E'))
    #                     _accumulate_hist(store, (subdir, 'hMeanPtOpposite'), sparse.Projection(axes[opposite], 'E'))
    #     for (subdir, hist_name), hist in store.items():
    #         write_object(output, subdir, hist, hist_name)

# build side x meanPt bins scenarios
    scenarios, rel_dirs = [], []
    for side_index, side in enumerate(SIDES):
        same = ('MeanPtA', 'MeanPtB')[side_index]
        opposite = ('MeanPtB', 'MeanPtA')[side_index]
        for mean_low, mean_high in zip(mean_edges[:-1], mean_edges[1:]):
            rel_dirs.append(f'{side}/{bin_label(mean_low, mean_high, 100)}')
            scenarios.append({
                'sels': {
                    'Eta': side_ranges[side_index],
                    same: [mean_low, mean_high],
                },
                'proj_vars': {
                    'hMassData': 'Mass',
                    'hPtData': 'Pt',
                    'hMeanPtOpposite': opposite,
                },
            })

    for i_pt, (low, high) in enumerate(zip(config['ptbins'][:-1], config['ptbins'][1:])):
        label = bin_label(low, high)
        store = {}

        cutset_sels = (
            {
                var: [cutset[var]['min'][i_pt], cutset[var]['max'][i_pt]]
                for var in ('ScoreBkg', 'ScorePrompt', 'ScoreFD')
                if var in cutset
            }
            if cutset else {}
        )

        for sparse, axes in load_sparse(config, process, 'CharmBulk', i_pt):
            set_range(sparse, axes, 'Pt', [low, high])
            apply_selections(sparse, axes, sels, i_pt, n_pt_bins)
            projects = fast_projection(sparse, axes, scenarios, [cutset_sels])[0]
            for rel_dir, hist_map in zip(rel_dirs, projects):
                subdir = f'{label}/{rel_dir}'
                # merge histograms with the same name
                for hist_name, hist in hist_map.items():
                    _accumulate_hist(store, (subdir, hist_name), hist)

        for (subdir, hist_name), hist in store.items():
            write_object(output, subdir, hist, hist_name)

def proj_data_sp(config, process, cutset, output):
    warnings.warn('TODO: proj_data_sp is not implemented; no SP result is produced')


def proj_data_bulk(config, process):
    """Bulk is an event-level process: run once, outside the candidate pT/cutset loops."""
    ROOT.TH1.AddDirectory(False)
    sels = pack_selections(process.get('selections'))
    candidate_edges = mean_pt_bins(config)
    mean_edges = sels.get('meanPtBins', candidate_edges)
    if mean_edges != candidate_edges:
        raise ValueError('Bulk and candidate mean-pT interval edges must match')

    range_axes = process.get('range_axes', ['MeanPtA', 'MeanPtB'])
    mean_axes = process.get('mean_axes', ['MeanPtB', 'MeanPtA'])
    track_axes = process.get('track_axes', ['NTracksB', 'NTracksA'])
    n_pt_bins = len(config['ptbins']) - 1

    store = {}
    for bulk, bulk_axes in load_sparse(config, process, 'Bulk'):
        apply_selections(bulk, bulk_axes, sels, 0, n_pt_bins)
        is_bundle = isinstance(bulk, dict)
        for index, side in enumerate(SIDES):
            sparse, axes = (bulk[side], bulk_axes[side]) if is_bundle else (bulk, bulk_axes)
            selection_axis = range_axes[index]
            mean_axis = mean_axes[index]
            track_axis = track_axes[index]
            for low, high in zip(mean_edges[:-1], mean_edges[1:]):
                subdir = f'{side}/{bin_label(low, high, 100)}'
                with preserve_ranges(sparse):
                    set_range(sparse, axes, selection_axis, [low, high])
                    # ROOT two-axis projection takes (Y, X): X = mean pT, Y = NTracks.
                    _accumulate_hist(
                        store,
                        (subdir, 'hMeanPtVsNTrk'),
                        sparse.Projection(axes[track_axis], axes[mean_axis], 'E'),
                    )
                    # Project the same-side mean pT over the identical mean/track cells.
                    for variable in (mean_axis, track_axis):
                        axis = sparse.GetAxis(axes[variable])
                        axis.SetRange(max(1, axis.GetFirst()), min(axis.GetNbins(), axis.GetLast()))
                    _accumulate_hist(
                        store,
                        (subdir, 'hMeanPtSame'),
                        sparse.Projection(axes[selection_axis], 'E'),
                    )

        # Full-sample MeanPtA x MeanPtB joint for the exact global sigma
        h_axb = bulk['hMeanPtAxB'] if is_bundle else bulk.Projection(bulk_axes['MeanPtB'], bulk_axes['MeanPtA'], 'E')
        _accumulate_hist(store, ('', 'hMeanPtAxB'), h_axb)

    # Marginal 1D distributions from the accumulated 2D joint
    joint = store[('', 'hMeanPtAxB')]
    _accumulate_hist(store, ('', 'hMeanPtA'), joint.ProjectionX('hMeanPtA', 0, -1, 'e'))
    _accumulate_hist(store, ('', 'hMeanPtB'), joint.ProjectionY('hMeanPtB', 0, -1, 'e'))

    directory = run_directory(config) / 'projs' / 'proj_bulk'
    directory.mkdir(parents=True, exist_ok=True)
    with ROOT.TFile.Open(str(directory / 'proj_bulk.root'), 'RECREATE') as output:
        for (subdir, hist_name), hist in store.items():
            write_object(output, subdir, hist, hist_name)