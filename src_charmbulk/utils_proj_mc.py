"""MC mass/pT projections and optional D/B weights."""
from array import array
import math
import ROOT
from utils_thn import (get_sparse, select_mc_category, preserve_ranges, set_range,
                       apply_selections, apply_cutset, pack_selections, release_thn)
from utils_common import bin_label, histogram, preprocessed_files
from utils_data_model import get_sparse_spec
from utils_label import SIDES
from utils_list import list_files
from utils_log import logger


def load_mc(config, process, pt_index, cuts=None):
    """Stream (name, sparse, axes) one MC category at a time and release after use."""
    low, high = config['ptbins'][pt_index:pt_index + 2]
    nPtBins = len(config['ptbins']) - 1
    particle = config.get('Dmeson', 'Dzero')
    names = process.get('sparses')
    if names is None:
        names = list(dict.fromkeys(
            name for entry in config['preprocess']['inputs']
            for name in entry['sparses'] if name.startswith(('Reco', 'Gen'))
        ))
    if not names:
        raise ValueError('No MC sparse names configured')

    ### LOAD PREPROCESSED MC ###
    if process.get('preprocessed', False):
        targets = {get_sparse_spec(name, particle).prep for name in names}
        if len(targets) != 1:
            raise ValueError(f'MC sparses {names} span multiple preprocess targets {sorted(targets)}')
        target = next(iter(targets))
        files = preprocessed_files(config, target, pt_range=(low, high), cuts=cuts)
        for name in names:
            sparse, axes = None, None
            try:
                for filename in files:
                    ar_file = ROOT.TFile.Open(str(filename), 'READ')
                    if not ar_file or ar_file.IsZombie():
                        raise OSError(f'Cannot open ROOT file: {filename}')
                    current = None
                    try:
                        current, current_axes = get_sparse(ar_file, name=name, particle=particle, preprocessed=True)
                        if sparse is None:
                            axes = current_axes
                            # Take ownership directly without Clone()
                            sparse = current
                            current = None
                        else:
                            if current_axes != axes or current.GetNdimensions() != sparse.GetNdimensions():
                                raise ValueError(
                                    f'{name}: incompatible axes/dims in {filename} vs accumulated sparse '
                                    f'(ndim {current.GetNdimensions()} vs {sparse.GetNdimensions()}, axes {current_axes} vs {axes})')
                            sparse.Add(current)
                    finally:
                        release_thn(current)
                        del current
                        ar_file.Close()
                yield name, sparse, axes
            finally:
                release_thn(sparse)
                del sparse
        return

    ### LOAD RAW MC AND APPLY INPUT SELECTIONS ###
    inputs = config['preprocess']['inputs']
    if process.get('files'):
        inputs = [dict(files=process['files'], sparses=names, selections=process.get('input_selections'))]
    for name in names:
        sparse, axes = None, None
        try:
            for entry in inputs:
                if name not in entry['sparses']:
                    continue
                for filename in list_files(entry['files'], suffix='.root'):
                    ar_file = ROOT.TFile.Open(str(filename), 'READ')
                    if not ar_file or ar_file.IsZombie():
                        raise OSError(f'Cannot open ROOT file: {filename}')
                    raw_sparse, selected = None, None
                    try:
                        raw_sparse, current_axes = get_sparse(ar_file, name=name, particle=particle, preprocessed=False)
                        with preserve_ranges(raw_sparse):
                            select_mc_category(raw_sparse, current_axes, name, particle)
                            set_range(raw_sparse, current_axes, 'Pt', [low, high])
                            apply_selections(raw_sparse, current_axes, entry.get('selections'), pt_index, nPtBins)
                            kept_axes = array('i', range(raw_sparse.GetNdimensions()))
                            selected = raw_sparse.Projection(len(kept_axes), kept_axes, 'EO')
                        release_thn(raw_sparse)
                        raw_sparse = None

                        if sparse is None:
                            axes = current_axes
                            ROOT.SetOwnership(selected, True)
                            sparse = selected
                            selected = None
                        else:
                            if current_axes != axes or selected.GetNdimensions() != sparse.GetNdimensions():
                                raise ValueError(
                                    f'{name}: incompatible axes/dims in {filename} vs accumulated sparse '
                                    f'(ndim {selected.GetNdimensions()} vs {sparse.GetNdimensions()}, axes {current_axes} vs {axes})')
                            sparse.Add(selected)
                    finally:
                        release_thn(selected)
                        release_thn(raw_sparse)
                        del selected, raw_sparse
                        ar_file.Close()
            if sparse is None:
                raise ValueError(f'No input configured for {name}')
            yield name, sparse, axes
        finally:
            release_thn(sparse)
            del sparse


def load_weights(process):
    """Load per-origin MC weights as {'prompt': {axis: obj}, 'nonprompt': {axis: obj}}."""
    weights = {'prompt': {}, 'nonprompt': {}}
    mc_weights = process.get('mc_weights') or {}

    # pT shape weights from compute_eff_weights.py (pt_weights.root)
    pt_cfg = mc_weights.get('pt') or {}
    apply_prompt = bool(pt_cfg.get('apply_prompt', False))
    apply_nonprompt = bool(pt_cfg.get('apply_nonprompt', False))
    if apply_prompt or apply_nonprompt:
        weight_path = pt_cfg['file']
        raa_model = pt_cfg.get('raa_model', 'TAMU')
        model_dir = str(raa_model).strip() if raa_model else 'fonll'
        variation = str(pt_cfg.get('variation') or 'cent').strip()
        with ROOT.TFile.Open(str(weight_path), 'READ') as source:
            if not source or source.IsZombie():
                raise OSError(f'Cannot open pT weights ROOT file: {weight_path}')
            for enabled, flavour, axis_name in (
                (apply_prompt, 'prompt', 'Pt'),
                (apply_nonprompt, 'nonprompt', 'PtBMoth'),
            ):
                if not enabled:
                    continue
                hist_path = f'{model_dir}/{flavour}/hPtWeight_{variation}'
                hist = source.Get(hist_path)
                if not hist:
                    raise KeyError(f'{hist_path!r} missing in {weight_path}')
                cloned = hist.Clone(f'mcweight_{flavour}_{axis_name}')
                cloned.SetDirectory(0)
                weights[flavour][axis_name] = cloned

    return weights


def project_pt(sparse, axes, name, weights):
    """Project Pt (1D), optionally applying per-origin weights (Prompt vs FD; RecoRefl unweighted)."""
    if name in ('RecoPrompt', 'GenPrompt'):
        active = (weights or {}).get('prompt') or {}
    elif name in ('RecoFD', 'GenFD'):
        active = (weights or {}).get('nonprompt') or {}
    else:
        active = {}

    if not active:
        proj = sparse.Projection(axes['Pt'], 'E')
        proj.SetDirectory(0)
        return proj

    for variable in active:
        if variable not in axes:
            raise ValueError(f'{name} has no {variable} axis required for requested weights')

    variables = ['Pt'] + [v for v in active if v != 'Pt']
    reduced = sparse.Projection(len(variables), array('i', [axes[v] for v in variables]), 'E')
    try:
        result = sparse.Projection(axes['Pt'], 'E')
        result.SetDirectory(0)
        result.Reset('ICES')
        var_axes = [(variables.index(v), v, reduced.GetAxis(variables.index(v)), w) for v, w in active.items()]
        coordinates = array('i', [0] * len(variables))
        n_out = 0

        for index in range(reduced.GetNbins()):
            content = reduced.GetBinContent(index, coordinates)
            if content == 0.0:
                continue
            factor = 1.0
            for pos, variable, axis, weight in var_axes:
                coord = coordinates[pos]
                w_bin = weight.FindFixBin(axis.GetBinCenter(coord))
                if coord < 1 or coord > axis.GetNbins() or w_bin < 1 or w_bin > weight.GetNbinsX():
                    n_out += 1
                    val = 0.0
                else:
                    val = float(weight.GetBinContent(w_bin))
                if not math.isfinite(val) or val < 0.0:
                    raise ValueError(f'{name}/{variable}: invalid MC weight {val!r}')
                factor *= val
                if factor == 0.0:
                    break
            if factor == 0.0:
                continue
            target = coordinates[0]
            result.SetBinContent(target, result.GetBinContent(target) + content * factor)
            err = math.sqrt(reduced.GetBinError2(index))
            result.SetBinError(target, math.hypot(result.GetBinError(target), err * factor))

        if n_out:
            logger.warning('%s: %d populated sparse bin(s) outside weight range set to 0', name, n_out)
        return result
    finally:
        # Release temporary multi-axis THnSparse immediately on return or error
        release_thn(reduced)
        del reduced

def project_reco(sparses, target, weights, save_centrality=False):
    """dev's reconstructed-MC outputs, with reflection handled separately."""
    counts = {}
    for name, (sparse, axes) in sparses.items():
        if not name.startswith('Reco'):
            continue
        if name == 'RecoPrompt':
            suffix = 'Prompt'
        elif name == 'RecoFD':
            suffix = 'FD'
        else:
            suffix = name  # 'RecoRefl' -> hRecoReflPt / hRecoReflMass
        distribution = project_pt(sparse, axes, name, weights)
        target.WriteTObject(distribution, f'h{suffix}Pt', 'Overwrite')
        target.WriteTObject(sparse.Projection(axes['Mass'], 'E'), f'h{suffix}Mass', 'Overwrite')
        counts[name] = distribution.Integral(0, distribution.GetNbinsX() + 1)
        if save_centrality and name == 'RecoPrompt':
            target.WriteTObject(sparse.Projection(axes['Cent'], 'E'), 'hPromptRecoCent', 'Overwrite')
    return counts


def project_gen(sparses, target, weights, save_centrality=False):
    """dev's generated-MC outputs; never apply reconstructed score cuts here."""
    counts = {}
    for name, (sparse, axes) in sparses.items():
        if name == 'GenPrompt':
            output_name = 'hPromptGenPt'
        elif name == 'GenFD':
            output_name = 'hFDGenPt'
        else:
            continue
        distribution = project_pt(sparse, axes, name, weights)
        target.WriteTObject(distribution, output_name, 'Overwrite')
        counts[name] = distribution.Integral(0, distribution.GetNbinsX() + 1)
        if save_centrality and name == 'GenPrompt':
            target.WriteTObject(sparse.Projection(axes['Cent'], 'E'), 'hPromptGenCent', 'Overwrite')
    return counts


def proj_mc(config, process, cutset, output):
    """Standard dev flow: pT -> input selections -> reco scores -> reco/gen projections."""
    weights = load_weights(process)
    nPtBins = len(config['ptbins']) - 1
    for index, (low, high) in enumerate(zip(config['ptbins'][:-1], config['ptbins'][1:])):
        label = bin_label(low, high)
        pt_directory = output.GetDirectory(label) or output.mkdir(label)
        cuts = {
            var: cutset[var]['max'][index]
            for var in ('ScoreBkg', 'ScorePrompt', 'ScoreFD')
            if cutset and var in cutset
        }
        ### APPLY PROCESS SELECTIONS AND RECO CUTSET ###
        for name, sparse, axes in load_mc(config, process, index, cuts=cuts):
            set_range(sparse, axes, 'Pt', [low, high])
            apply_selections(sparse, axes, process.get('selections'), index, nPtBins)
            if name.startswith('Reco'):
                apply_cutset(sparse, axes, cutset, index)
            current = {name: (sparse, axes)}
            project_reco(current, pt_directory, weights)
            project_gen(current, pt_directory, weights)


def proj_mc_charmbulk(config, process, cutset, output):
    """Charm-bulk MC: inclusive projections, then independent A/B Y selections."""
    weights = load_weights(process)
    nPtBins = len(config['ptbins']) - 1
    side_ranges = pack_selections(process.get('selections'))['y_ranges']
    if len(side_ranges) != 2:
        raise ValueError('Charm-bulk MC requires two y_ranges')
    for index, (low, high) in enumerate(zip(config['ptbins'][:-1], config['ptbins'][1:])):
        label = bin_label(low, high)
        pt_directory = output.GetDirectory(label) or output.mkdir(label)
        cuts = {
            var: cutset[var]['max'][index]
            for var in ('ScoreBkg', 'ScorePrompt', 'ScoreFD')
            if cutset and var in cutset
        }
        ### APPLY PROCESS SELECTIONS AND RECO CUTSET ###
        for name, sparse, axes in load_mc(config, process, index, cuts=cuts):
            set_range(sparse, axes, 'Pt', [low, high])
            apply_selections(sparse, axes, process.get('selections'), index, nPtBins)
            if name.startswith('Reco'):
                apply_cutset(sparse, axes, cutset, index)
            current = {name: (sparse, axes)}
            project_reco(current, pt_directory, weights)
            project_gen(current, pt_directory, weights)
            ### PROJECT EACH SUBEVENT IN ITS OWN Y RANGE (nested side dirs) ###
            for side_index, side in enumerate(SIDES):
                side_directory = pt_directory.GetDirectory(side) or pt_directory.mkdir(side)
                with preserve_ranges(sparse):
                    set_range(sparse, axes, 'Y', side_ranges[side_index])
                    project_reco(current, side_directory, weights)
                    project_gen(current, side_directory, weights)


def proj_mc_cent_diff(config, process, cutset, output):
    """Centrality process owns its pT/centrality loops and yield summaries."""
    weights = load_weights(process)
    nPtBins = len(config['ptbins']) - 1
    edges = pack_selections(process.get('selections'))['centrality_bins']
    for index, (low, high) in enumerate(zip(config['ptbins'][:-1], config['ptbins'][1:])):
        label = bin_label(low, high)
        pt_directory = output.GetDirectory(label) or output.mkdir(label)
        cuts = {
            var: cutset[var]['max'][index]
            for var in ('ScoreBkg', 'ScorePrompt', 'ScoreFD')
            if cutset and var in cutset
        }
        for name, sparse, axes in load_mc(config, process, index, cuts=cuts):
            set_range(sparse, axes, 'Pt', [low, high])
            apply_selections(sparse, axes, process.get('selections'), index, nPtBins)
            if name.startswith('Reco'):
                apply_cutset(sparse, axes, cutset, index)
            current = {name: (sparse, axes)}
            project_reco(current, pt_directory, weights, save_centrality=True)
            project_gen(current, pt_directory, weights, save_centrality=True)
            yields = []
            for cent_low, cent_high in zip(edges[:-1], edges[1:]):
                cent_label = f'cent_{cent_low:g}_{cent_high:g}'
                cent_directory = pt_directory.GetDirectory(cent_label) or pt_directory.mkdir(cent_label)
                with preserve_ranges(sparse):
                    set_range(sparse, axes, 'Cent', [cent_low, cent_high])
                    counts = project_reco(current, cent_directory, weights, save_centrality=True)
                    counts.update(project_gen(current, cent_directory, weights, save_centrality=True))
                    yields.append(counts[name])
            pt_directory.WriteTObject(histogram(name, edges, yields), f'hCentDiffYields{name}', 'Overwrite')
