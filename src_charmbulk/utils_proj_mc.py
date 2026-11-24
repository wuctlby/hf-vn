"""MC mass/pT projections and optional D/B weights."""
from array import array
import math
import ROOT
from utils_thn import (get_sparse, select_mc_category, preserve_ranges, set_range,
                       apply_selections, apply_cutset, pack_selections)
from utils_common import bin_label, histogram, run_directory
from utils_label import SIDES
from utils_list import list_files


def load_mc(config, process, pt_index):
    """Load the selected MC categories for one D-meson pT bin."""
    low, high = config['ptbins'][pt_index:pt_index + 2]
    label = bin_label(low, high)
    nPtBins = len(config['ptbins']) - 1
    particle = config.get('Dmeson', 'Dzero')
    names = process.get('sparses')
    if names is None:
        names = list(dict.fromkeys(name for entry in config['preprocess']['inputs']
                                   for name in entry['sparses'] if name.startswith(('Reco', 'Gen'))))
    if not names:
        raise ValueError('No MC sparse names configured')
    sparses = {}

    ### LOAD PREPROCESSED MC ###
    if process.get('preprocessed', False):
        directory = run_directory(config) / 'preprocess'
        #### preprocess/<ptbin>/MC/AnalysisResults_<ptbin>.root ####
        filename = directory / label / 'MC' / f'AnalysisResults_{label}.root'
        with ROOT.TFile.Open(str(filename), 'READ') as AR:
            for name in names:
                sparse, axes = get_sparse(AR, name=name, particle=particle, preprocessed=True)
                sparses[name] = sparse.Clone(), axes
        return sparses

    ### LOAD RAW MC AND APPLY INPUT SELECTIONS ###
    inputs = config['preprocess']['inputs']
    if process.get('files'):
        inputs = [dict(files=process['files'], sparses=names, selections=process.get('input_selections'))]
    for entry in inputs:
        categories = [name for name in names if name in entry['sparses']]
        if not categories:
            continue
        for filename in list_files(entry['files'], suffix='.root'):
            with ROOT.TFile.Open(str(filename), 'READ') as AR:
                for name in categories:
                    sparse, axes = get_sparse(AR, name=name, particle=particle, preprocessed=False)
                    # Reco categories share one raw sparse, as do GenPrompt and GenFD.
                    with preserve_ranges(sparse):
                        select_mc_category(sparse, axes, name)
                        set_range(sparse, axes, 'Pt', [low, high])
                        apply_selections(sparse, axes, entry.get('selections'), pt_index, nPtBins)
                        kept_axes = array('i', range(sparse.GetNdimensions()))
                        selected = sparse.Projection(len(kept_axes), kept_axes, 'EO')
                    if name in sparses:
                        sparses[name][0].Add(selected)  # add selected bins, not the raw sparse
                    else:
                        sparses[name] = selected, axes
    for name in names:
        if name not in sparses:
            raise ValueError(f'No input configured for {name}')
    return sparses


def load_weights(process):
    weights = {}
    if process.get('ApplyPtWeightsD') and process.get('ApplyPtWeightsB'):
        raise ValueError('D and B pT reweighting are alternative prescriptions')
    for flag, key, name in (
        ('ApplyPtWeightsD', 'Pt', 'hPtWeightsFONLLtimesTAMUDcent'),
        ('ApplyPtWeightsB', 'PtBMoth', 'hPtWeightsFONLLtimesTAMUBcent'),
    ):
        if process.get(flag):
            with ROOT.TFile.Open(str(process['PtWeightsFile']), 'READ') as source:
                weight = source.Get(name)
                if not weight:
                    raise KeyError(f'{name} missing in {source.GetName()}')
                weights[key] = weight.Clone()
                weights[key].SetDirectory(0)
    if process.get('ApplyBSpeciesWeights'):
        weights['FlagBHad'] = process['Bspeciesweights']
    return weights


def project_pt(sparse, axes, name, weights):
    active = {key: value for key, value in weights.items()
              if key == 'Pt' or name.endswith('FD')}
    if not active:
        return sparse.Projection(axes['Pt'], 'E')
    for variable in active:
        if variable not in axes:
            raise ValueError(f'{name} has no {variable} axis required for requested weights')
    variables = ['Pt'] + [variable for variable in active if variable != 'Pt']
    reduced = sparse.Projection(len(variables), array('i', [axes[v] for v in variables]), 'EO')
    result = sparse.Projection(axes['Pt'], 'E')
    result.Reset()
    coordinates = array('i', [0] * len(variables))
    for index in range(reduced.GetNbins()):
        content = reduced.GetBinContent(index, coordinates)
        factor = 1.
        for variable, weight in active.items():
            position = variables.index(variable)
            axis = reduced.GetAxis(position)
            center = axis.GetBinCenter(coordinates[position])
            if variable == 'FlagBHad':
                factor *= weight[int(round(center))]
            else:
                factor *= weight.GetBinContent(weight.FindFixBin(center))
        if not math.isfinite(factor) or factor < 0:
            raise ValueError('Invalid MC weight')
        target = coordinates[0]
        result.SetBinContent(target, result.GetBinContent(target) + content * factor)
        result.SetBinError(target, math.hypot(result.GetBinError(target), reduced.GetBinError(index) * factor))
    return result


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
        sparses = load_mc(config, process, index)
        ### APPLY PROCESS SELECTIONS AND RECO CUTSET ###
        for name, (sparse, axes) in sparses.items():
            set_range(sparse, axes, 'Pt', [low, high])
            apply_selections(sparse, axes, process.get('selections'), index, nPtBins)
            if name.startswith('Reco'):
                apply_cutset(sparse, axes, cutset, index)
        label = bin_label(low, high)
        pt_directory = output.GetDirectory(label) or output.mkdir(label)
        project_reco(sparses, pt_directory, weights)
        project_gen(sparses, pt_directory, weights)


def proj_mc_charmbulk(config, process, cutset, output):
    """Charm-bulk MC: inclusive projections, then independent A/B Y selections."""
    weights = load_weights(process)
    nPtBins = len(config['ptbins']) - 1
    side_ranges = pack_selections(process.get('selections'))['y_ranges']
    if len(side_ranges) != 2:
        raise ValueError('Charm-bulk MC requires two y_ranges')
    for index, (low, high) in enumerate(zip(config['ptbins'][:-1], config['ptbins'][1:])):
        sparses = load_mc(config, process, index)
        ### APPLY PROCESS SELECTIONS AND RECO CUTSET ###
        for name, (sparse, axes) in sparses.items():
            set_range(sparse, axes, 'Pt', [low, high])
            apply_selections(sparse, axes, process.get('selections'), index, nPtBins)
            if name.startswith('Reco'):
                apply_cutset(sparse, axes, cutset, index)
        label = bin_label(low, high)
        pt_directory = output.GetDirectory(label) or output.mkdir(label)
        project_reco(sparses, pt_directory, weights)
        project_gen(sparses, pt_directory, weights)
        ### PROJECT EACH SUBEVENT IN ITS OWN Y RANGE (nested side dirs) ###
        for side_index, side in enumerate(SIDES):
            side_sparses = {}
            for name, (sparse, axes) in sparses.items():
                selected = sparse.Clone(f'{name}_{side}')
                set_range(selected, axes, 'Y', side_ranges[side_index])
                side_sparses[name] = selected, axes
            side_directory = pt_directory.GetDirectory(side) or pt_directory.mkdir(side)
            project_reco(side_sparses, side_directory, weights)
            project_gen(side_sparses, side_directory, weights)


def proj_mc_cent_diff(config, process, cutset, output):
    """Centrality process owns its pT/centrality loops and yield summaries."""
    weights = load_weights(process)
    nPtBins = len(config['ptbins']) - 1
    edges = pack_selections(process.get('selections'))['centrality_bins']
    for index, (low, high) in enumerate(zip(config['ptbins'][:-1], config['ptbins'][1:])):
        sparses = load_mc(config, process, index)
        ### APPLY PROCESS SELECTIONS AND RECO CUTSET ###
        for name, (sparse, axes) in sparses.items():
            set_range(sparse, axes, 'Pt', [low, high])
            apply_selections(sparse, axes, process.get('selections'), index, nPtBins)
            if name.startswith('Reco'):
                apply_cutset(sparse, axes, cutset, index)
        label = bin_label(low, high)
        pt_directory = output.GetDirectory(label) or output.mkdir(label)
        project_reco(sparses, pt_directory, weights, save_centrality=True)
        project_gen(sparses, pt_directory, weights, save_centrality=True)
        ### PROJECT AND COLLECT YIELDS IN EACH CENTRALITY BIN ###
        yields = {name: [] for name in sparses}
        for cent_low, cent_high in zip(edges[:-1], edges[1:]):
            centrality_sparses = {}
            for name, (sparse, axes) in sparses.items():
                selected = sparse.Clone(f'{name}_cent_{cent_low:g}_{cent_high:g}')
                set_range(selected, axes, 'Cent', [cent_low, cent_high])
                centrality_sparses[name] = selected, axes
            cent_label = f'cent_{cent_low:g}_{cent_high:g}'
            cent_directory = pt_directory.GetDirectory(cent_label) or pt_directory.mkdir(cent_label)
            counts = project_reco(centrality_sparses, cent_directory, weights, save_centrality=True)
            counts.update(project_gen(centrality_sparses, cent_directory, weights, save_centrality=True))
            for name, count in counts.items():
                yields[name].append(count)
        for name, counts in yields.items():
            pt_directory.WriteTObject(histogram(name, edges, counts), f'hCentDiffYields{name}', 'Overwrite')
