"""Compare raw/preprocessed projections and independently check real-data cuts."""
import argparse
from copy import deepcopy
from pathlib import Path
import json
import numpy as np
import ROOT
import uproot
import yaml
from utils_common import (bin_label, get_object, check_edges, open_root, run_directory)
from proj_thn import project


def validate(config):
    run = run_directory(config)
    cutset = yaml.safe_load((run / 'cutsets' / 'cutset_00.yml').read_text())
    raw_config = deepcopy(config)
    for group in ('proj_data', 'proj_mc'):
        for entry in raw_config['projections'][group]:
            entry['process']['preprocessed'] = False
    raw_path = project(raw_config, cutset, run / 'raw_check', ['proj_data', 'proj_mc'])
    counts = 0
    with uproot.open(raw_path) as original, uproot.open(run / 'projs' / 'proj_00.root') as reduced:
        for name, kind in original.classnames().items():
            if not kind.startswith('TH1'):
                continue
            np.testing.assert_allclose(original[name].values(flow=True), reduced[name].values(flow=True), rtol=0, atol=1e-8, err_msg=name)
            np.testing.assert_allclose(original[name].variances(flow=True), reduced[name].variances(flow=True), rtol=0, atol=1e-8, err_msg=name)
            counts += 1
    # Independent raw candidate projection with numeric input-axis indices.
    data_path = config['preprocess']['inputs'][0]['files'][0]
    with open_root(data_path) as source, open_root(run / 'projs' / 'proj_00.root') as output:
        sparse = get_object(source, 'hf-task-pt-fluc-charm-hadrons/hCharmBulkCorrelations')
        def interval(index, low, high):
            axis = sparse.GetAxis(index)
            axis.SetRange(max(1, axis.FindFixBin(low + 1e-9)), min(axis.GetNbins(), axis.FindFixBin(high - 1e-9)))
        interval(1, 30, 40)
        interval(2, config['ptbins'][0], config['ptbins'][1])
        interval(4, 0, cutset['ScoreBkg']['max'][0])
        interval(5, cutset['ScoreFD']['min'][0], 1)
        interval(6, -.8, -.2)
        interval(7, 0, .71)
        expected = sparse.Projection(0, 'E')
        label = bin_label(*config['ptbins'][:2])
        actual = get_object(output, f'{label}/a_side/pt_0_71/hMassData')
        np.testing.assert_allclose([expected.GetBinContent(i) for i in range(expected.GetNbinsX() + 2)],
                                   [actual.GetBinContent(i) for i in range(actual.GetNbinsX() + 2)])
    report = dict(compared_histograms=counts, raw_preprocessed_values_and_variances='pass', independent_mass_projection='pass')
    report.update(validate_processes(config, cutset))
    if (run / 'v0pT' / 'v0pT.root').exists():
        report.update(validate_results(config))
    (run / 'validation.json').write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))


def validate_processes(config, cutset):
    """Check the independent standard and centrality processes against inclusive MC."""
    run = run_directory(config)
    standard = deepcopy(config)
    standard['projections']['proj_mc'][0]['process']['name'] = 'proj_mc'
    standard['projections']['proj_data'][0]['process']['name'] = 'proj_data'
    standard_path = project(standard, cutset, run / 'standard_check', ['proj_mc', 'proj_data'])
    centrality = deepcopy(config)
    process = centrality['projections']['proj_mc'][0]['process']
    process['name'] = 'proj_mc_cent_diff'
    process['selections'] = [{'centrality_bins': [30, 35, 40]}]
    centrality_path = project(centrality, cutset, run / 'centrality_check', ['proj_mc'])
    with uproot.open(run / 'projs' / 'proj_00.root') as reference, uproot.open(standard_path) as standard_file, uproot.open(centrality_path) as centrality_file:
        for low, high in zip(config['ptbins'][:-1], config['ptbins'][1:]):
            directory = bin_label(low, high)
            for category, name in [('RecoPrompt', 'hPromptPt'), ('RecoFD', 'hFDPt'),
                                    ('GenPrompt', 'hPromptGenPt'), ('GenFD', 'hFDGenPt')]:
                expected = reference[f'{directory}/{name}'].values(flow=True)
                np.testing.assert_allclose(standard_file[f'{directory}/{name}'].values(flow=True), expected)
                split = sum(centrality_file[f'{directory}/cent_{lo}_{hi}/{name}'].values(flow=True)
                            for lo, hi in [(30, 35), (35, 40)])
                np.testing.assert_allclose(split, expected)
                summary = centrality_file[f'{directory}/hCentDiffYields{category}'].values()
                np.testing.assert_allclose(summary.sum(), expected.sum())
    return dict(standard_mc_process='pass', centrality_process_partition='pass')


def validate_results(config):
    from utils_common import mean_pt_bins
    # Sum the original sparse cells directly, independent of the projected TH2.
    ROOT.gInterpreter.Declare(r'''
    std::vector<double> charm_bulk_means(THnSparse* sparse, const std::vector<double>& edges) {
        int coordinates[6];
        int ranges = edges.size() - 1;
        std::vector<double> result(4*ranges, 0.);
        for (Long64_t cell = 0; cell < sparse->GetNbins(); ++cell) {
            double count = sparse->GetBinContent(cell, coordinates);
            if (!count) continue;
            double values[6];
            bool regular = true;
            for (int axis = 0; axis < 6; ++axis) {
                regular &= coordinates[axis] >= 1 && coordinates[axis] <= sparse->GetAxis(axis)->GetNbins();
                values[axis] = sparse->GetAxis(axis)->GetBinCenter(coordinates[axis]);
            }
            if (!regular || values[0] < 30 || values[0] >= 40 || values[4] < 1 || values[5] < 1) continue;
            for (int side = 0; side < 2; ++side) {
                double selected = values[1+side];
                double mean = values[2-side];
                double tracks = values[5-side];
                for (int range = 0; range < ranges; ++range) {
                    if (selected < edges[range] || selected >= edges[range+1]) continue;
                    result[side*ranges+range] += count*tracks*mean;
                    result[2*ranges+side*ranges+range] += count*tracks;
                }
            }
        }
        for (int bin = 0; bin < 2*ranges; ++bin) result[bin] /= result[2*ranges+bin];
        return result;
    }
    ''')
    run = run_directory(config)
    mean_edges = mean_pt_bins(config)
    labels = [bin_label(low, high, 100) for low, high in zip(mean_edges[:-1], mean_edges[1:])]
    with open_root(config['preprocess']['inputs'][0]['files'][0]) as source:
        sparse = get_object(source, 'hf-task-pt-fluc-charm-hadrons/hMeanPtTrkAllColls')
        direct = np.array(ROOT.charm_bulk_means(sparse, mean_edges))
    result = {}
    with uproot.open(run / 'v0pT' / 'mean_pT' / 'mean_pT.root') as means_file, uproot.open(
            run / 'v0pT' / 'fraction' / config['pt_fraction'].get('method', 'data_driven') / 'fraction.root') as fractions_file, uproot.open(
            run / 'v0pT' / 'v0pT.root') as observable_file:
        for source in (means_file, fractions_file, observable_file):
            assert not any('Tree' in kind for kind in source.classnames().values())
        for index, side in enumerate(('a_side', 'b_side')):
            means = means_file[f'{side}/hMeanPt'].values()
            np.testing.assert_allclose(means, direct[index * len(labels):(index + 1) * len(labels)], atol=1e-12)
            fractions = np.array([fractions_file[f'{side}/{label}/hFraction'].values() for label in labels])
            np.testing.assert_allclose(fractions.sum(axis=0), 1., atol=1e-12)
            expected = (fractions * means[:, None]).mean(axis=0) - fractions.mean(axis=0) * means.mean()
            actual = observable_file[f'{side}/hV0'].values()
            np.testing.assert_allclose(actual, expected, atol=1e-12)
            errors = observable_file[f'{side}/hV0'].errors()
            assert np.isfinite(actual).all() and np.isfinite(errors).all()
            result[side] = dict(mean_pt=means.tolist(), v0=actual.tolist(), errors=errors.tolist(),
                                fraction_min=float(fractions.min()), fraction_max=float(fractions.max()))
    return dict(independent_bulk_mean='pass', fraction_normalization='pass', v0_recomputed='pass',
                histogram_only_outputs='pass', values=result)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config')
    arguments = parser.parse_args()
    with open(arguments.config, 'r', encoding='utf-8') as cfg:
        config = yaml.safe_load(cfg)
    check_edges(config['ptbins'])
    validate(config)
