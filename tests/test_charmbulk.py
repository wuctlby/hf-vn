"""Numerical regressions for cuts, input resolution, side pairing and covariance."""
from array import array
from io import StringIO
from pathlib import Path
import tempfile
import unittest
import warnings
from unittest.mock import Mock, patch

import numpy as np
import ROOT
import yaml

from compute_v0pt import bin_sigma, v0_and_covariance
from mean_pt import event_mean_pt
from utils_common import mean_pt_bins, parser_mean_pt_bins
from utils_data_model import (
    SparseSpec,
    diff_axes,
    get_sparse_spec,
    normalize_particle,
    resolve_axes_from_titles,
)
from utils_list import list_files
from utils_thn import apply_selections, get_sparse, preserve_ranges, set_range

ROOT.TH1.AddDirectory(False)

# Real axis titles observed in flook_full (PbPb 2023 pass4) input files.
D0_RECO_13_TITLES = [
    'BDT score bkg.',
    'BDT score prompt.',
    'BDT score non-prompt.',
    'inv. mass (#pi K) (GeV/#it{c}^{2})',
    '#it{p}_{T} (GeV/#it{c})',
    'y',
    'D0 type',
    '#it{p}_{T}^{B} (GeV/#it{c})',
    'Origin',
    'Centrality',
    'Number of PV contributors',
    'Occupancy',
    'Interaction rate',
]
D0_RECO_11_TITLES = [
    'BDT score bkg.',
    'BDT score non-prompt.',
    'BDT score prompt.',
    'inv. mass (#pi K) (GeV/#it{c}^{2})',
    '#it{p}_{T} (GeV/#it{c})',
    'y',
    'D0 type',
    '#it{p}_{T}^{B} (GeV/#it{c})',
    'Origin',
    'Number of PV contributors',
    'Centrality',
]
CHARM_BULK_TITLES = [
    'Inv. mass (GeV/#it{c}^{2})',
    'Centrality',
    '#it{p}_{T} (GeV/#it{c})',
    'Sign',
    'Bkg score',
    'FD score',
    'Eta',
    'Mean pT of tracks in subevent A (GeV/#it{c})',
    'Mean pT of tracks in subevent B (GeV/#it{c})',
    '#it{p}_{T}^{cand} * <#it{p}_{T}>^{trks} (GeV^{2}/#it{c}^{2})',
    'N_{tracks} in subevent A',
    'N_{tracks} in subevent B',
]


def titled_sparse(name, titles, nbins=2):
    """Build a THnSparseD with one axis title per dimension."""
    ndim = len(titles)
    sparse = ROOT.THnSparseD(name, '', ndim, array('i', [nbins] * ndim),
                             array('d', [0.] * ndim), array('d', [1.] * ndim))
    for index, title in enumerate(titles):
        sparse.GetAxis(index).SetTitle(title)
    return sparse


def mocked_source(sparse):
    """A TFile stand-in whose Get() returns ``sparse`` and whose name is readable."""
    source = Mock()
    source.Get.return_value = sparse
    source.GetName.return_value = 'fake.root'
    return source


def write_empty_root(path):
    handle = ROOT.TFile.Open(str(path), 'RECREATE')
    handle.Close()


class CharmBulkTests(unittest.TestCase):
    def test_mixed_files_and_manifests(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            (base / 'nested').mkdir()
            one, two = base / 'AnalysisResults_1.root', base / 'nested' / 'AnalysisResults_2.root'
            one.touch()
            two.touch()
            manifest = base / 'files.txt'
            manifest.write_text('AnalysisResults_1.root\nmissing.root\nnested\n')
            with warnings.catch_warnings(record=True) as messages:
                files = list_files([one, base / 'nested', manifest], prefix='AnalysisResults', suffix='.root')
                self.assertEqual(files, sorted(map(str, [one, two])))
                self.assertEqual(len(messages), 1)
            with self.assertRaises(FileNotFoundError):
                list_files(manifest, strict=True)
            with self.assertRaises(ValueError):
                list_files(base, prefix='absent')

    def test_input_symlinks(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            target = base / 'payload.bin'
            target.touch()
            inputs = base / 'inputs'
            inputs.mkdir()
            first, second = inputs / 'part1.root', inputs / 'part2.root'
            for link in (first, second):
                link.symlink_to(target)
            manifest = base / 'files.txt'
            manifest.write_text('inputs/part1.root\ninputs/part2.root\n')
            for source in ([first, second], inputs, manifest):
                with self.subTest(source=source):
                    self.assertEqual(list_files(source, prefix=''), [str(target.resolve())])
            (inputs / 'lost.root').symlink_to(base / 'missing.bin')
            with self.assertWarns(UserWarning):
                self.assertEqual(list_files(inputs, prefix=''), [str(target.resolve())])
            with self.assertRaises(FileNotFoundError):
                list_files(inputs, prefix='', strict=True)

    def test_disjoint_bins_and_restore(self):
        sparse = ROOT.THnSparseD('edges', '', 1, array('i', [4]), array('d', [0]), array('d', [4]))
        for coordinate in (.5, 1.5, 2.5, 3.5):
            sparse.Fill(array('d', [coordinate]))
        with preserve_ranges(sparse):
            set_range(sparse, {'Pt': 0}, 'Pt', [0, 2])
            self.assertEqual(sparse.Projection(0).Integral(), 2)
        with preserve_ranges(sparse):
            set_range(sparse, {'Pt': 0}, 'Pt', [2, 4])
            self.assertEqual(sparse.Projection(0).Integral(), 2)
            with self.assertRaises(ValueError):
                set_range(sparse, {'Pt': 0}, 'Pt', [0, 1])
        self.assertEqual(sparse.Projection(0).Integral(), 4)

    def test_sparse_spec_self_check_and_particles(self):
        self.assertEqual(normalize_particle('D0'), 'Dzero')
        self.assertEqual(normalize_particle('dzero'), 'Dzero')
        self.assertEqual(normalize_particle('421'), 'Dzero')
        self.assertEqual(normalize_particle(' D+ '), 'Dplus')
        self.assertEqual(normalize_particle('dplus'), 'Dplus')
        self.assertEqual(normalize_particle('411'), 'Dplus')
        self.assertEqual(normalize_particle('Ds'), 'Ds')
        self.assertEqual(normalize_particle('Ds+'), 'Ds')
        self.assertEqual(normalize_particle('431'), 'Ds')
        self.assertEqual(normalize_particle('Lc'), 'Lc')
        self.assertEqual(normalize_particle('Lc+'), 'Lc')
        self.assertEqual(normalize_particle('4122'), 'Lc')
        with self.assertRaises(ValueError):
            normalize_particle('Dstar')

        valid = SparseSpec('DATA', ('task/object',), ('A', 'B'), {'out': ('dir/object', ('B',))}, {'A': (0, 1)})
        self.assertEqual(valid.raw_axes, ('A', 'B'))
        invalid_specs = [
            dict(datatype='OTHER', raw_paths=('t/o',), raw_axes=('A',), derived={'k': ('d/o', ('A',))}),
            dict(datatype='DATA', raw_paths=(), raw_axes=('A',), derived={'k': ('d/o', ('A',))}),
            dict(datatype='DATA', raw_paths=('t/o',), raw_axes=('A', 'A'), derived={'k': ('d/o', ('A',))}),
            dict(datatype='DATA', raw_paths=('t/o',), raw_axes=('A',), derived={}),
            dict(datatype='DATA', raw_paths=('t/o',), raw_axes=('A', 'B'), derived={'k': ('d/o', ('B', 'C'))}),
            dict(datatype='DATA', raw_paths=('t/o',), raw_axes=('A',), derived={'k': ('d/o', ('A', 'A'))}),
            dict(datatype='DATA', raw_paths=('t/o',), raw_axes=('A',), derived={'k': ('d/o', ('A',))},
                 category_cuts={'B': (0, 0)}),
            dict(datatype='DATA', raw_paths=('t/o',), raw_axes=('A',), derived={'k': ('d/o', ('A',))},
                 category_cuts={'A': (2, 1)}),
        ]
        for kwargs in invalid_specs:
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                SparseSpec(**kwargs)

        for particle in ('Dzero', 'Dplus', 'Ds'):
            for name in ('RecoPrompt', 'RecoFD', 'GenPrompt', 'GenFD'):
                spec = get_sparse_spec(name, particle)
                self.assertEqual(spec.datatype, 'MC')
                self.assertTrue(spec.auto_resolve)
                _, derived_axes = spec.derived[name]
                self.assertLessEqual(set(derived_axes), set(spec.raw_axes))
        self.assertEqual(get_sparse_spec('RecoPrompt', 'Dzero').category_cuts,
                         {'Origin': (2, 2), 'CandType': (1, 2)})
        self.assertEqual(get_sparse_spec('RecoRefl', 'Dzero').category_cuts, {'CandType': (3, 4)})
        self.assertEqual(get_sparse_spec('RecoFD', 'Dplus').category_cuts, {})
        self.assertEqual(get_sparse_spec('GenFD', 'Ds').category_cuts, {})
        self.assertTrue(get_sparse_spec('RecoPrompt', 'Dplus').raw_paths[0].startswith('hf-task-dplus/'))
        self.assertTrue(get_sparse_spec('RecoPrompt', 'Ds').raw_paths[0].startswith('hf-task-ds/'))
        # Reco tables of D+/Ds have no Y axis, but their Gen tables do.
        for particle in ('Dplus', 'Ds'):
            self.assertNotIn('Y', get_sparse_spec('RecoPrompt', particle).derived['RecoPrompt'][1])
            self.assertIn('Y', get_sparse_spec('GenPrompt', particle).derived['GenPrompt'][1])
            self.assertIn('Y', get_sparse_spec('GenFD', particle).derived['GenFD'][1])
        # DATA sparses are shared: every particle without its own definition inherits COMMON_SPECS.
        self.assertIs(get_sparse_spec('CharmBulk', 'Dplus'), get_sparse_spec('CharmBulk', 'Dzero'))
        self.assertIs(get_sparse_spec('Bulk', 'Ds'), get_sparse_spec('Bulk', 'Dzero'))
        self.assertEqual(get_sparse_spec('CharmBulk', 'Dzero').datatype, 'DATA')
        self.assertFalse(get_sparse_spec('CharmBulk', 'Dzero').auto_resolve)
        bulk = get_sparse_spec('Bulk', 'Dzero')
        self.assertEqual(set(bulk.derived), {'hMeanPtAxB', 'a_side', 'b_side'})
        self.assertEqual(len(bulk.derived['hMeanPtAxB'][1]), 2)
        self.assertEqual(len(bulk.derived['a_side'][1]), 3)
        self.assertEqual(len(bulk.derived['b_side'][1]), 3)
        with self.assertRaises(ValueError):
            get_sparse_spec('NoSuchSparse', 'Dzero')

    def test_diff_axes_reports_missing_shifted_unexpected(self):
        self.assertEqual(diff_axes(('A', 'B'), {'A': 0, 'B': 1}), [])
        self.assertEqual(
            diff_axes(('ScoreBkg', 'ScorePrompt', 'ScoreFD', 'Mass'),
                      {'ScoreBkg': 0, 'ScoreFD': 1, 'ScorePrompt': 2, 'Mass': 3}),
            ['shifted:ScorePrompt:1->2', 'shifted:ScoreFD:2->1'],
        )
        self.assertEqual(diff_axes(('A', 'B'), {'A': 0}), ['missing:B'])
        self.assertEqual(diff_axes(('A',), {'A': 0, 'Z': 3}), ['unexpected:Z'])

    def test_axis_resolution_and_spec_layouts(self):
        axes, unmatched = resolve_axes_from_titles(D0_RECO_13_TITLES)
        self.assertEqual(axes['ScoreBkg'], 0)
        self.assertEqual(axes['ScorePrompt'], 1)
        self.assertEqual(axes['ScoreFD'], 2)
        self.assertEqual(axes['Cent'], 9)
        self.assertEqual(axes['NPvContr'], 10)
        self.assertEqual(axes['Occ'], 11)
        self.assertEqual(axes['InteractionRate'], 12)
        self.assertEqual(unmatched, [])
        self.assertTrue(set(get_sparse_spec('RecoFD', 'Dzero').derived['RecoFD'][1]) <= set(axes))

        axes, unmatched = resolve_axes_from_titles(D0_RECO_11_TITLES)
        self.assertEqual(axes['ScoreFD'], 1)
        self.assertEqual(axes['ScorePrompt'], 2)
        self.assertEqual(axes['Cent'], 10)
        self.assertEqual(axes['NPvContr'], 9)
        self.assertEqual(axes['Pt'], 4)
        self.assertEqual(axes['PtBMoth'], 7)
        self.assertEqual(unmatched, [])

        # Real DATA titles: PtProduct contains '#it{p}_{T}' but must not shadow Pt.
        axes, unmatched = resolve_axes_from_titles(CHARM_BULK_TITLES)
        self.assertEqual(axes['Mass'], 0)
        self.assertEqual(axes['Cent'], 1)
        self.assertEqual(axes['Pt'], 2)
        self.assertEqual(axes['ScoreBkg'], 4)
        self.assertEqual(axes['ScoreFD'], 5)
        self.assertEqual(axes['Eta'], 6)
        self.assertEqual(axes['MeanPtA'], 7)
        self.assertEqual(axes['MeanPtB'], 8)
        self.assertEqual(axes['NTracksA'], 10)
        self.assertEqual(axes['NTracksB'], 11)
        self.assertEqual(axes['PtProduct'], 9)
        self.assertEqual([index for index, _ in unmatched], [3])

        self.assertEqual(get_sparse_spec('RecoFD', 'Dzero').derived['RecoFD'][0], 'RecoFD/hSparseRecoFD')
        self.assertEqual(get_sparse_spec('CharmBulk', 'Dzero').derived['CharmBulk'][0], 'CharmBulk/hCharmBulk')

    def test_duplicate_axis_goes_to_unmatched(self):
        axes, unmatched = resolve_axes_from_titles(['y', 'y'])
        self.assertEqual(axes, {'Y': 0})
        self.assertEqual(unmatched, [(1, 'y')])

    def test_mc_raw_axis_autocorrect_warns_once(self):
        sparse = titled_sparse('hBdtScore', D0_RECO_11_TITLES)
        with patch('utils_thn.logger') as mock_logger, patch('utils_thn._layout_warned', set()):
            first, axes = get_sparse(mocked_source(sparse), 'RecoPrompt', 'Dzero')
            second, axes_again = get_sparse(mocked_source(sparse), 'RecoPrompt', 'Dzero')
        self.assertIs(first, sparse)
        self.assertIs(second, sparse)
        self.assertEqual(axes, axes_again)
        # 2023 11-axis D0 MC has swapped titles for axes 1 & 2, so ScorePrompt/ScoreFD
        # stay pinned to raw_axes (1, 2) while Cent/NPvContr still auto-resolve from titles.
        self.assertEqual(axes['ScorePrompt'], 1)
        self.assertEqual(axes['ScoreFD'], 2)
        self.assertEqual(axes['NPvContr'], 9)
        self.assertEqual(axes['Cent'], 10)
        layout_warnings = [call for call in mock_logger.warning.call_args_list
                           if call.args and 'raw axis layout differs' in call.args[0]]
        pinned_warnings = [call for call in mock_logger.warning.call_args_list
                           if call.args and 'pinned raw_axes override' in call.args[0]]
        self.assertEqual(len(layout_warnings), 1)
        self.assertEqual(len(pinned_warnings), 1)
        report = layout_warnings[0].args[2]
        self.assertIn('missing:Occ', report)
        self.assertIn('missing:InteractionRate', report)
        self.assertIn('ScorePrompt:title=2->pinned=1', pinned_warnings[0].args[2])
        self.assertIn('ScoreFD:title=1->pinned=2', pinned_warnings[0].args[2])

    def test_mc_raw_required_axis_missing_raises(self):
        without_centrality = [title for title in D0_RECO_11_TITLES if title != 'Centrality']
        sparse = titled_sparse('hNoCent', without_centrality)
        with self.assertRaises(ValueError):
            get_sparse(mocked_source(sparse), 'RecoPrompt', 'Dzero')

    def test_mc_raw_duplicate_required_axis_raises(self):
        sparse = titled_sparse('hDupCent', D0_RECO_11_TITLES + ['Centrality'])
        with self.assertRaises(ValueError):
            get_sparse(mocked_source(sparse), 'RecoPrompt', 'Dzero')

    def test_data_raw_titles_agree_with_raw_axes(self):
        sparse = titled_sparse('hCharmBulkCorrelations', CHARM_BULK_TITLES)
        with patch('utils_thn.logger') as mock_logger:
            result, axes = get_sparse(mocked_source(sparse), 'CharmBulk', 'Dzero')
        self.assertIs(result, sparse)
        self.assertEqual(axes['MeanPtA'], 7)
        self.assertEqual(axes['NTracksB'], 11)
        mock_logger.warning.assert_not_called()

    def test_data_raw_core_title_conflict_raises(self):
        titles = list(CHARM_BULK_TITLES)
        titles[1], titles[2] = titles[2], titles[1]  # Pt and Centrality swapped
        sparse = titled_sparse('hSwappedCore', titles)
        with self.assertRaises(ValueError):
            get_sparse(mocked_source(sparse), 'CharmBulk', 'Dzero')

    def test_data_raw_noncore_title_conflict_only_warns(self):
        titles = list(CHARM_BULK_TITLES)
        titles[4], titles[5] = titles[5], titles[4]  # Bkg and FD scores swapped
        sparse = titled_sparse('hSwappedScores', titles)
        with patch('utils_thn.logger') as mock_logger:
            _, axes = get_sparse(mocked_source(sparse), 'CharmBulk', 'Dzero')
        self.assertEqual(axes['ScoreBkg'], 4)
        self.assertEqual(axes['ScoreFD'], 5)
        mock_logger.warning.assert_called()

    def test_data_raw_undeclared_resolved_axis_only_warns(self):
        titles = list(CHARM_BULK_TITLES)
        titles[3] = 'y'  # resolves to Y, which is not declared in CharmBulk raw_axes
        sparse = titled_sparse('hUndeclared', titles)
        with patch('utils_thn.logger') as mock_logger:
            _, axes = get_sparse(mocked_source(sparse), 'CharmBulk', 'Dzero')
        self.assertEqual(axes['Sign'], 3)
        mock_logger.warning.assert_called()

    def test_data_raw_wrong_ndim_raises(self):
        sparse = titled_sparse('hShort', CHARM_BULK_TITLES[:-1])
        with self.assertRaises(ValueError):
            get_sparse(mocked_source(sparse), 'CharmBulk', 'Dzero')

    def test_preprocessed_axes_come_from_derived_spec(self):
        titles = ['Centrality', 'y', '#it{p}_{T} (GeV/#it{c})', 'inv. mass (GeV/#it{c}^{2})',
                  'BDT score non-prompt.', 'BDT score bkg.']  # deliberately shuffled
        sparse = titled_sparse('hSparseRecoPrompt', titles)
        result, axes = get_sparse(mocked_source(sparse), 'RecoPrompt', 'Dzero', preprocessed=True)
        self.assertIs(result, sparse)
        self.assertEqual(axes, {'ScoreBkg': 0, 'ScoreFD': 1, 'Mass': 2, 'Pt': 3, 'Y': 4, 'Cent': 5})

    def test_preprocessed_ndim_mismatch_raises(self):
        sparse = titled_sparse('hSparseRecoPrompt', D0_RECO_13_TITLES[:5])
        with self.assertRaises(ValueError):
            get_sparse(mocked_source(sparse), 'RecoPrompt', 'Dzero', preprocessed=True)

    def test_preprocessed_bulk_bundle(self):
        joint = ROOT.TH2D('hMeanPtAxB', '', 4, 0, 1, 4, 0, 1)
        side_a = titled_sparse('hBulkA', ['MeanPtA', 'MeanPtB', 'NTracksB'])
        side_b = titled_sparse('hBulkB', ['MeanPtB', 'MeanPtA', 'NTracksA'])
        objects = {'Bulk/hMeanPtAxB': joint, 'Bulk/hBulkA': side_a, 'Bulk/hBulkB': side_b}
        source = Mock()
        source.Get.side_effect = objects.get
        source.GetName.return_value = 'fake.root'
        bundle, axes = get_sparse(source, 'Bulk', 'Dzero', preprocessed=True)
        self.assertEqual(set(bundle), {'hMeanPtAxB', 'a_side', 'b_side'})
        self.assertEqual(axes['hMeanPtAxB'], {'MeanPtA': 0, 'MeanPtB': 1})
        self.assertEqual(axes['a_side'], {'MeanPtA': 0, 'MeanPtB': 1, 'NTracksB': 2})
        self.assertEqual(axes['b_side'], {'MeanPtB': 0, 'MeanPtA': 1, 'NTracksA': 2})

    def test_apply_selections_scores(self):
        sparse = ROOT.THnSparseD('scores', '', 2, array('i', [10, 10]), array('d', [0, 0]), array('d', [1, 1]))
        for coordinates in ((.1, .9), (.9, .1), (.1, .1)):
            sparse.Fill(array('d', coordinates))
        apply_selections(sparse, {'ScorePrompt': 0, 'ScoreFD': 1}, [{'prompt_cuts': [.2]}], 0, 1)
        self.assertEqual(sparse.Projection(0).Integral(), 2)
        apply_selections(sparse, {'ScorePrompt': 0, 'ScoreFD': 1}, [{'non-prompt_cuts': [.2]}], 0, 1)
        self.assertEqual(sparse.Projection(0).Integral(), 1)

    def test_event_mean_pt(self):
        counts = np.array([[2., 0.], [0., 1.]])
        mean, n_events, n_tracks, mean_trk = event_mean_pt(counts, np.array([1., 3.]), np.array([2., 6.]))
        self.assertAlmostEqual(mean, 5 / 3)      # (2*1 + 1*3) / 3, event-weighted
        self.assertAlmostEqual(n_events, 3.)
        self.assertAlmostEqual(n_tracks, 10.)    # 2*2 + 1*6
        self.assertAlmostEqual(mean_trk, 2.2)    # (2*2*1 + 1*6*3) / 10, track-weighted
        with self.assertRaises(ValueError):
            event_mean_pt(counts * 0, np.array([1., 3.]), np.array([2., 6.]))

    def test_bulk_conditions_same_side_and_projects_opposite(self):
        from utils_proj_data import proj_data_bulk

        # Preprocessed Bulk bundle returned by utils_proj_data.load_sparse('Bulk'):
        #   a_side axes (MeanPtA, MeanPtB, NTracksB), b_side axes (MeanPtB, MeanPtA, NTracksA).
        bulk_a = ROOT.THnSparseD('a_side', '', 3, array('i', [10, 10, 10]),
                                 array('d', [0, 0, 0]), array('d', [1, 1, 10]))
        bulk_a.Fill(array('d', [.15, .85, 7.5]), 2.)
        bulk_b = ROOT.THnSparseD('b_side', '', 3, array('i', [10, 10, 10]),
                                 array('d', [0, 0, 0]), array('d', [1, 1, 10]))
        bulk_b.Fill(array('d', [.25, .65, 8.5]), 1.)
        bulk = {
            'hMeanPtAxB': ROOT.TH2D('hMeanPtAxB', '', 10, 0, 1, 10, 0, 1),
            'a_side': bulk_a,
            'b_side': bulk_b,
        }
        bulk_axes = {
            'a_side': {'MeanPtA': 0, 'MeanPtB': 1, 'NTracksB': 2},
            'b_side': {'MeanPtB': 0, 'MeanPtA': 1, 'NTracksA': 2},
        }
        config = {'projections': {'proj_data_bulk': {'preprocessed': True, 'meanPtBins': 2}},
                  'ptbins': [0., 1.]}
        process = {}
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            with patch('utils_proj_data.load_sparse', return_value=[(bulk, bulk_axes)]), \
                 patch('utils_proj_data.run_directory', return_value=base), \
                 patch('utils_proj_data.mean_pt_bins', return_value=[0, .5, 1]):
                proj_data_bulk(config, process)
            with ROOT.TFile(str(base / 'projs' / 'proj_bulk' / 'proj_bulk.root'), 'READ') as output:
                a = output.Get('a_side/pt_0_50/hMeanPtVsNTrk')
                b = output.Get('b_side/pt_0_50/hMeanPtVsNTrk')
                same_a = output.Get('a_side/pt_0_50/hMeanPtSame')
                same_b = output.Get('b_side/pt_0_50/hMeanPtSame')
                self.assertAlmostEqual(a.GetMean(1), .85)
                self.assertAlmostEqual(a.GetMean(2), 7.5)
                self.assertAlmostEqual(b.GetMean(1), .65)
                self.assertAlmostEqual(b.GetMean(2), 8.5)
                self.assertAlmostEqual(same_a.GetMean(), .15)
                self.assertAlmostEqual(same_b.GetMean(), .25)
                self.assertEqual(same_a.Integral(), a.Integral())
                self.assertEqual(same_b.Integral(), b.Integral())

    def test_fit_with_nonpositive_ndf_produces_diagnostics(self):
        from mass_fit import fitter_core_histo

        mass = ROOT.TH1D('test_mass', '', 4, 1.7, 2.1)
        mass.Fill(1.85)
        parameters = {'signal': 'kGaus', 'background': 'kExpo', 'sigma': .02,
                      'mass_limits': [1.7, 2.1], 'mean': 1.865, 'fix_sigma': False, 'rebin': 1}
        with patch('utils_mass_fit.DataHandler'), patch('utils_mass_fit.F2MassFitter') as fitter_type:
            mock_fitter = fitter_type.return_value
            mock_fitter.mass_zfit.return_value.valid = True
            mock_fitter.mass_zfit.return_value.converged = True
            mock_fitter.get_ndf.return_value = 0
            fitter, values, extras = fitter_core_histo(mass, parameters)
        self.assertIsNone(fitter)
        self.assertEqual(values['hFitValid'], (0., 0.))
        self.assertTrue(extras['diagnostic']['converged'])
        self.assertIn('ndf', extras['diagnostic']['reason'])

    def test_v0_event_weights_and_full_covariance(self):
        fractions = np.array([[.2, .8], [.6, .4]])
        mean = np.array([1., 3.])
        n_events = np.array([1., 3.])
        unit_covariance = np.array([[1., -1.], [-1., 1.]])
        values, propagated = v0_and_covariance(fractions, mean, n_events,
                                               np.array([.01, .04])[:, None, None] * unit_covariance, .5)
        np.testing.assert_allclose(values, [.6, -.6], rtol=0, atol=1e-14)
        np.testing.assert_allclose(propagated, [[.0468, -.0792], [-.0792, .2448]], rtol=0, atol=1e-14)
        same = {'a_side': np.array([1., 2.]), 'b_side': np.array([1., 3.])}
        opposite = {'a_side': np.array([2., 3.]), 'b_side': np.array([2., 4.])}
        counts = {side: np.ones(2) for side in same}
        self.assertAlmostEqual(bin_sigma(same, opposite, counts), np.sqrt(.625))

    def test_fraction_normalization(self):
        # data-driven pT-shape fraction per mean-pT range, computed inline
        yields = np.array([[30., 40.], [70., 60.]])
        n_ranges, n_pT = yields.shape
        fractions = np.zeros_like(yields)
        jacobian = np.zeros((yields.size, yields.size))
        for r in range(n_ranges):
            total = yields[r].sum()
            block = slice(r * n_pT, (r + 1) * n_pT)
            for i in range(n_pT):
                index = r * n_pT + i
                fractions[r, i] = yields[r, i] / total
                jacobian[index, block] = -yields[r, i] / total ** 2
                jacobian[index, index] += 1.0 / total
        covariance = jacobian @ np.diag(yields.ravel()) @ jacobian.T
        # each range's fraction is a pT spectrum shape summing to 1 over pT
        np.testing.assert_allclose(fractions.sum(axis=1), 1.)
        np.testing.assert_allclose(fractions[0], [3 / 7, 4 / 7])
        # within one range the pT bins are anti-correlated (sum-to-1 constraint)
        self.assertLess(covariance[0, 1], 0)
        np.testing.assert_allclose(covariance[[0, 1]].sum(axis=0), 0, atol=1e-15)

    def test_apply_selections_missing_axis_log_levels(self):
        with patch('utils_thn.logger') as mock_logger:
            sparse = ROOT.THnSparseD('nofd', '', 1, array('i', [10]), array('d', [0]), array('d', [1]))
            apply_selections(sparse, {'Pt': 0}, [{'fd_cuts': [.2]}], 0, 1)
            mock_logger.debug.assert_called()
            mock_logger.warning.assert_not_called()

        with patch('utils_thn.logger') as mock_logger:
            sparse = ROOT.THnSparseD('nocent', '', 1, array('i', [10]), array('d', [0]), array('d', [1]))
            apply_selections(sparse, {'Pt': 0}, {'centrality': [30, 40]}, 0, 1)
            mock_logger.warning.assert_called()

    def test_apply_cutset_missing_score_axis_raises(self):
        from utils_thn import apply_cutset

        sparse = ROOT.THnSparseD('cut', '', 2, array('i', [10, 10]), array('d', [0, 0]), array('d', [1, 1]))
        with self.assertRaises(ValueError):
            apply_cutset(sparse, {'ScoreBkg': 0, 'Pt': 1}, {'ScoreFD': {'min': [0.], 'max': [1.]}}, 0)
        with self.assertRaises(ValueError):
            apply_cutset(sparse, {'ScoreFD': 0, 'Pt': 1}, {'ScoreBkg': {'min': [0.], 'max': [1.]}}, 0)

    def test_load_mc_preprocessed_incompatible_file_raises(self):
        from utils_proj_mc import load_mc

        process = {'sparses': ['RecoPrompt'], 'preprocessed': True}
        axes6 = {'ScoreBkg': 0, 'ScoreFD': 1, 'Mass': 2, 'Pt': 3, 'Y': 4, 'Cent': 5}
        axes7 = {'ScoreBkg': 0, 'ScoreFD': 1, 'Mass': 2, 'Pt': 3, 'Y': 4, 'PtBMoth': 5, 'Cent': 6}
        sparse6 = ROOT.THnSparseD('s6', '', 6, array('i', [2] * 6), array('d', [0] * 6), array('d', [1] * 6))
        sparse7 = ROOT.THnSparseD('s7', '', 7, array('i', [2] * 7), array('d', [0] * 7), array('d', [1] * 7))
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            config = {'ptbins': [0., 1., 2.], 'Dmeson': 'Dzero', 'outdir': str(base)}
            mc_dir = base / 'preprocess' / 'mc' / 'pt_0_10'
            mc_dir.mkdir(parents=True)
            files = [mc_dir / 'AnalysisResults_pt_0_10_1.root', mc_dir / 'AnalysisResults_pt_0_10_2.root']
            for filename in files:
                write_empty_root(filename)
            with patch('utils_proj_mc.get_sparse', side_effect=[(sparse6, axes6), (sparse7, axes7)]):
                with self.assertRaises(ValueError):
                    list(load_mc(config, process, 0))

    def test_load_mc_raw_incompatible_file_raises(self):
        from utils_proj_mc import load_mc

        config = {'ptbins': [0., 1., 2.], 'Dmeson': 'Dzero', 'preprocess': {'inputs': []}}
        axes_a = {'ScoreBkg': 0, 'ScorePrompt': 1, 'ScoreFD': 2, 'Mass': 3, 'Pt': 4, 'Y': 5,
                  'CandType': 6, 'PtBMoth': 7, 'Origin': 8, 'NPvContr': 9, 'Cent': 10,
                  'Occ': 11, 'InteractionRate': 12}
        axes_b = dict(axes_a)
        axes_b['Occ'], axes_b['InteractionRate'] = 12, 11  # same keys/dim, different layout
        sparse = titled_sparse('hRaw', [
            'BDT score bkg.', 'BDT score prompt.', 'BDT score non-prompt.',
            'inv. mass (#pi K) (GeV/#it{c}^{2})', '#it{p}_{T} (GeV/#it{c})', 'y', 'D0 type',
            '#it{p}_{T}^{B} (GeV/#it{c})', 'Origin', 'Centrality',
            'Number of PV contributors', 'Occupancy', 'Interaction rate',
        ])
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            for index in (1, 2):
                write_empty_root(base / f'AnalysisResults_{index}.root')
            process = {'sparses': ['RecoPrompt'], 'files': [str(base)]}
            with patch('utils_proj_mc.get_sparse', side_effect=[(sparse, axes_a), (sparse, axes_b)]):
                with self.assertRaises(ValueError):
                    list(load_mc(config, process, 0))

    def test_echo_line_deduplicates_warnings_only(self):
        import runner

        seen = set()
        with patch('builtins.print') as mock_print:
            runner._echo_line('2026-01-01 00:00:00 | WARNING | mod | repeated\n', seen)
            runner._echo_line('2026-01-01 00:00:01 | WARNING | mod | repeated\n', seen)
            runner._echo_line('Traceback (most recent call last):\n', seen)
            runner._echo_line('Traceback (most recent call last):\n', seen)
            runner._echo_line('Error in <TFile::Open>: bad file\n', seen)
            runner._echo_line('Error in <TFile::Open>: bad file\n', seen)
            runner._echo_line('| ERROR | not echoed\n', seen)
            runner._echo_line('| CRITICAL | not echoed\n', seen)
        printed = [call.args[0] for call in mock_print.call_args_list]
        self.assertEqual(len(printed), 5)  # 1 warning + 2 tracebacks + 2 ROOT errors
        self.assertEqual(printed[0], '2026-01-01 00:00:00 | WARNING | mod | repeated')
        self.assertFalse(any('\n' in line for line in printed))
        self.assertFalse(any('| ERROR |' in line or '| CRITICAL |' in line for line in printed))

        with patch('builtins.print') as mock_print:
            runner._echo_line('| WARNING | no dedupe without a task set\n', None)
            runner._echo_line('| WARNING | no dedupe without a task set\n', None)
        self.assertEqual(mock_print.call_count, 2)

    def test_run_cmd_echoes_only_warnings_and_counts_all(self):
        import runner

        lines = [
            '2026-01-01 00:00:00 | WARNING | mod | repeated\n',
            '2026-01-01 00:00:01 | WARNING | mod | repeated\n',
            '| WARNING | unique\n',
            '| ERROR | an error\n',
            '| CRITICAL | a critical\n',
            'Traceback (most recent call last):\n',
            'Traceback (most recent call last):\n',
            'Error in <TFile::Open>: bad file\n',
        ]

        class FakeProc:
            def __init__(self, lines):
                self.stdout = iter(lines)

            def wait(self):
                return 0

        seen = set()
        with patch('runner.subprocess.Popen', side_effect=lambda *a, **k: FakeProc(lines)), \
             patch('builtins.print') as mock_print:
            log_file = StringIO()
            warns = runner.TaskExecutor._run_cmd(['python', 'script.py'], {}, log_file, seen_warns=seen)
            first_prints = mock_print.call_count
            warns_again = runner.TaskExecutor._run_cmd(['python', 'script.py'], {}, StringIO(), seen_warns=seen)
            second_prints = mock_print.call_count - first_prints
        self.assertEqual(warns, 3)  # every warning is counted, duplicates included
        self.assertEqual(warns_again, 3)
        self.assertEqual(first_prints, 5)   # 2 unique warnings + 2 tracebacks + 1 ROOT error
        self.assertEqual(second_prints, 3)  # warnings already seen by this task; errors never deduped
        for line in lines:
            self.assertIn(line, log_file.getvalue())
        printed = [call.args[0] for call in mock_print.call_args_list]
        self.assertFalse(any('| ERROR |' in line or '| CRITICAL |' in line for line in printed))
        self.assertEqual(sum('| WARNING |' in line for line in printed), 2)

    def test_parser_and_resolve_mean_pt_bins(self):
        self.assertEqual(
            parser_mean_pt_bins({'projections': {'proj_data_bulk': {'preprocessed': True, 'meanPtBins': 5}}}),
            {'nbins': 5, 'quantile_levels': [0.0015, 0.9985], 'source': 'sym'},
        )
        self.assertEqual(
            parser_mean_pt_bins({
                'projections': {'proj_data_bulk': {'preprocessed': True, 'meanPtBins': {
                    'nbins': 4, 'quantile_levels': [0.0, 1.0], 'source': 'a_side',
                }}}
            }),
            {'nbins': 4, 'quantile_levels': [0.0, 1.0], 'source': 'a_side'},
        )
        self.assertEqual(
            parser_mean_pt_bins({'projections': {'proj_data_bulk': {'preprocessed': True, 'meanPtBins': {}}}}),
            {'nbins': 8, 'quantile_levels': [0.0015, 0.9985], 'source': 'sym'},
        )

        invalid_configs = [
            {'projections': {'proj_data_bulk': {'preprocessed': False, 'meanPtBins': 5}}},
            {'projections': {'proj_data_bulk': {
                'preprocessed': True, 'selections': {'centrality': [30, 40]}, 'meanPtBins': 5,
            }}},
            {'projections': {'proj_data_bulk': {'preprocessed': True}}},
            {'projections': {'proj_data_bulk': {'preprocessed': True, 'meanPtBins': [0.0, 0.5, 1.0]}}},
            {'projections': {'proj_data_bulk': {'preprocessed': True, 'meanPtBins': True}}},
            {'projections': {'proj_data_bulk': {'preprocessed': True, 'meanPtBins': 5.0}}},
            {'projections': {'proj_data_bulk': {'preprocessed': True, 'meanPtBins': {
                'nbins': 5, 'quantile_levels': [0.5, 0.5],
            }}}},
            {'projections': {'proj_data_bulk': {'preprocessed': True, 'meanPtBins': {
                'nbins': 5, 'quantile_levels': [-0.1, 1.0],
            }}}},
            {'projections': {'proj_data_bulk': {'preprocessed': True, 'meanPtBins': {
                'nbins': 5, 'source': 'c_side',
            }}}},
        ]
        for bad in invalid_configs:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                parser_mean_pt_bins(bad)

        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            cfg = {'projections': {'proj_data_bulk': {'preprocessed': True, 'meanPtBins': 5}}}
            with patch('utils_common.run_directory', return_value=base):
                with self.assertRaises(FileNotFoundError):
                    mean_pt_bins(cfg)
                edges_file = base / 'mean_pt_bins' / 'edges.yml'
                edges_file.parent.mkdir(parents=True)
                # Mismatched nbins must raise
                edges_file.write_text(yaml.safe_dump({
                    'nbins': 4,
                    'quantile_levels': [0.0015, 0.9985],
                    'sources': {'sym': {'edges': [0.0, 0.25, 0.5, 0.75, 1.0]}},
                }), encoding='utf-8')
                with self.assertRaises(ValueError):
                    mean_pt_bins(cfg)
                # Mismatched quantile_levels must raise
                edges_file.write_text(yaml.safe_dump({
                    'nbins': 5,
                    'quantile_levels': [0.0, 1.0],
                    'sources': {'sym': {'edges': [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]}},
                }), encoding='utf-8')
                with self.assertRaises(ValueError):
                    mean_pt_bins(cfg)
                # Matching metadata resolves each source cleanly
                edges_file.write_text(yaml.safe_dump({
                    'nbins': 5,
                    'quantile_levels': [0.0015, 0.9985],
                    'sources': {
                        'sym': {'edges': [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]},
                        'a_side': {'edges': [0.0, 0.19, 0.39, 0.59, 0.79, 1.0]},
                        'b_side': {'edges': [0.0, 0.21, 0.41, 0.61, 0.81, 1.0]},
                    },
                }), encoding='utf-8')
                self.assertEqual(mean_pt_bins(cfg), [0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
                cfg_a = {'projections': {'proj_data_bulk': {
                    'preprocessed': True, 'meanPtBins': {'nbins': 5, 'source': 'a_side'},
                }}}
                self.assertEqual(mean_pt_bins(cfg_a), [0.0, 0.19, 0.39, 0.59, 0.79, 1.0])

    def test_make_mean_pt_bins_all_sources_and_consistency(self):
        from make_mean_pt_bins import make_mean_pt_bins

        with tempfile.TemporaryDirectory() as directory:
            run_dir = Path(directory)
            bulk_dir = run_dir / 'preprocess' / 'bulk'
            bulk_dir.mkdir(parents=True)
            for shard, shift in enumerate((0.0, 0.01)):
                h = ROOT.TH2D('hMeanPtAxB', '', 200, 0.0, 1.0, 200, 0.0, 1.0)
                for i in range(20, 180):
                    x = (i + 0.5) / 200.0
                    weight = float(100 - abs(i - 100))
                    h.Fill(x, min(0.995, x + shift), weight)
                with ROOT.TFile.Open(str(bulk_dir / f'AnalysisResults_bulk_{shard}.root'), 'RECREATE') as out:
                    out.mkdir('Bulk')
                    out.cd('Bulk')
                    h.Write('hMeanPtAxB')

            cfg = {
                'outdir': str(run_dir),
                'projections': {'proj_data_bulk': {
                    'preprocessed': True,
                    'meanPtBins': {'nbins': 5, 'quantile_levels': [0.0, 1.0], 'source': 'sym'},
                }},
            }
            with patch('make_mean_pt_bins.run_directory', return_value=run_dir):
                out_edges = make_mean_pt_bins(cfg, workers=1)

            self.assertEqual(out_edges, run_dir / 'mean_pt_bins' / 'edges.yml')
            data = yaml.safe_load(out_edges.read_text(encoding='utf-8'))
            self.assertEqual(data['nbins'], 5)
            self.assertEqual(data['quantile_levels'], [0.0, 1.0])
            self.assertEqual(set(data['sources']), {'sym', 'a_side', 'b_side'})

            with ROOT.TFile.Open(str(run_dir / 'mean_pt_bins' / 'cdf.root'), 'READ') as cdf_file:
                tot_a = int(round(cdf_file.Get('hMeanPtA').Integral(1, 200)))
                tot_b = int(round(cdf_file.Get('hMeanPtB').Integral(1, 200)))
            self.assertEqual(sum(b['a']['events'] for b in data['sources']['sym']['bins']), tot_a)
            self.assertEqual(sum(b['b']['events'] for b in data['sources']['sym']['bins']), tot_b)
            self.assertEqual(sum(b['a']['events'] for b in data['sources']['a_side']['bins']), tot_a)
            self.assertEqual(sum(b['b']['events'] for b in data['sources']['b_side']['bins']), tot_b)

            with patch('utils_common.run_directory', return_value=run_dir):
                for src in ('sym', 'a_side', 'b_side'):
                    cfg['projections']['proj_data_bulk']['meanPtBins']['source'] = src
                    edges = mean_pt_bins(cfg)
                    self.assertEqual(len(edges), 6)
                    self.assertEqual(edges, data['sources'][src]['edges'])

    def test_build_workflow_mean_pt_bins_and_expand(self):
        import runner

        cfg = {
            'groups': 'charmbulk',
            'operations': {'make_mean_pt_bins': True},
            'fitConfig': {'SigmaSource': 'file'},
            'projections': {'proj_data_bulk': {'preprocessed': True, 'meanPtBins': 5}},
        }
        wf = runner.build_workflow(cfg)
        by_name = {t.name: t for t in wf}
        self.assertIn('make_mean_pt_bins', by_name)
        self.assertEqual(by_name['make_mean_pt_bins'].deps, ())
        self.assertEqual(by_name['make_mean_pt_bins'].inputs, ())
        self.assertEqual(by_name['make_mean_pt_bins'].expand, 'inner')
        self.assertEqual(by_name['preprocess'].expand, 'inner')
        self.assertFalse(by_name['preprocess'].cached)
        self.assertEqual(by_name['preprocess'].outputs, ())
        self.assertEqual(by_name['pre_fit'].expand, 'inner')
        self.assertNotIn('make_mean_pt_bins', by_name['proj_mc_charmbulk'].deps)
        for task in wf:
            self.assertNotIn('preprocess', task.deps)
            if task.name != 'preprocess':
                self.assertNotIn('preprocess', task.config_keys)
        for consumer in ('proj_data_charmbulk', 'proj_bulk', 'efficiencies', 'pre_fit',
                         'mass_fit', 'cut_variation', 'mean_pt', 'pt_fraction', 'compute_v0pt'):
            self.assertIn('make_mean_pt_bins', by_name[consumer].deps)

        wf_chi2 = runner.build_workflow({'groups': 'chi2', 'operations': {}})
        self.assertNotIn('make_mean_pt_bins', [t.name for t in wf_chi2])
        for task in wf_chi2:
            self.assertNotIn('preprocess', task.deps)
            if task.name != 'preprocess':
                self.assertNotIn('preprocess', task.config_keys)

    def test_preprocess_dir_resolution(self):
        from utils_common import preprocess_dir

        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            custom = base / 'shared_prep'
            self.assertEqual(
                preprocess_dir({'outdir': str(base / 'run_a'), 'preprocess': {'outdir': str(custom)}}),
                (custom / 'preprocess').resolve(),
            )
            self.assertEqual(
                preprocess_dir({'outdir': str(base / 'run_a')}),
                (base / 'run_a' / 'preprocess').resolve(),
            )
            with self.assertRaises(ValueError):
                preprocess_dir({})

    def test_preprocessed_files_pt_merge_subdivide_and_cut_warnings(self):
        from utils_common import preprocessed_files, save_yaml

        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            prep = base / 'preprocess'
            cfg = {'outdir': str(base), 'ptbins': [1.0, 2.5]}

            # Populate bulk and data ([1, 1.5], [1.5, 2], [2, 2.5]) plus .partial and jobs/ noise
            for rel, fname in (
                ('bulk', 'AnalysisResults_bulk.root'),
                ('bulk/jobs', 'AnalysisResults_0_0.root'),
                ('data/pt_10_15', 'AnalysisResults_pt_10_15.root'),
                ('data/pt_10_15', 'AnalysisResults_pt_10_15.partial.root'),
                ('data/pt_10_15/jobs', 'AnalysisResults_0_0.root'),
                ('data/pt_15_20', 'AnalysisResults_pt_15_20.root'),
                ('data/pt_20_25', 'AnalysisResults_pt_20_25.root'),
            ):
                d = prep / rel
                d.mkdir(parents=True, exist_ok=True)
                (d / fname).write_bytes(b'ok')

            save_yaml(prep / 'data' / 'meta.yaml', {
                'Pt': [1.0, 1.5, 2.0, 2.5],
                'ScoreBkg': [0.01, 0.02, 0.05],
                'ScoreFD': [0.8, 0.9, 0.9],
                'Cent': [30.0, 40.0],
            })

            # Unsplit bulk lookup ignores jobs/
            bulk_files = preprocessed_files(cfg, 'bulk')
            self.assertEqual([Path(p).name for p in bulk_files], ['AnalysisResults_bulk.root'])

            # Exact single bin, 3-bin merge, and subdivision inside one bin
            exact = preprocessed_files(cfg, 'data', pt_range=(1.0, 1.5))
            self.assertEqual([Path(p).name for p in exact], ['AnalysisResults_pt_10_15.root'])

            merged = preprocessed_files(cfg, 'data', pt_range=(1.0, 2.5))
            self.assertEqual(
                [Path(p).name for p in merged],
                ['AnalysisResults_pt_10_15.root', 'AnalysisResults_pt_15_20.root', 'AnalysisResults_pt_20_25.root'],
            )

            subdivided = preprocessed_files(cfg, 'data', pt_range=(1.0, 1.25))
            self.assertEqual([Path(p).name for p in subdivided], ['AnalysisResults_pt_10_15.root'])

            # Uncovered pT range raises FileNotFoundError
            with self.assertRaises(FileNotFoundError):
                preprocessed_files(cfg, 'data', pt_range=(0.5, 1.5))
            with self.assertRaises(FileNotFoundError):
                preprocessed_files(cfg, 'data', pt_range=(2.0, 3.0))

            # Cut check: tighter-or-equal cut stays silent; looser than min(covered bins) warns
            with patch('utils_common.logger') as mock_logger:
                preprocessed_files(cfg, 'data', pt_range=(1.0, 2.5), cuts={'ScoreBkg': 0.01, 'ScoreFD': 0.8})
                mock_logger.warning.assert_not_called()

            with patch('utils_common.logger') as mock_logger:
                preprocessed_files(cfg, 'data', pt_range=(1.0, 2.5), cuts={'ScoreBkg': 0.02, 'ScoreFD': 0.85})
                self.assertEqual(mock_logger.warning.call_count, 2)

    def test_preprocess_per_target_meta_and_cross_check(self):
        import preprocess as prep_mod
        from utils_common import open_yaml, save_yaml
        from utils_prep import _record_selections

        # _record_selections uses canonical axis names, flattens axis_ranges, and skips ==1.0 score cuts
        data_axes = {'Mass': 0, 'Cent': 1, 'Pt': 2, 'ScoreBkg': 3, 'ScoreFD': 4, 'NTracksA': 5}
        bulk_axes = {'Cent': 0, 'MeanPtA': 1, 'NTracksA': 2}
        sels = [
            {'bkg_cuts': [0.01, 0.05]},
            {'prompt_cuts': [1.0, 1.0]},
            {'fd_cuts': [1.0]},
            {'centrality': [30, 40]},
            {'axis_ranges': {'NTracksA': [1, 2000], 'NonExistent': [0, 5]}},
        ]
        self.assertEqual(
            _record_selections(data_axes, sels, pt_bins=[1, 2, 3, 4]),
            {'Pt': [1.0, 2.0, 3.0, 4.0], 'ScoreBkg': [0.01, 0.05, 0.05], 'Cent': [30.0, 40.0],
             'NTracksA': [1.0, 2000.0]},
        )
        self.assertEqual(
            _record_selections(bulk_axes, sels),
            {'Cent': [30.0, 40.0], 'NTracksA': [1.0, 2000.0]},
        )
        mc_axes = {'Cent': 0, 'Pt': 1, 'ScoreBkg': 2, 'ScorePrompt': 3, 'ScoreFD': 4}
        self.assertIn(
            'ScorePrompt',
            _record_selections(mc_axes, [{'prompt_cuts': [0.5, 1.0]}], pt_bins=[1, 2, 3]),
        )

        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            raw_dir = base / 'raw'
            raw_dir.mkdir()
            raw_data = raw_dir / 'AnalysisResults_data_0.root'
            raw_mc = raw_dir / 'AnalysisResults_mc_0.root'
            raw_data.write_bytes(b'data')
            raw_mc.write_bytes(b'mc')

            def fake_extract(job):
                cfg, input_cfg, _filename, job_name, out_dir = job
                produced, meta = {}, {}
                for name in input_cfg['sparses']:
                    if name == 'Bulk':
                        p = out_dir / 'bulk' / 'jobs' / f'{job_name}.root'
                        p.parent.mkdir(parents=True, exist_ok=True)
                        p.write_bytes(b'bulk')
                        produced[p] = 10
                        meta['bulk'] = _record_selections(bulk_axes, input_cfg.get('selections'))
                    elif name == 'CharmBulk':
                        p = out_dir / 'data' / 'pt_10_20' / 'jobs' / f'{job_name}.root'
                        p.parent.mkdir(parents=True, exist_ok=True)
                        p.write_bytes(b'data')
                        produced[p] = 10
                        meta['data'] = _record_selections(data_axes, input_cfg.get('selections'), cfg['ptbins'])
                    else:
                        p = out_dir / 'mc' / 'pt_10_20' / 'jobs' / f'{job_name}.root'
                        p.parent.mkdir(parents=True, exist_ok=True)
                        p.write_bytes(b'mc')
                        produced[p] = 10
                        meta['mc'] = _record_selections(mc_axes, input_cfg.get('selections'), cfg['ptbins'])
                return produced, meta

            def fake_merge(groups, merge_workers=1):
                for grp_dir in groups:
                    folder = grp_dir.name
                    (grp_dir / f'AnalysisResults_{folder}.root').write_bytes(b'merged')

            class FakePool:
                def __init__(self, *a, **k):
                    pass

                def __enter__(self):
                    return self

                def __exit__(self, *a):
                    return False

                def imap_unordered(self, fn, jobs, chunksize=1):
                    for job in jobs:
                        yield fake_extract(job)

            class FakeCtx:
                def Pool(self, *a, **k):
                    return FakePool(*a, **k)

            # 1. Run data + bulk + mc with differing ScoreBkg (allowed) and matching shared keys -> matched
            cfg_match = base / 'cfg_match.yaml'
            cfg_match.write_text(yaml.safe_dump({
                'outdir': str(base),
                'Dmeson': 'Dzero',
                'ptbins': [1.0, 2.0],
                'preprocess': {
                    'outdir': str(base),
                    'inputs': [
                        {
                            'files': [str(raw_data)],
                            'sparses': ['CharmBulk', 'Bulk'],
                            'selections': [
                                {'bkg_cuts': [0.01]},
                                {'centrality': [30, 40]},
                                {'axis_ranges': {'NTracksA': [1, 2000]}},
                            ],
                        },
                        {
                            'files': [str(raw_mc)],
                            'sparses': ['RecoPrompt'],
                            'selections': [
                                {'bkg_cuts': [0.05]},
                                {'prompt_cuts': [1.0]},
                                {'centrality': [30, 40]},
                            ],
                        },
                    ],
                },
            }), encoding='utf-8')

            with patch('preprocess.mp.get_context', return_value=FakeCtx()), \
                 patch('preprocess.merge_groups', side_effect=fake_merge):
                prep_mod.preprocess(str(cfg_match), workers=1)

            prep = base / 'preprocess'
            self.assertFalse((prep / '.tmp').exists())
            self.assertEqual(
                open_yaml(prep / 'bulk' / 'meta.yaml'),
                {'Cent': [30.0, 40.0], 'NTracksA': [1.0, 2000.0]},
            )
            self.assertEqual(
                open_yaml(prep / 'data' / 'meta.yaml'),
                {'Pt': [1.0, 2.0], 'ScoreBkg': [0.01], 'Cent': [30.0, 40.0], 'NTracksA': [1.0, 2000.0]},
            )
            self.assertEqual(
                open_yaml(prep / 'mc' / 'meta.yaml'),
                {'Pt': [1.0, 2.0], 'ScoreBkg': [0.05], 'Cent': [30.0, 40.0]},
            )
            self.assertEqual(open_yaml(prep / '_meta_preprocess.yaml'), {'status': 'matched'})
            for target, expected_raw in (('bulk', raw_data), ('data', raw_data), ('mc', raw_mc)):
                self.assertEqual((prep / target / 'inputs.txt').read_text(encoding='utf-8').strip(), str(expected_raw))
                self.assertTrue((prep / target / 'config.yaml').is_file())
                self.assertFalse((prep / target / '_bins.yaml').exists())

            # 2. Add a 4th target with mismatched Cent/NTracksA/ScoreFD and rerun MC only -> unmatched + data inputs intact
            save_yaml(prep / 'extra' / 'meta.yaml', {
                'Cent': [0.0, 10.0],
                'NTracksA': [5.0, 2000.0],
                'ScoreFD': [0.5],
            })
            cfg_mc_fd = base / 'cfg_mc_fd.yaml'
            cfg_mc_fd.write_text(yaml.safe_dump({
                'outdir': str(base),
                'Dmeson': 'Dzero',
                'ptbins': [1.0, 2.0],
                'preprocess': {
                    'outdir': str(base),
                    'inputs': [{
                        'files': [str(raw_mc)],
                        'sparses': ['RecoPrompt'],
                        'selections': [{'fd_cuts': [0.8]}, {'centrality': [30, 40]}],
                    }],
                },
            }), encoding='utf-8')
            with patch('preprocess.mp.get_context', return_value=FakeCtx()), \
                 patch('preprocess.merge_groups', side_effect=fake_merge), \
                 patch('preprocess.logger') as mock_logger:
                prep_mod.preprocess(str(cfg_mc_fd), workers=1)
                self.assertEqual(mock_logger.warning.call_count, 3)

            summary = open_yaml(prep / '_meta_preprocess.yaml')
            self.assertEqual(summary['status'], 'unmatched')
            self.assertIn('Cent', summary)
            self.assertIn('NTracksA', summary)
            self.assertIn('ScoreFD', summary)
            self.assertNotIn('ScoreBkg', summary)
            # Single-target MC rerun preserved DATA/Bulk inputs.txt
            self.assertEqual((prep / 'data' / 'inputs.txt').read_text(encoding='utf-8').strip(), str(raw_data))

    def test_preprocess_temp_promote_failure_and_merge_only(self):
        import preprocess as prep_mod
        from utils_common import open_yaml
        from utils_prep import _record_selections

        data_axes = {'Mass': 0, 'Cent': 1, 'Pt': 2, 'ScoreBkg': 3}
        bulk_axes = {'Cent': 0, 'MeanPtA': 1}
        mc_axes = {'Cent': 0, 'Pt': 1, 'ScoreBkg': 2}

        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            raw_dir = base / 'raw'
            raw_dir.mkdir()
            raw_data = raw_dir / 'AnalysisResults_data_0.root'
            raw_mc = raw_dir / 'AnalysisResults_mc_0.root'
            raw_data.write_bytes(b'data')
            raw_mc.write_bytes(b'mc')

            def make_cfg(path, cent):
                path.write_text(yaml.safe_dump({
                    'outdir': str(base),
                    'Dmeson': 'Dzero',
                    'ptbins': [1.0, 2.0],
                    'preprocess': {
                        'outdir': str(base),
                        'inputs': [
                            {'files': [str(raw_data)], 'sparses': ['CharmBulk', 'Bulk'],
                             'selections': [{'centrality': cent}]},
                            {'files': [str(raw_mc)], 'sparses': ['RecoPrompt'],
                             'selections': [{'centrality': cent}]},
                        ],
                    },
                }), encoding='utf-8')

            def fake_extract(job):
                cfg, input_cfg, _filename, job_name, out_dir = job
                produced, meta = {}, {}
                for name in input_cfg['sparses']:
                    if name == 'Bulk':
                        p = out_dir / 'bulk' / 'jobs' / f'{job_name}.root'
                        p.parent.mkdir(parents=True, exist_ok=True)
                        p.write_bytes(b'bulk')
                        produced[p] = 5
                        meta['bulk'] = _record_selections(bulk_axes, input_cfg.get('selections'))
                    elif name == 'CharmBulk':
                        p = out_dir / 'data' / 'pt_10_20' / 'jobs' / f'{job_name}.root'
                        p.parent.mkdir(parents=True, exist_ok=True)
                        p.write_bytes(b'data')
                        produced[p] = 10
                        meta['data'] = _record_selections(data_axes, input_cfg.get('selections'), cfg['ptbins'])
                    else:
                        p = out_dir / 'mc' / 'pt_10_20' / 'jobs' / f'{job_name}.root'
                        p.parent.mkdir(parents=True, exist_ok=True)
                        p.write_bytes(b'mc')
                        produced[p] = 8
                        meta['mc'] = _record_selections(mc_axes, input_cfg.get('selections'), cfg['ptbins'])
                return produced, meta

            class FakePool:
                def __init__(self, *a, **k):
                    pass

                def __enter__(self):
                    return self

                def __exit__(self, *a):
                    return False

                def imap_unordered(self, fn, jobs, chunksize=1):
                    for job in jobs:
                        yield fake_extract(job)

            class FakeCtx:
                def Pool(self, *a, **k):
                    return FakePool(*a, **k)

            merged_targets = []
            fail_targets = set()

            def fake_merge(groups, merge_workers=1):
                for grp_dir in groups:
                    target = grp_dir.name if grp_dir.name == 'bulk' else grp_dir.parent.name
                    merged_targets.append(target)
                    if target in fail_targets:
                        raise RuntimeError(f'boom on {target}')
                    (grp_dir / f'AnalysisResults_{grp_dir.name}.root').write_bytes(b'merged')

            cfg_v1 = base / 'cfg_v1.yaml'
            cfg_v2 = base / 'cfg_v2.yaml'
            make_cfg(cfg_v1, [30, 40])
            make_cfg(cfg_v2, [0, 10])
            prep = base / 'preprocess'

            # 1. Clean baseline v1
            with patch('preprocess.mp.get_context', return_value=FakeCtx()), \
                 patch('preprocess.merge_groups', side_effect=fake_merge):
                prep_mod.preprocess(str(cfg_v1), workers=1)
            self.assertEqual(open_yaml(prep / 'data' / 'meta.yaml')['Cent'], [30.0, 40.0])

            # 2. v2 with keep_jobs=True where data merge fails: bulk & mc promote, data stays old v1, .tmp/data preserved
            merged_targets.clear()
            fail_targets.add('data')
            with patch('preprocess.mp.get_context', return_value=FakeCtx()), \
                 patch('preprocess.merge_groups', side_effect=fake_merge):
                with self.assertRaises(RuntimeError):
                    prep_mod.preprocess(str(cfg_v2), workers=1, keep_jobs=True)

            self.assertEqual(open_yaml(prep / 'bulk' / 'meta.yaml')['Cent'], [0.0, 10.0])
            self.assertEqual(open_yaml(prep / 'mc' / 'meta.yaml')['Cent'], [0.0, 10.0])
            self.assertEqual(open_yaml(prep / 'data' / 'meta.yaml')['Cent'], [30.0, 40.0])  # untouched!
            self.assertTrue((prep / '.tmp' / 'data' / '_bins.yaml').is_file())
            self.assertTrue((prep / 'mc' / '_bins.yaml').is_file())  # kept under --keep-jobs
            self.assertEqual(open_yaml(prep / '_meta_preprocess.yaml')['status'], 'unmatched')

            # 3. --merge-only Priority 1: resumes ONLY .tmp/data (never re-merges promoted mc/bulk even with kept jobs!)
            merged_targets.clear()
            fail_targets.clear()
            with patch('preprocess.merge_groups', side_effect=fake_merge):
                prep_mod.preprocess(str(cfg_v2), workers=1, keep_jobs=True, merge_only=True)
            self.assertEqual(merged_targets, ['data'])
            self.assertFalse((prep / '.tmp').exists())
            self.assertEqual(open_yaml(prep / 'data' / 'meta.yaml')['Cent'], [0.0, 10.0])
            self.assertEqual(open_yaml(prep / '_meta_preprocess.yaml'), {'status': 'matched'})

            # 4. --merge-only Priority 2: .tmp is empty, re-merges kept jobs/ in promoted dirs and cleans up
            merged_targets.clear()
            with patch('preprocess.merge_groups', side_effect=fake_merge):
                prep_mod.preprocess(str(cfg_v2), workers=1, keep_jobs=False, merge_only=True)
            self.assertEqual(set(merged_targets), {'bulk', 'data', 'mc'})
            for target in ('bulk', 'data', 'mc'):
                self.assertFalse((prep / target / '_bins.yaml').exists())
                self.assertEqual(list((prep / target).rglob('jobs')), [])

            # 5. --merge-only with neither .tmp nor kept jobs raises FileNotFoundError
            with self.assertRaises(FileNotFoundError):
                prep_mod.preprocess(str(cfg_v2), workers=1, merge_only=True)

            # 6. Incomplete extract in .tmp (missing _bins.yaml) raises RuntimeError
            incomplete = prep / '.tmp' / 'data' / 'pt_10_20' / 'jobs'
            incomplete.mkdir(parents=True)
            (incomplete / 'AnalysisResults_0_0.root').write_bytes(b'partial')
            with self.assertRaises(RuntimeError):
                prep_mod.preprocess(str(cfg_v2), workers=1, merge_only=True)

    def test_fingerprinter_stream_isolation_and_partial_filter(self):
        import os
        import runner
        from utils_common import save_yaml
        from utils_runner import Fingerprinter

        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            prep = base / 'preprocess'
            main_dir = base / 'cutvar_test'
            (main_dir / 'cutsets').mkdir(parents=True)
            (main_dir / 'cutsets' / 'cutset_00.yml').write_text('x: 1\n', encoding='utf-8')
            (main_dir / 'mean_pt_bins').mkdir(parents=True)
            (main_dir / 'mean_pt_bins' / 'edges.yml').write_text('nbins: 2\n', encoding='utf-8')

            bulk_f = prep / 'bulk' / 'AnalysisResults_bulk.root'
            data_f = prep / 'data' / 'pt_10_20' / 'AnalysisResults_pt_10_20.root'
            mc_f = prep / 'mc' / 'pt_10_20' / 'AnalysisResults_pt_10_20.root'
            partial_f = prep / 'data' / 'pt_10_20' / 'AnalysisResults_pt_10_20.partial.root'
            for f in (bulk_f, data_f, mc_f, partial_f):
                f.parent.mkdir(parents=True, exist_ok=True)
                f.write_bytes(b'v1')
            save_yaml(prep / 'data' / 'meta.yaml', {'Pt': [1.0, 2.0]})
            save_yaml(prep / 'mc' / 'meta.yaml', {'Pt': [1.0, 2.0]})
            save_yaml(prep / 'bulk' / 'meta.yaml', {})

            cfg = {
                'outdir': str(base),
                'groups': 'charmbulk',
                'Dmeson': 'Dzero',
                'ptbins': [1.0, 2.0],
                'operations': {},
                'projections': {
                    'proj_data_bulk': {'preprocessed': True, 'meanPtBins': 2},
                    'proj_data_charmbulk': {'preprocessed': True},
                    'proj_mc_charmbulk': {'preprocessed': True},
                },
            }
            wf = runner.build_workflow(cfg)
            by_name = {t.name: t for t in wf}
            fp = Fingerprinter(base / '.cache')

            def hashes():
                return {
                    name: fp.compute(by_name[name], cfg, by_name, main_dir)[0]
                    for name in ('make_mean_pt_bins', 'proj_bulk', 'proj_data_charmbulk', 'proj_mc_charmbulk')
                }

            h0 = hashes()

            # .partial.root must be ignored
            partial_f.write_bytes(b'v2_partial_ignored')
            self.assertEqual(hashes(), h0)

            # Mutating MC only changes proj_mc_charmbulk
            mc_f.write_bytes(b'v2_mc_changed')
            os.utime(mc_f, ns=(mc_f.stat().st_atime_ns, mc_f.stat().st_mtime_ns + 1_000_000))
            h_mc = hashes()
            self.assertNotEqual(h_mc['proj_mc_charmbulk'], h0['proj_mc_charmbulk'])
            self.assertEqual(h_mc['proj_data_charmbulk'], h0['proj_data_charmbulk'])
            self.assertEqual(h_mc['make_mean_pt_bins'], h0['make_mean_pt_bins'])
            self.assertEqual(h_mc['proj_bulk'], h0['proj_bulk'])

            # Mutating DATA only changes proj_data_charmbulk
            data_f.write_bytes(b'v2_data_changed')
            os.utime(data_f, ns=(data_f.stat().st_atime_ns, data_f.stat().st_mtime_ns + 1_000_000))
            h_data = hashes()
            self.assertNotEqual(h_data['proj_data_charmbulk'], h_mc['proj_data_charmbulk'])
            self.assertEqual(h_data['proj_mc_charmbulk'], h_mc['proj_mc_charmbulk'])
            self.assertEqual(h_data['make_mean_pt_bins'], h_mc['make_mean_pt_bins'])
            self.assertEqual(h_data['proj_bulk'], h_mc['proj_bulk'])

            # Mutating bulk only changes make_mean_pt_bins & proj_bulk
            bulk_f.write_bytes(b'v2_bulk_changed')
            os.utime(bulk_f, ns=(bulk_f.stat().st_atime_ns, bulk_f.stat().st_mtime_ns + 1_000_000))
            h_bulk = hashes()
            self.assertNotEqual(h_bulk['make_mean_pt_bins'], h_data['make_mean_pt_bins'])
            self.assertNotEqual(h_bulk['proj_bulk'], h_data['proj_bulk'])
            self.assertEqual(h_bulk['proj_data_charmbulk'], h_data['proj_data_charmbulk'])
            self.assertEqual(h_bulk['proj_mc_charmbulk'], h_data['proj_mc_charmbulk'])

            # preprocessed: False skips external preprocessed stats
            cfg_raw = {**cfg, 'projections': {**cfg['projections'], 'proj_data_charmbulk': {'preprocessed': False}}}
            self.assertEqual(fp._external_input_stats(by_name['proj_data_charmbulk'], cfg_raw), [])

    def test_runner_non_cas_preprocess_test_skip_and_only(self):
        import json
        import runner
        from utils_common import save_yaml

        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            prep = base / 'preprocess'
            cfg_path = base / 'cfg.yml'
            cfg = {
                'outdir': str(base),
                'suffix': 's1',
                'groups': 'charmbulk',
                'Dmeson': 'Dzero',
                'ptbins': [1.0, 2.0],
                'operations': {
                    'preprocess': True,
                    'make_mean_pt_bins': False,
                },
                'projections': {
                    'proj_data_bulk': {'preprocessed': True, 'meanPtBins': 2},
                },
            }
            cfg_path.write_text(yaml.safe_dump(cfg), encoding='utf-8')

            calls = []

            def fake_execute(self, task, sandbox, cutset_source_dir, checkpoint=False, resume=False):
                calls.append((task.name, sandbox))
                if task.name == 'preprocess':
                    (prep / 'bulk').mkdir(parents=True, exist_ok=True)
                    (prep / 'bulk' / 'AnalysisResults_bulk.root').write_bytes(b'bulk')
                    save_yaml(prep / 'bulk' / 'meta.yaml', {})
                elif task.name == 'make_mean_pt_bins':
                    (sandbox / 'mean_pt_bins').mkdir(parents=True, exist_ok=True)
                    (sandbox / 'mean_pt_bins' / 'edges.yml').write_text('nbins: 2\n', encoding='utf-8')
                return '00:00', 0, [f'python {task.script}']

            # 1. direct mode runs preprocess with sandbox=None, no .cache/preprocess, no manifest entry
            with patch.object(runner.TaskExecutor, 'execute', fake_execute):
                runner.run(str(cfg_path), workers=1, mode='direct')
            self.assertEqual(calls, [('preprocess', None)])
            self.assertFalse((base / '.cache' / 'preprocess').exists())
            manifest_path = base / 'cutvar_s1' / 'manifest.json'
            self.assertFalse(manifest_path.exists())

            # 2. --only runs a task even when operations.<op> is False, and records commands in _meta.json
            calls.clear()
            with patch.object(runner.TaskExecutor, 'execute', fake_execute):
                runner.run(str(cfg_path), workers=1, mode='direct', only=['make_mean_pt_bins'])
            self.assertEqual(len(calls), 1)
            self.assertEqual(calls[0][0], 'make_mean_pt_bins')
            self.assertIsNotNone(calls[0][1])
            manifest = json.loads(manifest_path.read_text(encoding='utf-8'))
            self.assertIn('make_mean_pt_bins', manifest)
            self.assertNotIn('preprocess', manifest)
            meta = json.loads((base / '.cache' / 'make_mean_pt_bins' / manifest['make_mean_pt_bins'] / '_meta.json')
                              .read_text(encoding='utf-8'))
            self.assertEqual(meta['commands'], ['python make_mean_pt_bins.py'])

            # 3. --mode test skips preprocess even when operations.preprocess=True, still runs consumer
            cfg['operations']['make_mean_pt_bins'] = True
            cfg_path.write_text(yaml.safe_dump(cfg), encoding='utf-8')
            calls.clear()
            with patch.object(runner.TaskExecutor, 'execute', fake_execute):
                runner.run(str(cfg_path), workers=1, mode='test')
            self.assertEqual([name for name, _ in calls], ['make_mean_pt_bins'])

            # 4. Unknown task in --only fails fast
            with self.assertRaises(ValueError):
                runner.run(str(cfg_path), workers=1, mode='test', only=['no_such_task'])
if __name__ == '__main__':
    unittest.main()
