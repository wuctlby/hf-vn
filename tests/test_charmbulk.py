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

from compute_v0pt import bin_sigma, v0_and_covariance
from mean_pt import event_mean_pt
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
        self.assertEqual(axes['ScoreFD'], 1)
        self.assertEqual(axes['ScorePrompt'], 2)
        self.assertEqual(axes['Cent'], 10)
        layout_warnings = [call for call in mock_logger.warning.call_args_list
                           if call.args and 'raw axis layout differs' in call.args[0]]
        self.assertEqual(len(layout_warnings), 1)
        report = layout_warnings[0].args[2]
        self.assertIn('missing:Occ', report)
        self.assertIn('missing:InteractionRate', report)
        self.assertIn('shifted:ScorePrompt:1->2', report)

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
        config = {'projections': {'proj_data_charmbulk': {'selections': {'meanPtBins': [0, .5, 1]}}},
                  'ptbins': [0., 1.]}
        process = {'selections': {'meanPtBins': [0, .5, 1]}}
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            with patch('utils_proj_data.load_sparse', return_value=[(bulk, bulk_axes)]), \
                 patch('utils_proj_data.run_directory', return_value=base):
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

        config = {'ptbins': [0., 1., 2.], 'Dmeson': 'Dzero'}
        process = {'sparses': ['RecoPrompt'], 'preprocessed': True}
        axes6 = {'ScoreBkg': 0, 'ScoreFD': 1, 'Mass': 2, 'Pt': 3, 'Y': 4, 'Cent': 5}
        axes7 = {'ScoreBkg': 0, 'ScoreFD': 1, 'Mass': 2, 'Pt': 3, 'Y': 4, 'PtBMoth': 5, 'Cent': 6}
        sparse6 = ROOT.THnSparseD('s6', '', 6, array('i', [2] * 6), array('d', [0] * 6), array('d', [1] * 6))
        sparse7 = ROOT.THnSparseD('s7', '', 7, array('i', [2] * 7), array('d', [0] * 7), array('d', [1] * 7))
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            mc_dir = base / 'preprocess' / 'pt_0_10' / 'MC'
            mc_dir.mkdir(parents=True)
            files = [mc_dir / 'AnalysisResults_pt_0_10_1.root', mc_dir / 'AnalysisResults_pt_0_10_2.root']
            for filename in files:
                write_empty_root(filename)
            with patch('utils_proj_mc.run_directory', return_value=base), \
                 patch('utils_proj_mc.get_sparse', side_effect=[(sparse6, axes6), (sparse7, axes7)]):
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


if __name__ == '__main__':
    unittest.main()
