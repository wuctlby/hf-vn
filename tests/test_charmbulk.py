"""Numerical regressions for cuts, input resolution, side pairing and covariance."""
from array import array
from pathlib import Path
import tempfile
import unittest
import warnings
from unittest.mock import patch

import numpy as np
import ROOT

from compute_v0pt import bin_sigma, v0_and_covariance
from mean_pt import event_mean_pt
from utils_data_model import derived_axes, resolve_axes_from_titles
from utils_list import list_files
from utils_thn import apply_selections, get_sparse_dict, preserve_ranges, set_range

ROOT.TH1.AddDirectory(False)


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

    def test_axis_resolution_and_derived_layouts(self):
        titles_13 = [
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
        axes, unmatched = resolve_axes_from_titles(titles_13)
        self.assertEqual(axes['ScoreBkg'], 0)
        self.assertEqual(axes['ScorePrompt'], 1)
        self.assertEqual(axes['ScoreFD'], 2)
        self.assertEqual(axes['Cent'], 9)
        self.assertEqual(axes['NPvContr'], 10)
        self.assertEqual(axes['Occ'], 11)
        self.assertEqual(axes['InteractionRate'], 12)
        self.assertEqual(unmatched, [])
        self.assertTrue(set(derived_axes['RecoFD']) | {'Origin', 'CandType'} <= set(axes))

        titles_11 = [
            'BDT score bkg.', 'BDT score non-prompt.', 'BDT score prompt.',
            'inv. mass (#pi K) (GeV/#it{c}^{2})', '#it{p}_{T} (GeV/#it{c})', 'y',
            'D0 type', '#it{p}_{T}^{B} (GeV/#it{c})', 'Origin',
            'Number of PV contributors', 'Centrality',
        ]
        axes, unmatched = resolve_axes_from_titles(titles_11)
        self.assertEqual(axes['ScoreFD'], 1)
        self.assertEqual(axes['ScorePrompt'], 2)
        self.assertEqual(axes['Cent'], 10)
        self.assertEqual(axes['NPvContr'], 9)
        self.assertEqual(axes['Pt'], 4)
        self.assertEqual(axes['PtBMoth'], 7)
        self.assertEqual(unmatched, [])
        self.assertTrue(set(derived_axes['RecoFD']) | {'Origin', 'CandType'} <= set(axes))

        self.assertIn('PtBMoth', derived_axes['RecoFD'])
        self.assertNotIn('PtBMoth', derived_axes['RecoPrompt'])
        self.assertEqual(derived_axes['GenFD'], ['Pt', 'PtBMoth', 'Y', 'Cent'])
        self.assertEqual(get_sparse_dict('hCharmBulkCorrelations', 'Dzero')['Pt'], 2)
        self.assertEqual(get_sparse_dict('hCharmBulk', 'Dzero')['ScoreBkg'], 3)

    def test_duplicate_axis_goes_to_unmatched(self):
        axes, unmatched = resolve_axes_from_titles(['y', 'y'])
        self.assertEqual(axes, {'Y': 0})
        self.assertEqual(unmatched, [(1, 'y')])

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

    def test_get_mc_sparse_preprocessed_resolves_titles(self):
        from unittest.mock import Mock
        from utils_thn import get_mc_sparse

        # derived_axes['RecoPrompt'] = ['ScoreBkg','ScoreFD','Mass','Pt','Y','Cent'] (6 axes)
        sparse = ROOT.THnSparseD('hSparseRecoPrompt', '', 6, array('i', [10] * 6),
                                 array('d', [0] * 6), array('d', [1] * 6))
        titles = [
            'BDT score bkg.',
            'BDT score non-prompt.',
            'inv. mass (#pi K) (GeV/#it{c}^{2})',
            '#it{p}_{T} (GeV/#it{c})',
            'y',
            'Centrality',
        ]
        for i, title in enumerate(titles):
            sparse.GetAxis(i).SetTitle(title)
        source = Mock()
        source.Get.return_value = sparse
        source.GetName.return_value = 'fake.root'
        _, axes = get_mc_sparse(source, 'RecoPrompt', 'Dzero', preprocessed=True)
        self.assertEqual(axes['ScoreBkg'], 0)
        self.assertEqual(axes['ScoreFD'], 1)
        self.assertEqual(axes['Mass'], 2)
        self.assertEqual(axes['Pt'], 3)
        self.assertEqual(axes['Y'], 4)
        self.assertEqual(axes['Cent'], 5)

    def test_run_cmd_echo_filter(self):
        from io import StringIO
        import runner

        lines = [
            '| WARNING | a warning\n',
            '| ERROR | an error\n',
            '| CRITICAL | a critical\n',
            'Traceback (most recent call last):\n',
            'Error in <TFile::Open>: bad file\n',
        ]

        class FakeProc:
            def __init__(self, lines):
                self.stdout = iter(lines)

            def wait(self):
                return 0

        log_file = StringIO()
        with patch('runner.subprocess.Popen', return_value=FakeProc(lines)), \
             patch('builtins.print') as mock_print:
            warns = runner.TaskExecutor._run_cmd(['python', 'script.py'], {}, log_file)
        self.assertEqual(warns, 1)
        log_content = log_file.getvalue()
        for line in lines:
            self.assertIn(line, log_content)
        self.assertEqual(mock_print.call_count, 3)
        printed = [call.args[0] for call in mock_print.call_args_list]
        self.assertTrue(any('WARNING' in p for p in printed))
        self.assertTrue(any('Traceback' in p for p in printed))
        self.assertTrue(any('Error in <' in p for p in printed))
        self.assertFalse(any('| ERROR |' in p for p in printed))
        self.assertFalse(any('| CRITICAL |' in p for p in printed))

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
                tf = ROOT.TFile.Open(str(filename), 'RECREATE')
                tf.Close()
            with patch('utils_proj_mc.run_directory', return_value=base), \
                 patch('utils_proj_mc.get_sparse', side_effect=[(sparse6, axes6), (sparse7, axes7)]):
                with self.assertRaises(ValueError):
                    list(load_mc(config, process, 0))


if __name__ == '__main__':
    unittest.main()
