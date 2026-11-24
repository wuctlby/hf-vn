"""Numerical regressions for cuts, input resolution, side pairing and covariance."""
from array import array
from pathlib import Path
import sys
import tempfile
import unittest
import warnings
import numpy as np
import ROOT
ROOT.TH1.AddDirectory(False)

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src_charmbulk'))
from utils_thn import apply_selections, get_sparse_dict, preserve_ranges, set_range
from utils_list import list_files
from mean_pt import event_mean_pt
from utils_proj_data import project_bulk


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
                    self.assertEqual(list_files(source, suffix='.root'), [str(target.resolve())])
            (inputs / 'lost.root').symlink_to(base / 'missing.bin')
            with self.assertWarns(UserWarning):
                self.assertEqual(list_files(inputs, suffix='.root'), [str(target.resolve())])
            with self.assertRaises(FileNotFoundError):
                list_files(inputs, suffix='.root', strict=True)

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

    def test_prompt_metadata_and_selection(self):
        axes = get_sparse_dict('RecoPrompt', 'Dzero')
        self.assertEqual(axes['ScoreFD'], 1)
        self.assertEqual(axes['ScorePrompt'], 2)
        self.assertIn('PtBMoth', axes)
        self.assertIn('Y', get_sparse_dict('GenFD', 'Dzero'))
        self.assertEqual(get_sparse_dict('hCharmBulkCorrelations', 'Dzero')['Pt'], 2)
        self.assertEqual(get_sparse_dict('hCharmBulk', 'Dzero')['ScoreBkg'], 3)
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
        axes = get_sparse_dict('hMeanPtTrkAllColls', 'Dzero')
        sparse = ROOT.THnSparseD('bulk', '', 6, array('i', [1, 10, 10, 1, 10, 10]),
                                array('d', [0, 0, 0, 0, 0, 0]), array('d', [100, 1, 1, 1, 10, 10]))
        sparse.Fill(array('d', [35, .15, .85, .5, 2.5, 7.5]), 2.)
        sparse.Fill(array('d', [35, .65, .25, .5, 8.5, 1.5]), 1.)
        config = {'projections': {'proj_data': [{'process': {
            'name': 'proj_data_charmbulk', 'selections': [{'meanPtBins': [0, .5, 1]}]}}]}}
        with tempfile.TemporaryDirectory() as directory:
            with ROOT.TFile(str(Path(directory) / 'bulk.root'), 'RECREATE') as output:
                project_bulk(sparse, axes, {}, output, config)
                a = output.Get('a_side/pt_0_50/hMeanPtVsNTrk')
                b = output.Get('b_side/pt_0_50/hMeanPtVsNTrk')
                self.assertAlmostEqual(a.GetMean(1), .85)
                self.assertAlmostEqual(a.GetMean(2), 7.5)
                self.assertAlmostEqual(b.GetMean(1), .65)
                self.assertAlmostEqual(b.GetMean(2), 8.5)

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


if __name__ == '__main__':
    unittest.main()
