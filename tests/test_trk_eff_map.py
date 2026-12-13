"""ROOT round-trip regressions for charm-bulk track weight maps."""
from pathlib import Path
import tempfile
import unittest

import numpy as np
import ROOT
import yaml

from deps.trk_eff_map import COUNTS, TASK, main


def write_input(path, cells, bad_accounting=False):
    """Two fine bins per axis merge into one populated analysis bin."""
    path.parent.mkdir(parents=True)
    with ROOT.TFile.Open(str(path), "RECREATE") as output:
        directory = output.mkdir(TASK)
        for k, name in enumerate(COUNTS):
            h = ROOT.TH2D(name, name, 5, 0., 1., 4, -1., 1.)
            for (ix, iy), row in cells.items():
                h.SetBinContent(ix, iy, row[k])
                h.SetBinError(ix, iy, np.sqrt(2 * row[k]))
            if bad_accounting and name == "hEffRecAll":
                h.SetBinContent(0, 0, 1)
            directory.WriteObject(h, name)


class TestTrackWeights(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.paths = [self.root / str(run) / "AnalysisResults.root" for run in (111, 222)]
        # Gen, RecAll, RecPrim, RecSec, RecOtherColl, RecFake, RecPrimGenPt.
        write_input(self.paths[0], {(2, 1): (8, 8, 4, 1, 1, 2, 4),
                                    (3, 2): (12, 8, 6, 1, 1, 0, 5)})
        write_input(self.paths[1], {(2, 1): (70, 30, 20, 6, 3, 1, 25)})
        self.cfg = dict(runs={111: str(self.paths[0]), 222: str(self.paths[1])},
                        pt_edges=[0.2, 0.6, 1.0], eta_edges=[-1., 0., 1.],
                        quality=dict(high_pt_min=0.2, min_counts=50, max_relative_error=0.2),
                        plots=False, outdir=str(self.root / "output"))

    def run_config(self):
        cfgfile = self.root / "config.yaml"
        cfgfile.write_text(yaml.safe_dump(self.cfg))
        main(cfgfile)

    def test_pooled_ratios_run_ratios_sumw2_and_invalid_bins(self):
        self.run_config()
        outdir = Path(self.cfg["outdir"])
        with ROOT.TFile.Open(str(outdir / "trk_eff_map.root")) as output:
            prim = output.Get("hEffRecPrim")
            self.assertEqual(prim.GetBinContent(1, 1), 30)
            self.assertAlmostEqual(prim.GetBinError(1, 1) ** 2, 60.)
            gen = 90
            rec = 46
            for key, expected in (("hWeight", gen / rec), ("hWeightPureEff", gen / 30),
                                  ("hWeightGenPt", 30 / rec * gen / 34)):
                h = output.Get(key)
                self.assertEqual(h.ClassName(), "TH2F")
                self.assertAlmostEqual(h.GetBinContent(1, 1), expected, places=6)
                self.assertEqual(h.GetBinContent(2, 1), 0)
                self.assertEqual(h.GetBinError(2, 1), 0)
            err = output.Get("hWeight").GetBinError(1, 1)
            self.assertAlmostEqual(err, gen / rec * np.sqrt(2 / gen + 2 / rec))
            self.assertEqual(output.Get("hHighPtFlags").GetBinContent(1, 1), 3)
        for run, expected in ((111, 20 / 16), (222, 70 / 30)):
            with ROOT.TFile.Open(str(outdir / "runs" / str(run) / "trk_eff_map.root")) as output:
                self.assertAlmostEqual(output.Get("hWeight").GetBinContent(1, 1), expected, places=6)

    def test_migration_weights_validate_each_methods_efficiency(self):
        path = self.root / "migration" / "AnalysisResults.root"
        write_input(path, {(2, 1): (10, 15, 11, 2, 1, 1, 8),
                           (4, 3): (10, 12, 8, 2, 1, 1, 11)})
        del self.cfg["runs"]
        self.cfg["input"] = str(path)
        self.run_config()
        with ROOT.TFile.Open(str(Path(self.cfg["outdir"]) / "trk_eff_map.root")) as output:
            nominal, pure, genpt = (output.Get(k) for k in ("hWeight", "hWeightPureEff", "hWeightGenPt"))
            self.assertEqual(nominal.GetBinContent(1, 1), 0)
            self.assertEqual(nominal.GetBinError(1, 1), 0)
            self.assertEqual(pure.GetBinContent(1, 1), 0)
            self.assertAlmostEqual(genpt.GetBinContent(1, 1), 11 / 15 * 10 / 8, places=6)
            self.assertAlmostEqual(nominal.GetBinContent(2, 2), 10 / 12, places=6)
            self.assertEqual(genpt.GetBinContent(2, 2), 0)

    def test_misalignment_and_fine_accounting_are_rejected(self):
        self.cfg["pt_edges"][0] = 0.21
        with self.assertRaisesRegex(ValueError, "do not align"):
            self.run_config()
        self.cfg["pt_edges"][0] = 0.2
        path = self.root / "bad" / "AnalysisResults.root"
        write_input(path, {}, bad_accounting=True)
        self.cfg["runs"] = {333: str(path)}
        with self.assertRaisesRegex(ValueError, "RecAll accounting mismatch"):
            self.run_config()
