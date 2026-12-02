import sys
import ROOT
import yaml
import argparse
from pathlib import Path
SCRIPT_DIR = Path(__file__).parent
sys.path.append(str(SCRIPT_DIR.parent))
from utils_list import list_files

# ROOT.gStyle.SetNumberContours(99)
ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetPalette(ROOT.kViridis)



import ROOT


def draw_2d_hist(
    hist,
    canvas_name: str,
    draw_opt: str,
    out_png,
    logz: bool = False,
    z_range: tuple[float, float] | None = None,
):
    """Draw a 2D histogram with COLZ or SURF options and save to PNG."""
    is_3d = "SURF" in draw_opt.upper()
    has_colorbar = "Z" in draw_opt.upper()

    c = ROOT.TCanvas(canvas_name, canvas_name, 1000, 800)
    c.SetLogx()
    if logz:
        c.SetLogz()

    c.SetLeftMargin(0.10)
    c.SetBottomMargin(0.10)
    c.SetRightMargin(0.12 if has_colorbar else 0.06)

    if is_3d:
        c.SetTheta(38)
        c.SetPhi(45)

    # DrawCopy lets the pad own its copy without mutating the original hist
    h_draw = hist.DrawCopy(draw_opt)
    h_draw.GetXaxis().SetRangeUser(0.1, 5.0)
    h_draw.GetYaxis().SetRangeUser(-0.8, 0.8)
    h_draw.GetXaxis().SetTitle("MC truth #it{p}_{T} (GeV/#it{c})")
    h_draw.GetYaxis().SetTitle("#eta")
    h_draw.GetXaxis().SetNoExponent(True)

    offset = 1.6 if is_3d else 1.2
    h_draw.GetXaxis().SetTitleOffset(offset)
    h_draw.GetYaxis().SetTitleOffset(offset)
    if is_3d:
        h_draw.GetXaxis().CenterTitle(True)
        h_draw.GetYaxis().CenterTitle(True)

    if z_range is not None:
        h_draw.SetMinimum(z_range[0])
        h_draw.SetMaximum(z_range[1])
    elif logz:
        # Avoid zero-bin warnings in log Z scale
        h_draw.SetMinimum(0.01)

    h_draw.GetZaxis().SetMoreLogLabels(False)

    c.Modified()
    c.Update()
    c.SaveAs(str(out_png))
    return c, h_draw

from pathlib import Path
import yaml
import ROOT

def draw_eff_summary(
    h_rec,
    h_gen,
    h_eff,
    out_path,
    canvas_name: str = "c_trk_eff_summary",
    x_range: tuple[float, float] = (0.1, 5.0),
    y_range: tuple[float, float] = (-0.8, 0.8),
    eff_range: tuple[float, float] = (0.0, 1.05),
):
    """Draw Rec, Gen (shared log-Z colorbar) and Efficiency side by side."""
    # Exact pixel geometry so all 3 plot frames have identical size (W_PLOT x H_PLOT)
    w_plot, h_plot = 560, 520
    m_top, m_bot = 75, 95
    h_tot = m_top + h_plot + m_bot

    # Frame-to-frame gaps: gap_23 = 3 * gap_12
    gap_12 = 50
    gap_23 = 3 * gap_12
    r1 = 20
    l2 = gap_12 - r1
    r2 = 85
    l3 = gap_23 - r2

    lr_margins = [
        (95, r1),                # Rec: Y axis + title
        (l2, r2),                # Gen: shared log-Z colorbar
        (l3, 130),               # Eff: Y labels + linear Z colorbar + 'Efficiency' title
    ]
    pad_ws = [l + w_plot + r for l, r in lr_margins]
    w_tot = sum(pad_ws)

    x_edges = [0.0]
    for pw in pad_ws:
        x_edges.append(x_edges[-1] + pw / w_tot)

    max_z = max(h_rec.GetMaximum(), h_gen.GetMaximum())
    panels = [
        dict(
            hist=h_rec,
            title="Reconstructed matched primary tracks",
            draw_opt="COL",
            logz=True,
            z_range=(1.0, max_z),
            z_title="",
            show_y_labels=True,
            show_y_title=True,
        ),
        dict(
            hist=h_gen,
            title="Generated primary tracks",
            draw_opt="COLZ",
            logz=True,
            z_range=(1.0, max_z),
            z_title="",
            show_y_labels=False,
            show_y_title=False,
        ),
        dict(
            hist=h_eff,
            title="Tracking efficiency",
            draw_opt="COLZ",
            logz=False,
            z_range=eff_range,
            z_title="Efficiency",
            show_y_labels=True,
            show_y_title=False,
        ),
    ]

    old_opt_title = ROOT.gStyle.GetOptTitle()
    ROOT.gStyle.SetOptTitle(0)
    try:
        c = ROOT.TCanvas(canvas_name, canvas_name, w_tot, h_tot)
        c.SetMargin(0, 0, 0, 0)
        keep = []

        for i, spec in enumerate(panels):
            l_px, r_px = lr_margins[i]
            pw = pad_ws[i]

            c.cd()
            pad = ROOT.TPad(f"{canvas_name}_p{i}", "", x_edges[i], 0.0, x_edges[i + 1], 1.0)
            pad.SetLeftMargin(l_px / pw)
            pad.SetRightMargin(r_px / pw)
            pad.SetTopMargin(m_top / h_tot)
            pad.SetBottomMargin(m_bot / h_tot)
            pad.SetTickx(1)
            pad.SetTicky(1)
            pad.SetLogx(1)
            pad.SetLogz(1 if spec["logz"] else 0)
            pad.Draw()
            pad.cd()

            h_draw = spec["hist"].DrawCopy(spec["draw_opt"])
            h_draw.SetTitle("")

            # X axis
            xax = h_draw.GetXaxis()
            xax.SetRangeUser(*x_range)
            xax.SetTitle("MC truth #it{p}_{T} (GeV/#it{c})")
            xax.SetTitleFont(43)
            xax.SetLabelFont(43)
            xax.SetTitleSize(26)
            xax.SetLabelSize(22)
            xax.SetTitleOffset(1.30)
            xax.SetMoreLogLabels(True)
            xax.SetNoExponent(True)
            xax.CenterTitle(False)

            # Y axis
            yax = h_draw.GetYaxis()
            yax.SetRangeUser(*y_range)
            yax.SetTitle("#eta" if spec["show_y_title"] else "")
            yax.SetTitleFont(43)
            yax.SetLabelFont(43)
            yax.SetTitleSize(26)
            yax.SetLabelSize(22 if spec["show_y_labels"] else 0)
            yax.SetTitleOffset(1.25)

            # Z axis
            z_min, z_max = spec["z_range"]
            h_draw.SetMinimum(z_min)
            h_draw.SetMaximum(z_max)
            zax = h_draw.GetZaxis()
            zax.SetTitle(spec["z_title"])
            zax.SetTitleFont(43)
            zax.SetLabelFont(43)
            zax.SetTitleSize(24)
            zax.SetLabelSize(20)
            zax.SetTitleOffset(1.35)
            zax.SetMoreLogLabels(False)
            zax.CenterTitle(True)

            # Refine colorbar width & position (identical 20 px bar on both Z panels)
            pad.Update()
            if "Z" in spec["draw_opt"]:
                pal = h_draw.GetListOfFunctions().FindObject("palette")
                if pal:
                    x_frame_r = 1.0 - r_px / pw
                    pal.SetX1NDC(x_frame_r + 10.0 / pw)
                    pal.SetX2NDC(x_frame_r + 32.0 / pw)
                    pal.SetY1NDC(m_bot / h_tot)
                    pal.SetY2NDC(1.0 - m_top / h_tot)

            # Clean panel header centered over the plot frame (not the whole pad)
            x_center = (l_px + 0.5 * w_plot) / pw
            y_title = 1.0 - (0.52 * m_top) / h_tot
            lat = ROOT.TLatex()
            lat.SetNDC(True)
            lat.SetTextFont(43)
            lat.SetTextSize(26)
            lat.SetTextAlign(22)
            lat.DrawLatex(x_center, y_title, spec["title"])

            pad.Modified()
            pad.Update()
            keep.extend([pad, h_draw, lat])

        c._keep = keep
        c.Modified()
        c.Update()

        out_path = Path(out_path)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        c.SaveAs(str(out_path))
        return c
    finally:
        ROOT.gStyle.SetOptTitle(old_opt_title)

def main(config):
    with open(config, 'r') as f:
        cfg = yaml.safe_load(f)
    inputs = list_files(cfg['input'], suffix='.root')
    outdir = Path(cfg['outdir'])
    for input_file in inputs:
        with ROOT.TFile(str(input_file), "READ") as f:
            hEffRec = f.Get("hf-task-pt-fluc-charm-hadrons/hEffRec")
            hEffRec.SetDirectory(0)
            hEffGen = f.Get("hf-task-pt-fluc-charm-hadrons/hEffGen")
            hEffGen.SetDirectory(0)

            hEff = hEffRec.Clone("hEff")
            hEff.SetDirectory(0)
            # Binomial errors for efficiency (reconstructed subset of generated)
            hEff.Divide(hEffRec, hEffGen, 1.0, 1.0, "B")
            hEff.SetTitle("Tracking efficiency")

        # (histogram, short_tag, use_logz, z_range)
        plot_specs = [
            (hEffRec, "rec", True, None),
            (hEffGen, "gen", True, None),
            (hEff,    "eff", False, (0.0, 1.05)),
        ]
        draw_modes = [
            ("colz", "COLZ"),
            ("surf", "SURF2 FB"),
        ]

        with ROOT.TFile(str(outdir / "trk_eff_map.root"), "RECREATE") as f:
            hEffRec.Write()
            hEffGen.Write()
            hEff.Write()
            
            c_summary = draw_eff_summary(hEffRec, hEffGen, hEff, outdir / "trk_eff_summary.png")
            c_summary.Write()
            c_summary.SaveAs(str(outdir / "trk_eff_summary.png"))
            
            max_z = max(hEffRec.GetMaximum(), hEffGen.GetMaximum())
            # min_z = min(hEffRec.GetMinimum(), hEffGen.GetMinimum())
            c_eff, h_eff = draw_2d_hist(hEff, "c_eff", "COLZ", outdir / "trk_eff.png", logz=False, z_range=(0.0, 1.05))
            c_eff.Write()
            c_eff_surf, _ = draw_2d_hist(hEff, "c_eff_surf", "SURF2 FB", outdir / "trk_eff_surf.png", logz=False, z_range=(0.0, 1.05))
            c_eff_surf.Write()
            c_rec, h_rec = draw_2d_hist(hEffRec, "c_rec", "COLZ", outdir / "trk_rec.png", logz=True, z_range=(1, max_z))
            c_rec.Write()
            c_gen, h_gen = draw_2d_hist(hEffGen, "c_gen", "COLZ", outdir / "trk_gen.png", logz=True, z_range=(1, max_z))
            c_gen.Write()
    pass

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Arguments")
    parser.add_argument("config", type=str, help="configuration file",
                        default="config_trk_eff_map.yaml")
    args = parser.parse_args()

    main(
        config=args.config
    )