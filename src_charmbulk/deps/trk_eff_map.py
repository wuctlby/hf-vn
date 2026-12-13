"""Build charm-bulk track weights from the seven matched-event MC histograms."""
import argparse
import math
import os
import sys
from pathlib import Path

import ROOT
import numpy as np
import yaml

sys.path.append(str(Path(__file__).resolve().parents[1]))
from utils_common import open_yaml
from utils_list import list_files
from utils_log import logger

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetPalette(ROOT.kViridis)

REC_CATEGORIES = ("hEffRecPrim", "hEffRecSec", "hEffRecOtherColl", "hEffRecFake")
TASK = "hf-task-pt-fluc-charm-hadrons/MC"
INPUT_HISTOGRAMS = {
    "gen": [
        "hEffGenPrim",
        "hEffGenPrimNoSelRec",
    ],
    "rec": [
        "hEffRecAll",
        "hEffRecPrim",
        "hEffRecSec",
        "hEffRecOtherColl",
        "hEffRecFake",
        "hEffRecPrimGenPt",
    ],
    "evt": "hMcEventStatus",
}

PT_BINS = [0.1, 0.2, 1.0, 3.0, 6.0]
BIN_WIDTHS = [0.05, 0.01, 0.05, 0.2]
BINNING = np.concatenate(
    [
        np.linspace(
            PT_BINS[i],
            PT_BINS[i + 1],
            int(round((PT_BINS[i + 1] - PT_BINS[i]) / bw)) + 1,
        )[:-1]
        for i, bw in enumerate(BIN_WIDTHS)
    ]
    + [[PT_BINS[-1]]]
)
# print(f"Using {len(BINNING)-1} pT bins: {BINNING}")

ETA_WIDTH = 0.05
ETA_BINS = np.linspace(-0.8, 0.8, int(round(1.6 / ETA_WIDTH)) + 1)


def rebin_th2(h_src, x_edges, y_edges, name: str, tol: float = 1e-6):
    x_edges = np.asarray(x_edges, dtype=np.float64)
    y_edges = np.asarray(y_edges, dtype=np.float64)

    xax_src, yax_src = h_src.GetXaxis(), h_src.GetYaxis()
    nx_src, ny_src = h_src.GetNbinsX(), h_src.GetNbinsY()
    src_x = np.array([xax_src.GetBinLowEdge(i) for i in range(1, nx_src + 2)], dtype=np.float64)
    src_y = np.array([yax_src.GetBinLowEdge(i) for i in range(1, ny_src + 2)], dtype=np.float64)

    x_bad = [float(e) for e in x_edges if np.min(np.abs(src_x - e)) > tol]
    y_bad = [float(e) for e in y_edges if np.min(np.abs(src_y - e)) > tol]
    if x_bad or y_bad:
        raise ValueError(
            f"[{h_src.GetName()}] target bin edges do not align with source histogram bin edges within tolerance {tol}:\n"
            f"  X : {x_bad[:5]} | Raw X: n={nx_src}, [{src_x[0]:g}, {src_x[-1]:g}], dx0={src_x[1] - src_x[0]:.4g}\n"
            f"  Y : {y_bad[:5]} | Raw Y: n={ny_src}, [{src_y[0]:g}, {src_y[-1]:g}], dy0={src_y[1] - src_y[0]:.4g}"
        )

    nx_dst, ny_dst = len(x_edges) - 1, len(y_edges) - 1
    h_dst = ROOT.TH2D(name, h_src.GetTitle(), nx_dst, x_edges, ny_dst, y_edges)
    h_dst.SetDirectory(0)
    h_dst.Sumw2()

    xax_dst, yax_dst = h_dst.GetXaxis(), h_dst.GetYaxis()
    x_map = [
        (ix, xax_dst.FindFixBin(xax_src.GetBinCenter(ix)) - 1)
        for ix in range(1, nx_src + 1)
    ]
    x_map = [(ix, tx) for ix, tx in x_map if 0 <= tx < nx_dst]

    y_map = [
        (iy, yax_dst.FindFixBin(yax_src.GetBinCenter(iy)) - 1)
        for iy in range(1, ny_src + 1)
    ]
    y_map = [(iy, ty) for iy, ty in y_map if 0 <= ty < ny_dst]

    vals = np.zeros((nx_dst, ny_dst), dtype=np.float64)
    err2 = np.zeros((nx_dst, ny_dst), dtype=np.float64)
    for ix, tx in x_map:
        for iy, ty in y_map:
            v = h_src.GetBinContent(ix, iy)
            e = h_src.GetBinError(ix, iy)
            if v != 0.0 or e != 0.0:
                vals[tx, ty] += v
                err2[tx, ty] += e * e

    for tx in range(nx_dst):
        for ty in range(ny_dst):
            if vals[tx, ty] != 0.0 or err2[tx, ty] != 0.0:
                h_dst.SetBinContent(tx + 1, ty + 1, float(vals[tx, ty]))
                h_dst.SetBinError(tx + 1, ty + 1, float(np.sqrt(err2[tx, ty])))
                # if any([vals[tx, ty] < 50]):
                #     print(
                #         f"[rebin_th2] Warning: low content in bin ({tx+1}, {ty+1}) of '{h_dst.GetName()}': "
                #         f"content={vals[tx, ty]:.3g}, error={np.sqrt(err2[tx, ty]):.3g}"
                #     )
    h_dst.SetEntries(h_src.GetEntries())

    return h_dst


def draw_2d_hist(
    hist,
    canvas_name: str,
    draw_opt: str,
    out_png,
    logz: bool = False,
    x_range: tuple[float, float] | None = None,
    z_range: tuple[float, float] | None = None,
    stats: bool = False,
):
    """Draw a 2D histogram with COLZ or SURF options and save to PNG."""
    is_3d = "SURF" in draw_opt.upper()
    has_colorbar = "Z" in draw_opt.upper()

    old_opt_stat = ROOT.gStyle.GetOptStat()
    ROOT.gStyle.SetOptStat(1111 if stats else 0)
    try:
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

        h_draw = hist.DrawCopy(draw_opt)
        h_draw.SetStats(1 if stats else 0)

        xax = h_draw.GetXaxis()
        yax = h_draw.GetYaxis()
        xax.SetTitle("#it{p}_{T} (GeV/#it{c})")
        yax.SetTitle("#eta")
        xax.SetNoExponent(True)
        xax.SetMoreLogLabels(True)
        if x_range is not None:
            xax.SetRangeUser(x_range[0], x_range[1])

        offset = 1.6 if is_3d else 1.2
        xax.SetTitleOffset(offset)
        yax.SetTitleOffset(offset)
        if is_3d:
            xax.CenterTitle(True)
            yax.CenterTitle(True)

        if z_range is not None:
            h_draw.SetMinimum(z_range[0])
            h_draw.SetMaximum(z_range[1])
        elif logz:
            h_draw.SetMinimum(0.01)

        h_draw.GetZaxis().SetMoreLogLabels(False)

        c.Modified()
        c.Update()

        if stats and has_colorbar:
            st = h_draw.FindObject("stats")
            if st:
                x2 = 1.0 - c.GetRightMargin()
                st.SetX1NDC(x2 - 0.22)
                st.SetX2NDC(x2)
                c.Modified()
                c.Update()

        out_png = Path(out_png)
        out_png.parent.mkdir(parents=True, exist_ok=True)
        c.SaveAs(str(out_png))
        return c, h_draw
    finally:
        ROOT.gStyle.SetOptStat(old_opt_stat)


def draw_eff_summary(
    h_rec,
    h_gen,
    h_eff,
    out_path,
    canvas_name: str = "c_trk_eff_summary",
    x_range: tuple[float, float] | None = (0.05, 6.0),
    eff_range: tuple[float, float] = (0.0, 1.05),
    panel_titles: tuple[str, str, str] = (
        "Reconstructed matched primary tracks",
        "Generated primary tracks",
        "Tracking efficiency",
    ),
    eff_z_title: str = "Efficiency",
):
    """Draw numerator, denominator (shared log-Z colorbar) and ratio side by side."""
    w_plot, h_plot = 560, 520
    m_top, m_bot = 75, 95
    h_tot = m_top + h_plot + m_bot

    gap_12 = 50
    gap_23 = 3 * gap_12
    r1 = 20
    l2 = gap_12 - r1
    r2 = 85
    l3 = gap_23 - r2

    lr_margins = [
        (95, r1),
        (l2, r2),
        (l3, 130),
    ]
    pad_ws = [left + w_plot + right for left, right in lr_margins]
    w_tot = sum(pad_ws)

    x_edges = [0.0]
    for pw in pad_ws:
        x_edges.append(x_edges[-1] + pw / w_tot)

    max_z = max(1.01, h_rec.GetMaximum(), h_gen.GetMaximum())
    panels = [
        dict(
            hist=h_rec,
            title=panel_titles[0],
            draw_opt="COL",
            logz=True,
            z_range=(1.0, max_z),
            z_title="",
            show_y_labels=True,
            show_y_title=True,
        ),
        dict(
            hist=h_gen,
            title=panel_titles[1],
            draw_opt="COLZ",
            logz=True,
            z_range=(1.0, max_z),
            z_title="",
            show_y_labels=False,
            show_y_title=False,
        ),
        dict(
            hist=h_eff,
            title=panel_titles[2],
            draw_opt="COLZ",
            logz=False,
            z_range=eff_range,
            z_title=eff_z_title,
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

            xax = h_draw.GetXaxis()
            xax.SetTitle("#it{p}_{T} (GeV/#it{c})")
            xax.SetTitleFont(43)
            xax.SetLabelFont(43)
            xax.SetTitleSize(26)
            xax.SetLabelSize(22)
            xax.SetTitleOffset(1.30)
            xax.SetMoreLogLabels(True)
            xax.SetNoExponent(True)
            xax.CenterTitle(False)
            if x_range is not None:
                xax.SetRangeUser(x_range[0], x_range[1])

            yax = h_draw.GetYaxis()
            yax.SetTitle("#eta" if spec["show_y_title"] else "")
            yax.SetTitleFont(43)
            yax.SetLabelFont(43)
            yax.SetTitleSize(26)
            yax.SetLabelSize(22 if spec["show_y_labels"] else 0)
            yax.SetTitleOffset(1.25)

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

            pad.Update()
            if "Z" in spec["draw_opt"]:
                pal = h_draw.GetListOfFunctions().FindObject("palette")
                if pal:
                    x_frame_r = 1.0 - r_px / pw
                    pal.SetX1NDC(x_frame_r + 10.0 / pw)
                    pal.SetX2NDC(x_frame_r + 32.0 / pw)
                    pal.SetY1NDC(m_bot / h_tot)
                    pal.SetY2NDC(1.0 - m_top / h_tot)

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


def draw_ratio_1d(
    h_pt,
    h_eta,
    out_path,
    canvas_name: str,
    x_range: tuple[float, float] = (0.06, 6.0),
    y_range: tuple[float, float] | None = None,
    pt_symbol: str = "#it{p}_{T}",
    y_title: str = "Efficiency",
    titles: tuple[str, str] = ("Efficiency vs #it{p}_{T}", "Efficiency vs #eta"),
    ref_line: float | None = 1.0,
    symmetric_ref: bool = False,
    extra_note: str = "",
    formula: str | None = None,
):
    """Draw 1D projections (vs pT and vs eta) side by side in HD layout."""
    w_plot, h_plot = 1000, 900
    m_top, m_bot = 120, 160
    h_tot = m_top + h_plot + m_bot

    lr_margins = [
        (195, 45),
        (185, 55),
    ]
    pad_ws = [left + w_plot + right for left, right in lr_margins]
    w_tot = sum(pad_ws)

    x_edges = [0.0]
    for pw in pad_ws:
        x_edges.append(x_edges[-1] + pw / w_tot)

    eta_min = h_eta.GetXaxis().GetXmin()
    eta_max = h_eta.GetXaxis().GetXmax()
    suffix_note = f",   {extra_note}" if extra_note else ""
    panels = [
        dict(
            hist=h_pt,
            x_title=f"{pt_symbol} (GeV/#it{{c}})",
            y_title=y_title,
            header=titles[0],
            note=f"|#eta| < {eta_max:g}{suffix_note}",
            logx=True,
            xr=x_range,
        ),
        dict(
            hist=h_eta,
            x_title="#eta",
            y_title=y_title,
            header=titles[1],
            note=f"{x_range[0]:g} < {pt_symbol} < {x_range[1]:g} GeV/#it{{c}}{suffix_note}",
            logx=False,
            xr=(eta_min, eta_max),
        ),
    ]

    if y_range is not None:
        y_lo, y_hi = y_range
    elif symmetric_ref and ref_line is not None:
        max_dev = 0.0
        for spec in panels:
            h = spec["hist"]
            ax = h.GetXaxis()
            b_lo = max(1, ax.FindFixBin(spec["xr"][0] + 1e-6))
            b_hi = min(h.GetNbinsX(), ax.FindFixBin(spec["xr"][1] - 1e-6))
            for b in range(b_lo, b_hi + 1):
                v = h.GetBinContent(b)
                e = h.GetBinError(b)
                if v > 0.0:
                    max_dev = max(max_dev, abs(v - ref_line) + e)
        raw_half = 1.50 * max_dev
        nice_steps = (0.05, 0.08, 0.10, 0.12, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50, 0.75, 1.0)
        half = next((s for s in nice_steps if s >= raw_half), math.ceil(raw_half * 4.0) / 4.0)
        y_lo = max(0.0, ref_line - half) if ref_line - half < 0.0 else ref_line - half
        y_hi = ref_line + half
    else:
        max_val = 0.0
        for spec in panels:
            h = spec["hist"]
            ax = h.GetXaxis()
            b_lo = max(1, ax.FindFixBin(spec["xr"][0] + 1e-6))
            b_hi = min(h.GetNbinsX(), ax.FindFixBin(spec["xr"][1] - 1e-6))
            for b in range(b_lo, b_hi + 1):
                v = h.GetBinContent(b)
                e = h.GetBinError(b)
                if v > 0.0:
                    max_val = max(max_val, v + e)
        y_lo = 0.0
        if max_val <= 0.0:
            y_hi = 1.2
        elif ref_line == 1.0:
            y_hi = max(1.18, math.ceil(1.22 * max_val * 20.0) / 20.0)
        else:
            step = 0.05 if max_val < 0.4 else 0.10
            y_hi = max(step * 2, math.ceil((1.30 * max_val) / step) * step)

    # y_hi = min(y_hi, 2.0)

    old_opt_title = ROOT.gStyle.GetOptTitle()
    old_end_err = ROOT.gStyle.GetEndErrorSize()
    old_grid_col = ROOT.gStyle.GetGridColor()
    old_grid_sty = ROOT.gStyle.GetGridStyle()

    ROOT.gStyle.SetOptTitle(0)
    ROOT.gStyle.SetEndErrorSize(0)
    ROOT.gStyle.SetGridColor(ROOT.kGray)
    ROOT.gStyle.SetGridStyle(3)
    try:
        c = ROOT.TCanvas(canvas_name, canvas_name, w_tot, h_tot)
        c.SetMargin(0, 0, 0, 0)
        keep = []

        color = ROOT.kBlue - 4
        for i, spec in enumerate(panels):
            l_px, r_px = lr_margins[i]
            pw = pad_ws[i]

            c.cd()
            pad = ROOT.TPad(f"{canvas_name}_p{i}", "", x_edges[i], 0.0, x_edges[i + 1], 1.0)
            pad.SetLeftMargin(l_px / pw)
            pad.SetRightMargin(r_px / pw)
            pad.SetTopMargin(m_top / h_tot)
            pad.SetBottomMargin(m_bot / h_tot)
            pad.SetFrameLineWidth(2)
            pad.SetTickx(1)
            pad.SetTicky(1)
            pad.SetGridy(1)
            pad.SetLogx(1 if spec["logx"] else 0)
            pad.Draw()
            pad.cd()

            h_draw = spec["hist"].DrawCopy("E1")
            h_draw.SetTitle("")
            h_draw.SetStats(0)
            h_draw.SetMarkerStyle(20)
            h_draw.SetMarkerSize(1.8)
            h_draw.SetMarkerColor(color)
            h_draw.SetLineColor(color)
            h_draw.SetLineWidth(3)

            xax = h_draw.GetXaxis()
            xax.SetTitle(spec["x_title"])
            xax.SetTitleFont(43)
            xax.SetLabelFont(43)
            xax.SetTitleSize(46)
            xax.SetLabelSize(36)
            xax.SetTitleOffset(1.30)
            xax.SetLabelOffset(0.012)
            xax.SetRangeUser(spec["xr"][0], spec["xr"][1])
            if spec["logx"]:
                xax.SetMoreLogLabels(True)
                xax.SetNoExponent(True)
            else:
                xax.SetNdivisions(508)

            yax = h_draw.GetYaxis()
            yax.SetTitle(spec["y_title"])
            yax.SetTitleFont(43)
            yax.SetLabelFont(43)
            yax.SetTitleSize(44)
            yax.SetLabelSize(36)
            yax.SetTitleOffset(1.60)
            yax.SetLabelOffset(0.012)
            yax.SetNdivisions(506)
            h_draw.SetMinimum(y_lo)
            h_draw.SetMaximum(y_hi)

            if ref_line is not None and y_lo < ref_line < y_hi:
                line = ROOT.TLine(spec["xr"][0], ref_line, spec["xr"][1], ref_line)
                line.SetLineColor(ROOT.kGray + 2)
                line.SetLineStyle(2)
                line.SetLineWidth(3)
                line.Draw("SAME")
                h_draw.Draw("E1 SAME")
                keep.append(line)

            x_center = (l_px + 0.5 * w_plot) / pw
            y_title_pos = 1.0 - (0.50 * m_top) / h_tot
            lat_hdr = ROOT.TLatex()
            lat_hdr.SetNDC(True)
            lat_hdr.SetTextFont(43)
            lat_hdr.SetTextSize(42)
            lat_hdr.SetTextAlign(22)
            lat_hdr.DrawLatex(x_center, y_title_pos, spec["header"])

            lat_note = ROOT.TLatex()
            lat_note.SetNDC(True)
            lat_note.SetTextFont(43)
            lat_note.SetTextSize(34)
            lat_note.SetTextAlign(13)
            lat_note.DrawLatex((l_px + 36.0) / pw, 1.0 - (m_top + 32.0) / h_tot, spec["note"])

            if i == 0 and formula:
                lat_f = ROOT.TLatex()
                lat_f.SetNDC(True)
                lat_f.SetTextFont(43)
                lat_f.SetTextSize(38)
                lat_f.SetTextAlign(13)
                lat_f.DrawLatex((l_px + 36.0) / pw, 1.0 - (m_top + 95.0) / h_tot, formula)
                keep.append(lat_f)

            pad.RedrawAxis()
            pad.Modified()
            pad.Update()
            keep.extend([pad, h_draw, lat_hdr, lat_note])

        c._keep = keep
        c.Modified()
        c.Update()

        out_path = Path(out_path)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        c.SaveAs(str(out_path))
        return c
    finally:
        ROOT.gStyle.SetOptTitle(old_opt_title)
        ROOT.gStyle.SetEndErrorSize(old_end_err)
        ROOT.gStyle.SetGridColor(old_grid_col)
        ROOT.gStyle.SetGridStyle(old_grid_sty)


def plot_from_specs(plot_specs, outdir, stats=False):
    """Draw 2D histograms from (hist, draw_opt, use_logz, x_range, z_range) specs to PNG."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    drawn = []
    for hist, draw_opt, use_logz, x_range, z_range in plot_specs:
        opt_tag = "surf" if "SURF" in draw_opt.upper() else "colz"
        tag = f"{hist.GetName()}_{opt_tag}"
        c, h_draw = draw_2d_hist(
            hist,
            canvas_name=f"c_{tag}",
            draw_opt=draw_opt,
            out_png=outdir / f"{tag}.png",
            logz=use_logz,
            x_range=x_range,
            z_range=z_range,
            stats=stats,
        )
        drawn.append((c, h_draw))
    return drawn

def build_weights(hist):
    nx, ny = hist.GetNbinsX(), hist.GetNbinsY()
    xax, yax = hist.GetXaxis(), hist.GetYaxis()
    x_edges = np.array([xax.GetBinLowEdge(i) for i in range(1, nx + 2)], dtype=np.float64)
    y_edges = np.array([yax.GetBinLowEdge(i) for i in range(1, ny + 2)], dtype=np.float64)
    hWeights = ROOT.TH2F(
        f"{hist.GetName()}Weights",
        f"Track weights w = 1 / {hist.GetName()};#it{{p}}_{{T}} (GeV/#it{{c}});#eta",
        nx, x_edges,
        ny, y_edges,
    )
    hWeights.SetDirectory(0)
    hWeights.Sumw2()

    nInvalid, nValid = 0, 0
    for ix in range(1, nx + 1):
        for iy in range(1, ny + 1):
            eff = hist.GetBinContent(ix, iy)
            err = hist.GetBinError(ix, iy)
            if math.isfinite(eff) and math.isfinite(err) and eff > 0.0 and err > 0.0:
                weight = 1.0 / eff
                weight_err = err / (eff * eff)
                if math.isfinite(weight) and math.isfinite(weight_err) and weight > 0.0 and weight_err > 0.0:
                    hWeights.SetBinContent(ix, iy, weight)
                    hWeights.SetBinError(ix, iy, weight_err)
                    nValid += 1
                    continue
            hWeights.SetBinContent(ix, iy, 0.0)
            hWeights.SetBinError(ix, iy, 0.0)
            nInvalid += 1
    hWeights.SetEntries(hist.GetEntries())
    logger.info(
        "[build_weights] Built '%s' from '%s': valid=%d, invalid=%d %s",
        hWeights.GetName(), hist.GetName(), nValid, nInvalid, str(RUN_NUM) if "RUN_NUM" in globals() else ""
    )

    return hWeights


def compute_eff_map(inputs: list[str], outdir: Path, cfg: dict) -> Path:
    """Compute efficiency and 1/eff weight histograms and write trk_eff_map.root."""
    outdir = Path(outdir)
    x_range = tuple(cfg.get("x_range", (0.06, 6.0)))
    do_plots = bool(cfg.get("plots", True))

    hGens, hRecs = {}, {}
    for input_file in inputs:
        with ROOT.TFile.Open(str(input_file), "READ") as f:
            if not f or f.IsZombie():
                raise OSError(f"Failed to open input ROOT file: {input_file}")
            for val in INPUT_HISTOGRAMS["gen"]:
                h = f.Get(f"{TASK}/{val}")
                if not h:
                    raise KeyError(f"Missing '{TASK}/{val}' in {input_file}")
                h.SetDirectory(0)
                if val not in hGens:
                    hGens[val] = h
                else:
                    hGens[val].Add(h)

            for val in INPUT_HISTOGRAMS["rec"]:
                h = f.Get(f"{TASK}/{val}")
                if not h:
                    raise KeyError(f"Missing '{TASK}/{val}' in {input_file}")
                h.SetDirectory(0)
                if val not in hRecs:
                    hRecs[val] = h
                else:
                    hRecs[val].Add(h)

    hEffAll = ROOT.TH2D(
        "hEffAll",
        "Efficiency: rec. all (#it{p}_{T}^{rec}) / gen. primary (#it{p}_{T}^{gen});#it{p}_{T} (GeV/#it{c});#eta",
        len(BINNING) - 1, BINNING, len(ETA_BINS) - 1, ETA_BINS,
    )
    hEffPrim = ROOT.TH2D(
        "hEffPrim",
        "Primary efficiency: rec. primary (#it{p}_{T}^{rec}) / gen. primary (#it{p}_{T}^{gen});#it{p}_{T} (GeV/#it{c});#eta",
        len(BINNING) - 1, BINNING, len(ETA_BINS) - 1, ETA_BINS,
    )
    hEffPrimGenPt = ROOT.TH2D(
        "hEffPrimGenPt",
        "MC-truth primary efficiency: rec. primary (#it{p}_{T}^{gen}) / gen. primary (#it{p}_{T}^{gen});#it{p}_{T}^{gen} (GeV/#it{c});#eta",
        len(BINNING) - 1, BINNING, len(ETA_BINS) - 1, ETA_BINS,
    )
    hPurity = ROOT.TH2D(
        "hPurity",
        "Primary purity: rec. primary / rec. all (#it{p}_{T}^{rec});#it{p}_{T}^{rec} (GeV/#it{c});#eta",
        len(BINNING) - 1, BINNING, len(ETA_BINS) - 1, ETA_BINS,
    )
    hNonPrimFrac = ROOT.TH2D(
        "hNonPrimFrac",
        "Non-primary fraction: rec. (sec. + other coll. + fake) / rec. all (#it{p}_{T}^{rec});#it{p}_{T}^{rec} (GeV/#it{c});#eta",
        len(BINNING) - 1, BINNING, len(ETA_BINS) - 1, ETA_BINS,
    )
    hPtMigration = ROOT.TH2D(
        "hPtMigration",
        "#it{p}_{T} migration (rec. primary): #it{N}(#it{p}_{T}^{rec}) / #it{N}(#it{p}_{T}^{gen});#it{p}_{T} (GeV/#it{c});#eta",
        len(BINNING) - 1, BINNING, len(ETA_BINS) - 1, ETA_BINS,
    )
    hEvtBias = ROOT.TH2D(
        "hEvtBias",
        "Event-selection bias #it{R} (gen. primary, #it{p}_{T}^{gen});#it{p}_{T}^{gen} (GeV/#it{c});#eta",
        len(BINNING) - 1, BINNING, len(ETA_BINS) - 1, ETA_BINS,
    )

    # COMPUTE ===============================================
    h_gen_prim = rebin_th2(hGens["hEffGenPrim"], BINNING, ETA_BINS, "hEffGenPrim_rebin")
    h_gen_nosel = rebin_th2(hGens["hEffGenPrimNoSelRec"], BINNING, ETA_BINS, "hEffGenPrimNoSelRec_rebin")
    h_gen_tot = h_gen_prim.Clone("hEffGenPrimTot_rebin")
    h_gen_tot.SetDirectory(0)
    h_gen_tot.Add(h_gen_nosel)

    # h_rec_all = rebin_th2(hRecs["hEffRecAll"], BINNING, ETA_BINS, "hEffRecAll_rebin")
    h_rec_prim = rebin_th2(hRecs["hEffRecPrim"], BINNING, ETA_BINS, "hEffRecPrim_rebin")
    h_rec_prim_genpt = rebin_th2(hRecs["hEffRecPrimGenPt"], BINNING, ETA_BINS, "hEffRecPrimGenPt_rebin")
    h_rec_sec = rebin_th2(hRecs["hEffRecSec"], BINNING, ETA_BINS, "hEffRecSec_rebin")
    h_rec_other_coll = rebin_th2(hRecs["hEffRecOtherColl"], BINNING, ETA_BINS, "hEffRecOtherColl_rebin")

    h_rec_nonprim = h_rec_sec.Clone("hEffRecNonPrim_rebin")
    h_rec_nonprim.SetDirectory(0)
    h_rec_nonprim.Add(h_rec_other_coll)

    h_rec_all = h_rec_prim.Clone("hEffRecAll_rebin")
    h_rec_all.SetDirectory(0)
    h_rec_all.Add(h_rec_nonprim)

    ix_lo = h_gen_prim.GetXaxis().FindFixBin(x_range[0] + 1e-6)
    ix_hi = h_gen_prim.GetXaxis().FindFixBin(x_range[1] - 1e-6)
    ny = h_gen_prim.GetNbinsY()
    i_sel = h_gen_prim.Integral(ix_lo, ix_hi, 1, ny)
    i_tot = h_gen_tot.Integral(ix_lo, ix_hi, 1, ny)
    mean_ret = i_sel / i_tot if i_tot > 0 else 1.0

    ratio_specs = [
        dict(
            tag="eff_all",
            h_num=h_rec_all,
            h_den=h_gen_prim,
            h_2d=hEffAll,
            div_opt="",
            scale=1.0,
            titles=(
                "Rec. all tracks (#it{p}_{T}^{rec})",
                "Gen. primary tracks (#it{p}_{T}^{gen})",
                "Efficiency (rec. all / gen. prim.)",
            ),
            z_title="Efficiency",
            z_range=tuple(cfg.get("eff_all_z", (0.0, 1.05))),
            pt_symbol="#it{p}_{T}",
            y_title_1d="Efficiency",
            y_range_1d=cfg.get("eff_all_y1d", (0.0, 1.2)),
            titles_1d=(
                "Efficiency (rec. all / gen. prim.) vs #it{p}_{T}",
                "Efficiency (rec. all / gen. prim.) vs #eta",
            ),
            ref_line=1.0,
            symmetric_ref=False,
        ),
        dict(
            tag="eff_prim",
            h_num=h_rec_prim,
            h_den=h_gen_prim,
            h_2d=hEffPrim,
            div_opt="",
            scale=1.0,
            titles=(
                "Rec. primary tracks (#it{p}_{T}^{rec})",
                "Gen. primary tracks (#it{p}_{T}^{gen})",
                "Primary efficiency (rec. prim. / gen. prim.)",
            ),
            z_title="Primary efficiency",
            z_range=tuple(cfg.get("eff_prim_z", (0.0, 1.05))),
            pt_symbol="#it{p}_{T}",
            y_title_1d="Primary efficiency",
            y_range_1d=cfg.get("eff_prim_y1d", (0.0, 1.2)),
            titles_1d=(
                "Primary efficiency (rec. prim. / gen. prim.) vs #it{p}_{T}",
                "Primary efficiency (rec. prim. / gen. prim.) vs #eta",
            ),
            ref_line=1.0,
            symmetric_ref=False,
        ),
        dict(
            tag="eff_prim_genpt",
            h_num=h_rec_prim_genpt,
            h_den=h_gen_prim,
            h_2d=hEffPrimGenPt,
            div_opt="B",
            scale=1.0,
            titles=(
                "Rec. primary tracks (#it{p}_{T}^{gen})",
                "Gen. primary tracks (#it{p}_{T}^{gen})",
                "MC-truth efficiency (in #it{p}_{T}^{gen})",
            ),
            z_title="MC-truth efficiency",
            z_range=tuple(cfg.get("eff_prim_genpt_z", (0.0, 1.05))),
            pt_symbol="#it{p}_{T}^{gen}",
            y_title_1d="MC-truth efficiency",
            y_range_1d=cfg.get("eff_prim_genpt_y1d", (0.0, 1.2)),
            titles_1d=(
                "MC-truth primary efficiency vs #it{p}_{T}^{gen}",
                "MC-truth primary efficiency vs #eta",
            ),
            ref_line=1.0,
            symmetric_ref=False,
        ),
        dict(
            tag="purity",
            h_num=h_rec_prim,
            h_den=h_rec_all,
            h_2d=hPurity,
            div_opt="B",
            scale=1.0,
            titles=(
                "Rec. primary tracks (#it{p}_{T}^{rec})",
                "Rec. all tracks (#it{p}_{T}^{rec})",
                "Primary purity (rec. prim. / rec. all)",
            ),
            z_title="Primary purity",
            z_range=tuple(cfg.get("purity_z", (0.0, 1.01))),
            pt_symbol="#it{p}_{T}^{rec}",
            y_title_1d="Primary purity",
            y_range_1d=cfg.get("purity_y1d", (0.0, 1.2)),
            titles_1d=(
                "Primary track purity vs #it{p}_{T}^{rec}",
                "Primary track purity vs #eta",
            ),
            ref_line=1.0,
            symmetric_ref=False,
        ),
        dict(
            tag="non_prim_frac",
            h_num=h_rec_nonprim,
            h_den=h_rec_all,
            h_2d=hNonPrimFrac,
            div_opt="B",
            scale=1.0,
            titles=(
                "Rec. non-primary tracks (#it{p}_{T}^{rec})",
                "Rec. all tracks (#it{p}_{T}^{rec})",
                "Non-primary fraction (non-prim. / rec. all)",
            ),
            z_title="Non-primary fraction",
            z_range=tuple(cfg.get("non_prim_frac_z", (0.0, 1.01))),
            pt_symbol="#it{p}_{T}^{rec}",
            y_title_1d="Non-primary fraction",
            y_range_1d=cfg.get("non_prim_frac_y1d", (0.0, 1.2)),
            titles_1d=(
                "Non-primary track fraction vs #it{p}_{T}^{rec}",
                "Non-primary track fraction vs #eta",
            ),
            ref_line=None,
            symmetric_ref=False,
        ),
        dict(
            tag="pt_migration",
            h_num=h_rec_prim,
            h_den=h_rec_prim_genpt,
            h_2d=hPtMigration,
            div_opt="",
            scale=1.0,
            titles=(
                "Rec. primary tracks (#it{p}_{T}^{rec})",
                "Rec. primary tracks (#it{p}_{T}^{gen})",
                "#it{p}_{T} migration: rec. prim. (#it{p}_{T}^{rec} / #it{p}_{T}^{gen})",
            ),
            z_title="#it{N}(#it{p}_{T}^{rec}) / #it{N}(#it{p}_{T}^{gen})",
            z_range=tuple(cfg.get("pt_migration_z", (0.80, 1.20))),
            pt_symbol="#it{p}_{T}",
            y_title_1d="#it{N}(#it{p}_{T}^{rec}) / #it{N}(#it{p}_{T}^{gen})",
            y_range_1d=cfg.get("pt_migration_y1d", (0.0, 1.2)),
            titles_1d=(
                "#it{p}_{T} migration (rec. primary) vs #it{p}_{T}",
                "#it{p}_{T} migration (rec. primary) vs #eta",
            ),
            ref_line=1.0,
            symmetric_ref=True,
        ),
        dict(
            tag="evt_bias",
            h_num=h_gen_prim,
            h_den=h_gen_tot,
            h_2d=hEvtBias,
            div_opt="B",
            scale=1.0 / mean_ret if mean_ret > 0 else 1.0,
            titles=(
                "Gen. primary (rec., sel. evt)",
                "Gen. primary (rec., sel. + unsel. evt)",
                "Event-selection bias #it{R}(#it{p}_{T}^{gen}, #eta)",
            ),
            z_title="Spectral bias #it{R}",
            z_range=tuple(cfg.get("evt_bias_z", (0.90, 1.10))),
            pt_symbol="#it{p}_{T}^{gen}",
            y_title_1d="#it{R}",
            y_range_1d=cfg.get("evt_bias_y1d", (0.0, 1.2)),
            titles_1d=(
                "Event-selection bias (gen. primary) vs #it{p}_{T}^{gen}",
                "Event-selection bias (gen. primary) vs #eta",
            ),
            ref_line=1.0,
            symmetric_ref=True,
            extra_note=f"#bar{{#varepsilon}}_{{evt}} = {mean_ret:.4f}",
            formula="#it{R} = #frac{1}{#bar{#varepsilon}_{evt}} #frac{#it{N}_{rec., sel.}^{trk}}{#it{N}_{rec., sel.}^{trk} + #it{N}_{rec., unsel.}^{trk}}",
        ),
    ]

    hists_1d = []
    for spec in ratio_specs:
        h_num, h_den, h_2d = spec["h_num"], spec["h_den"], spec["h_2d"]
        div_opt, scale = spec["div_opt"], spec["scale"]
        tag, base_name = spec["tag"], h_2d.GetName()

        # 2D ratio
        if h_2d.GetSumw2N() == 0:
            h_2d.Sumw2()
        h_2d.Divide(h_num, h_den, 1.0, 1.0, div_opt)
        if scale != 1.0:
            h_2d.Scale(scale)

        # 1D projection vs pT (integrated over full |eta| < 0.8)
        h_num_pt = h_num.ProjectionX(f"_{tag}_num_pt", 1, ny, "e")
        h_den_pt = h_den.ProjectionX(f"_{tag}_den_pt", 1, ny, "e")
        h_num_pt.SetDirectory(0)
        h_den_pt.SetDirectory(0)
        h_pt = h_num_pt.Clone(f"{base_name}Pt")
        h_pt.SetDirectory(0)
        h_pt.SetTitle(f"{spec['titles_1d'][0]};{spec['pt_symbol']} (GeV/#it{{c}});{spec['y_title_1d']}")
        h_pt.Divide(h_num_pt, h_den_pt, 1.0, 1.0, div_opt)
        if scale != 1.0:
            h_pt.Scale(scale)

        # 1D projection vs eta (integrated over x_range in pT)
        h_num_eta = h_num.ProjectionY(f"_{tag}_num_eta", ix_lo, ix_hi, "e")
        h_den_eta = h_den.ProjectionY(f"_{tag}_den_eta", ix_lo, ix_hi, "e")
        h_num_eta.SetDirectory(0)
        h_den_eta.SetDirectory(0)
        h_eta = h_num_eta.Clone(f"{base_name}Eta")
        h_eta.SetDirectory(0)
        h_eta.SetTitle(f"{spec['titles_1d'][1]};#eta;{spec['y_title_1d']}")
        h_eta.Divide(h_num_eta, h_den_eta, 1.0, 1.0, div_opt)
        if scale != 1.0:
            h_eta.Scale(scale)

        spec["h_pt"] = h_pt
        spec["h_eta"] = h_eta
        hists_1d.extend([h_pt, h_eta])

    # PLOT & SAVE ===========================================
    outdir.mkdir(parents=True, exist_ok=True)
    eff_maps = [spec["h_2d"] for spec in ratio_specs]
    raw_hists = [*hGens.values(), *hRecs.values()]

    if do_plots:
        raw_png_dir = outdir / "raw"
        max_z_raw = max([1.01] + [h.GetMaximum() for h in raw_hists])
        plot_specs_eff = [
            (spec["h_2d"], opt, False, x_range, spec["z_range"])
            for spec in ratio_specs
            for opt in ("COLZ", "SURF2 FB")
        ]
        plot_specs_raw = [
            (h, "COLZ", True, x_range, (1.0, max_z_raw))
            for h in raw_hists
        ]
        plot_from_specs(plot_specs_eff, outdir)
        plot_from_specs(plot_specs_raw, raw_png_dir, stats=True)

    hWeights_all = build_weights(hEffAll)
    hWeights_prim = build_weights(hEffPrim)

    root_out = outdir / "trk_eff_map.root"
    with ROOT.TFile(str(root_out), "RECREATE") as f:
        f.cd()
        hWeights_all.Write()
        hWeights_prim.Write()

        for h in eff_maps:
            h.Write()
        for h in hists_1d:
            h.Write()

        d_raw = f.mkdir("raw")
        d_raw.cd()
        for h in raw_hists:
            h.Write()

        if do_plots:
            summary_png_dir = outdir / "summary"
            d_summary = f.mkdir("summary")
            for spec in ratio_specs:
                tag = spec["tag"]
                c_sum = draw_eff_summary(
                    spec["h_num"],
                    spec["h_den"],
                    spec["h_2d"],
                    summary_png_dir / f"trk_{tag}_summary.png",
                    canvas_name=f"c_trk_{tag}_summary",
                    x_range=x_range,
                    eff_range=spec["z_range"],
                    panel_titles=spec["titles"],
                    eff_z_title=spec["z_title"],
                )
                d_summary.cd()
                c_sum.Write()

                c_1d = draw_ratio_1d(
                    spec["h_pt"],
                    spec["h_eta"],
                    summary_png_dir / f"trk_{tag}_1d.png",
                    canvas_name=f"c_trk_{tag}_1d",
                    x_range=x_range,
                    y_range=tuple(spec["y_range_1d"]) if spec.get("y_range_1d") is not None else None,
                    pt_symbol=spec["pt_symbol"],
                    y_title=spec["y_title_1d"],
                    titles=spec["titles_1d"],
                    ref_line=spec["ref_line"],
                    symmetric_ref=spec["symmetric_ref"],
                    extra_note=spec.get("extra_note", ""),
                    formula=spec.get("formula"),
                )
                d_summary.cd()
                c_1d.Write()

    return root_out


def main(config):
    cfg = open_yaml(config)
    outdir = Path(cfg["outdir"])
    mode = cfg.get("mode", "all")
    runs = cfg.get("runs") or []

    if mode == "all" and not runs:
        merged = list_files(cfg["input"], suffix=".root")
        return compute_eff_map(merged, outdir, cfg)

    if mode == "group":
        if not isinstance(runs, list) or not all(isinstance(g, list) and g for g in runs):
            raise ValueError("[mode=group] 'runs' must be a non-empty list of non-empty run lists")
        groups = [[int(r) for r in g] for g in runs]
        config_runs = [r for g in groups for r in g]
    else:
        config_runs = [int(r) for r in runs]

    seen: set[int] = set()
    dups: list[int] = []
    for r in config_runs:
        if r in seen and r not in dups:
            dups.append(r)
        seen.add(r)
    if dups:
        raise ValueError(f"[mode={mode}] Duplicate runs in 'runs': {dups}")

    B = set(config_runs)
    skip_runs = {int(r) for r in (cfg.get("skip_runs") or [])}
    input_dirs = [Path(p) for p in ([cfg["input"]] if isinstance(cfg["input"], str) else cfg["input"])]
    if not input_dirs:
        raise ValueError(f"[mode={mode}] 'input' must be non-empty")
    for d in input_dirs:
        if not d.is_dir():
            raise FileNotFoundError(f"Input directory not found: {d}")

    seen_dir_runs: set[int] = set()
    raw_files: dict[int, list[str]] = {}
    for d in input_dirs:
        for p in sorted(d.iterdir()):
            if p.is_dir() and p.name.isascii() and p.name.isdigit():
                r = int(p.name)
                seen_dir_runs.add(r)
                raw_files.setdefault(r, []).extend(str(f) for f in p.rglob("AnalysisResults*.root"))

    disk_files: dict[int, list[str]] = {}
    for r in sorted(seen_dir_runs):
        r_files = sorted(set(raw_files[r]))
        if r_files:
            disk_files[r] = r_files
        else:
            logger.warning("[mode=%s] Empty run directory (no AnalysisResults*.root): %d", mode, r)
    A = set(disk_files.keys())

    if B & skip_runs:
        logger.warning(
            "[mode=%s] Runs in both 'runs' and 'skip_runs' ('runs' takes priority, kept): %s",
            mode,
            sorted(B & skip_runs),
        )
    extra_in_input = sorted(A - B)
    skipped_runs = [r for r in extra_in_input if r in skip_runs]
    unexpected_runs = [r for r in extra_in_input if r not in skip_runs]
    if skipped_runs:
        logger.info("[mode=%s] Skipping %d input runs listed in skip_runs: %s", mode, len(skipped_runs), skipped_runs)
    if unexpected_runs:
        raise ValueError(
            f"[mode={mode}] {len(unexpected_runs)} runs under input path not in config 'runs' "
            f"(add to 'runs' or 'skip_runs'): {unexpected_runs}"
        )

    entries = []
    if mode == "all":
        missing = [r for r in config_runs if r not in disk_files]
        merged = [f for r in config_runs for f in disk_files.get(r, ())]
        if missing:
            logger.warning("[mode=all] Missing MC runs (in config 'runs' not under input path): %s", missing)
        if not merged:
            raise ValueError("[mode=all] No valid input ROOT files found for configured runs")
        compute_eff_map(merged, outdir, cfg)
        entries.append({"key": "all", "runs": list(config_runs), "missing_mc_runs": missing, "file": "trk_eff_map.root"})

    elif mode == "group":
        for i, g_runs in enumerate(groups):
            key = f"group_{i + 1}"
            missing = [r for r in g_runs if r not in disk_files]
            merged = [f for r in g_runs for f in disk_files.get(r, ())]
            if missing:
                logger.warning("[mode=group, %s] Missing MC runs: %s", key, missing)
            if not merged:
                raise ValueError(f"[mode=group, {key}] No valid input ROOT files found for group runs")
            compute_eff_map(merged, outdir / key, cfg)
            entries.append({"key": key, "runs": list(g_runs), "missing_mc_runs": missing, "file": f"{key}/trk_eff_map.root"})

    elif mode == "run_by_run":
        missing_all = [r for r in config_runs if r not in disk_files]
        if missing_all:
            logger.warning(
                "[mode=run_by_run] Skipping %d missing MC runs (in config 'runs' not under input path): %s",
                len(missing_all),
                missing_all,
            )
        for r in config_runs:
            if r not in disk_files:
                continue
            global RUN_NUM
            RUN_NUM = r
            compute_eff_map(disk_files[r], outdir / str(r), cfg)
            entries.append({"key": str(r), "runs": [r], "missing_mc_runs": [], "file": f"{r}/trk_eff_map.root"})
        if not entries:
            raise ValueError("[mode=run_by_run] No valid input ROOT files found for any configured run")

    manifest_path = outdir / "manifest.yaml"
    outdir.mkdir(parents=True, exist_ok=True)
    with open(manifest_path, "w", encoding="utf-8") as f:
        yaml.safe_dump(
            {
                "dataset": cfg.get("dataset", ""),
                "mode": mode,
                "skipped_runs": skipped_runs,
                "missing_mc_runs": sorted(B - A),
                "entries": entries,
            },
            f,
            sort_keys=False,
        )
    logger.info("Wrote manifest: %s (%d entries)", manifest_path, len(entries))
    return manifest_path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Arguments")
    parser.add_argument("config", type=str, nargs="?", default="config_trk_eff_map.yaml", help="configuration file")
    args = parser.parse_args()
    for ds in open_yaml(args.config).get("datasets", []):
        if ds.get("enabled", True):
            main(ds)