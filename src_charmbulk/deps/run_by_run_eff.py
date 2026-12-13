"""Compare run-by-run and group/all tracking efficiency projections vs pT and eta."""
import math
from pathlib import Path

import numpy as np
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetOptTitle(0)
ROOT.gStyle.SetEndErrorSize(0)
ROOT.gStyle.SetGridColor(ROOT.kGray)
ROOT.gStyle.SetGridStyle(3)
ROOT.gStyle.SetPalette(ROOT.kRainbow)

# input & output paths
BASE_DIR = Path("/home/wuct/MetaData/MC/PbPb/v0pT/26h11eff/train_822370/weights")
INPUT_DIR = BASE_DIR / "run_by_run"
GROUP_DIR = BASE_DIR / "group"
ALL_DIR = BASE_DIR / "all"
OUTPUT_DIR = BASE_DIR / "compare"

# plot settings
CANVAS_W, CANVAS_H = 2560, 1440
X_RANGE = (0.1, 6.0)
ETA_RANGE = (-0.8, 0.8)
ALPHA = 0.8
MEAN_PT_RANGE = (0.2, 1.2)
# MEAN_EFF_SPECS = {
#     "hEffAll": ((5.4, 6.4), 0.1, 1),    # (range, bin_width, group_bins)
#     "hEffPrim": ((0.6, 0.76), 0.01, 1),  # (range, bin_width, group_bins)
# }
MEAN_EFF_SPECS = {
    "hEffAll": ((0.6, 0.7), 0.01, 1),    # (range, bin_width, group_bins)
    "hEffPrim": ((0.6, 0.7), 0.01, 1),  # (range, bin_width, group_bins)
}
MEAN_EFF_SPECS = {
    "hEffAll": ((0.66, 0.76), 0.01, 1),    # (range, bin_width, group_bins)
    "hEffPrim": ((0.66, 0.76), 0.01, 1),  # (range, bin_width, group_bins)
}
MEAN_EFF_RUNS_PER_LINE = 5
HIST_SPECS = [
    (
        "hEffAllPt",
        "hEffAll",
        "Efficiency (rec. all / gen. prim.) vs #it{p}_{T}",
        "Efficiency",
        "#it{p}_{T} (GeV/#it{c})",
        X_RANGE,
        True,
        "|#eta| < 0.8",
    ),
    (
        "hEffPrimPt",
        "hEffPrim",
        "Primary efficiency (rec. prim. / gen. prim.) vs #it{p}_{T}",
        "Primary efficiency",
        "#it{p}_{T} (GeV/#it{c})",
        X_RANGE,
        True,
        "|#eta| < 0.8",
    ),
    (
        "hEffAllEta",
        "hEffAllEta",
        "Efficiency (rec. all / gen. prim.) vs #eta",
        "Efficiency",
        "#eta",
        ETA_RANGE,
        False,
        f"{X_RANGE[0]:g} < #it{{p}}_{{T}} < {X_RANGE[1]:g} GeV/#it{{c}}",
    ),
    (
        "hEffPrimEta",
        "hEffPrimEta",
        "Primary efficiency (rec. prim. / gen. prim.) vs #eta",
        "Primary efficiency",
        "#eta",
        ETA_RANGE,
        False,
        f"{X_RANGE[0]:g} < #it{{p}}_{{T}} < {X_RANGE[1]:g} GeV/#it{{c}}",
    ),
]
MARKER_STYLES = (20, 21, 22, 23, 33, 34, 24, 25, 26, 27)


def build_canvas(
    entries: list[tuple[str, ROOT.TH1]],
    canvas_name: str,
    title: str,
    y_title: str,
    legend_title: str,
    out_path: Path,
    x_title: str = "#it{p}_{T} (GeV/#it{c})",
    x_range: tuple[float, float] = X_RANGE,
    logx: bool = True,
    note: str = "|#eta| < 0.8",
):
    """Build a 2K comparison canvas (left 2/3 split 7:3 eff/ratio, right 1/3 rainbow legend)."""
    n = len(entries)
    is_many = n > 10
    ref_label, h_ref = entries[0]

    n_pal = ROOT.TColor.GetNumberOfColors()
    colors = [
        ROOT.TColor.GetColorPalette(int(round(i * (n_pal - 1) / max(n - 1, 1))))
        for i in range(n)
    ]

    ratios = []
    for i in range(1, n):
        _, h = entries[i]
        h_ratio = h.Clone(f"{canvas_name}_ratio_{i}")
        h_ratio.SetDirectory(0)
        h_ratio.Divide(h, h_ref, 1.0, 1.0)
        ratios.append((i, h_ratio))

    # Determine robust Y range for top efficiency panel within x_range
    vals = []
    vals_plus_err = []
    for _, h in entries:
        ax = h.GetXaxis()
        b_lo = max(1, ax.FindFixBin(x_range[0] + 1e-6))
        b_hi = min(h.GetNbinsX(), ax.FindFixBin(x_range[1] - 1e-6))
        for b in range(b_lo, b_hi + 1):
            v = h.GetBinContent(b)
            e = h.GetBinError(b)
            if math.isfinite(v) and math.isfinite(e) and v > 0.0:
                vals.append(v)
                vals_plus_err.append(v + e)

    y_lo = 0.0
    if not vals:
        y_hi = 1.2
    else:
        y_ref = float(np.percentile(vals, 99.5)) if is_many else max(vals_plus_err)
        y_raw = 1.22 * y_ref
        if y_raw <= 1.2:
            step = 0.1
        elif y_raw <= 3.0:
            step = 0.2
        elif y_raw <= 10.0:
            step = 0.5
        else:
            step = 1.0
        y_hi = max(step, math.ceil(y_raw / step) * step)

    # Determine robust Y range for bottom ratio panel within x_range
    r_vals = []
    r_lo_errs = []
    r_hi_errs = []
    for _, h_ratio in ratios:
        ax = h_ratio.GetXaxis()
        b_lo = max(1, ax.FindFixBin(x_range[0] + 1e-6))
        b_hi = min(h_ratio.GetNbinsX(), ax.FindFixBin(x_range[1] - 1e-6))
        for b in range(b_lo, b_hi + 1):
            v = h_ratio.GetBinContent(b)
            e = h_ratio.GetBinError(b)
            if math.isfinite(v) and math.isfinite(e) and v > 0.0:
                r_vals.append(v)
                r_lo_errs.append(v - e)
                r_hi_errs.append(v + e)

    if not r_vals:
        r_lo, r_hi = 0.8, 1.2
    else:
        if is_many:
            lo_q, hi_q = np.percentile(r_vals, [1.0, 99.0])
        else:
            lo_q, hi_q = min(r_lo_errs), max(r_hi_errs)
        lo = min(float(lo_q), 1.0)
        hi = max(float(hi_q), 1.0)
        span = max(hi - lo, 0.02)
        r_lo_raw = max(0.0, lo - 0.25 * span)
        r_hi_raw = hi + 0.25 * span
        if span < 0.04:
            r_step = 0.005
        elif span < 0.15:
            r_step = 0.02
        elif span < 0.5:
            r_step = 0.05
        else:
            r_step = 0.1
        r_lo = max(0.0, math.floor(r_lo_raw / r_step) * r_step)
        r_hi = math.ceil(r_hi_raw / r_step) * r_step

    # Canvas & pads: left 2/3 split ~7:3 (top eff, bottom ratio), right 1/3 legend
    c = ROOT.TCanvas(canvas_name, canvas_name, CANVAS_W, CANVAS_H)
    c.SetCanvasSize(CANVAS_W, CANVAS_H)
    c.SetMargin(0.0, 0.0, 0.0, 0.0)
    keep = []

    x_split = 2.0 / 3.0
    y_split = 0.33
    left_w = CANVAS_W * x_split
    m_left = 190.0 / left_w
    m_right = 35.0 / left_w

    pad_top = ROOT.TPad(f"{canvas_name}_top", "", 0.0, y_split, x_split, 1.0)
    pad_top.SetLeftMargin(m_left)
    pad_top.SetRightMargin(m_right)
    pad_top.SetTopMargin(95.0 / (CANVAS_H * (1.0 - y_split)))
    pad_top.SetBottomMargin(0.022)
    pad_top.SetLogx(1 if logx else 0)
    pad_top.SetTickx(1)
    pad_top.SetTicky(1)
    pad_top.SetGridy(1)
    pad_top.SetFrameLineWidth(2)

    pad_bot = ROOT.TPad(f"{canvas_name}_bot", "", 0.0, 0.0, x_split, y_split)
    pad_bot.SetLeftMargin(m_left)
    pad_bot.SetRightMargin(m_right)
    pad_bot.SetTopMargin(0.025)
    pad_bot.SetBottomMargin(155.0 / (CANVAS_H * y_split))
    pad_bot.SetLogx(1 if logx else 0)
    pad_bot.SetTickx(1)
    pad_bot.SetTicky(1)
    pad_bot.SetGridy(1)
    pad_bot.SetFrameLineWidth(2)

    pad_leg = ROOT.TPad(f"{canvas_name}_leg", "", x_split, 0.0, 1.0, 1.0)
    pad_leg.SetMargin(0.0, 0.0, 0.0, 0.0)

    c.cd()
    pad_top.Draw()
    pad_bot.Draw()
    pad_leg.Draw()
    keep.extend([pad_top, pad_bot, pad_leg])

    # Top panel: efficiency curves
    pad_top.cd()
    frame_top = pad_top.DrawFrame(x_range[0], y_lo, x_range[1], y_hi)
    keep.append(frame_top)

    xax_top = frame_top.GetXaxis()
    xax_top.SetLabelSize(0)
    xax_top.SetTitleSize(0)
    if not logx:
        xax_top.SetNdivisions(508)

    yax_top = frame_top.GetYaxis()
    yax_top.SetTitle(y_title)
    yax_top.SetTitleFont(43)
    yax_top.SetLabelFont(43)
    yax_top.SetTitleSize(42)
    yax_top.SetLabelSize(34)
    yax_top.SetTitleOffset(1.45)
    yax_top.SetNdivisions(506)

    if y_lo < 1.0 < y_hi:
        line_top = ROOT.TLine(x_range[0], 1.0, x_range[1], 1.0)
        line_top.SetLineColor(ROOT.kGray + 2)
        line_top.SetLineStyle(2)
        line_top.SetLineWidth(2)
        line_top.Draw("SAME")
        keep.append(line_top)

    styled_hists = []
    for i, (label, h) in enumerate(entries):
        col = colors[i]
        h_draw = h.Clone(f"{canvas_name}_h_{i}")
        h_draw.SetDirectory(0)
        h_draw.SetFillStyle(0)
        h_draw.SetLineColorAlpha(col, ALPHA)
        h_draw.SetMarkerColorAlpha(col, ALPHA)
        if is_many:
            h_draw.SetLineWidth(1)
            h_draw.SetMarkerStyle(20)
            h_draw.SetMarkerSize(0.9)
        else:
            h_draw.SetLineWidth(3)
            h_draw.SetMarkerStyle(MARKER_STYLES[i % len(MARKER_STYLES)])
            h_draw.SetMarkerSize(1.5)
        h_draw.Draw("E1 SAME")
        styled_hists.append((label, col, h_draw))
        keep.append(h_draw)

    x_center = m_left + 0.5 * (1.0 - m_left - m_right)
    y_hdr = 1.0 - 0.5 * pad_top.GetTopMargin()
    lat_title = ROOT.TLatex()
    lat_title.SetNDC(True)
    lat_title.SetTextFont(43)
    lat_title.SetTextSize(40)
    lat_title.SetTextAlign(22)
    lat_title.DrawLatex(x_center, y_hdr, title)

    lat_note = ROOT.TLatex()
    lat_note.SetNDC(True)
    lat_note.SetTextFont(43)
    lat_note.SetTextSize(32)
    lat_note.SetTextAlign(13)
    lat_note.DrawLatex(m_left + 0.025, 1.0 - pad_top.GetTopMargin() - 0.035, note)
    keep.extend([lat_title, lat_note])

    pad_top.RedrawAxis()

    # Bottom panel: ratio to first entry
    pad_bot.cd()
    frame_bot = pad_bot.DrawFrame(x_range[0], r_lo, x_range[1], r_hi)
    keep.append(frame_bot)

    xax_bot = frame_bot.GetXaxis()
    xax_bot.SetTitle(x_title)
    xax_bot.SetTitleFont(43)
    xax_bot.SetLabelFont(43)
    xax_bot.SetTitleSize(42)
    xax_bot.SetLabelSize(34)
    xax_bot.SetTitleOffset(1.22)
    xax_bot.SetLabelOffset(0.018)
    if logx:
        xax_bot.SetMoreLogLabels(True)
        xax_bot.SetNoExponent(True)
    else:
        xax_bot.SetNdivisions(508)

    yax_bot = frame_bot.GetYaxis()
    yax_bot.SetTitle(f"Ratio / {ref_label}")
    yax_bot.SetTitleFont(43)
    yax_bot.SetLabelFont(43)
    yax_bot.SetTitleSize(34)
    yax_bot.SetLabelSize(30)
    yax_bot.SetTitleOffset(1.85)
    yax_bot.SetLabelOffset(0.012)
    yax_bot.SetNdivisions(505)
    yax_bot.CenterTitle(True)

    line_bot = ROOT.TLine(x_range[0], 1.0, x_range[1], 1.0)
    line_bot.SetLineColor(ROOT.kGray + 2)
    line_bot.SetLineStyle(2)
    line_bot.SetLineWidth(2)
    line_bot.Draw("SAME")
    keep.append(line_bot)

    for i, h_ratio in ratios:
        col = colors[i]
        h_ratio.SetFillStyle(0)
        h_ratio.SetLineColorAlpha(col, ALPHA)
        h_ratio.SetMarkerColorAlpha(col, ALPHA)
        if is_many:
            h_ratio.SetLineWidth(1)
            h_ratio.SetMarkerStyle(20)
            h_ratio.SetMarkerSize(0.9)
        else:
            h_ratio.SetLineWidth(3)
            h_ratio.SetMarkerStyle(MARKER_STYLES[i % len(MARKER_STYLES)])
            h_ratio.SetMarkerSize(1.5)
        h_ratio.Draw("E1 SAME")
        keep.append(h_ratio)

    pad_bot.RedrawAxis()

    # Right 1/3 panel: rainbow legend
    pad_leg.cd()
    lat_leg = ROOT.TLatex()
    lat_leg.SetNDC(True)
    lat_leg.SetTextFont(43)
    lat_leg.SetTextSize(34)
    lat_leg.SetTextAlign(12)
    lat_leg.DrawLatex(0.04, 0.945, f"{legend_title} ({n})")

    lat_ref = ROOT.TLatex()
    lat_ref.SetNDC(True)
    lat_ref.SetTextFont(43)
    lat_ref.SetTextSize(26)
    lat_ref.SetTextColor(ROOT.kGray + 2)
    lat_ref.SetTextAlign(12)
    lat_ref.DrawLatex(0.04, 0.905, f"Ratio ref: {ref_label}")
    keep.extend([lat_leg, lat_ref])

    if n <= 10:
        ncols = 1
        text_size = 34
        y_bot = max(0.05, 0.875 - n * 0.065)
    elif n <= 35:
        ncols = 2
        text_size = 28
        y_bot = max(0.05, 0.875 - math.ceil(n / 2) * 0.045)
    elif n <= 75:
        ncols = 3
        text_size = 25
        y_bot = 0.05
    else:
        ncols = 4
        text_size = 22
        y_bot = 0.05

    leg = ROOT.TLegend(0.03, y_bot, 0.98, 0.875)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.SetTextFont(43)
    leg.SetTextSize(text_size)
    leg.SetNColumns(ncols)
    leg.SetColumnSeparation(0.04)
    leg.SetMargin(0.32 if ncols > 1 else 0.22)

    for label, col, h_draw in styled_hists:
        if is_many:
            swatch = ROOT.TBox()
            swatch.SetFillStyle(1001)
            swatch.SetFillColorAlpha(col, ALPHA)
            swatch.SetLineColorAlpha(col, ALPHA)
            leg.AddEntry(swatch, label, "f")
            keep.append(swatch)
        else:
            leg.AddEntry(h_draw, label, "pe")

    leg.Draw()
    keep.append(leg)

    c._keep = keep
    c.Modified()
    c.Update()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    c.SaveAs(str(out_path))
    return c


def build_mean_eff_canvas(
    entries: list[tuple[str, ROOT.TH1]],
    canvas_name: str,
    title: str,
    y_title: str,
    out_path: Path,
    eff_range: tuple[float, float] = (0.6, 0.7),
    bin_width: float = 0.01,
    group_bins: int = 1,
):
    """Fill run-by-run mean efficiency over [0.2, 1.2] GeV/c and list runs by bin group."""
    del title  # unused; header explicitly reflects the MEAN_PT_RANGE summary
    run_means = []
    for label, h in entries:
        ax = h.GetXaxis()
        b_lo = max(1, ax.FindFixBin(MEAN_PT_RANGE[0] + 1e-6))
        b_hi = min(h.GetNbinsX(), ax.FindFixBin(MEAN_PT_RANGE[1] - 1e-6))
        vals = [h.GetBinContent(b) for b in range(b_lo, b_hi + 1)]
        run_means.append((label, float(np.mean(vals))))

    eff_lo, eff_hi = eff_range
    dec = 1 if bin_width >= 0.1 else 2
    n_bins = int(round((eff_hi - eff_lo) / bin_width))
    n_groups = n_bins // group_bins
    h_tot = ROOT.TH1D(f"{canvas_name}_tot", "", n_bins, eff_lo, eff_hi)
    h_tot.SetDirectory(0)

    groups: list[list[str]] = [[] for _ in range(n_groups)]
    underflow: list[tuple[str, float]] = []
    overflow: list[tuple[str, float]] = []
    for label, mean_val in run_means:
        h_tot.Fill(mean_val)
        b = h_tot.GetXaxis().FindFixBin(mean_val)
        if 1 <= b <= n_bins:
            groups[(b - 1) // group_bins].append(label)
        elif b < 1:
            underflow.append((label, mean_val))
        else:
            overflow.append((label, mean_val))

    n_in = sum(len(g) for g in groups)
    if n_in == 0:
        all_vals = [v for _, v in run_means]
        print(
            f"[WARNING] [{canvas_name}] 0 runs in [{eff_lo:.{dec}f}, {eff_hi:.{dec}f}] "
            f"(observed [{min(all_vals):.4f}, {max(all_vals):.4f}]); skipping plot"
        )
        return None

    c = ROOT.TCanvas(canvas_name, canvas_name, CANVAS_W, CANVAS_H)
    c.SetCanvasSize(CANVAS_W, CANVAS_H)
    c.SetMargin(0.0, 0.0, 0.0, 0.0)
    keep = [h_tot]

    x_split = 2.0 / 3.0
    left_w = CANVAS_W * x_split
    m_left = 190.0 / left_w
    m_right = 45.0 / left_w
    m_top = 110.0 / CANVAS_H
    m_bot = 155.0 / CANVAS_H

    pad_hist = ROOT.TPad(f"{canvas_name}_hist", "", 0.0, 0.0, x_split, 1.0)
    pad_hist.SetLeftMargin(m_left)
    pad_hist.SetRightMargin(m_right)
    pad_hist.SetTopMargin(m_top)
    pad_hist.SetBottomMargin(m_bot)
    pad_hist.SetTickx(1)
    pad_hist.SetTicky(1)
    pad_hist.SetGridy(1)
    pad_hist.SetFrameLineWidth(2)

    pad_txt = ROOT.TPad(f"{canvas_name}_txt", "", x_split, 0.0, 1.0, 1.0)
    pad_txt.SetMargin(0.0, 0.0, 0.0, 0.0)

    c.cd()
    pad_hist.Draw()
    pad_txt.Draw()
    keep.extend([pad_hist, pad_txt])

    # Left 2/3: 0.01-width histogram colored by 5-bin groups from left to right
    n_pal = ROOT.TColor.GetNumberOfColors()
    group_cols = [
        ROOT.TColor.GetColorPalette(int(round((0.08 + 0.84 * g / max(n_groups - 1, 1)) * (n_pal - 1))))
        for g in range(n_groups)
    ]

    max_cnt = h_tot.GetMaximum()
    y_hi = max(5.0, math.ceil(1.25 * max_cnt / 5.0) * 5.0)

    pad_hist.cd()
    frame = pad_hist.DrawFrame(eff_lo, 0.0, eff_hi, y_hi)
    keep.append(frame)

    xax = frame.GetXaxis()
    xax.SetTitle(f"Mean {y_title.lower()} ({MEAN_PT_RANGE[0]:g} < #it{{p}}_{{T}} < {MEAN_PT_RANGE[1]:g} GeV/#it{{c}})")
    xax.SetTitleFont(43)
    xax.SetLabelFont(43)
    xax.SetTitleSize(42)
    xax.SetLabelSize(34)
    xax.SetTitleOffset(1.25)
    xax.SetLabelOffset(0.015)
    if n_bins <= 10:
        xax.SetNdivisions(n_bins, False)
    elif n_groups <= 10:
        xax.SetNdivisions(100 * group_bins + n_groups, False)
    else:
        xax.SetNdivisions(510, True)

    yax = frame.GetYaxis()
    yax.SetTitle("Number of runs")
    yax.SetTitleFont(43)
    yax.SetLabelFont(43)
    yax.SetTitleSize(42)
    yax.SetLabelSize(34)
    yax.SetTitleOffset(1.45)
    yax.SetNdivisions(506)

    for g in range(1, n_groups):
        x_sep = eff_lo + g * group_bins * bin_width
        sep_line = ROOT.TLine(x_sep, 0.0, x_sep, y_hi)
        sep_line.SetLineColor(ROOT.kGray + 1)
        sep_line.SetLineStyle(2)
        sep_line.SetLineWidth(2)
        sep_line.Draw("SAME")
        keep.append(sep_line)

    for g in range(n_groups):
        x_g_lo = eff_lo + g * group_bins * bin_width
        x_g_hi = x_g_lo + group_bins * bin_width
        h_grp = ROOT.TH1D(f"{canvas_name}_grp_{g}", "", group_bins, x_g_lo, x_g_hi)
        h_grp.SetDirectory(0)
        b_start = g * group_bins + 1
        for b_local in range(1, group_bins + 1):
            h_grp.SetBinContent(b_local, h_tot.GetBinContent(b_start + b_local - 1))
        if h_grp.Integral() > 0:
            g_col = group_cols[g]
            h_grp.SetFillStyle(1001)
            h_grp.SetFillColorAlpha(g_col, ALPHA)
            h_grp.SetLineColor(g_col)
            h_grp.SetLineWidth(2)
            h_grp.Draw("HIST SAME")
        keep.append(h_grp)

    for b in range(1, n_bins + 1):
        cnt = int(round(h_tot.GetBinContent(b)))
        if cnt > 0:
            lat_cnt = ROOT.TLatex()
            lat_cnt.SetTextFont(43)
            lat_cnt.SetTextSize(26)
            lat_cnt.SetTextAlign(21)
            lat_cnt.DrawLatex(h_tot.GetBinCenter(b), cnt + 0.015 * y_hi, str(cnt))
            keep.append(lat_cnt)

    x_center = m_left + 0.5 * (1.0 - m_left - m_right)
    lat_hdr = ROOT.TLatex()
    lat_hdr.SetNDC(True)
    lat_hdr.SetTextFont(43)
    lat_hdr.SetTextSize(40)
    lat_hdr.SetTextAlign(22)
    lat_hdr.DrawLatex(
        x_center,
        1.0 - 0.5 * m_top,
        f"Run-by-run mean {y_title.lower()} ({MEAN_PT_RANGE[0]:g} < #it{{p}}_{{T}} < {MEAN_PT_RANGE[1]:g} GeV/#it{{c}})",
    )

    lat_info = ROOT.TLatex()
    lat_info.SetNDC(True)
    lat_info.SetTextFont(43)
    lat_info.SetTextSize(30)
    lat_info.SetTextAlign(13)
    x_note = m_left + 0.025
    y_note = 1.0 - m_top - 0.035
    lat_info.DrawLatex(x_note, y_note, "|#eta| < 0.8")
    lat_info.DrawLatex(x_note, y_note - 0.040, f"Runs in [{eff_lo:.{dec}f}, {eff_hi:.{dec}f}]: {n_in} / {len(entries)}")
    lat_info.DrawLatex(x_note, y_note - 0.080, f"Mean = {h_tot.GetMean():.4f},  RMS = {h_tot.GetRMS():.4f}")
    keep.extend([lat_hdr, lat_info])

    pad_hist.RedrawAxis()

    # Right 1/3: run numbers grouped left-to-right by 5 bins, 5 runs per line
    pad_txt.cd()
    pad_txt.Range(0.0, 0.0, 1.0, 1.0)

    lat_t1 = ROOT.TLatex()
    lat_t1.SetNDC(True)
    lat_t1.SetTextFont(43)
    lat_t1.SetTextSize(34)
    lat_t1.SetTextAlign(12)
    lat_t1.DrawLatex(0.04, 0.945, f"Run numbers ({n_in} in range)")

    lat_t2 = ROOT.TLatex()
    lat_t2.SetNDC(True)
    lat_t2.SetTextFont(43)
    lat_t2.SetTextSize(24)
    lat_t2.SetTextColor(ROOT.kGray + 2)
    lat_t2.SetTextAlign(12)
    # lat_t2.DrawLatex(0.04, 0.908, "5-bin groups (0.05 step)")
    keep.extend([lat_t1, lat_t2])

    sections: list[tuple[str, list[str], int, bool]] = []
    for g in range(n_groups):
        lo_g = eff_lo + g * group_bins * bin_width
        hi_g = lo_g + group_bins * bin_width
        sections.append((f"{lo_g:.{dec}f} - {hi_g:.{dec}f}", groups[g], group_cols[g], True))
    if underflow:
        sections.append((f"< {eff_lo:.{dec}f}", [f"{r} ({v:.3f})" for r, v in underflow], ROOT.kGray + 2, False))
    if overflow:
        sections.append((f">= {eff_hi:.{dec}f}", [f"{r} ({v:.3f})" for r, v in overflow], ROOT.kGray + 2, False))

    total_slots = 0.0
    for _, items, _, _ in sections:
        if items:
            per_line = 3 if any("(" in item for item in items) else MEAN_EFF_RUNS_PER_LINE
            total_slots += 1.0 + math.ceil(len(items) / per_line) + 0.35
        else:
            total_slots += 1.15

    line_step = min(0.032, (0.895 - 0.030) / max(total_slots, 1.0))
    text_size = max(16, min(26, int(line_step * CANVAS_H * 0.64)))
    sw_h = min(0.008, 0.30 * line_step)

    y_cur = 0.895
    for rng_label, items, sec_col, is_inrange in sections:
        swatch = ROOT.TBox(0.04, y_cur - sw_h, 0.072, y_cur + sw_h)
        swatch.SetFillStyle(1001)
        if is_inrange:
            swatch.SetFillColorAlpha(sec_col, ALPHA)
        else:
            swatch.SetFillColor(sec_col)
        swatch.SetLineColor(sec_col)
        swatch.Draw("F")
        keep.append(swatch)

        lat_sec = ROOT.TLatex()
        lat_sec.SetNDC(True)
        lat_sec.SetTextFont(63)
        lat_sec.SetTextSize(text_size + 2)
        lat_sec.SetTextColor(sec_col)
        lat_sec.SetTextAlign(12)
        if items:
            lat_sec.DrawLatex(0.088, y_cur, f"{rng_label}  ({len(items)})")
            keep.append(lat_sec)
            y_cur -= line_step

            per_line = 3 if any("(" in item for item in items) else MEAN_EFF_RUNS_PER_LINE
            col_dx = 0.30 if per_line == 3 else 0.185
            for start in range(0, len(items), per_line):
                row_items = items[start : start + per_line]
                for col_idx, item in enumerate(row_items):
                    lat_r = ROOT.TLatex()
                    lat_r.SetNDC(True)
                    lat_r.SetTextFont(43)
                    lat_r.SetTextSize(text_size)
                    lat_r.SetTextColor(ROOT.kBlack if is_inrange else ROOT.kGray + 2)
                    lat_r.SetTextAlign(12)
                    lat_r.DrawLatex(0.048 + col_idx * col_dx, y_cur, item)
                    keep.append(lat_r)
                y_cur -= line_step
            y_cur -= 0.35 * line_step
        else:
            lat_sec.DrawLatex(0.088, y_cur, f"{rng_label}  (0):  none")
            keep.append(lat_sec)
            y_cur -= 1.15 * line_step

    c._keep = keep
    c.Modified()
    c.Update()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    c.SaveAs(str(out_path))
    return c


# Collect run_by_run files from 6-digit subdirectories
run_files: list[tuple[str, Path]] = []
missing_run_files: list[str] = []
for p in sorted(INPUT_DIR.iterdir(), key=lambda x: x.name):
    if p.is_dir() and len(p.name) == 6 and p.name.isascii() and p.name.isdigit():
        root_file = p / "trk_eff_map.root"
        if root_file.is_file():
            run_files.append((p.name, root_file))
        else:
            missing_run_files.append(p.name)
if missing_run_files:
    print(f"[WARNING] Missing trk_eff_map.root in {len(missing_run_files)} run dirs: {missing_run_files}")

# Collect group + all files ("all" placed first as ratio reference)
group_all_files: list[tuple[str, Path]] = [("all", ALL_DIR / "trk_eff_map.root")]
group_subdirs = [p for p in GROUP_DIR.iterdir() if p.is_dir() and "group" in p.name]
group_subdirs.sort(
    key=lambda p: (
        int(p.name.rsplit("_", 1)[-1]) if p.name.rsplit("_", 1)[-1].isdigit() else 0,
        p.name,
    )
)
for p in group_subdirs:
    root_file = p / "trk_eff_map.root"
    if root_file.is_file():
        group_all_files.append((p.name, root_file))
    else:
        print(f"[WARNING] Missing trk_eff_map.root in group dir: {p}")

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

comparisons = [
    ("run_by_run", "Run number", run_files),
    ("group_all", "Sample", group_all_files),
]

for comp_tag, legend_title, file_entries in comparisons:
    for hist_name, out_tag, title, y_title, x_title, x_range, logx, note in HIST_SPECS:
        loaded: list[tuple[str, ROOT.TH1]] = []
        skipped: list[str] = []
        for label, root_path in file_entries:
            if not root_path.is_file():
                skipped.append(f"{label} (missing file)")
                continue
            with ROOT.TFile.Open(str(root_path), "READ") as f:
                if not f or f.IsZombie():
                    skipped.append(f"{label} (zombie file)")
                    continue
                h = f.Get(hist_name)
                if not h:
                    skipped.append(f"{label} (missing {hist_name})")
                    continue
                h_copy = h.Clone(f"{comp_tag}_{hist_name}_{label}")
                h_copy.SetDirectory(0)

            has_pos = any(
                h_copy.GetBinContent(b) > 0.0
                for b in range(1, h_copy.GetNbinsX() + 1)
            )
            if not has_pos:
                skipped.append(label)
                continue
            loaded.append((label, h_copy))

        if skipped:
            print(f"[WARNING] [{comp_tag}/{hist_name}] Skipped {len(skipped)} empty/missing entries: {skipped}")
        if not loaded:
            raise RuntimeError(f"[{comp_tag}/{hist_name}] No valid histograms found")

        out_png = OUTPUT_DIR / f"{comp_tag}_{out_tag}.png"
        build_canvas(
            entries=loaded,
            canvas_name=f"c_{comp_tag}_{out_tag}",
            title=title,
            y_title=y_title,
            legend_title=legend_title,
            out_path=out_png,
            x_title=x_title,
            x_range=x_range,
            logx=logx,
            note=note,
        )
        print(f"[INFO] Saved {out_png} ({len(loaded)} entries)")

        if comp_tag == "run_by_run" and out_tag in MEAN_EFF_SPECS:
            eff_range, bin_width, group_bins = MEAN_EFF_SPECS[out_tag]
            out_mean_png = OUTPUT_DIR / f"{comp_tag}_{out_tag}_mean.png"
            c_mean = build_mean_eff_canvas(
                entries=loaded,
                canvas_name=f"c_{comp_tag}_{out_tag}_mean",
                title=title,
                y_title=y_title,
                out_path=out_mean_png,
                eff_range=eff_range,
                bin_width=bin_width,
                group_bins=group_bins,
            )
            if c_mean is not None:
                print(f"[INFO] Saved {out_mean_png}")
