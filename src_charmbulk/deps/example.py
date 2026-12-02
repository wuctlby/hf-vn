import array
import math
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)

# Schematic Hagedorn shape (peaks around pT ~ 0.29 GeV/c)
P0, ALPHA, N_POW = 1.0, 2.0, 9.0
PEAK_PT = ALPHA * P0 / (N_POW - ALPHA)
NORM = (PEAK_PT ** ALPHA) * ((1.0 + PEAK_PT / P0) ** (-N_POW))

# Plot range and highlighted edge bins
X_MIN, X_MAX = 0.1, 1.5
Y_MIN, Y_MAX = 0.0, 1.22
CUT_LO, CUT_HI = 0.2, 1.0
OUT_BINS = [(0.1, 0.2), (1.0, 1.1)]
IN_BINS = [(0.2, 0.3), (0.9, 1.0)]

# Exaggerated schematic resolution for clear visual separation
SIGMA_SMEAR = 0.12


def gen_shape(pt):
    """Normalized schematic MC generated spectrum."""
    if pt <= 0.0:
        return 0.0
    return (pt ** ALPHA) * ((1.0 + pt / P0) ** (-N_POW)) / NORM


def rec_truth_shape(pt):
    """Reconstructed tracks filled in truth pT (gen_shape * turn-on efficiency)."""
    if pt <= 0.0:
        return 0.0
    eff = 0.85 / (1.0 + math.exp(-(pt - 0.195) / 0.028))
    return gen_shape(pt) * eff


def build_convolved_rec_graph(x_grid, sigma=SIGMA_SMEAR):
    """Convolve rec_truth_shape with a Gaussian kernel to obtain rec pT distribution."""
    t_min, t_max, n_int = 0.002, 2.6, 4000
    dt = (t_max - t_min) / n_int
    t_vals = [t_min + (i + 0.5) * dt for i in range(n_int)]
    f_vals = [rec_truth_shape(t) for t in t_vals]

    norm_g = dt / (math.sqrt(2.0 * math.pi) * sigma)
    inv_2sig2 = 1.0 / (2.0 * sigma * sigma)
    half_win = 5.0 * sigma

    xs, ys = array.array('d'), array.array('d')
    for x in x_grid:
        j_lo = max(0, int((x - half_win - t_min) / dt))
        j_hi = min(n_int, int((x + half_win - t_min) / dt) + 1)
        val = 0.0
        for j in range(j_lo, j_hi):
            diff = x - t_vals[j]
            val += f_vals[j] * math.exp(-diff * diff * inv_2sig2)
        xs.append(x)
        ys.append(val * norm_g)
    return ROOT.TGraph(len(xs), xs, ys)


def build_graph(func, x_grid):
    """Sample func on x_grid into a TGraph."""
    xs = array.array('d', x_grid)
    ys = array.array('d', (func(x) for x in x_grid))
    return ROOT.TGraph(len(xs), xs, ys)


def build_between_polygon(gr_upper, gr_lower, x_lo, x_hi, n_pts=400):
    """Build a closed TGraph filling the region where gr_upper >= gr_lower."""
    x_samples = [x_lo + (x_hi - x_lo) * i / n_pts for i in range(n_pts + 1)]
    y_hi = []
    y_lo = []
    for x in x_samples:
        yu = gr_upper.Eval(x)
        yl = gr_lower.Eval(x)
        # Clamp to prevent self-intersection near curve crossings
        y_hi.append(max(yu, yl))
        y_lo.append(yl)

    xs = array.array('d', x_samples + x_samples[::-1] + [x_samples[0]])
    ys = array.array('d', y_hi + y_lo[::-1] + [y_hi[0]])
    return ROOT.TGraph(len(xs), xs, ys)


def draw_panel(
    pad,
    main_graph,
    panel_label,
    x_title,
    color,
    keep_alive,
    truth_graph=None,
    fill_regions=None,
    is_top=False,
):
    """Render one formatted schematic panel on a log-X axis."""
    pad.cd()
    pad.SetLogx()
    pad.SetTicks(1, 1)

    frame = pad.DrawFrame(X_MIN, Y_MIN, X_MAX, Y_MAX)

    # Y-axis: keep ticks and title only, hide numeric tick labels
    yaxis = frame.GetYaxis()
    yaxis.SetTitle('Counts')
    yaxis.SetTitleFont(43)
    yaxis.SetTitleSize(25)
    yaxis.SetTitleOffset(0.75)
    yaxis.SetLabelSize(0)
    yaxis.SetNdivisions(505)

    # X-axis formatting
    xaxis = frame.GetXaxis()
    xaxis.SetTitle(x_title)
    xaxis.SetMoreLogLabels(True)
    xaxis.SetNoExponent(True)
    xaxis.SetTitleFont(43)
    xaxis.SetLabelFont(43)
    xaxis.SetTitleSize(25)
    xaxis.SetLabelSize(25)
    xaxis.SetTitleOffset(1.15)

    # Shaded bins: outside (red) and within (green) the measured pT range
    for x0, x1 in OUT_BINS:
        box = ROOT.TBox(x0, Y_MIN, x1, Y_MAX)
        box.SetFillColorAlpha(ROOT.kRed, 0.15)
        box.SetLineWidth(0)
        box.Draw('F SAME')
        keep_alive.append(box)

    for x0, x1 in IN_BINS:
        box = ROOT.TBox(x0, Y_MIN, x1, Y_MAX)
        box.SetFillColorAlpha(ROOT.kGreen + 2, 0.15)
        box.SetLineWidth(0)
        box.Draw('F SAME')
        keep_alive.append(box)

    # Shaded regions enclosed between Rec and MC truth curves
    if fill_regions is not None:
        for poly, fill_color, alpha in fill_regions:
            poly.SetFillColorAlpha(fill_color, alpha)
            poly.SetLineWidth(0)
            poly.Draw('F SAME')
            keep_alive.append(poly)

    # Dotted vertical lines marking measured pT boundaries
    for x_cut in (CUT_LO, CUT_HI):
        line = ROOT.TLine(x_cut, Y_MIN, x_cut, Y_MAX)
        line.SetLineColor(ROOT.kGray + 1)
        line.SetLineStyle(3)
        line.SetLineWidth(2)
        line.Draw('SAME')
        keep_alive.append(line)

    # Optional grey dashed curve for reconstructed tracks in truth pT
    if truth_graph is not None:
        truth_graph.SetLineColor(ROOT.kGray + 2)
        truth_graph.SetLineStyle(2)
        truth_graph.SetLineWidth(3)
        truth_graph.Draw('L SAME')

    # Main solid spectrum curve
    main_graph.SetLineColor(color)
    main_graph.SetLineWidth(3)
    main_graph.Draw('L SAME')

    # Panel title
    title = ROOT.TLatex()
    title.SetNDC()
    title.SetTextFont(43)
    title.SetTextSize(25)
    title.DrawLatex(0.51, 0.86, panel_label)
    keep_alive.append(title)

    # Legend on top panel: blue and grey curves only
    if is_top:
        leg = ROOT.TLegend(0.50, 0.67, 0.94, 0.83)
        leg.SetBorderSize(0)
        leg.SetFillStyle(0)
        leg.SetTextFont(43)
        leg.SetTextSize(20)
        leg.AddEntry(main_graph, 'Reconstructed (filled in #it{p}_{T}^{rec})', 'l')
        if truth_graph is not None:
            leg.AddEntry(truth_graph, 'MC truth (filled in #it{p}_{T}^{gen})', 'l')
        leg.Draw()
        keep_alive.append(leg)

    pad.RedrawAxis()


# Dense log-spaced sampling grid for smooth curves
n_pts = 2000
x_grid = [X_MIN * ((X_MAX / X_MIN) ** (i / n_pts)) for i in range(n_pts + 1)]

gr_rec_truth = build_graph(rec_truth_shape, x_grid)
gr_rec_smeared = build_convolved_rec_graph(x_grid)
gr_gen = build_graph(gen_shape, x_grid)

# Enclosed areas in [0.1, 0.2] (Rec -> MC truth) and [0.2, 0.3] (MC truth -> Rec)
poly_left = build_between_polygon(gr_rec_smeared, gr_rec_truth, 0.1, 0.2)
poly_right = build_between_polygon(gr_rec_truth, gr_rec_smeared, 0.2, 0.3)
rec_fills = [
    (poly_left, ROOT.kAzure + 1, 0.38),
    (poly_right, ROOT.kOrange + 1, 0.42),
]

# Balanced aspect ratio for stacked two-panel figure
c = ROOT.TCanvas('c_eff_schematic', 'Reconstructed vs Generated pT Schematic', 740 + 370, 780 + 390)

pad_up = ROOT.TPad('pad_up', 'Rec', 0.0, 0.50, 1.0, 1.0)
pad_dn = ROOT.TPad('pad_dn', 'Gen', 0.0, 0.00, 1.0, 0.50)
for pad in (pad_up, pad_dn):
    pad.SetLeftMargin(0.08)
    pad.SetRightMargin(0.04)
    pad.SetTopMargin(0.06)
    pad.SetBottomMargin(0.18)
    pad.Draw()

keep_alive = [gr_rec_smeared, gr_rec_truth, gr_gen]

draw_panel(
    pad_up,
    gr_rec_smeared,
    'MC Reconstructed',
    '#it{p}_{T} (GeV/#it{c})',
    ROOT.kAzure + 1,
    keep_alive=keep_alive,
    truth_graph=gr_rec_truth,
    fill_regions=rec_fills,
    is_top=True,
)
draw_panel(
    pad_dn,
    gr_gen,
    'MC Generated',
    '#it{p}_{T}^{gen} (GeV/#it{c})',
    ROOT.kOrange + 7,
    keep_alive=keep_alive,
    is_top=False,
)

c.SaveAs('./trk_eff_range_schematic.pdf')
c.SaveAs('./trk_eff_range_schematic.png')