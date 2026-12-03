"""Build full-resolution bulk mean-pT CDFs and equal-statistics mean-pT bin edges.

Aggregates 2D Bulk/hMeanPtAxB from preprocessed bulk shards -> mean_pt_bins/cdf.root,
and derives TAxis-aligned equal-statistics edges for all sources (sym, a_side, b_side)
-> mean_pt_bins/edges.yml + mean_pt_bins_<source>.png + mean_pt_bins_compare.png.
"""
import argparse
import os
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
import ROOT
import yaml

from utils_common import (
    parser_mean_pt_bins,
    open_yaml,
    preprocessed_files,
    run_directory,
)
from utils_log import elapsed, logger

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)
ROOT.EnableThreadSafety()
N_CPUS = os.cpu_count() or 1

import multiprocessing as mp
import tempfile


def _sum_bulk_chunk(args):
    """Stream-sum Bulk/hMeanPtAxB over a file chunk in one process and write uncompressed handoff."""
    paths, out_file = args
    import ROOT
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)

    total = None
    for path in paths:
        h = None
        try:
            with ROOT.TFile.Open(str(path), 'READ') as f:
                h = f.Get('Bulk/hMeanPtAxB')
                h.SetDirectory(0)
            if total is None:
                total = h
                h = None
            else:
                total.Add(h)
        except Exception as e:
            raise RuntimeError(f'Error processing file {path}: {e}') from e
        finally:
            if h is not None:
                h.Delete()

    # compress=0: uncompressed local handoff
    with ROOT.TFile.Open(str(out_file), 'RECREATE', '', 0) as out:
        out.WriteTObject(total, 'hMeanPtAxB')
    total.Delete()
    return out_file


def build_cdf_hist(hist, name):
    """Build a same-axis CDF histogram where bin i stores F(BinUpEdge(i))."""
    nb = hist.GetNbinsX()
    counts = np.array([hist.GetBinContent(i) for i in range(1, nb + 1)], dtype=np.float64)
    total = float(counts.sum())

    cdf = np.cumsum(counts) / total
    cdf[-1] = 1.0  # set last bin to exactly 1.0 to avoid floating-point issues

    h_cdf = hist.Clone(name)
    h_cdf.SetDirectory(0)
    h_cdf.Reset('ICES')  # I: reset Integral, C: reset Contents, E: reset Errors, S: reset Statistics
    h_cdf.SetTitle(f'{name};{hist.GetXaxis().GetTitle()};CDF')
    for i in range(nb):
        h_cdf.SetBinContent(i + 1, float(cdf[i]))
        h_cdf.SetBinError(i + 1, 0.0)
    return h_cdf


def evaluate_events(hist, low, high, draw=True, draw_high=True, pad_bins=3):
    """Evaluate events in [low, high], and optionally shade interior bins and draw boundaries."""
    bin_low = hist.FindFixBin(low + 1e-9)
    bin_high = hist.FindFixBin(high - 1e-9)
    events = hist.Integral(bin_low, bin_high)
    if not draw:
        return events

    funcs = hist.GetListOfFunctions()
    y_min = 0.5  # positive baseline for log-y scale

    # Leave pad_bins unshaded on both ends of the range
    fill_low = bin_low + pad_bins
    fill_high = bin_high - pad_bins

    if fill_low <= fill_high:
        x_start = hist.GetBinLowEdge(fill_low)
        x_end = hist.GetBinLowEdge(fill_high + 1)

        shade = ROOT.TGraph()
        shade.SetPoint(0, x_start, y_min)
        for b in range(fill_low, fill_high + 1):
            x1 = hist.GetBinLowEdge(b)
            x2 = hist.GetBinLowEdge(b + 1)
            y = max(hist.GetBinContent(b), y_min)
            shade.SetPoint(shade.GetN(), x1, y)
            shade.SetPoint(shade.GetN(), x2, y)
        shade.SetPoint(shade.GetN(), x_end, y_min)
        shade.SetPoint(shade.GetN(), x_start, y_min)

        shade.SetFillStyle(1001)
        shade.SetFillColorAlpha(ROOT.kOrange - 3, 0.1)
        shade.SetLineWidth(0)
        ROOT.SetOwnership(shade, False)
        funcs.Add(shade, "F")

    edges_to_draw = [(low, bin_low)]
    if draw_high:
        edges_to_draw.append((high, bin_high))

    for x, b in edges_to_draw:
        y = max(hist.GetBinContent(b), y_min)
        line = ROOT.TLine(x, 0, x, y)
        line.SetLineColor(ROOT.kOrange - 3)
        line.SetLineStyle(7)
        line.SetLineWidth(2)
        ROOT.SetOwnership(line, False)
        funcs.Add(line)

    return events


def make_mean_pt_bins(config, workers=1, outdir=None):
    """Aggregate preprocessed Bulk/hMeanPtAxB -> cdf.root and derive edges for all sources -> edges.yml."""
    config = open_yaml(config)

    mpb_cfg = parser_mean_pt_bins(config)
    nbins = mpb_cfg['nbins']
    quantile_levels = mpb_cfg['quantile_levels']

    run = run_directory(config)
    if outdir is not None:
        out_path = Path(outdir)
    else:
        out_path = run / 'mean_pt_bins'
    out_path.mkdir(parents=True, exist_ok=True)

    # === Build the CDF from 2D Bulk/hMeanPtAxB ===================================================
    workers = max(workers, N_CPUS // 2 + N_CPUS // 4)
    files = preprocessed_files(config, 'bulk')
    # def _load_file(path):
    #     with ROOT.TFile.Open(str(path), 'READ') as f:
    #         h = f.Get('Bulk/hMeanPtAxB')
    #         h.SetDirectory(0)
    #         return h
    # h_axb = _load_file(files[0])
    # with ThreadPoolExecutor(max_workers=workers) as executor:
    #     futures = {executor.submit(_load_file, f): f for f in files[1:]}
    #     for future in as_completed(futures):
    #         path = futures[future]
    #         h = None
    #         try:
    #             h = future.result()
    #             h_axb.Add(h)
    #         except Exception as e:
    #             logger.error('Error processing file %s: %s', path, e)
    #             raise
    #         finally:
    #             if h is not None:
    #                 h.Delete()

    # h_axb = _load_file(files[0])
    # for path in files[1:]:
    #     h = None
    #     try:
    #         h = _load_file(path)
    #         h_axb.Add(h)
    #     except Exception as e:
    #         logger.error('Error processing file %s: %s', path, e)
    #         raise
    #     finally:
    #         if h is not None:
    #             h.Delete()
    
    def _load_file(path, obj_path='Bulk/hMeanPtAxB'):
        with ROOT.TFile.Open(str(path), 'READ') as f:
            h = f.Get(obj_path)
            h.SetDirectory(0)
            return h

    if len(files) <= 200 or workers <= 1:
        h_axb = _load_file(files[0])
        for path in files[1:]:
            h = None
            try:
                h = _load_file(path)
                h_axb.Add(h)
            except Exception as e:
                logger.error('Error processing file %s: %s', path, e)
                raise
            finally:
                if h is not None:
                    h.Delete()
    else:
        n_procs = min(workers, 8, max(1, len(files) // 60))
        with tempfile.TemporaryDirectory(prefix='mpb_chunks_') as tmp_dir:
            jobs = [
                (files[i::n_procs], str(Path(tmp_dir) / f'part_{i}.root'))
                for i in range(n_procs)
            ]
            with mp.get_context('spawn').Pool(processes=n_procs) as pool:
                part_files = pool.map(_sum_bulk_chunk, jobs)

            h_axb = _load_file(part_files[0], 'hMeanPtAxB')
            for part in part_files[1:]:
                h = None
                try:
                    h = _load_file(part, 'hMeanPtAxB')
                    h_axb.Add(h)
                finally:
                    if h is not None:
                        h.Delete()
    
    h_a = h_axb.ProjectionX('hMeanPtA', 0, -1, 'e')
    h_b = h_axb.ProjectionY('hMeanPtB', 0, -1, 'e')
    h_a.SetDirectory(0)
    h_b.SetDirectory(0)
    h_sym = h_a.Clone('hMeanPtSym')
    h_sym.SetDirectory(0)
    h_sym.Add(h_b)

    hCdfA = build_cdf_hist(h_a, 'hCdfA')
    hCdfB = build_cdf_hist(h_b, 'hCdfB')
    hCdfSum = build_cdf_hist(h_sym, 'hCdfSym')

    logger.info('Built bulk mean-pT CDF from %d files (%s)', len(files), elapsed())

    # === Derive equal-statistics edges for all three sources =====================================
    source_specs = [
        ('sym', 'hMeanPtSym', 'A + B', h_sym, hCdfSum),
        ('a_side', 'hMeanPtA', 'A side', h_a, hCdfA),
        ('b_side', 'hMeanPtB', 'B side', h_b, hCdfB),
    ]

    ql_low, ql_high = quantile_levels
    quantile_ranges = np.linspace(ql_low, ql_high, nbins + 1)  # target quantile_levels with nbins+1 edges
    a_total = float(h_a.Integral(1, h_a.GetNbinsX()))
    b_total = float(h_b.Integral(1, h_b.GetNbinsX()))

    sources_payload = {}
    edges_by_source = {}
    for src_key, src_name, _, h_src, cdf in source_specs:
        src_edges = [h_src.GetBinLowEdge(i) for i in range(1, h_src.GetNbinsX() + 2)]  # include upper edge of last bin
        src_counts = np.array([h_src.GetBinContent(i) for i in range(1, h_src.GetNbinsX() + 1)], dtype=np.float64)
        src_nonzero = np.flatnonzero(src_counts > 0)  # find the indices of bins with non-zero counts
        cdf_vals = np.array([0.0] + [cdf.GetBinContent(i) for i in range(1, h_src.GetNbinsX() + 1)], dtype=np.float64)

        quantile_src_edges = []
        for idx, q in enumerate(quantile_ranges):
            if idx == 0 and ql_low == 0.0:
                edge = src_edges[int(src_nonzero[0])]  # first non-zero bin edge
            elif idx == nbins and ql_high == 1.0:
                edge = src_edges[int(src_nonzero[-1]) + 1]  # upper edge of last non-zero bin
            else:
                edge = src_edges[int(np.argmin(np.abs(cdf_vals - q)))]  # bin edge closest to target quantile
            quantile_src_edges.append(edge)
        quantile_src_edges = [round(float(x), 6) for x in quantile_src_edges]

        logger.info('Source %s (%s):', src_key, src_name)
        bin_stats = []
        for idx, (low, high) in enumerate(zip(quantile_src_edges[:-1], quantile_src_edges[1:])):
            is_last = idx == len(quantile_src_edges) - 2
            # Only attach shades/lines to the histogram matching this source to avoid overlap
            a_events = evaluate_events(h_a, low, high, draw=(src_key == 'a_side'), draw_high=is_last, pad_bins=3)
            b_events = evaluate_events(h_b, low, high, draw=(src_key == 'b_side'), draw_high=is_last, pad_bins=3)
            if src_key == 'sym':
                evaluate_events(h_sym, low, high, draw=True, draw_high=is_last, pad_bins=3)

            a_frac = round(a_events / a_total, 6) if a_total > 0 else 0.0
            b_frac = round(b_events / b_total, 6) if b_total > 0 else 0.0
            if a_events <= 0 or b_events <= 0:
                logger.warning('Empty side in %s bin %d [%.6g, %.6g): A=%.0f, B=%.0f',
                                src_key, idx, low, high, a_events, b_events)
            bin_stats.append({
                "index": idx,
                "range": [float(low), float(high)],
                "a": {
                    "events": int(round(a_events)),
                    "fraction": round(float(a_frac), 6),
                },
                "b": {
                    "events": int(round(b_events)),
                    "fraction": round(float(b_frac), 6),
                },
            })
            logger.info('  bin %d [%.6g, %.6g): A=%d (%.2f%%), B=%d (%.2f%%)',
                        idx, low, high, int(round(a_events)), 100.0 * a_frac,
                        int(round(b_events)), 100.0 * b_frac)

        edges_by_source[src_key] = quantile_src_edges
        sources_payload[src_key] = {
            "source_histogram": str(src_name),
            "edges": [x for x in quantile_src_edges],
            "bins": bin_stats,
        }

    # === Write the output config =================================================================
    header_comment = (
        f"# Mean-pT binning derived from Bulk CDFs (sym, a_side, b_side)\n"
        f"# Bins: {nbins} equal-statistics bins | Quantile levels: {quantile_levels}\n\n"
    )
    payload = {
        "nbins": int(nbins),
        "quantile_levels": [float(x) for x in quantile_levels],
        "sources": sources_payload,
    }

    out_config_path = out_path / 'edges.yml'
    tmp = out_path / f'edges.tmp_{os.getpid()}'
    try:
        with open(tmp, 'w', encoding='utf-8') as f:
            f.write(header_comment)
            yaml.safe_dump(payload, f, sort_keys=False)
        os.replace(tmp, out_config_path)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise

    # === Plot and write outputs ==================================================================
    H = 1080  # 1080 -> 1296x1080 (1080p); 2160 -> 2592x2160 (4K)
    BASE_FONT = 20  # base pixel font size at 750px canvas height

    scale = H / 750.0
    W = int(round(900 * scale))
    hist_line_width = max(2, int(round(2 * scale)))
    cmp_line_width = max(1, int(round(1 * scale)))

    n_edges = len(quantile_ranges)
    base_font = BASE_FONT * scale
    cmp_font = base_font * 0.9  # slightly smaller for the 75%-height top pad
    table_ratio = 0.75 if n_edges <= 11 else 0.60

    for hist, color in ((h_sym, ROOT.kBlack), (h_a, ROOT.kAzure + 2), (h_b, ROOT.kRed + 1)):
        hist.SetStats(0)
        hist.SetTitle(";Mean #it{p}_{T} (GeV/#it{c});Counts")
        hist.SetLineColor(color)
        hist.SetLineWidth(hist_line_width)
        for axis, offset in ((hist.GetXaxis(), 1.12), (hist.GetYaxis(), 1.18)):
            axis.SetTitleSize(0.044)
            axis.SetLabelSize(0.038)
            axis.SetTitleOffset(offset)
    h_sym.SetMaximum(h_sym.GetMaximum() * 15)  # headroom for text and legend

    out_root_path = out_path / 'cdf.root'
    tmp_path = out_root_path.with_name(f'.{out_root_path.stem}.tmp_{os.getpid()}.root')
    try:
        with ROOT.TFile.Open(str(tmp_path), 'RECREATE') as output:
            # 1. Per-source shaded binning plots
            for src_key, _, src_title, h_src, _ in source_specs:
                quantile_src_edges = edges_by_source[src_key]

                canvas = ROOT.TCanvas(f'c_mean_pt_bins_{src_key}', f'Mean-pT Binning ({src_title})', W, H)
                canvas.SetLogy(1)
                canvas.SetTicks(1, 1)
                canvas.SetMargin(0.115, 0.035, 0.12, 0.045)  # left, right, bottom, top

                # Draw frame, source shades/lines underneath, then clean outlines on top
                h_sym.Draw('HIST')
                h_src.Draw('FUNC SAME')
                h_sym.Draw('HIST SAME')
                h_a.Draw('HIST SAME')
                h_b.Draw('HIST SAME')

                # Legend (aligned with top-left text)
                leg = ROOT.TLegend(0.61, 0.77, 0.945, 0.925)
                leg.SetBorderSize(0)
                leg.SetFillStyle(0)
                leg.SetMargin(0.18)  # compact line swatch width
                leg.SetTextFont(43)
                leg.SetTextSize(int(round(base_font)))
                leg.AddEntry(h_sym, f"A + B ({h_sym.GetEntries():,.0f})", "l")
                leg.AddEntry(h_a, f"A side ({h_a.GetEntries():,.0f})", "l")
                leg.AddEntry(h_b, f"B side ({h_b.GetEntries():,.0f})", "l")
                leg.Draw()

                # Annotation text
                latex = ROOT.TLatex()
                latex.SetNDC(True)
                latex.SetTextFont(43)
                latex.SetTextSize(int(round(base_font * 1.05)))
                latex.SetTextAlign(13)  # left-top aligned
                latex.SetTextColor(ROOT.kBlack)
                latex.DrawLatex(0.145, 0.92, f"Mean-#it{{p}}_{{T}} binning from {src_title}")
                latex.DrawLatex(0.145, 0.87, f"Bins: {nbins} | Quantile range: [{quantile_levels[0]:g}, {quantile_levels[1]:g}]")

                # Detailed quantile -> edge list in the upper-left empty space
                q_latex = ROOT.TLatex()
                q_latex.SetNDC(True)
                q_latex.SetTextFont(43)
                q_latex.SetTextAlign(13)
                q_latex.SetTextColor(ROOT.kGray + 2)
                q_latex.SetTextSize(int(round(base_font * table_ratio)))
                dy = min(0.030, 0.36 / (n_edges + 1))

                y0 = 0.815
                q_latex.DrawLatex(0.145, y0, "Quantile #rightarrow Edge (GeV/#it{c})")
                for idx, (q, edge) in enumerate(zip(quantile_ranges, quantile_src_edges)):
                    q_latex.DrawLatex(
                        0.145,
                        y0 - (idx + 1) * dy,
                        f"q_{{{idx}}} = {q:.4f} #rightarrow {edge:.4f}",
                    )

                canvas.RedrawAxis()
                canvas.Update()
                canvas.SaveAs(str(out_path / f'mean_pt_bins_{src_key}.png'))
                output.cd()
                canvas.Write()
                canvas.Close()

            # 2. Comparison plot: top pad (A & B + unified thin dashed lines) + bottom pad (3 horizontal bin tracks)
            c_cmp = ROOT.TCanvas('c_mean_pt_bins_compare', 'Mean-pT Binning Comparison (A vs B)', W, H)
            p_top = ROOT.TPad('p_cmp_top', '', 0.0, 0.25, 1.0, 1.0)
            p_bot = ROOT.TPad('p_cmp_bot', '', 0.0, 0.0, 1.0, 0.25)
            p_top.SetLogy(1)
            p_top.SetTicks(1, 1)
            p_top.SetMargin(0.115, 0.035, 0.02, 0.05)
            p_bot.SetTicks(1, 1)
            p_bot.SetMargin(0.115, 0.035, 0.38, 0.04)
            p_top.Draw()
            p_bot.Draw()

            h_a_cmp = h_a.Clone('hMeanPtA_cmp')
            h_b_cmp = h_b.Clone('hMeanPtB_cmp')
            for h_tmp in (h_a_cmp, h_b_cmp):
                h_tmp.SetDirectory(0)
                h_tmp.GetListOfFunctions().Clear()
            h_a_cmp.SetMaximum(max(h_a_cmp.GetMaximum(), h_b_cmp.GetMaximum()) * 15)
            h_a_cmp.GetXaxis().SetLabelSize(0)
            h_a_cmp.GetXaxis().SetTitleSize(0)
            h_a_cmp.GetYaxis().SetTitleSize(0.048)
            h_a_cmp.GetYaxis().SetLabelSize(0.042)
            h_a_cmp.GetYaxis().SetTitleOffset(1.10)

            bin_styles = [
                ('sym', 'A + B bins', ROOT.kOrange - 3, 2),
                ('a_side', 'A side bins', ROOT.TColor.GetColor('#00B4D8'), 1),
                ('b_side', 'B side bins', ROOT.TColor.GetColor('#FF4D8D'), 0),
            ]
            keep_objs = [p_top, p_bot, h_a_cmp, h_b_cmp]

            # --- Top pad: A & B histograms + unified thin bright dashed boundary lines ---
            p_top.cd()
            h_a_cmp.Draw('HIST')
            h_b_cmp.Draw('HIST SAME')

            leg_cmp = ROOT.TLegend(0.60, 0.66, 0.945, 0.925)
            leg_cmp.SetBorderSize(0)
            leg_cmp.SetFillStyle(0)
            leg_cmp.SetMargin(0.20)
            leg_cmp.SetTextFont(43)
            leg_cmp.SetTextSize(int(round(cmp_font)))
            leg_cmp.AddEntry(h_a_cmp, f"A side ({h_a.GetEntries():,.0f})", "l")
            leg_cmp.AddEntry(h_b_cmp, f"B side ({h_b.GetEntries():,.0f})", "l")

            for src_key, label, color, _ in bin_styles:
                edges = edges_by_source[src_key]
                for idx, edge in enumerate(edges):
                    shift = -1e-9 if idx == len(edges) - 1 else 1e-9
                    b = h_a_cmp.FindFixBin(edge + shift)
                    y = max(h_a_cmp.GetBinContent(b), h_b_cmp.GetBinContent(b), 0.5)
                    line = ROOT.TLine(edge, 0, edge, y)
                    line.SetLineColorAlpha(color, 0.85)
                    line.SetLineStyle(7)
                    line.SetLineWidth(cmp_line_width)
                    line.Draw()
                    keep_objs.append(line)
                swatch = ROOT.TBox(0, 0, 0, 0)
                swatch.SetFillStyle(1001)
                swatch.SetFillColorAlpha(color, 0.45)
                swatch.SetLineColor(color)
                swatch.SetLineStyle(7)
                swatch.SetLineWidth(hist_line_width)
                keep_objs.append(swatch)
                leg_cmp.AddEntry(swatch, label, "lf")
            leg_cmp.Draw()
            keep_objs.append(leg_cmp)

            h_a_cmp.Draw('HIST SAME')
            h_b_cmp.Draw('HIST SAME')

            latex = ROOT.TLatex()
            latex.SetNDC(True)
            latex.SetTextFont(43)
            latex.SetTextSize(int(round(cmp_font * 1.05)))
            latex.SetTextAlign(13)
            latex.SetTextColor(ROOT.kBlack)
            latex.DrawLatex(0.145, 0.915, "Mean-#it{p}_{T} binning comparison")
            latex.DrawLatex(0.145, 0.86, f"Bins: {nbins} | Quantile range: [{quantile_levels[0]:g}, {quantile_levels[1]:g}]")

            q_latex = ROOT.TLatex()
            q_latex.SetNDC(True)
            q_latex.SetTextFont(43)
            q_latex.SetTextAlign(13)
            q_latex.SetTextColor(ROOT.kGray + 2)
            q_latex.SetTextSize(int(round(cmp_font * table_ratio)))
            dy = min(0.036, 0.42 / (n_edges + 1))
            y0 = 0.80
            q_latex.DrawLatex(0.145, y0, "Quantile: sym / A / B (GeV/#it{c})")
            for idx, (q, e_sym, e_a, e_b) in enumerate(zip(
                quantile_ranges, edges_by_source['sym'], edges_by_source['a_side'], edges_by_source['b_side']
            )):
                q_latex.DrawLatex(
                    0.145,
                    y0 - (idx + 1) * dy,
                    f"q_{{{idx}}} = {q:.4f}: {e_sym:.3f} / {e_a:.3f} / {e_b:.3f}",
                )
            p_top.RedrawAxis()

            # --- Bottom pad: 3 horizontal bin-interval tracks (A+B, A side, B side) ---
            p_bot.cd()
            x_min = h_a_cmp.GetXaxis().GetXmin()
            x_max = h_a_cmp.GetXaxis().GetXmax()
            h_frame = ROOT.TH2F('h_cmp_frame', ';Mean #it{p}_{T} (GeV/#it{c});', 1, x_min, x_max, 3, 0.0, 3.0)
            h_frame.SetDirectory(0)
            h_frame.SetStats(0)
            h_frame.GetYaxis().SetBinLabel(2, 'A + B')
            h_frame.GetYaxis().SetBinLabel(3, 'A side')
            h_frame.GetYaxis().SetBinLabel(1, 'B side')
            h_frame.GetYaxis().SetLabelSize(0.125)
            h_frame.GetYaxis().SetTickLength(0)
            h_frame.GetXaxis().SetNdivisions(h_a_cmp.GetXaxis().GetNdivisions())
            h_frame.GetXaxis().SetTitleSize(0.144)
            h_frame.GetXaxis().SetLabelSize(0.126)
            h_frame.GetXaxis().SetTitleOffset(1.10)
            h_frame.Draw()
            keep_objs.append(h_frame)

            # reorder to up -> down A side, A+B, B side for bottom pad
            re_bin_styles = [bin_styles[2], bin_styles[0], bin_styles[1]]
            for row, (src_key, _, color, _) in enumerate(re_bin_styles):
                edges = edges_by_source[src_key]
                y_lo, y_hi = row + 0.16, row + 0.84
                for idx, (low, high) in enumerate(zip(edges[:-1], edges[1:])):
                    box = ROOT.TBox(low, y_lo, high, y_hi)
                    box.SetFillStyle(1001)
                    box.SetFillColorAlpha(color, 0.28 if idx % 2 == 0 else 0.55)
                    box.SetLineColor(color)
                    box.SetLineWidth(cmp_line_width)
                    box.Draw('l')
                    keep_objs.append(box)
            p_bot.RedrawAxis()

            c_cmp.Update()
            c_cmp.SaveAs(str(out_path / 'mean_pt_bins_compare.png'))
            output.cd()
            c_cmp.Write()
            c_cmp.Close()

            # 3. Write histograms with default auto-scaled maxima
            output.cd()
            h_sym.SetMaximum()
            h_axb.Write()
            h_a.Write()
            h_b.Write()
            h_sym.Write()
            hCdfA.Write()
            hCdfB.Write()
            hCdfSum.Write()
        os.replace(tmp_path, out_root_path)
    except BaseException:
        tmp_path.unlink(missing_ok=True)
        raise

    # === Log the output ==========================================================================
    logger.info('Computed %d mean-pT bins for %s (q=%s): %s -> %s (%s)',
                nbins, [s[0] for s in source_specs], quantile_levels, out_root_path, out_config_path, elapsed())
    return out_config_path


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config')
    parser.add_argument('-w', '--workers', type=int, default=1, help='Number of loading worker threads')
    parser.add_argument('-o', '--outdir', type=str, default=None, help='Optional output directory (used with --test)')
    parser.add_argument('-t', '--test', action='store_true', help='Test N mean pT bins')
    args = parser.parse_args()
    if not args.test:
        make_mean_pt_bins(args.config, workers=args.workers)
    else:
        if args.outdir is None:
            raise ValueError('Testing mean-pT binning requires --outdir to be specified')
        config = open_yaml(args.config)
        mpb_cfg = parser_mean_pt_bins(config)

        for test_nbins in range(5, 21):
            config['projections']['proj_data_bulk']['meanPtBins'] = {**mpb_cfg, 'nbins': test_nbins}
            test_outdir = Path(args.outdir) / 'mean_pt_bins' / 'test_nbins' / f'{test_nbins}'
            logger.info('Testing mean-pT binning with %d bins (all sources)', test_nbins)
            make_mean_pt_bins(config, workers=args.workers, outdir=test_outdir)