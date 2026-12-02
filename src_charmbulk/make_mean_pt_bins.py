"""Build full-resolution bulk mean-pT CDFs and equal-statistics mean-pT bin edges.

Aggregates 2D Bulk/hMeanPtAxB from preprocessed bulk shards -> mean_pt_bins/cdf.root,
and derives TAxis-aligned equal-statistics edges -> mean_pt_bins/edges.yml.
"""
import argparse
import os
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
import ROOT
import yaml

from utils_common import (
    bin_label,
    get_object,
    open_root,
    open_yaml,
    run_directory,
)
from utils_log import elapsed, logger

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)
ROOT.EnableThreadSafety()
N_CPUS = os.cpu_count() or 1

def build_cdf_hist(hist, name):
    """Build a same-axis CDF histogram where bin i stores F(BinUpEdge(i))."""
    nb = hist.GetNbinsX()
    counts = np.array([hist.GetBinContent(i) for i in range(1, nb + 1)], dtype=np.float64)
    total = float(counts.sum())

    cdf = np.cumsum(counts) / total
    cdf[-1] = 1.0 # set last bin to exactly 1.0 to avoid floating-point issues

    h_cdf = hist.Clone(name)
    h_cdf.SetDirectory(0)
    h_cdf.Reset('ICES') # I: reset Integral, C: reset Contents, E: reset Errors, S: reset Statistics
    h_cdf.SetTitle(f'{name};{hist.GetXaxis().GetTitle()};CDF')
    for i in range(nb):
        h_cdf.SetBinContent(i + 1, float(cdf[i]))
        h_cdf.SetBinError(i + 1, 0.0)
    return h_cdf

def evaluate_events(hist, low, high, draw_high=True):
    """Evaluate the number of events in hist between [low, high] and plot boundaries."""
    bin_low = hist.FindFixBin(low + 1e-9)
    bin_high = hist.FindFixBin(high - 1e-9)
    events = hist.Integral(bin_low, bin_high)

    color = ROOT.kRed - 4
    funcs = hist.GetListOfFunctions()

    shade = ROOT.TGraph()
    shade.SetPoint(0, low, 0)
    for b in range(bin_low, bin_high + 1):
        x1 = max(low, hist.GetBinLowEdge(b))
        x2 = min(high, hist.GetBinLowEdge(b) + hist.GetBinWidth(b))
        y = hist.GetBinContent(b)
        shade.SetPoint(shade.GetN(), x1, y)
        shade.SetPoint(shade.GetN(), x2, y)
    shade.SetPoint(shade.GetN(), high, 0)
    shade.SetPoint(shade.GetN(), low, 0)
    shade.SetFillStyle(3004)
    shade.SetFillColorAlpha(color, 0.2)
    shade.SetLineWidth(0)
    ROOT.SetOwnership(shade, False)
    funcs.Add(shade, "F")

    edges_to_draw = [(low, bin_low)]
    if draw_high:
        edges_to_draw.append((high, bin_high))

    for x, b in edges_to_draw:
        y = hist.GetBinContent(b)

        line = ROOT.TLine(x, 0, x, y)
        line.SetLineColor(color)
        line.SetLineStyle(7)
        line.SetLineWidth(2)

        # text = ROOT.TLatex(x, y * 1.01, f"{x:g}")
        # text.SetTextFont(42)
        # text.SetTextSize(0.032)
        # text.SetTextColor(color)
        # text.SetTextAlign(21)

        ROOT.SetOwnership(line, False)
        # ROOT.SetOwnership(text, False)
        funcs.Add(line)
        # funcs.Add(text)

    return events

def make_mean_pt_bins(config, workers=1):
    """Aggregate preprocessed Bulk/hMeanPtAxB -> cdf.root and derive TAxis-aligned edges -> edges.yml."""
    config = open_yaml(config)
    bulk_cfg = (config.get('projections') or {}).get('proj_data_bulk') or {}
    if not bulk_cfg.get('preprocessed', False):
        raise ValueError(
            'Only preprocessed Bulk data is supported for mean-pT binning; set projections.proj_data_bulk.preprocessed: true in config'
        )

    pt_bins_config = bulk_cfg.get('meanPtBins')
    if pt_bins_config is None:
        raise ValueError(
            'Missing projections.proj_data_bulk.meanPtBins in config; '
            'must be an int >= 2 or a dict with nbins, quantile_levels, and source'
        )
    if isinstance(pt_bins_config, int):
        if pt_bins_config < 2:
            raise ValueError('meanPtBins must be an int >= 2')
        nbins = pt_bins_config
        quantile_levels = [0.0, 1.0]
        source = 'sym'
    elif isinstance(pt_bins_config, dict):
        nbins = pt_bins_config.get('nbins')
        quantile_levels = pt_bins_config.get('quantile_levels', [0.0, 1.0])
        source = pt_bins_config.get('source', 'sym')

    run = run_directory(config)
    out_path = run / 'mean_pt_bins'
    out_path.mkdir(parents=True, exist_ok=True)

    # === Build the CDF from 2D Bulk/hMeanPtAxB ==============================
    workers = max(workers, N_CPUS // 2 + N_CPUS // 4)
    bulk_dir = run / 'preprocess' / 'bulk' / 'DATA'
    files = sorted(
        p for p in bulk_dir.glob('AnalysisResults_bulk*.root')
        if not p.name.endswith('.partial.root')
    )
    h_axb = None
    def _load_file(path):
        with ROOT.TFile.Open(str(path), 'READ') as f:
            h = f.Get('Bulk/hMeanPtAxB')
            h.SetDirectory(0)
            return h
    h_axb = _load_file(files[0])
    with ThreadPoolExecutor(max_workers=workers) as executor:
        futures = {executor.submit(_load_file, f): f for f in files[1:]}
        for future in as_completed(futures):
            path = futures[future]
            try:
                h = future.result()
                h_axb.Add(h)
            except Exception as e:
                logger.error('Error processing file %s: %s', path, e)
                raise
            finally:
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

    # === Derive equal-statistics edges from the CDF ==========================
    if source == 'sym':
        h_src = h_sym
        src_name = 'hMeanPtSym'
        cdf = hCdfSum
    elif source == 'a_side':
        h_src = h_a
        src_name = 'hMeanPtA'
        cdf = hCdfA
    elif source == 'b_side':
        h_src = h_b
        src_name = 'hMeanPtB'
        cdf = hCdfB
    else:
        raise ValueError(f'Invalid meanPtBins.source: {source}; must be one of sym, a_side, b_side')

    src_edges = [h_src.GetBinLowEdge(i) for i in range(1, h_src.GetNbinsX() + 2)] # include upper edge of last bin
    src_counts = np.array([h_src.GetBinContent(i) for i in range(1, h_src.GetNbinsX() + 1)], dtype=np.float64)
    src_nonzero = np.flatnonzero(src_counts > 0) # find the indices of bins with non-zero counts
    cdf_vals = np.array([0.0] + [cdf.GetBinContent(i) for i in range(1, h_src.GetNbinsX() + 1)], dtype=np.float64)
    ql_low, ql_high = quantile_levels
    quantile_ranges = np.linspace(ql_low, ql_high, nbins + 1) # target quantile_levels with nbins+1 edges

    quantile_src_edges = [] # store the edges corresponding to the target quantile_levels
    for idx, q in enumerate(quantile_ranges):
        if idx == 0 and ql_low == 0.0:
            edge = src_edges[int(src_nonzero[0])] # first non-zero bin edge
        elif idx == nbins and ql_high == 1.0:
            edge = src_edges[int(src_nonzero[-1]) + 1] # upper edge of last non-zero bin, right edge of only the last bin
        else:
            edge = src_edges[int(np.argmin(np.abs(cdf_vals - q)))] # find the bin edge closest to the target quantile
        quantile_src_edges.append(edge)

    a_total = float(h_a.Integral(1, h_a.GetNbinsX()))
    b_total = float(h_b.Integral(1, h_b.GetNbinsX()))
    bin_stats = [] # statistics for each bin
    for idx, (low, high) in enumerate(zip(quantile_src_edges[:-1], quantile_src_edges[1:])):
        is_last = idx == len(quantile_src_edges) - 2
        a_events = evaluate_events(h_a, low, high, draw_high=is_last)
        b_events = evaluate_events(h_b, low, high, draw_high=is_last)
        _ = evaluate_events(h_sym, low, high, draw_high=is_last) # also draw lines on the sym histogram
        a_frac = round(a_events / a_total, 6) if a_total > 0 else 0.0
        b_frac = round(b_events / b_total, 6) if b_total > 0 else 0.0
        if a_events <= 0 or b_events <= 0:
            logger.warning('Empty side in mean-pT bin %d [%.6g, %.6g): A=%.0f, B=%.0f',
                           idx, low, high, a_events, b_events)
        bin_stats.append({
            'range': [low, high],
            'a_events': int(round(a_events)),
            'a_frac': a_frac,
            'b_events': int(round(b_events)),
            'b_frac': b_frac,
        })

        logger.info('  bin %d [%.6g, %.6g): A=%d (%.2f%%), B=%d (%.2f%%)',
                    idx, low, high, int(round(a_events)), 100.0 * a_frac,
                    int(round(b_events)), 100.0 * b_frac)

    header_comment = (
        f"# Mean-pT binning derived from {src_name}\n"
        f"# Bins: {nbins} equal-statistics bins | Quantiles: {quantile_levels}\n\n"
    )

    payload = {
        "source_histogram": str(src_name),
        "nbins": int(nbins),
        "quantile_levels": [float(q) for q in quantile_levels],
        "edges": [float(x) for x in quantile_src_edges],
        "bins": [
            {
                "index": idx,
                "range": [float(item["range"][0]), float(item["range"][1])],
                "a": {
                    "events": int(item["a_events"]),
                    "fraction": round(float(item["a_frac"]), 6),
                },
                "b": {
                    "events": int(item["b_events"]),
                    "fraction": round(float(item["b_frac"]), 6),
                },
            }
            for idx, item in enumerate(bin_stats)
        ],
    }

    out_root_path = out_path / 'cdf.root'
    tmp_path = out_root_path.with_name(f'.{out_root_path.stem}.tmp_{os.getpid()}.root') # in case of concurrent runs, avoid clobbering the final file
    try:
        with ROOT.TFile.Open(str(tmp_path), 'RECREATE') as output:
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

    # Write the edges YAML file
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

    logger.info('Computed %d mean-pT bins (%s, q=%s): %s -> %s (%s)',
                nbins, src_name, quantile_levels, out_root_path, out_config_path, elapsed())
    return out_config_path

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config')
    parser.add_argument('-w', '--workers', type=int, default=1, help='Number of loading worker threads')
    args = parser.parse_args()
    make_mean_pt_bins(args.config, workers=args.workers)