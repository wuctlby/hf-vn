"""Compute v0(pT): the pT-differential D-fraction vs bulk-mean-pT correlation."""
import argparse

import numpy as np
import ROOT

from utils_common import bin_label, histogram, open_yaml, run_directory, write_object
from utils_label import SIDES


#100 ── loaders ─────────────────────────────────────────────────────────
def load_mean_pt(mean_pt_file, edges):
    """Return hMeanPt and hNevents per side (K mean-pT ranges)."""
    n_ranges = len(edges) - 1
    with ROOT.TFile.Open(str(mean_pt_file)) as source:
        mean = {side: np.empty(n_ranges) for side in SIDES}
        n_events = {side: np.empty(n_ranges) for side in SIDES}
        for side in SIDES:
            h_mean = source.Get(f'{side}/hMeanPt')
            h_nev = source.Get(f'{side}/hNevents')
            if not h_mean or not h_nev:
                raise KeyError(f'{side}/hMeanPt or hNevents missing in {mean_pt_file}')
            for g in range(n_ranges):
                mean[side][g] = h_mean.GetBinContent(g + 1)
                n_events[side][g] = h_nev.GetBinContent(g + 1)
    return mean, n_events


def load_fraction(fraction_file, edges, n_pt_bins):
    """Return hFraction per side and mean-pT range: (side, K, n_pt_bins)."""
    fraction = {side: np.empty((len(edges) - 1, n_pt_bins)) for side in SIDES}
    with ROOT.TFile.Open(str(fraction_file)) as source:
        for side in SIDES:
            for g, (low, high) in enumerate(zip(edges[:-1], edges[1:])):
                h = source.Get(f'{side}/{bin_label(low, high, 100)}/hFraction')
                if not h:
                    raise KeyError(f'{side}/{bin_label(low, high, 100)}/hFraction missing in {fraction_file}')
                for i in range(n_pt_bins):
                    fraction[side][g, i] = h.GetBinContent(i + 1)
    return fraction


#200 ── core ────────────────────────────────────────────────────────────
def event_average(values, n_events):
    """<X> = sum_g (N_g / N_tot) X_g  (event-count weighted mean over ranges)."""
    total = n_events.sum()
    return float((values * n_events).sum() / total)


def bin_sigma(pt_centers, mean_pt, n_events):
    """Binned sigma_[pT] = sqrt(<[pT]_A [pT]_B> - <[pT]_A> <[pT]_B>) from the a_side grouping."""
    pt_A = pt_centers              # same-side mean pT (bin center; TODO exact projection)
    pt_B = mean_pt['a_side']       # opposite-side bulk mean pT
    n_g = n_events['a_side']
    cov = event_average(pt_A * pt_B, n_g) - event_average(pt_A, n_g) * event_average(pt_B, n_g)
    return float(np.sqrt(max(cov, 0.0)))


def global_sigma(proj_bulk_file):
    """Exact global sigma_[pT] = sqrt(<AB> - <A><B>) from the full-sample MeanPtA x MeanPtB joint."""
    with ROOT.TFile.Open(str(proj_bulk_file)) as source:
        joint = source.Get('hMeanPtAxB')
        h_a = source.Get('hMeanPtA')
        h_b = source.Get('hMeanPtB')
        if not (joint and h_a and h_b):
            raise KeyError('hMeanPtAxB / hMeanPtA / hMeanPtB missing in proj_bulk.root')
        mean_a = sum(h_a.GetBinContent(i) * h_a.GetXaxis().GetBinCenter(i)
                     for i in range(1, h_a.GetNbinsX() + 1)) / h_a.Integral()
        mean_b = sum(h_b.GetBinContent(i) * h_b.GetXaxis().GetBinCenter(i)
                     for i in range(1, h_b.GetNbinsX() + 1)) / h_b.Integral()
        mean_ab = sum(joint.GetBinContent(ix, iy)
                      * joint.GetXaxis().GetBinCenter(ix) * joint.GetYaxis().GetBinCenter(iy)
                      for ix in range(1, joint.GetNbinsX() + 1)
                      for iy in range(1, joint.GetNbinsY() + 1)) / joint.Integral()
    cov = mean_ab - mean_a * mean_b
    return float(np.sqrt(max(cov, 0.0)))


#300 ── master ──────────────────────────────────────────────────────────
def compute_v0(config):
    """Compute v0(pT) per side and the A/B average."""
    config = open_yaml(config)
    run = run_directory(config)
    method = config['pt_fraction'].get('method', 'data_driven')
    edges = config['projections']['proj_data_charmbulk']['selections']['meanPtBins']
    pt_bins = config['ptbins']
    n_pt_bins = len(pt_bins) - 1

    mean_pt, n_events = load_mean_pt(run / 'v0pT' / 'mean_pT' / 'mean_pT.root', edges)
    fraction = load_fraction(run / 'v0pT' / 'fraction' / method / 'fraction.root', edges, n_pt_bins)

    # binned sigma (same-side mean pT = bin center)
    pt_centers = np.array([(low + high) / 2 for low, high in zip(edges[:-1], edges[1:])])
    sigma = bin_sigma(pt_centers, mean_pt, n_events)
    sigma_global = global_sigma(run / 'projs' / 'proj_bulk' / 'proj_bulk.root')

    # v0 per side: <f(pT)*[pT]_opp> - <f(pT)>*<[pT]_opp>, normalized by <f(pT)>*sigma
    v0 = {}
    for side in SIDES:
        f = fraction[side]           # (K, n_pt_bins) D fraction
        m = mean_pt[side]            # opposite-side bulk mean pT
        n_g = n_events[side]
        avg_m = event_average(m, n_g)
        v0[side] = np.empty(n_pt_bins)
        for i in range(n_pt_bins):
            fi = f[:, i]
            avg_f = event_average(fi, n_g)
            num = event_average(fi * m, n_g) - avg_f * avg_m
            v0[side][i] = num / (avg_f * sigma)
    v0_avg = (v0['a_side'] + v0['b_side']) / 2.0

    # TODO(cross-check): exact global sigma (project MeanPtProduct) vs binned sigma.
    # TODO(cross-check): scan K to check binning convergence.

    directory = run / 'v0pT'
    directory.mkdir(parents=True, exist_ok=True)
    with ROOT.TFile.Open(str(directory / 'v0pT.root'), 'RECREATE') as output:
        for side in SIDES:
            write_object(output, side, histogram('hV0', pt_bins, v0[side]), 'hV0')
        write_object(output, '', histogram('hV0Avg', pt_bins, v0_avg), 'hV0Avg')
        write_object(output, '', histogram('hSigma', [0, 1], [sigma]), 'hSigma')
        write_object(output, '', histogram('hSigmaGlobal', [0, 1], [sigma_global]), 'hSigmaGlobal')
    return directory / 'v0pT.root'


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config')
    args = parser.parse_args()
    compute_v0(args.config)
