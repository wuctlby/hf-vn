"""Mean pT per side and mean-pT range: bulk (event-weighted) or D (corrected yields)."""
import argparse

import numpy as np
import ROOT

from utils_common import bin_label, histogram, open_yaml, run_directory, write_object
from utils_label import SIDES
from utils_pt_fraction import read_corrected_yields
from utils_log import elapsed, logger


#100 ── core: event-weighted mean pT ────────────────────────────────────
def event_mean_pt(counts, mean_centers, track_centers):
    """Event- and track-weighted mean pT plus counts from a (mean pT, N tracks) histogram.

        <pT>_g   = sum(counts * mean_pT) / sum(counts)                  (event-weighted)
        <pT>_trk = sum(counts * N_trk * mean_pT) / sum(counts * N_trk)  (track-weighted)
    Also returns the event count ``N_ev,g = sum(counts)`` and the total track count
    ``N_trk = sum(counts * N_trk)``.
    """
    n_events = counts.sum()                                     # N_ev,g
    if n_events <= 0 or not np.isfinite(n_events):
        raise ValueError('No events in bulk selection')
    mean = float((counts * mean_centers[:, None]).sum() / n_events)  # event-weighted
    n_tracks = float((counts * track_centers[None, :]).sum())         # total track count
    mean_trk = float((counts * track_centers[None, :] * mean_centers[:, None]).sum() / n_tracks)  # track-weighted
    return mean, n_events, n_tracks, mean_trk


#200 ── bulk model ──────────────────────────────────────────────────────
def _bulk_mean_pt(config):
    """Event-weighted mean pT of the opposite-subevent bulk, per side."""
    run = run_directory(config)
    directory = run / 'v0pT' / 'mean_pT'
    directory.mkdir(parents=True, exist_ok=True)
    edges = config['projections']['proj_data_charmbulk']['selections']['meanPtBins']
    if len(edges) < 2 or any(high <= low for low, high in zip(edges[:-1], edges[1:])):
        raise ValueError(f'Invalid meanPtBins: {edges}')
    with ROOT.TFile.Open(str(run / 'projs' / 'proj_bulk' / 'proj_bulk.root')) as source, \
            ROOT.TFile.Open(str(directory / 'mean_pT.root'), 'RECREATE') as output:
        for side in SIDES:
            means, n_events, n_tracks, mean_trks, same_means = [], [], [], [], []
            for low, high in zip(edges[:-1], edges[1:]):
                path = f'{side}/{bin_label(low, high, 100)}/hMeanPtVsNTrk'
                hist = source.Get(path)
                if not hist:
                    raise KeyError(f'{path} missing in proj_bulk.root')
                n_mean, n_trk = hist.GetNbinsX(), hist.GetNbinsY()
                counts = np.array([[hist.GetBinContent(i + 1, j + 1)
                                    for j in range(n_trk)] for i in range(n_mean)])
                mean_centers = np.array([hist.GetXaxis().GetBinCenter(i + 1)
                                         for i in range(n_mean)])
                track_centers = np.array([hist.GetYaxis().GetBinCenter(j + 1)
                                          for j in range(n_trk)])
                mean, n_ev, n_tr, mean_trk = event_mean_pt(counts, mean_centers, track_centers)
                means.append(mean)
                n_events.append(n_ev)
                n_tracks.append(n_tr)
                mean_trks.append(mean_trk)
                same_path = f'{side}/{bin_label(low, high, 100)}/hMeanPtSame'
                same = source.Get(same_path)
                if not same:
                    raise KeyError(f'{same_path} missing in proj_bulk.root')
                if not np.isclose(same.Integral(), n_ev, rtol=1e-12, atol=0):
                    raise ValueError(f'Same- and opposite-side event counts disagree in {same_path}')
                same_means.append(sum(same.GetBinContent(index) * same.GetBinCenter(index)
                                      for index in range(1, same.GetNbinsX() + 1)) / n_ev)
            write_object(output, side, histogram('hMeanPt', edges, means), 'hMeanPt')
            write_object(output, side, histogram('hNevents', edges, n_events), 'hNevents')
            write_object(output, side, histogram('hNtracks', edges, n_tracks), 'hNtracks')
            write_object(output, side, histogram('hMeanPtTrkWeighted', edges, mean_trks), 'hMeanPtTrkWeighted')
            write_object(output, side, histogram('hMeanPtSame', edges, same_means), 'hMeanPtSame')
    return directory / 'mean_pT.root'


#300 ── D model ─────────────────────────────────────────────────────────
def _d_mean_pt(config, method):
    """D-meson mean pT from the corrected yields, per side.

    method:
      yield_weights   <pT> = sum(yield_i * pT_i^center) / sum(yield_i)
      sweights        per-event sWeights (interface reserved, not implemented)
    """
    if method == 'sweights':
        raise NotImplementedError('sWeights method reserved')
    if method != 'yield_weights':
        raise ValueError(f'Unknown D mean-pT method: {method}')
    run = run_directory(config)
    directory = run / 'v0pT' / 'mean_pT'
    directory.mkdir(parents=True, exist_ok=True)
    ptBins = config['ptbins']
    edges = config['projections']['proj_data_charmbulk']['selections']['meanPtBins']
    pt_centers = np.array([(low + high) / 2 for low, high in zip(ptBins[:-1], ptBins[1:])])
    with ROOT.TFile.Open(str(directory / 'mean_pT_Hc.root'), 'RECREATE') as output:
        for side in SIDES:
            means = []
            for low, high in zip(edges[:-1], edges[1:]):
                cutvar_file = run / 'cutVar' / side / bin_label(low, high, 100) / 'cutVar.root'
                yields, _ = read_corrected_yields(cutvar_file, ptBins)
                total = yields.sum()
                if total <= 0:
                    raise ValueError('Nonpositive corrected yield normalisation')
                means.append(float((yields * pt_centers).sum() / total))
            write_object(output, side, histogram('hMeanPtHc', edges, means), 'hMeanPtHc')
    return directory / 'mean_pT_Hc.root'


#400 ── master ──────────────────────────────────────────────────────────
def calculate_mean_pt(config, model='bulk', method='yield_weights'):
    """Mean pT per side × mean-pT range.

    model:
      bulk   event-weighted mean pT of the opposite-subevent bulk (proj_bulk)
      d      D-meson mean pT from the corrected yields (cutVar)
    method (model='d' only): yield_weights | sweights (reserved)
    """
    config = open_yaml(config)
    if model == 'bulk':
        out = _bulk_mean_pt(config)
        logger.info('Computed bulk mean pT -> %s (%s)', out, elapsed())
        return out
    if model == 'd':
        out = _d_mean_pt(config, method)
        logger.info('Computed D mean pT (%s) -> %s (%s)', method, out, elapsed())
        return out
    raise ValueError(f'Unknown mean-pT model: {model}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config')
    parser.add_argument('--model', choices=('bulk', 'd'), default='bulk',
                        help='bulk (event-weighted) or d (corrected-yield-weighted)')
    parser.add_argument('--method', choices=('yield_weights', 'sweights'), default='yield_weights',
                        help='D mean-pT method (only used with --model d)')
    arguments = parser.parse_args()
    calculate_mean_pt(arguments.config, model=arguments.model, method=arguments.method)
