"""Compute the D-fraction correlation with event-weighted bulk mean pT."""
import argparse

import numpy as np

from utils_common import (
    bin_label,
    get_object,
    histogram,
    mean_pt_bins,
    open_root,
    open_yaml,
    run_directory,
    write_covariance,
    write_object,
)
from utils_label import SIDES
from utils_log import elapsed, logger


def binned_values(hist, edges):
    actual = [hist.GetBinLowEdge(index) for index in range(1, hist.GetNbinsX() + 2)]
    if len(edges) != len(actual) or not np.allclose(actual, edges, rtol=0, atol=1e-12):
        raise ValueError(f'Unexpected bin edges for {hist.GetName()}: {actual}, expected {edges}')
    return np.array([hist.GetBinContent(index) for index in range(1, len(edges))])


def load_mean_pt(mean_pt_file, edges):
    same = {}
    opposite = {}
    counts = {}
    with open_root(mean_pt_file) as source:
        for side in SIDES:
            same[side] = binned_values(get_object(source, f'{side}/hMeanPtSame'), edges)
            opposite[side] = binned_values(get_object(source, f'{side}/hMeanPt'), edges)
            counts[side] = binned_values(get_object(source, f'{side}/hNevents'), edges)
    return same, opposite, counts


def load_fraction(fraction_file, edges, pt_bins):
    fractions, covariances = {}, {}
    n_pt_bins = len(pt_bins) - 1
    with open_root(fraction_file) as source:
        for side in SIDES:
            values, matrices = [], []
            for low, high in zip(edges[:-1], edges[1:]):
                path = f'{side}/{bin_label(low, high, 100)}'
                values.append(binned_values(get_object(source, f'{path}/hFraction'), pt_bins))
                hist = get_object(source, f'{path}/hFractionCovariance')
                if (hist.GetNbinsX(), hist.GetNbinsY()) != (n_pt_bins, n_pt_bins):
                    raise ValueError(f'Unexpected covariance dimensions in {path}')
                matrices.append([[hist.GetBinContent(i, j) for j in range(1, n_pt_bins + 1)]
                                 for i in range(1, n_pt_bins + 1)])
            fractions[side] = np.array(values)
            covariances[side] = np.array(matrices)
    return fractions, covariances


def event_weights(n_events):
    total = n_events.sum()
    if not np.isfinite(total) or total <= 0 or np.any(n_events < 0):
        raise ValueError('Expected finite nonnegative counts and a positive event total')
    return n_events / total


def bin_sigma(same, opposite, n_events):
    """Take the square root of the mean of the two binned cross-side covariances."""
    covariance = []
    for side in SIDES:
        weights = event_weights(n_events[side])
        centered_same = same[side] - weights @ same[side]
        centered_opposite = opposite[side] - weights @ opposite[side]
        covariance.append(weights @ (centered_same * centered_opposite))
    average_covariance = np.mean(covariance)
    if not np.isfinite(average_covariance) or average_covariance <= 0:
        raise ValueError(f'Expected positive binned cross-side covariance, got {average_covariance}')
    return float(np.sqrt(average_covariance))


def global_sigma(proj_bulk_file):
    """Cross-side fluctuation from the inclusive MeanPtA x MeanPtB histogram."""
    with open_root(proj_bulk_file) as source:
        joint = get_object(source, 'hMeanPtAxB')
        x_axis, y_axis = joint.GetXaxis(), joint.GetYaxis()
        x_bins = range(1, joint.GetNbinsX() + 1)
        y_bins = range(1, joint.GetNbinsY() + 1)
        a = np.array([x_axis.GetBinCenter(index) for index in x_bins])
        b = np.array([y_axis.GetBinCenter(index) for index in y_bins])
        counts = np.array([[joint.GetBinContent(i, j) for j in y_bins] for i in x_bins])
    weights = event_weights(counts)
    covariance = a @ weights @ b - (a @ weights.sum(axis=1)) * (weights.sum(axis=0) @ b)
    return float(np.sqrt(max(covariance, 0.0)))


def v0_and_covariance(fractions, mean_pt, n_events, fraction_covariances, sigma):
    """Propagate each range's full pT covariance with the bulk inputs held fixed."""
    n_ranges, n_pt_bins = fractions.shape
    if (mean_pt.shape != (n_ranges,) or n_events.shape != (n_ranges,)
            or fraction_covariances.shape != (n_ranges, n_pt_bins, n_pt_bins)):
        raise ValueError('Inconsistent fraction, bulk or covariance dimensions')
    if not np.isfinite(sigma) or sigma <= 0:
        raise ValueError('Expected positive finite sigma')
    if not (np.isfinite(fractions).all() and np.isfinite(mean_pt).all()
            and np.isfinite(fraction_covariances).all()):
        raise ValueError('Nonfinite fraction, bulk mean or fraction covariance')
    weights = event_weights(n_events)
    avg_fraction = weights @ fractions
    if np.any(avg_fraction <= 0):
        raise ValueError('Expected positive event-weighted fraction in each pT bin')
    avg_mean = weights @ mean_pt
    avg_fm = weights @ (fractions * mean_pt[:, None])
    denominator = avg_fraction * sigma
    values = (avg_fm - avg_fraction * avg_mean) / denominator

    centered_mean = mean_pt - avg_mean
    gradient = weights[:, None] * (centered_mean[:, None] - values * sigma) / denominator
    covariance = (gradient[:, :, None] * fraction_covariances * gradient[:, None, :]).sum(axis=0)
    if not (np.isfinite(values).all() and np.isfinite(covariance).all()):
        raise ValueError('Nonfinite v0 or propagated covariance')
    return values, covariance


def write_v0(output, directory, name, pt_bins, values, covariance):
    errors = np.sqrt(np.maximum(np.diag(covariance), 0))
    write_object(output, directory, histogram(name, pt_bins, values, errors), name)
    write_covariance(output, directory, f'{name}Covariance', covariance)


def compute_v0pt(config):
    config = open_yaml(config)
    run = run_directory(config)
    method = config.get('pt_fraction', {}).get('method', 'data_driven')
    edges = mean_pt_bins(config)
    pt_bins = config['ptbins']
    same, opposite, counts = load_mean_pt(run / 'v0pT' / 'mean_pT' / 'mean_pT.root', edges)
    fractions, covariances = load_fraction(run / 'v0pT' / 'fraction' / method / 'fraction.root', edges, pt_bins)
    sigma = bin_sigma(same, opposite, counts)
    sigma_global = global_sigma(run / 'projs' / 'proj_bulk' / 'proj_bulk.root')
    results = [v0_and_covariance(fractions[side], opposite[side], counts[side], covariances[side], sigma)
               for side in SIDES]
    values_a, covariance_a = results[0]
    values_b, covariance_b = results[1]

    output_file = run / 'v0pT' / 'results' / 'v0pT.root'
    output_file.parent.mkdir(parents=True, exist_ok=True)
    with open_root(output_file, 'RECREATE') as output:
        for side, (values, covariance) in zip(SIDES, results):
            write_v0(output, side, 'hV0', pt_bins, values, covariance)
        # No cross-side fraction covariance is available in the upstream files.
        write_v0(output, '', 'hV0Avg', pt_bins, (values_a + values_b) / 2, (covariance_a + covariance_b) / 4)
        write_object(output, '', histogram('hSigma', [0, 1], [sigma]), 'hSigma')
        write_object(output, '', histogram('hSigmaGlobal', [0, 1], [sigma_global]), 'hSigmaGlobal')
    logger.info('Computed v0(pT) -> %s (sigma=%.6f, sigma_global=%.6f) (%s)',
                output_file, sigma, sigma_global, elapsed())
    return output_file


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config')
    args = parser.parse_args()
    compute_v0pt(args.config)
