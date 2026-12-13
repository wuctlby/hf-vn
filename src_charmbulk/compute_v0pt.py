"""Compute the D-fraction correlation v0(pT) with event-weighted bulk mean pT."""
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


def bin_sigma(same, opposite, n_events):
    """Take the square root of the mean of the two binned cross-side covariances."""
    covariances = []
    for side in SIDES:
        total = n_events[side].sum()
        if not np.isfinite(total) or total <= 0:
            raise ValueError(f'Expected positive total event count for {side}, got {total}')
        weights = n_events[side] / total
        centered_same = same[side] - weights @ same[side]
        centered_opposite = opposite[side] - weights @ opposite[side]
        covariances.append(weights @ (centered_same * centered_opposite))
    average_covariance = np.mean(covariances)
    if not np.isfinite(average_covariance) or average_covariance <= 0:
        raise ValueError(f'Expected positive binned cross-side covariance, got {average_covariance}')
    return float(np.sqrt(average_covariance))


def v0_and_covariance(fractions, mean_pt, n_events, fraction_covariances, sigma):
    """Propagate each range's full pT covariance with the bulk inputs held fixed."""
    weights = n_events / n_events.sum()
    avg_fraction = weights @ fractions
    if not np.all(avg_fraction > 0):
        raise ValueError('Expected positive event-weighted fraction in each pT bin')
    avg_mean = weights @ mean_pt
    avg_fm = weights @ (fractions * mean_pt[:, None])
    denominator = avg_fraction * sigma
    values = (avg_fm - avg_fraction * avg_mean) / denominator

    centered_mean = mean_pt - avg_mean
    gradient = weights[:, None] * (centered_mean[:, None] - values * sigma) / denominator
    covariance = (gradient[:, :, None] * fraction_covariances * gradient[:, None, :]).sum(axis=0)
    return values, covariance


def compute_v0pt(config):
    """Compute D-meson v0(pT) and its covariance across mean-pT ranges and sides."""
    config = open_yaml(config)
    run = run_directory(config)
    pt_frac_cfg = config.get('pt_fraction') or {}
    method = pt_frac_cfg.get('method', 'data_driven')
    edges = mean_pt_bins(config)
    pt_bins = pt_frac_cfg.get('ptbins') or config['ptbins']

    def _read_hist1d(source, path, expected_edges):
        hist = get_object(source, path)
        actual = [hist.GetBinLowEdge(i) for i in range(1, hist.GetNbinsX() + 2)]
        if len(actual) != len(expected_edges) or not np.allclose(actual, expected_edges, rtol=0, atol=1e-12):
            raise ValueError(f'Unexpected bin edges for {path}: {actual}, expected {expected_edges}')
        return np.array([hist.GetBinContent(i) for i in range(1, len(expected_edges))])

    # 1. Load bulk mean pT & compute binned and global sigma([pT])
    same, opposite, counts = {}, {}, {}
    with open_root(run / 'v0pT' / 'mean_pT' / 'mean_pT.root') as source:
        for side in SIDES:
            same[side] = _read_hist1d(source, f'{side}/hMeanPtSame', edges)
            opposite[side] = _read_hist1d(source, f'{side}/hMeanPt', edges)
            counts[side] = _read_hist1d(source, f'{side}/hNevents', edges)
    sigma = bin_sigma(same, opposite, counts)

    with open_root(run / 'projs' / 'proj_bulk' / 'proj_bulk.root') as source:
        joint = get_object(source, 'hMeanPtAxB')
        x_axis, y_axis = joint.GetXaxis(), joint.GetYaxis()
        x_bins = range(1, joint.GetNbinsX() + 1)
        y_bins = range(1, joint.GetNbinsY() + 1)
        a_vals = np.array([x_axis.GetBinCenter(i) for i in x_bins])
        b_vals = np.array([y_axis.GetBinCenter(j) for j in y_bins])
        joint_counts = np.array([[joint.GetBinContent(i, j) for j in y_bins] for i in x_bins])
    joint_total = joint_counts.sum()
    if not np.isfinite(joint_total) or joint_total <= 0:
        raise ValueError(f'Expected positive joint event count in hMeanPtAxB, got {joint_total}')
    joint_weights = joint_counts / joint_total
    global_cov = float(
        a_vals @ joint_weights @ b_vals
        - (a_vals @ joint_weights.sum(axis=1)) * (joint_weights.sum(axis=0) @ b_vals)
    )
    if not np.isfinite(global_cov) or global_cov <= 0:
        raise ValueError(f'Expected positive global cross-side covariance, got {global_cov}')
    sigma_global = float(np.sqrt(global_cov))

    # 2. Load D pT fractions & per-range covariances
    fractions, covariances = {}, {}
    n_pt_bins = len(pt_bins) - 1
    with open_root(run / 'v0pT' / 'fraction' / method / 'fraction.root') as source:
        for side in SIDES:
            side_fracs, side_covs = [], []
            for low, high in zip(edges[:-1], edges[1:]):
                path = f'{side}/{bin_label(low, high, 100)}'
                side_fracs.append(_read_hist1d(source, f'{path}/hFraction', pt_bins))
                cov_hist = get_object(source, f'{path}/hFractionCovariance')
                if (cov_hist.GetNbinsX(), cov_hist.GetNbinsY()) != (n_pt_bins, n_pt_bins):
                    raise ValueError(f'Unexpected covariance dimensions in {path}: '
                                     f'{(cov_hist.GetNbinsX(), cov_hist.GetNbinsY())}, expected {(n_pt_bins, n_pt_bins)}')
                side_covs.append([
                    [cov_hist.GetBinContent(i, j) for j in range(1, n_pt_bins + 1)]
                    for i in range(1, n_pt_bins + 1)
                ])
            fractions[side] = np.array(side_fracs)
            covariances[side] = np.array(side_covs)

    # 3. Compute v0(pT) and write outputs (binned & global sigma)
    output_file = run / 'v0pT' / 'results' / 'v0pT.root'
    output_file.parent.mkdir(parents=True, exist_ok=True)
    with open_root(output_file, 'RECREATE') as output:
        for suffix, sig in (('', sigma), ('Global', sigma_global)):
            results = {}
            for side in SIDES:
                values, covariance = v0_and_covariance(
                    fractions[side], opposite[side], counts[side], covariances[side], sig,
                )
                results[side] = (values, covariance)

            # No cross-side fraction covariance is available in the upstream files.
            avg_values = sum(results[side][0] for side in SIDES) / len(SIDES)
            avg_cov = sum(results[side][1] for side in SIDES) / (len(SIDES) ** 2)
            entries = [(side, f'hV0{suffix}', *results[side]) for side in SIDES]
            entries.append(('', f'hV0Avg{suffix}', avg_values, avg_cov))
            for directory, name, vals, cov in entries:
                errs = np.sqrt(np.maximum(np.diag(cov), 0))
                write_object(output, directory, histogram(name, pt_bins, vals, errs), name)
                write_covariance(output, directory, f'{name}Covariance', cov)
            write_object(output, '', histogram(f'hSigma{suffix}', [0, 1], [sig]), f'hSigma{suffix}')

    logger.info('Computed v0(pT) -> %s (sigma=%.6f, sigma_global=%.6f) (%s)',
                output_file, sigma, sigma_global, elapsed())
    return output_file


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config')
    args = parser.parse_args()
    compute_v0pt(args.config)
