#!/usr/bin/env python3
"""
pt_fraction.py — Corrected yields and their pT-shape fractions (v0pT).

Two layers:

  pt_fraction(config, model=...)     # master: regular (once) | charm_bulk (loop)
  run_fraction(output, directory, ...)      # second layer: one range, read -> compute -> save

``fraction`` reads one mean-pT range's corrected yields, computes its pT-shape
fraction by ``method`` (data_driven / tsallis / power_law), and writes all outputs.
The master only resolves the layout and loops:

  regular    cutVar/cutVar.root                     (one call)
  charm_bulk cutVar/<side>/<mean_label>/cutVar.root  (one call per range)

The spectrum model (method) is fitted with ROOT's TF1/Minuit; the parameter -> yield
Jacobian is built by central difference of the binned-average yield; the fraction is
the binned-average model yield (integral / bin width) normalised over pT.

Output: v0pT/fraction/<method>/fraction.root
"""
import argparse

import numpy as np
import ROOT

from utils_common import (bin_label, histogram, mean_pt_bins, open_yaml, run_directory,
                          write_covariance, write_object)
from utils_label import PARTICLE_MASSES, SIDES
from utils_pt_fraction import YIELD_HISTS, draw_fraction_canvas, read_corrected_yields
from utils_log import elapsed, logger

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)

SKIP_FIRST_BINS = 1       # first pT bin excluded from the spectrum fit


# ── spectrum models (ROOT TF1) ─────────────────────────────────────────
def binned_average(tf1, edges):
    """Binned-average model yield per pT bin = ∫f dpT / bin width"""
    return np.array([tf1.Integral(low, high) / (high - low)
                     for low, high in zip(edges[:-1], edges[1:])])


def compute_jacobian(tf1, pTBins):
    """
    Calculates the Jacobian matrix of the binned average yield w.r.t. function parameters.
    Evaluated using the central difference method.

    Args:
        tf1: Parameterized function (e.g., ROOT.TF1) representing the yield.
        pTBins: Array or list of pT bin edges.

    Returns:
        array: A 2D array (shape: [N_bins, M_params]) representing the Jacobian matrix.

    The structure of the returned matrix is as follows:
    ```
    [
        [∂y(bin_1)/∂p_1, ∂y(bin_1)/∂p_2, ..., ∂y(bin_1)/∂p_M],
        [∂y(bin_2)/∂p_1, ∂y(bin_2)/∂p_2, ..., ∂y(bin_2)/∂p_M],
        ...
        [∂y(bin_N)/∂p_1, ∂y(bin_N)/∂p_2, ..., ∂y(bin_N)/∂p_M]
    ]
    ```

    Column j = derivative of every bin w.r.t. parameter j; this Jacobian maps the
    fitted-parameter covariance to the bin-yield covariance as ``J_param · C_param · J_paramᵀ``.
    """
    count = tf1.GetNpar()
    base = [tf1.GetParameter(index) for index in range(count)]
    jacobian = np.zeros((len(pTBins) - 1, count))
    for index, value in enumerate(base):
        step = max(abs(value) * 1e-5, 1e-7)
        tf1.SetParameter(index, value + step)
        plus = binned_average(tf1, pTBins)
        tf1.SetParameter(index, value - step)
        minus = binned_average(tf1, pTBins)
        tf1.SetParameter(index, value)   # restore the fitted value
        jacobian[:, index] = (plus - minus) / (2 * step)
    return jacobian

def model_formula(method, mass):
    """ROOT TF1 formula for the pT-differential yield density"""
    if method == 'tsallis':
        # Tsallis-Pareto distribution (often used in ALICE for heavy-flavor spectra).
        # Parameters:
        #   [0] = Integrated yield (dN/dy)
        #   [1] = Temperature parameter (T)
        #   [2] = Exponent (n)
        # The complex prefactor ensures the integral over pT yields exactly [0].
        return ("[0]*x*(([2]-1)*([2]-2)/([2]*[1]*([2]*[1]+{m}*([2]-2))))"
                "*(1+(sqrt(x*x+{m}*{m})-{m})/([2]*[1]))^(-[2])").format(m=mass)

    if method == 'power_law':
        # Standard Hagedorn-style power law distribution.
        # Parameters:
        #   [0] = Normalization amplitude (A)
        #   [1] = Scale parameter (p0)
        #   [2] = Exponent (n)
        return "[0]*x*(1+x/[1])^(-[2])"

    raise ValueError(f'Unknown spectrum model: {method}')

def fit_spectrum(yields, errors, pTBins, method, Dmeson):
    """Model pT spectrum

    Supported method:
    ---
    - tsallis
    - data-driven (raw data)

    Returns ``(modelled_yields, yield_covariance, fit)``; ``modelled_yields`` is the
    binned-average yield, ``yield_covariance`` = ``J_param · C_param · J_paramᵀ``, and
    ``fit`` is ``(parameters, parameter_errors)`` (None for data_driven).
    """
    if method == 'data_driven':
        return yields, np.diag(errors ** 2), None
    if len(yields) - SKIP_FIRST_BINS <= 3:
        raise ValueError('Spectrum model requires more than three valid fit bins')

    # define fit cuntion
    if method == 'tsallis':
        initial = [max(yields.sum(), 1.), .25, 6.]
        limits = ([0., .001, 2.01], [1e9, 1., 50.])
    elif method == 'power_law':
        initial = [max(yields.sum(), 1.), 1., 5.]
        limits = ([0., .01, .1], [1e9, 10., 50.])
    else:
        raise NotImplementedError(f'Unknown fraction method: {method}')

    # fit
    hist = histogram('hFit', pTBins, yields, errors)
    tf1 = ROOT.TF1('tf1_' + method, model_formula(method, PARTICLE_MASSES[Dmeson]), pTBins[0], pTBins[-1])
    tf1.SetParameters(*initial)
    for index, (low, high) in enumerate(zip(limits[0], limits[1])):
        tf1.SetParLimits(index, low, high)
    result = hist.Fit(tf1, "S I Q", "", pTBins[SKIP_FIRST_BINS], pTBins[-1])
    if not result or result.Status() != 0:
        raise ValueError('Spectrum fit did not converge')

    # record fit parameters
    nPars = tf1.GetNpar()
    parameters = np.array([tf1.GetParameter(index) for index in range(nPars)])
    covariance_matrix = result.GetCovarianceMatrix()
    parameter_covariance = np.array([[covariance_matrix[i][j] for j in range(nPars)] for i in range(nPars)])
    if not np.isfinite(parameter_covariance).all():
        raise ValueError('Invalid model fit covariance')

    modelled = binned_average(tf1, pTBins)
    jacobian = compute_jacobian(tf1, pTBins) # TODO: return to MC sampling?
    # average yield of each bin, covariance between each bin, values and error of fit parameters
    return modelled, jacobian @ parameter_covariance @ jacobian.T, (parameters, np.sqrt(np.diag(parameter_covariance)))


# ── second layer: one range, read -> compute -> save ────────────────────
def run_fraction(output, directory, cutvar_file, ptBins, method, Dmeson, selection, source='prompt'):
    """Read one range's corrected yields, compute its pT-shape fraction, and save.

    ``method`` selects how the yield is turned into the fraction: ``data_driven``
    uses the corrected yield directly, ``tsallis`` / ``power_law`` use a ROOT-fitted
    binned-average model.  Everything is written under ``directory``.
    """
    # read corrected yield (default: prompt)
    hist_name = YIELD_HISTS[source]
    yields, yield_errs = read_corrected_yields(cutvar_file, ptBins, source=source)
    write_object(output, directory, histogram(hist_name, ptBins, yields, yield_errs), hist_name)

    # compute the pT-shape fraction by method
    modelled_yields, yield_covariance, fit = fit_spectrum(yields, yield_errs, ptBins, method, Dmeson)
    nPtBins = len(modelled_yields)
    total = modelled_yields.sum()
    if total <= 0:
        raise ValueError('Nonpositive yield normalisation')
    fractions = modelled_yields / total
    jacobian = np.zeros((nPtBins, nPtBins))
    for i in range(nPtBins):
        jacobian[i, :] = -modelled_yields[i] / total ** 2    # df_i/dY_j (j != i)
        jacobian[i, i] += 1.0 / total                        # + df_i/dY_i
    fraction_covariance = jacobian @ yield_covariance @ jacobian.T

    # save yields, fractions, covariances, canvas, and fit parameters
    modelled_errors = np.sqrt(np.maximum(np.diag(yield_covariance), 0))
    fraction_errors = np.sqrt(np.maximum(np.diag(fraction_covariance), 0))
    yield_hist = histogram('hYield', ptBins, modelled_yields, modelled_errors)
    fraction_hist = histogram('hFraction', ptBins, fractions, fraction_errors)
    yield_hist.SetTitle(f'yield ({method});#it{{p}}_{{T}} (GeV/#it{{c}});yield')
    fraction_hist.SetTitle(f'fraction ({method});#it{{p}}_{{T}} (GeV/#it{{c}});fraction')
    write_object(output, directory, yield_hist, 'hYield')
    write_object(output, directory, fraction_hist, 'hFraction')
    write_covariance(output, directory, 'hYieldCovariance', yield_covariance)
    write_covariance(output, directory, 'hFractionCovariance', fraction_covariance)
    write_object(output, directory, draw_fraction_canvas(yield_hist, fraction_hist, method, selection), 'cFraction')
    if fit:
        parameters, parameter_errors = fit
        write_object(output, directory, histogram('hParameters', [0, 1, 2, 3], parameters, parameter_errors), 'hParameters')


# ── first layer: master ─────────────────────────────────────────────────
def pt_fraction(config, model='charm_bulk'):
    """Compute corrected yields and pT-shape fractions for a regular or charm_bulk layout."""
    config = open_yaml(config)
    run = run_directory(config)
    pt_frac_cfg = config.get('pt_fraction') or {}
    method = pt_frac_cfg.get('method', 'data_driven')
    source = pt_frac_cfg.get('source', 'prompt')
    ptBins = pt_frac_cfg.get('ptbins') or config['ptbins']
    Dmeson = config['Dmeson']
    output_directory = run / 'v0pT' / 'fraction' / method
    output_directory.mkdir(parents=True, exist_ok=True)

    with ROOT.TFile.Open(str(output_directory / 'fraction.root'), 'RECREATE') as output:
        if model == 'regular':
            run_fraction(output, '', run / 'cutVar' / 'cutVar.root', ptBins, method, Dmeson, 'regular', source=source)
        elif model == 'charm_bulk':
            mean_edges = mean_pt_bins(config)
            for side in SIDES:
                for low, high in zip(mean_edges[:-1], mean_edges[1:]):
                    label = bin_label(low, high, 100)
                    run_fraction(output, f'{side}/{label}', run / 'cutVar' / side / label / 'cutVar.root',
                             ptBins, method, Dmeson, f'{side} {label}', source=source)
        else:
            raise ValueError(f'Unknown yield fraction model: {model}')
    out = output_directory / 'fraction.root'
    logger.info('Computed pT fractions (%s, %s) -> %s (%s)', model, method, out, elapsed())
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config')
    parser.add_argument('--model', choices=('regular', 'charm_bulk'), default='charm_bulk',
                        help='Input layout: regular (flat cutVar/cutVar.root) or charm_bulk (side x mean-pT)')
    args = parser.parse_args()
    pt_fraction(args.config, model=args.model)
