#!/usr/bin/env python3
"""
mass_fit.py — Fit invariant-mass distributions with flarefly's F2MassFitter.

Two layers (mirrors pt_fraction.py / efficiencies.py):

  fitter_master(config, projection, *, model='regular', prefit_sigma=False)
      # master: regular (once) | charm_bulk (loop side x mean-pT)
  run_fit(output_file, projection, ptbins, mass_paths, parameters, selection_label='')
      # second layer: one selection, fit every pT bin -> one ROOT + PDFs

The binned fit core lives in ``utils_mass_fit.fitter_core_histo`` (flarefly, no
wrapper).  The master only resolves the layout and loops:

  regular     pt_XX_YY/hMassData                      (one call)
  charm_bulk  pt_XX_YY/<side>/<mean_label>/hMassData  (one call per side x range)

Sigma handling (see resolve_sigma):

  --prefit-sigma       fit cutset 00 with free widths, write sigma_00.root.
  SigmaSource: file    read widths from the sigma reference (cutset 0); FixSigma
                       decides fixed/free.
  SigmaSource: config  use the Sigma values listed in fitConfig; FixSigma decides fixed/free.

Usage:
    CUDA_VISIBLE_DEVICES=-1 python3 mass_fit.py flow_config.yml proj_file.root
    python3 mass_fit.py flow_config.yml proj_file.root --model charm_bulk
    python3 mass_fit.py flow_config.yml proj_00.root --prefit-sigma
"""
import argparse
import os

os.environ.setdefault('ZFIT_DISABLE_TF_WARNINGS', '1')
os.environ.setdefault('CUDA_VISIBLE_DEVICES', '-1')
os.environ.setdefault('TF_NUM_INTRAOP_THREADS', '1')
os.environ.setdefault('TF_NUM_INTEROP_THREADS', '1')

from pathlib import Path

import numpy as np
import ROOT
import matplotlib
matplotlib.use('Agg')
from matplotlib.backends.backend_pdf import PdfPages

from utils_common import bin_label, run_directory, open_yaml
from utils_label import PARTICLE_MASSES, charm_bulk_label, SIDES
from utils_mass_fit import fitter_core_histo
from utils_mass_plot import write_fit_plots

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)

#000 ── Constants & helpers ─────────────────────────────────────────────


def get_pt_dependent_param(param, n_pt_bins, pair=False):
    """Expand a scalar or list into one entry per pT bin (repeat the last entry).

    ``pair=True`` treats a flat ``[low, high]`` list as one range shared by every
    pT bin, instead of two separate values.
    """
    if pair and isinstance(param, list) and len(param) == 2 and not isinstance(param[0], (list, tuple)):
        return [list(param)] * n_pt_bins
    if isinstance(param, list):
        return [param[min(index, len(param) - 1)] for index in range(n_pt_bins)]
    return [param] * n_pt_bins


#100 ── Fit configuration & sigma ───────────────────────────────────────
def load_sigma_reference(reference, pt_edges):
    """Read hSigma bin contents from a reference raw-yields ROOT file."""
    if not Path(reference).is_file():
        raise FileNotFoundError(
            f"Missing sigma file {reference}. Supply SigmaFile or run cutset 00 with --prefit-sigma."
        )
    source = ROOT.TFile.Open(str(reference))
    if not source or source.IsZombie():
        raise OSError(f"Cannot open ROOT file: {reference}")
    try:
        distribution = source.Get('hSigma')
        if not distribution:
            raise KeyError(f'hSigma missing in {reference}')
        edges = [distribution.GetBinLowEdge(index) for index in range(1, distribution.GetNbinsX() + 2)]
        if len(edges) != len(pt_edges) or not np.allclose(edges, pt_edges, rtol=0, atol=1e-7):
            raise ValueError(f'hSigma pT bins {edges} do not match {pt_edges} in {reference}')
        widths = [distribution.GetBinContent(index) for index in range(1, len(edges))]
    finally:
        source.Close()
    if not all(np.isfinite(width) and width >= 0 for width in widths):
        raise ValueError(f'Invalid hSigma in {reference}')
    return widths


def resolve_sigma_file(settings, run, default, **template):
    """Resolve the sigma reference path for ``SigmaSource: file``.

    Uses ``SigmaFile`` (a template formatted with ``template``, e.g. side/mean_label
    for charm-bulk) when given, otherwise the layout-specific ``default``.
    """
    if settings.get('SigmaFile'):
        return run / settings['SigmaFile'].format(**template)
    return default


def resolve_sigma(settings, pt_edges, *, prefit_sigma, sigma_file=None):
    """Return ``(widths, fix_sigma)``.

    The width source and whether it is fixed are two orthogonal choices:

    * ``prefit_sigma``       — config ``Sigma`` as initial values, always floated.
    * ``SigmaSource: file``  — widths from ``sigma_file``, fixed/free per ``FixSigma``.
    * ``SigmaSource: config``— config ``Sigma`` values, fixed/free per ``FixSigma``.

    ``sigma_file`` is resolved by the caller via ``resolve_sigma_file``.
    """
    source = settings.get('SigmaSource', 'config')
    if source not in ('config', 'file'):
        raise ValueError(f'Unknown SigmaSource: {source}')

    if prefit_sigma:
        return settings.get('Sigma', 0.02), False

    fix_sigma = settings.get('FixSigma', False)
    if source == 'file':
        if sigma_file is None:
            raise ValueError('SigmaSource=file requires SigmaFile or a sigma reference file')
        return load_sigma_reference(sigma_file, pt_edges), fix_sigma

    return settings.get('Sigma', 0.02), fix_sigma


def build_parameters(settings, pt_edges, particle='Dzero', *, sigmas=None, fix_sigma=None):
    """Build one parameter dict per pT bin from the ``fitConfig`` settings.

    Each dict carries the fit-function configuration for one pT bin:
    ``particle, signal, background, mass_limits, rebin, mean, sigma, fix_sigma,
    compute_sweights``.
    """
    n_pt_bins = len(pt_edges) - 1
    if sigmas is None:
        sigmas = settings.get('Sigma', 0.02)
    if fix_sigma is None:
        fix_sigma = settings.get('FixSigma', False)
    compute_sweights = settings.get('ComputeSWeights', False)

    mass_ranges = get_pt_dependent_param(settings.get('MassFitRanges', [1.72, 2.02]), n_pt_bins, pair=True)
    rebins = get_pt_dependent_param(settings.get('Rebin', 1), n_pt_bins)
    signals = get_pt_dependent_param(settings.get('SgnFunc', 'kGaus'), n_pt_bins)
    backgrounds = get_pt_dependent_param(settings.get('BkgFunc', 'kExpo'), n_pt_bins)
    sigmas = get_pt_dependent_param(sigmas, n_pt_bins)
    fix_sigmas = get_pt_dependent_param(fix_sigma, n_pt_bins)
    if 'Mean' in settings:
        means = get_pt_dependent_param(settings['Mean'], n_pt_bins)
    else:
        default_mean = PARTICLE_MASSES.get(particle)
        means = [default_mean if default_mean is not None else sum(rng) / 2 for rng in mass_ranges]

    # TODO(correlated bkg): resolve the reflection / second-peak / template
    # configuration here and carry it in each parameter dict, so fitter_core_histo
    # can assemble the extra PDFs from the parameters alone.
    return [{
        'particle': particle,
        'signal': signals[index],
        'background': backgrounds[index],
        'mass_limits': mass_ranges[index],
        'rebin': int(rebins[index]),
        'mean': means[index],
        'sigma': sigmas[index],
        'fix_sigma': fix_sigmas[index],
        'compute_sweights': compute_sweights,
    } for index in range(n_pt_bins)]


#200 ── Second layer: one selection ────────────────────────────────────
def run_fit(output_file, projection, ptbins, mass_paths, parameters, selection_label=''):
    """Fit every pT bin of one selection and write one result file + PDFs.

    Layout-agnostic: it only loops the given ``mass_paths`` and writes to
    ``output_file``.  The output histograms are determined by the fit core's
    ``values`` (so a future correlated-background output needs no change here).
    """
    ROOT.gROOT.SetBatch(True)

    output_file = Path(output_file)
    if len(mass_paths) != len(parameters) or len(parameters) != len(ptbins) - 1:
        raise ValueError('Supply one mass path and one parameter dict per pT bin')
    output_file.parent.mkdir(parents=True, exist_ok=True)

    infile = ROOT.TFile.Open(str(projection))
    if not infile or infile.IsZombie():
        raise OSError(f'Cannot open projection file: {projection}')

    n_pt_bins = len(ptbins) - 1
    pt_arr = np.array(ptbins, dtype='d')
    histograms = {}  # created lazily from the first fit's values

    mass_pdf = output_file.with_suffix('.pdf')
    residual_pdf = output_file.with_name(output_file.stem + '_residuals.pdf')
    mass_pages = PdfPages(str(mass_pdf))
    residual_pages = PdfPages(str(residual_pdf))

    try:
        for index, (mass_path, params) in enumerate(zip(mass_paths, parameters)):
            pt_low, pt_high = ptbins[index], ptbins[index + 1]

            mass = infile.Get(mass_path)
            if not mass:
                raise RuntimeError(f'No mass histogram at {projection}:{mass_path}')
            mass.SetDirectory(0)

            fitter, values, extras = fitter_core_histo(mass, params)  # extras reserved (future sWeights)
            if not histograms:
                histograms = {name: ROOT.TH1D(name, name, n_pt_bins, pt_arr) for name in values}
            for name, (value, error) in values.items():
                histograms[name].SetBinContent(index + 1, float(value))
                histograms[name].SetBinError(index + 1, float(error))

            # Plotting is cosmetic; a plot failure must not lose the yields.
            if fitter is not None:
                try:
                    write_fit_plots(fitter, mass_pages, residual_pages,
                                    params.get('particle', 'Dzero'),
                                    pt_low, pt_high, selection_label)
                except Exception as error:
                    print(f'Plot failed for {projection}:{mass_path}: {error}', flush=True)
    finally:
        infile.Close()
        mass_pages.close()
        residual_pages.close()

    outfile = ROOT.TFile.Open(str(output_file), 'RECREATE')
    for histogram in histograms.values():
        histogram.Write()
    outfile.Close()

    return output_file


#300 ── First layer: master ────────────────────────────────────────────
def fitter_master(config, projection, *, model='regular', prefit_sigma=False):
    """Fit one projection: regular (once) or charm_bulk (side x mean-pT loop).

    This is the only layer that knows the layout (mass-histogram paths, output
    paths, sigma reference and selection label); the fitting itself is delegated
    to ``run_fit`` -> ``fitter_core_histo``.
    """
    config = open_yaml(config)
    projection = Path(projection)
    if prefit_sigma and projection.name != 'proj_00.root':
        raise ValueError('Use proj_00.root for the cutset-00 sigma pre-fit')

    settings = config['fitConfig']
    particle = config.get('Dmeson', 'Dzero')
    run = run_directory(config)
    pt_edges = config['ptbins']

    if model == 'regular':
        if prefit_sigma:
            output_file = run / 'sigma' / 'sigma_00.root'
        else:
            output_file = run / 'raw_yields' / ('raw_yields_' + projection.name.removeprefix('proj_'))

        sigma_file = None if prefit_sigma else resolve_sigma_file(settings, run, run / 'sigma' / 'sigma_00.root')
        widths, fix_sigma = resolve_sigma(settings, pt_edges, prefit_sigma=prefit_sigma, sigma_file=sigma_file)

        mass_paths = [f'{bin_label(low, high)}/hMassData'
                      for low, high in zip(pt_edges[:-1], pt_edges[1:])]
        parameters = build_parameters(settings, pt_edges, particle, sigmas=widths, fix_sigma=fix_sigma)
        return [run_fit(output_file, projection, pt_edges, mass_paths, parameters)]

    elif model == 'charm_bulk':
        mean_edges = config['projections']['proj_data_charmbulk']['selections']['meanPtBins']
        outputs = []
        for side in SIDES:
            for low, high in zip(mean_edges[:-1], mean_edges[1:]):
                label = bin_label(low, high, 100)

                if prefit_sigma:
                    output_file = run / 'sigma' / side / label / 'sigma_00.root'
                else:
                    output_file = run / 'raw_yields' / side / label / ('raw_yields_' + projection.name.removeprefix('proj_'))

                sigma_file = (None if prefit_sigma
                              else resolve_sigma_file(settings, run, run / 'sigma' / side / label / 'sigma_00.root',
                                                      side=side, mean_label=label))
                widths, fix_sigma = resolve_sigma(settings, pt_edges, prefit_sigma=prefit_sigma, sigma_file=sigma_file)

                mass_paths = [f'{bin_label(low, high)}/{side}/{label}/hMassData'
                              for low, high in zip(pt_edges[:-1], pt_edges[1:])]
                parameters = build_parameters(settings, pt_edges, particle, sigmas=widths, fix_sigma=fix_sigma)

                outputs.append(run_fit(output_file, projection, pt_edges, mass_paths, parameters,
                                       selection_label=charm_bulk_label(side, low, high)))
        return outputs

    else:
        raise ValueError(f'Unknown mass fit model: {model}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config')
    parser.add_argument('projection')
    parser.add_argument('--model', choices=('regular', 'charm_bulk'), default='regular',
                        help='Projection layout: regular (pt_XX_YY/hMassData) or charm_bulk (side x mean-pT)')
    parser.add_argument('--prefit-sigma', action='store_true',
                        help='Fit free widths from proj_00.root and write sigma_00.root')
    args = parser.parse_args()

    fitter_master(args.config, args.projection, model=args.model, prefit_sigma=args.prefit_sigma)
