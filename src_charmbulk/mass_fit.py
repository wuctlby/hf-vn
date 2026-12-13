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
  charm_bulk  pt_XX_YY/<side>/<mean_label>/hMassData  (one call per side x range;
              prefit uses side-inclusive pt_XX_YY/<side>/hMassData)

Sigma handling (see resolve_sigma):

  --prefit-sigma       fit cutset 00 with free widths, write sigma_00.root
                       (sigma/<side>/sigma_00.root for charm_bulk).
  SigmaSource: file    read widths from the sigma reference (cutset 0); FixSigma
                       decides fixed/free.
  SigmaSource: config  use the Sigma values listed in fitConfig; FixSigma decides fixed/free.

Usage:
    CUDA_VISIBLE_DEVICES=-1 python3 mass_fit.py flow_config.yml proj_file.root
    python3 mass_fit.py flow_config.yml proj_file.root --model charm_bulk
    python3 mass_fit.py flow_config.yml proj_00.root --prefit-sigma
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import gc
import multiprocessing as mp
import os
import sys

os.environ['ZFIT_DISABLE_TF_WARNINGS'] = '1'
os.environ['CUDA_VISIBLE_DEVICES'] = '-1'   # RTX 5070 (CC 12.0) unsupported by this TF build
os.environ['TF_NUM_INTRAOP_THREADS'] = '1'
os.environ['TF_NUM_INTEROP_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'

from alive_progress import alive_bar
from pathlib import Path

import numpy as np
import ROOT
# Initialize ROOT/Cling (and its libzstd) before TensorFlow loads its bundled ZSTD symbols
ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)
import tensorflow as tf
try:
    tf.config.threading.set_intra_op_parallelism_threads(1)
    tf.config.threading.set_inter_op_parallelism_threads(1)
except RuntimeError:
    pass
import matplotlib
matplotlib.use('Agg')
from matplotlib.backends.backend_pdf import PdfPages

from utils_common import bin_label, mean_pt_bins, run_directory, open_yaml
from utils_label import PARTICLE_MASSES, SIDE_LABELS, charm_bulk_label, SIDES
from utils_log import elapsed, logger
from utils_mass_fit import fitter_core_histo
from utils_plot import write_fit_plots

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
def _read_reference_hist(reference, hist_name, pt_edges, *, required=True):
    """Read a pT-binned reference histogram (e.g. hSigma, hMean) from a ROOT file."""
    if not Path(reference).is_file():
        raise FileNotFoundError(
            f"Missing sigma file {reference}. Supply SigmaFile or run cutset 00 with --prefit-sigma."
        )
    source = ROOT.TFile.Open(str(reference))
    if not source or source.IsZombie():
        raise OSError(f"Cannot open ROOT file: {reference}")
    try:
        distribution = source.Get(hist_name)
        if not distribution:
            if required:
                raise KeyError(f'{hist_name} missing in {reference}')
            return None
        edges = [distribution.GetBinLowEdge(index) for index in range(1, distribution.GetNbinsX() + 2)]
        if len(edges) != len(pt_edges) or not np.allclose(edges, pt_edges, rtol=0, atol=1e-7):
            raise ValueError(f'{hist_name} pT bins {edges} do not match {pt_edges} in {reference}')
        values = [distribution.GetBinContent(index) for index in range(1, len(edges))]
    finally:
        source.Close()
    if required and not all(np.isfinite(val) and val >= 0 for val in values):
        raise ValueError(f'Invalid {hist_name} in {reference}')
    return values


def load_sigma_reference(reference, pt_edges):
    """Read hSigma bin contents from a reference raw-yields ROOT file."""
    return _read_reference_hist(reference, 'hSigma', pt_edges, required=True)


def load_mean_reference(reference, pt_edges):
    """Read optional hMean bin contents from a sigma reference file for warm-start."""
    return _read_reference_hist(reference, 'hMean', pt_edges, required=False)


def resolve_sigma_file(settings, run, default, **template):
    """Resolve the sigma reference path for ``SigmaSource: file``.

    Uses ``SigmaFile`` (a template formatted with ``template``, e.g. ``side``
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


def build_parameters(settings, pt_edges, particle='Dzero', *, sigmas=None, fix_sigma=None, means=None):
    """Build one parameter dict per pT bin from the ``fitConfig`` settings.

    Each dict carries the fit-function configuration for one pT bin:
    ``particle, signal, background, mass_limits, rebin, mean, sigma, fix_sigma,
    compute_sweights``.  ``means`` overrides the mean initial values (e.g.
    hMean warm start from a sigma reference file); they stay free in the fit.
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
    default_mean = PARTICLE_MASSES.get(particle)
    fallback_means = [default_mean if default_mean is not None else sum(rng) / 2 for rng in mass_ranges]
    if 'Mean' in settings:
        means = get_pt_dependent_param(settings['Mean'], n_pt_bins)
    elif means is not None:
        raw_means = get_pt_dependent_param(means, n_pt_bins)
        means = [
            val if (val is not None and np.isfinite(val) and val > 0) else fallback
            for val, fallback in zip(raw_means, fallback_means)
        ]
    else:
        means = fallback_means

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


def load_reflection(mc_projection, pt_edges, side, mass_ranges=None):
    """Load the reflection template (hRecoReflMass) and fixed R/S ratio per pT bin.

    Returns a list of ``(refl_hist, r_over_s)``.  ``r_over_s`` follows the
    dev-v0 convention: ``R / (S + R)`` integrated within the mass fit range,
    where S = reconstructed prompt + feed-down signal and R = reflected
    candidates in the MC projection (charm_bulk layout: ``pt_XX_YY/<side>/...``).
    """
    source = ROOT.TFile.Open(str(mc_projection))
    if not source or source.IsZombie():
        raise OSError(f'Cannot open MC projection for reflection: {mc_projection}')
    if mass_ranges is None:
        mass_ranges = [(None, None)] * (len(pt_edges) - 1)
    reflections = []
    try:
        for index, (low, high) in enumerate(zip(pt_edges[:-1], pt_edges[1:])):
            mass_min, mass_max = mass_ranges[index]
            base = f'{bin_label(low, high)}/{side}'
            refl = source.Get(f'{base}/hRecoReflMass')
            if not refl:
                raise KeyError(f'hRecoReflMass missing at {base} in {mc_projection}')
            prompt = source.Get(f'{base}/hPromptMass')
            fd = source.Get(f'{base}/hFDMass')

            def ranged_integral(hist):
                if hist is None:
                    return 0.0
                if mass_min is None or mass_max is None:
                    return hist.Integral()
                axis = hist.GetXaxis()
                b1, b2 = axis.FindBin(mass_min * 1.0001), axis.FindBin(mass_max * 0.9999)
                return hist.Integral(b1, b2)

            n_signal = ranged_integral(prompt) + ranged_integral(fd)
            n_refl = ranged_integral(refl)
            r_over_s = n_refl / (n_signal + n_refl) if (n_signal + n_refl) > 0 else 0.0
            refl_clone = refl.Clone()
            refl_clone.SetDirectory(0)
            reflections.append((refl_clone, r_over_s))
    finally:
        source.Close()
    return reflections


#200 ── Second layer: one selection ────────────────────────────────────
def _run_fit_single(task):
    """Run one selection fit from a task dict (safe for serial and spawn workers)."""
    parameters = task['parameters']
    refl_cfg = task['reflection']
    if refl_cfg is not None:
        reflections = load_reflection(
            refl_cfg['mc_projection'], task['pt_edges'], task['side'], refl_cfg['mass_ranges']
        )
        for params, refl in zip(parameters, reflections):
            params['reflection'] = refl
            params['reflection_model'] = refl_cfg['model']

    output = run_fit(
        task['output_file'],
        task['projection'],
        task['pt_edges'],
        task['mass_paths'],
        parameters,
        selection_label=task['selection_label'],
        plot_cfg=task['plot_cfg'],
    )
    return task['label'], output

def run_fit(output_file, projection, ptbins, mass_paths, parameters, selection_label='', *, plot_cfg=None):
    """Fit every pT bin of one selection and write one result file + PDFs.

    Layout-agnostic: it only loops the given ``mass_paths`` and writes to
    ``output_file``.  The output histograms are determined by the fit core's
    ``values`` (so a future correlated-background output needs no change here).

    ``plot_cfg`` (from ``resolve_plot_config``) controls plotting; ``None``
    reproduces the legacy always-plot behaviour.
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

    do_plot = True if plot_cfg is None else bool(plot_cfg.get('enabled', True))
    mass_pdf = output_file.with_suffix('.pdf')
    residual_pdf = output_file.with_name(output_file.stem + '_residuals.pdf')
    mass_pages = PdfPages(str(mass_pdf)) if do_plot else None
    residual_pages = PdfPages(str(residual_pdf)) if do_plot else None

    try:
        for index, (mass_path, params) in enumerate(zip(mass_paths, parameters)):
            pt_low, pt_high = ptbins[index], ptbins[index + 1]

            mass = infile.Get(mass_path)
            if not mass:
                raise RuntimeError(f'No mass histogram at {projection}:{mass_path}')
            mass.SetDirectory(0)

            fitter, values, extras = fitter_core_histo(mass, params)
            diagnostic = extras.get('diagnostic', {})
            if diagnostic.get('status') != 'converged':
                logger.warning('%s:%s: %s (valid=%s, converged=%s, ndf=%s)',
                               projection, mass_path, diagnostic.get('reason'),
                               diagnostic.get('valid'), diagnostic.get('converged'), diagnostic.get('ndf'))
            if not histograms:
                histograms = {name: ROOT.TH1D(name, name, n_pt_bins, pt_arr) for name in values}
            for name, (value, error) in values.items():
                histograms[name].SetBinContent(index + 1, float(value))
                histograms[name].SetBinError(index + 1, float(error))

            # Plotting is cosmetic; a plot failure must not lose the yields.
            if do_plot and fitter is not None:
                try:
                    write_fit_plots(fitter, mass_pages, residual_pages,
                                    params.get('particle', 'Dzero'),
                                    pt_low, pt_high, selection_label, values=values)
                except Exception as error:
                    logger.warning('Plot failed for %s:%s: %s', projection, mass_path, error)
            del fitter, mass
    finally:
        infile.Close()
        if mass_pages is not None:
            mass_pages.close()
        if residual_pages is not None:
            residual_pages.close()
        gc.collect()

    outfile = ROOT.TFile.Open(str(output_file), 'RECREATE')
    for histogram in histograms.values():
        histogram.Write()
    outfile.Close()

    # Merge the per-pT pages into single-page collages (dev-v0 form).
    if do_plot and (plot_cfg is None or plot_cfg.get('collage', True)):
        try:
            from pdf_merger import collage_pdf_pages_to_single
            save_png = True if plot_cfg is None else bool(plot_cfg.get('collage_png', True))
            zoom = 2.0 if plot_cfg is None else float(plot_cfg.get('collage_zoom', 2.0))
            for src_pdf in (mass_pdf, residual_pdf):
                if not src_pdf.exists():
                    continue
                out_pdf = src_pdf.parent / 'all_pt_bins' / src_pdf.name
                out_png = str(out_pdf.with_suffix('.png')) if save_png else None
                collage_pdf_pages_to_single(
                    src_pdf, str(out_pdf), output_png=out_png, cols=min(4, n_pt_bins), render_zoom=zoom
                )
        except Exception as error:
            logger.warning('PDF collage failed: %s', error)

    return output_file


#300 ── First layer: master ────────────────────────────────────────────
def select_indices(total, strategy='all'):
    """Resolve a sampling strategy into a set of 0-based indices within ``range(total)``.

    Supported ``strategy`` values:
      * ``'all'``            — all indices ``0 .. total - 1``
      * ``'none'``           — empty set
      * ``'first_mid_last'`` — first, middle and last index (adapts to any ``total``)
      * ``int`` ``k``        — ``k`` evenly spaced indices including both ends
      * ``list[int]``        — explicit indices (supports negative Python indexing)
    """
    if total <= 0 or strategy == 'none':
        return set()
    if strategy == 'all' or strategy is None:
        return set(range(total))
    if strategy == 'first_mid_last':
        strategy = 3
    if isinstance(strategy, bool):
        return set(range(total)) if strategy else set()
    if isinstance(strategy, int):
        if strategy <= 0:
            return set()
        if strategy == 1:
            return {0}
        if strategy >= total:
            return set(range(total))
        return {int(round(i * (total - 1) / (strategy - 1))) for i in range(strategy)}
    if isinstance(strategy, (list, tuple)):
        return {idx % total for idx in strategy if -total <= idx < total}
    raise ValueError(f'Unknown plot sampling strategy: {strategy!r}')


def resolve_plot_config(settings, projection, *, prefit_sigma=False):
    """Resolve ``fitConfig.plots`` into a per-projection plot config dict."""
    cfg = settings.get('plots') or {}
    enabled = bool(cfg.get('enabled', True))
    cutset_strategy = cfg.get('cutsets', 'all')

    if not enabled:
        cutset_enabled = False
    elif cutset_strategy == 'prefit_only':
        cutset_enabled = bool(prefit_sigma)
    elif prefit_sigma:
        cutset_enabled = cutset_strategy != 'none'
    else:
        siblings = sorted(p.name for p in projection.parent.glob('proj_*.root'))
        if projection.name not in siblings:
            siblings = [projection.name]
        cutset_idx = siblings.index(projection.name)
        cutset_enabled = cutset_idx in select_indices(len(siblings), cutset_strategy)

    return {
        'enabled': cutset_enabled,
        'mean_bins': cfg.get('mean_bins', 'all'),
        'collage': bool(cfg.get('collage', True)),
        'collage_png': bool(cfg.get('collage_png', True)),
        'collage_zoom': float(cfg.get('collage_zoom', 2.0)),
    }


def fitter_master(config, projection, *, model='regular', prefit_sigma=False, workers=1):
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
    plot_cfg = resolve_plot_config(settings, projection, prefit_sigma=prefit_sigma)
    use_file_ref = not prefit_sigma and settings.get('SigmaSource', 'config') == 'file'

    if model == 'regular':
        if prefit_sigma:
            output_file = run / 'sigma' / 'sigma_00.root'
        else:
            output_file = run / 'raw_yields' / ('raw_yields_' + projection.name.removeprefix('proj_'))

        sigma_file = None if prefit_sigma else resolve_sigma_file(settings, run, run / 'sigma' / 'sigma_00.root')
        widths, fix_sigma = resolve_sigma(settings, pt_edges, prefit_sigma=prefit_sigma, sigma_file=sigma_file)
        means = load_mean_reference(sigma_file, pt_edges) if use_file_ref else None

        mass_paths = [f'{bin_label(low, high)}/hMassData'
                      for low, high in zip(pt_edges[:-1], pt_edges[1:])]
        parameters = build_parameters(settings, pt_edges, particle, sigmas=widths, fix_sigma=fix_sigma, means=means)
        outputs = [run_fit(output_file, projection, pt_edges, mass_paths, parameters, plot_cfg=plot_cfg)]
        logger.info('Finished fitting %s (regular) in %s', projection.name, elapsed())
        return outputs

    elif model == 'charm_bulk':
        refl_enabled = settings.get('reflection', {}).get('enabled', False)
        mc_projection = projection.parents[1] / 'proj_mc' / projection.name if refl_enabled else None
        refl_model = settings.get('reflection', {}).get('model', 'doublegaus') if refl_enabled else None
        mass_ranges = get_pt_dependent_param(settings.get('MassFitRanges', [1.72, 2.02]),
                                             len(pt_edges) - 1, pair=True)
        refl_cfg = ({
            'mc_projection': mc_projection,
            'model': refl_model,
            'mass_ranges': mass_ranges,
        } if (mc_projection is not None and refl_enabled) else None)

        tasks = []
        if prefit_sigma:
            widths, fix_sigma = resolve_sigma(settings, pt_edges, prefit_sigma=True, sigma_file=None)
            for side in SIDES:
                output_file = run / 'sigma' / side / 'sigma_00.root'
                mass_paths = [f'{bin_label(pt_low, pt_high)}/{side}/hMassData'
                              for pt_low, pt_high in zip(pt_edges[:-1], pt_edges[1:])]
                parameters = build_parameters(settings, pt_edges, particle,
                                              sigmas=widths, fix_sigma=fix_sigma, means=None)
                tasks.append({
                    'label': side,
                    'side': side,
                    'output_file': output_file,
                    'projection': projection,
                    'pt_edges': pt_edges,
                    'mass_paths': mass_paths,
                    'parameters': parameters,
                    'selection_label': SIDE_LABELS[side],
                    'plot_cfg': dict(plot_cfg),
                    'reflection': refl_cfg,
                })
        else:
            mean_edges = mean_pt_bins(config)
            n_mean_bins = len(mean_edges) - 1
            selected_mean_bins = select_indices(n_mean_bins, plot_cfg['mean_bins']) if plot_cfg['enabled'] else set()
            for side in SIDES:
                sigma_file = resolve_sigma_file(settings, run, run / 'sigma' / side / 'sigma_00.root', side=side)
                widths, fix_sigma = resolve_sigma(settings, pt_edges, prefit_sigma=False, sigma_file=sigma_file)
                means = load_mean_reference(sigma_file, pt_edges) if use_file_ref else None
                for mean_idx, (low, high) in enumerate(zip(mean_edges[:-1], mean_edges[1:])):
                    label = bin_label(low, high, 100)
                    output_file = run / 'raw_yields' / side / label / ('raw_yields_' + projection.name.removeprefix('proj_'))
                    mass_paths = [f'{bin_label(pt_low, pt_high)}/{side}/{label}/hMassData'
                                  for pt_low, pt_high in zip(pt_edges[:-1], pt_edges[1:])]
                    parameters = build_parameters(settings, pt_edges, particle,
                                                  sigmas=widths, fix_sigma=fix_sigma, means=means)
                    tasks.append({
                        'label': f'{side}/{label}',
                        'side': side,
                        'output_file': output_file,
                        'projection': projection,
                        'pt_edges': pt_edges,
                        'mass_paths': mass_paths,
                        'parameters': parameters,
                        'selection_label': charm_bulk_label(side, low, high),
                        'plot_cfg': {**plot_cfg, 'enabled': mean_idx in selected_mean_bins},
                        'reflection': refl_cfg,
                    })

        total = len(tasks)
        n_workers = min(max(1, workers), total) if prefit_sigma else 1
        done = 0
        with alive_bar(total, title='mass_fit', receipt=False,
                       disable=not sys.stdout.isatty()) as bar:
            if n_workers > 1:
                ctx = mp.get_context('spawn')
                with ProcessPoolExecutor(max_workers=n_workers, mp_context=ctx) as pool:
                    futures = {pool.submit(_run_fit_single, task): task['label'] for task in tasks}
                    for future in as_completed(futures):
                        tag, _ = future.result()
                        done += 1
                        bar.text(tag)
                        bar()
                        if not sys.stdout.isatty():
                            print(f'[STATUS] {done}/{total} done: {tag} in {elapsed()}', flush=True)
            else:
                for task in tasks:
                    tag, _ = _run_fit_single(task)
                    done += 1
                    bar.text(tag)
                    bar()
                    if not sys.stdout.isatty():
                        print(f'[STATUS] {done}/{total} done: {tag} in {elapsed()}', flush=True)

        outputs = [task['output_file'] for task in tasks]
        logger.info('Finished fitting %s (%d selections) in %s', projection.name, len(outputs), elapsed())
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
    parser.add_argument('-w', '--workers', type=int, default=1,
                        help='Worker processes for internal parallelization, do not use parallized outside (default: 1)')
    args = parser.parse_args()

    fitter_master(args.config, args.projection, model=args.model, prefit_sigma=args.prefit_sigma, workers=args.workers)