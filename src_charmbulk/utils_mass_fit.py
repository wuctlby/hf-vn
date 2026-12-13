import ROOT
# Initialize ROOT/Cling (and its libzstd) before flarefly/TensorFlow loads bundled ZSTD symbols.
ROOT.gROOT.SetBatch(True)

import numpy as np
from flarefly import F2MassFitter
from flarefly.data_handler import DataHandler

from utils_label import DECAY_CHANNELS
from utils_log import logger

# Mapping from our naming to flarefly naming
SIGNAL_NAMES = {
    "kGaus": "gaussian",
    "k2Gaus": "doublegaus",
}

BACKGROUND_NAMES = {
    "kExpo": "expo",
    "kLin": "chebpol1",
    "kPol2": "chebpol2",
    "kPol3": "chebpol3",
}

ZERO_HISTO_KEYS = ('hRawYields', 'hMean', 'hSigma', 'hChi2', 'hNdf', 'hRedChi2',
                   'hSignificance', 'hSoverB', 'hFitValid')


def zero_values():
    """All-zero observables for a no-signal / failed fit (yield = 0)."""
    return {name: (0.0, 0.0) for name in ZERO_HISTO_KEYS}

def smooth_ref(hist):
    '''replace zero bins with (bin_left + bin_right) / 2'''
    nbins = hist.GetNbinsX()
    for i in range(1, nbins + 1):
        if hist.GetBinContent(i) != 0:
            continue
        n_neighbors = 0
        neighbor_sum = 0.0
        for neighbor in (i - 1, i + 1):
            if 1 <= neighbor <= nbins:
                neighbor_sum += hist.GetBinContent(neighbor)
                n_neighbors += 1
        if n_neighbors > 0:
            hist.SetBinContent(i, neighbor_sum / 3)

def doublegaus_temp(refl_hist):
    """Create a double Gaussian template from a reflection histogram.
    Args:
        refl_hist (ROOT.TH1): The reflection histogram to fit.
    Returns:
        ROOT.TH1: The smoothed double Gaussian template histogram.
    """
    dg_temp = refl_hist.Clone()
    dg_temp.Reset()

    def _fit_doublegaus_pars(refl_hist):
        """Fit a double Gaussian to a reflection histogram and return the fitted parameters.

        Args:
            ref_hist (ROOT.TH1): The reflection histogram to fit.

        Returns:
            dict: ``{'mu1', 'sigma1', 'mu2', 'sigma2', 'frac1'}``
        """
        lo, hi = refl_hist.GetXaxis().GetXmin(), refl_hist.GetXaxis().GetXmax()
        func = ROOT.TF1('refl_dg',
                        '[0]*([3]/(TMath::Sqrt(2.*TMath::Pi())*[2])'
                        '*TMath::Exp(-(x-[1])*(x-[1])/(2.*[2]*[2]))'
                        '+(1.-[3])/(TMath::Sqrt(2.*TMath::Pi())*[5])'
                        '*TMath::Exp(-(x-[4])*(x-[4])/(2.*[5]*[5])))', lo, hi)
        func.SetParameter(0, refl_hist.GetMaximum())
        func.SetParLimits(3, 0., 1.)
        func.SetParameter(3, 0.5)
        func.SetParameter(1, 1.84)
        func.SetParameter(2, 0.050)
        func.SetParameter(4, 1.88)
        func.SetParameter(5, 0.050)
        ROOT.TVirtualFitter.SetMaxIterations(50000)
        refl_hist.Fit(func, 'REMQ0')
        norm, mu1, sigma1, frac1, mu2, sigma2 = [func.GetParameter(i) for i in range(6)]
        pars = {'mu1': mu1, 'sigma1': abs(sigma1), 'mu2': mu2, 'sigma2': abs(sigma2),
                'frac1': min(max(frac1, 0.0), 1.0)}
        del func
        return pars

    mu1, sigma1, mu2, sigma2, frac1 = _fit_doublegaus_pars(refl_hist).values()
    for i in range(1, dg_temp.GetNbinsX() + 1):
        x = dg_temp.GetBinCenter(i)
        value = (frac1 / (np.sqrt(2 * np.pi) * sigma1) *
                 np.exp(-0.5 * ((x - mu1) / sigma1) ** 2) +
                 (1 - frac1) / (np.sqrt(2 * np.pi) * sigma2) *
                 np.exp(-0.5 * ((x - mu2) / sigma2) ** 2))
        dg_temp.SetBinContent(i, value)
    return dg_temp

def fitter_core_histo(mass, parameters):
    """Fit one binned mass histogram; return ``(fitter, values, extras)``.

    This is the generic binned core: it only depends on ``mass`` and
    ``parameters``, with no knowledge of sides, mean-pT bins or cutsets.

    ``parameters`` keys:
        particle, signal, background, mass_limits, rebin, mean, sigma, fix_sigma,
        compute_sweights (optional, default False)

    ``values`` maps output-histogram name -> ``(value, error)``.
    ``extras`` is reserved for optional per-fit outputs (e.g. binned sWeights
    under ``extras['sweights']`` when ``compute_sweights`` is set).
    """
    signal = SIGNAL_NAMES.get(parameters['signal'], parameters['signal'])
    background = BACKGROUND_NAMES.get(parameters['background'], parameters['background'])
    if signal == 'doublegaus':
        raise ValueError('doublegaus needs separate sigma1 and sigma2; hSigma describes one width')

    if not np.isfinite(parameters['sigma']) or parameters['sigma'] <= 0:
        return None, zero_values(), {'diagnostic': {'status': 'skipped', 'reason': 'Invalid initial sigma'}}

    h = mass.Clone()
    h.SetDirectory(0)
    if parameters['rebin'] > 1:
        h.Rebin(parameters['rebin'])
    if h.Integral() <= 0:
        return None, zero_values(), {'diagnostic': {'status': 'skipped', 'reason': 'Empty mass spectrum'}}

    data = DataHandler(h, var_name='mass', limits=parameters['mass_limits'])
    particle = parameters.get('particle', 'Dzero')

    # ========================== Reflection handling ==========================
    # Optional fixed reflection template (hRecoReflMass) with R/(S + R) ratio.
    # reflection_model
    # - 'hist': use the smoothed histogram as the reflection template
    # - 'doublegaus': use a double Gaussian with two mean values as the reflection template
    reflection = parameters.get('reflection')  # (TH1D, r_over_s) or None
    reflection_model = parameters.get('reflection_model', 'doublegaus')  
    refl_data = None
    r_over_s = None
    if reflection is not None:
        refl_hist, r_over_s = reflection
        refl_hist = refl_hist.Clone()
        refl_hist.SetDirectory(0)
        if parameters['rebin'] > 1:
            refl_hist.Rebin(parameters['rebin'])
        if refl_hist.Integral() <= 0:
            logger.warning('Reflection for %s is empty, skipping reflection',
                           parameters.get('name', 'unknown'))
            reflection = None
        else:
            if reflection_model == 'hist':
                smooth_ref(refl_hist)
            elif reflection_model == 'doublegaus' or reflection_model == '2gaus':
                refl_hist = doublegaus_temp(refl_hist)
            refl_data = DataHandler(refl_hist, var_name='mass', limits=parameters['mass_limits'])
    # reflection is always the first bkg pdf
    backgrounds = ['hist', background] if reflection is not None else [background]
    bkg_labels = [r'Swapped #K#it{#pi}', 'Background'] if reflection is not None else ['Background']
    # ========================= End of reflection handling ==========================

    fitter = F2MassFitter(
        data,
        name_signal_pdf=[signal],
        name_background_pdf=backgrounds,
        label_signal_pdf=DECAY_CHANNELS.get(particle, [particle]),
        label_bkg_pdf=bkg_labels,
    )
    mean_parameter = 'm' if signal == 'voigtian' else 'mu'
    fitter.set_signal_initpar(0, mean_parameter, parameters['mean'])
    fitter.set_signal_initpar(0, 'sigma', parameters['sigma'], fix=parameters['fix_sigma'])
    expo_index = 1 if reflection is not None else 0
    if background == 'expo':
        fitter.set_background_initpar(expo_index, 'lam', -0.5)
    if reflection is not None:
        fitter.set_background_template(0, refl_data)
        fitter.background_pdfs[0]['frac'] = r_over_s * fitter.signal_pdfs[0]['frac']

    diagnostic = {'valid': None, 'converged': None}
    extras = {'diagnostic': diagnostic}
    try:
        result = fitter.mass_zfit(do_prefit=False)
        diagnostic.update(valid=bool(result.valid), converged=bool(result.converged))
        # if not diagnostic['valid'] or not diagnostic['converged']:
        #     # The free fit fell into a local minimum (typically the signal
        #     # fraction driven to its lower limit at low S/B).  Pin the signal
        #     # mean to the nominal mass and refit, so the yield and its error
        #     # come from a well-defined minimum.
        #     nominal_mean = PARTICLE_MASSES.get(particle, parameters['mean'])
        #     fitter.set_signal_initpar(0, mean_parameter, nominal_mean, fix=True)
        #     result = fitter.mass_zfit(do_prefit=False)
        #     diagnostic.update(valid=bool(result.valid), converged=bool(result.converged))
        if not diagnostic['valid'] or not diagnostic['converged']:
            raise ValueError('Mass fit did not converge')

        chi2 = fitter.get_chi2()
        ndf = fitter.get_ndf()
        if not np.isfinite(ndf) or ndf <= 0:
            raise ValueError(f'Non-positive or invalid ndf: {ndf}')
        values = {
            'hRawYields': fitter.get_raw_yield(0),
            'hMean': fitter.get_mass(0),
            'hSigma': fitter.get_sigma(0),
            'hChi2': (chi2, 0.),
            'hNdf': (ndf, 0.),
            'hRedChi2': (chi2 / ndf, 0.),
            'hSignificance': fitter.get_significance(0, nsigma=3.),
            'hSoverB': fitter.get_signal_over_background(0, nsigma=3.),
            'hFitValid': (1., 0.),
        }
        for name, (value, error) in values.items():
            if not np.isfinite([value, error]).all() or error < 0:
                raise ValueError(f'Invalid {name}: {value} +/- {error}')
        if min(values['hRawYields']) <= 0 or values['hSigma'][0] <= 0:
            raise ValueError('Invalid signal yield or width')
        if not parameters['fix_sigma'] and values['hSigma'][1] <= 0:
            raise ValueError('Free sigma has no fitted uncertainty')
    except Exception as error:
        diagnostic.update(status='failed', reason=str(error))
        return None, zero_values(), extras

    diagnostic['status'] = 'converged'
    if parameters.get('compute_sweights', False):
        # Binned sWeights: one weight per mass bin.  Useful only for weighting the
        # mass spectrum itself; per-candidate weighting needs the unbinned (tree) core.
        extras['sweights'] = fitter.get_sweights()
    return fitter, values, extras
