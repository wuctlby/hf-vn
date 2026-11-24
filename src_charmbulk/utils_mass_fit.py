import numpy as np
import ROOT
from flarefly import F2MassFitter
from flarefly.data_handler import DataHandler

from utils_label import DECAY_CHANNELS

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
        return None, zero_values(), {}    # no sigma (no-signal bin) -> zero yield

    h = mass.Clone()
    h.SetDirectory(0)
    if parameters['rebin'] > 1:
        h.Rebin(parameters['rebin'])
    if h.Integral() <= 0:
        return None, zero_values(), {}    # empty spectrum -> zero yield

    data = DataHandler(h, var_name='mass', limits=parameters['mass_limits'])
    particle = parameters.get('particle', 'Dzero')
    # TODO(correlated bkg): F2MassFitter accepts multiple signal/background PDFs;
    # a correlated background (reflections / templates) would be appended here to
    # name_signal_pdf / name_background_pdf with its own init parameters, driven
    # by the corresponding keys resolved in mass_fit.build_parameters.
    fitter = F2MassFitter(
        data,
        name_signal_pdf=[signal],
        name_background_pdf=[background],
        label_signal_pdf=DECAY_CHANNELS.get(particle, [particle]),
        label_bkg_pdf=['Background'],
    )
    mean_parameter = 'm' if signal == 'voigtian' else 'mu'
    fitter.set_signal_initpar(0, mean_parameter, parameters['mean'])
    fitter.set_signal_initpar(0, 'sigma', parameters['sigma'], fix=parameters['fix_sigma'])

    try:
        result = fitter.mass_zfit(do_prefit=False)
        if not result.valid or not result.converged:
            raise ValueError('Mass fit did not converge')

        chi2 = fitter.get_chi2()
        ndf = fitter.get_ndf()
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
    except ValueError:
        return None, zero_values(), {}    # no signal / bad fit -> zero yield

    extras = {}
    if parameters.get('compute_sweights', False):
        # Binned sWeights: one weight per mass bin.  Useful only for weighting the
        # mass spectrum itself; per-candidate weighting needs the unbinned (tree) core.
        extras['sweights'] = fitter.get_sweights()
    return fitter, values, extras
