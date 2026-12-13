"""Shared ROOT drawing style and helpers."""
import warnings

from ROOT import gStyle, gROOT, TGaxis  # pylint: disable=import-error,no-name-in-module
from ROOT import (  # pylint: disable=import-error,no-name-in-module
    kAzure, kBlack, kBlue, kCyan, kGray, kGreen, kMagenta,
    kOrange, kPink, kRed, kSpring, kTeal, kViolet, kWhite, kYellow,
)

from utils_label import mass_axis_label, particle_pt_label

__all__ = [
    'GetROOTColor',
    'SetGlobalStyle',
    'SetObjectStyle',
    'set_global_style',
    'write_fit_plots',
]


def set_global_style():
    """Apply the ATLAS-like global ROOT style used across the analysis."""
    SetGlobalStyle(
        padleftmargin=0.3, padrightmargin=0.15,
        padbottommargin=0.4, padtopmargin=0.1,
        labelsizey=0.04, optstat=0, opttitle=0,
        titleoffsetx=0.91, titleoffsety=1.1, titlesizex=0.05,
        maxdigits=3,
    )


def SetGlobalStyle(**kwargs):
    '''
    Method to set global style.

    Parameters
    ----------

    - padrightmargin (float), default = 0.035
    - padleftmargin (float), default = 0.12
    - padtopmargin (float), default = 0.035
    - padbottommargin (float), default = 0.1

    - titlesize (float), default = 0.050
    - titlesizex (float), default = 0.050
    - titlesizey (float), default = 0.050
    - titlesizez (float), default = 0.050

    - labelsize (float), default = 0.045
    - labelsizex (float), default = 0.045
    - labelsizey (float), default = 0.045
    - labelsizez (float), default = 0.045

    - titleoffset (float), default = 1.2
    - titleoffsetx (float), default = 1.2
    - titleoffsey (float), default = 1.2
    - titleoffsetz (float), default = 1.2

    - opttitle (int), default = 0
    - optstat (int), default = 0

    - padtickx (int), default = 1
    - padticky (int), default = 1

    - maxdigits (int), default no max value

    - palette (int), default kBird
    '''

    # pad margins
    if 'padrightmargin' in kwargs:
        gStyle.SetPadRightMargin(kwargs['padrightmargin'])
    else:
        gStyle.SetPadRightMargin(0.035)

    if 'padleftmargin' in kwargs:
        gStyle.SetPadLeftMargin(kwargs['padleftmargin'])
    else:
        gStyle.SetPadLeftMargin(0.12)

    if 'padtopmargin' in kwargs:
        gStyle.SetPadTopMargin(kwargs['padtopmargin'])
    else:
        gStyle.SetPadTopMargin(0.035)

    if 'padbottommargin' in kwargs:
        gStyle.SetPadBottomMargin(kwargs['padbottommargin'])
    else:
        gStyle.SetPadBottomMargin(0.1)

    # title sizes
    if 'titlesize' in kwargs:
        gStyle.SetTitleSize(kwargs['titlesize'], 'xyz')
    else:
        gStyle.SetTitleSize(0.050, 'xyz')

    if 'titlesizex' in kwargs:
        gStyle.SetTitleSize(kwargs['titlesizex'], 'x')
    if 'titlesizey' in kwargs:
        gStyle.SetTitleSize(kwargs['titlesizex'], 'y')
    if 'titlesizez' in kwargs:
        gStyle.SetTitleSize(kwargs['titlesizex'], 'z')

    # label sizes
    if 'labelsize' in kwargs:
        gStyle.SetLabelSize(kwargs['labelsize'], 'xyz')
    else:
        gStyle.SetLabelSize(0.045, 'xyz')

    if 'labelsizex' in kwargs:
        gStyle.SetLabelSize(kwargs['labelsizex'], 'x')
    if 'labelsizey' in kwargs:
        gStyle.SetLabelSize(kwargs['labelsizey'], 'y')
    if 'labelsizez' in kwargs:
        gStyle.SetLabelSize(kwargs['labelsizez'], 'z')

    # title offsets
    if 'titleoffset' in kwargs:
        gStyle.SetTitleOffset(kwargs['titleoffset'], 'xyz')
    else:
        gStyle.SetTitleOffset(1.2, 'xyz')

    if 'titleoffsetx' in kwargs:
        gStyle.SetTitleOffset(kwargs['titleoffsetx'], 'x')
    if 'titleoffsety' in kwargs:
        gStyle.SetTitleOffset(kwargs['titleoffsety'], 'y')
    if 'titleoffsetz' in kwargs:
        gStyle.SetTitleOffset(kwargs['titleoffsetz'], 'z')

    # other options
    if 'opttitle' in kwargs:
        gStyle.SetOptTitle(kwargs['opttitle'])
    else:
        gStyle.SetOptTitle(0)

    if 'optstat' in kwargs:
        gStyle.SetOptStat(kwargs['optstat'])
    else:
        gStyle.SetOptStat(0)

    if 'padtickx' in kwargs:
        gStyle.SetPadTickX(kwargs['padtickx'])
    else:
        gStyle.SetPadTickX(1)

    if 'padticky' in kwargs:
        gStyle.SetPadTickY(kwargs['padticky'])
    else:
        gStyle.SetPadTickY(1)

    gStyle.SetLegendBorderSize(0)

    if 'maxdigits' in kwargs:
        TGaxis.SetMaxDigits(kwargs['maxdigits'])

    if 'palette' in kwargs:
        gStyle.SetPalette(kwargs['palette'])

    gROOT.ForceStyle()


def SetObjectStyle(obj, **kwargs):
    '''
    Method to set root object style.

    Parameters
    ----------

    - obj: object to set style

    - linecolor (int) default 1 (black)
    - linealpha (float) default 1
    - linewidth (int) default 2
    - linestyle (int) default 1

    - markercolor (int) default 1 (black)
    - markeralpha (float) default 1
    - markerstyle (int) default 20 (full circle)
    - markersize (int) default 20 (full circle)

    - fillcolor (int) default no filling
    - fillalpha (float) default 1
    - fillstyle (int) default 0 (no style)

    - color (int) sets same color for line, marker and fill
    - alpha (float) sets same alpha for line, marker and fill
    '''

    # alpha parameters
    lalpha = kwargs.get('linealpha', 1)
    malpha = kwargs.get('markeralpha', 1)
    falpha = kwargs.get('fillalpha', 1)
    if 'alpha' in kwargs:
        lalpha = kwargs['alpha']
        malpha = kwargs['alpha']
        falpha = kwargs['alpha']
    if 'linealpha' in kwargs:
        lalpha = kwargs['linealpha']
    if 'markeralpha' in kwargs:
        malpha = kwargs['markeralpha']
    if 'fillalpha' in kwargs:
        falpha = kwargs['fillalpha']

    # line styles
    if 'linecolor' in kwargs:
        if lalpha < 1:
            obj.SetLineColorAlpha(kwargs['linecolor'], lalpha)
        else:
            obj.SetLineColor(kwargs['linecolor'])
    else:
        if lalpha < 1:
            obj.SetLineColorAlpha(1, lalpha)
        else:
            obj.SetLineColor(1)

    if 'linewidth' in kwargs:
        obj.SetLineWidth(kwargs['linewidth'])
    else:
        obj.SetLineWidth(2)

    if 'linestyle' in kwargs:
        obj.SetLineStyle(kwargs['linestyle'])
    else:
        obj.SetLineStyle(1)

    # marker styles
    if 'markercolor' in kwargs:
        if malpha < 1:
            obj.SetMarkerColorAlpha(kwargs['markercolor'], malpha)
        else:
            obj.SetMarkerColor(kwargs['markercolor'])
    else:
        if malpha < 1:
            obj.SetMarkerColorAlpha(1, malpha)
        else:
            obj.SetMarkerColor(1)

    if 'markersize' in kwargs:
        obj.SetMarkerSize(kwargs['markersize'])
    else:
        obj.SetMarkerSize(1)

    if 'markerstyle' in kwargs:
        obj.SetMarkerStyle(kwargs['markerstyle'])
    else:
        obj.SetMarkerStyle(20)

    # fill styles
    if 'fillcolor' in kwargs:
        if falpha < 1:
            obj.SetFillColorAlpha(kwargs['fillcolor'], falpha)
        else:
            obj.SetFillColor(kwargs['fillcolor'])

    if 'fillstyle' in kwargs:
        obj.SetFillStyle(kwargs['fillstyle'])

    #global color
    if 'color' in kwargs:
        if lalpha < 1:
            obj.SetLineColorAlpha(kwargs['color'], lalpha)
        else:
            obj.SetLineColor(kwargs['color'])
        if malpha < 1:
            obj.SetMarkerColorAlpha(kwargs['color'], malpha)
        else:
            obj.SetMarkerColor(kwargs['color'])
        if falpha < 1:
            obj.SetFillColorAlpha(kwargs['color'], falpha)
        else:
            obj.SetFillColor(kwargs['color'])


def GetROOTColor(color='kBlack'):
    '''
    Method to retrieve a ROOT color

    Parameters
    ----------

    - color: color according to ROOT TColor convention

    Returns
    ----------

    - ROOT color corresponding to input color

    '''
    cMapROOT = {'kBlack': kBlack, 'kWhite': kWhite, 'kGrey': kGray,
                'kRed': kRed, 'kBlue': kBlue, 'kGreen': kGreen,
                'kTeal': kTeal, 'kAzure': kAzure, 'kCyan': kCyan,
                'kOrange': kOrange, 'kYellow': kYellow, 'kSpring': kSpring,
                'kMagenta': kMagenta, 'kViolet': kViolet, 'kPink': kPink}

    ROOTcolor = None
    for colorKey in cMapROOT:
        if colorKey in color:
            ROOTcolor = cMapROOT.get(colorKey)
            break
    if ROOTcolor:
        for shade in range(0, 11):
            if f' + {shade}' in color or f'+{shade}' in color:
                ROOTcolor += shade
                break
            elif f' - {shade}' in color or f'-{shade}' in color:
                ROOTcolor -= shade
                break

    return ROOTcolor



def write_fit_plots(fitter, mass_pages, residual_pages, particle, low, high, selection_label, values=None):
    """Draw one mass fit and its background-subtracted residuals."""
    import matplotlib.pyplot as plt

    title = particle_pt_label(particle, low, high)
    if selection_label:
        title += "\n" + selection_label
    mass_label = mass_axis_label(particle)

    if values is not None:
        mass, mass_error = values['hMean']
        sigma, sigma_error = values['hSigma']
        signal, signal_error = values['hRawYields']
        signif, signif_err = values['hSignificance']
        sob, sob_err = values['hSoverB']
        chi2, ndf = values['hChi2'][0], values['hNdf'][0]
        red_chi2 = values['hRedChi2'][0] if 'hRedChi2' in values else (chi2 / ndf if ndf > 0 else float('nan'))
    else:
        mass, mass_error = fitter.get_mass(0)
        sigma, sigma_error = fitter.get_sigma(0)
        signal, signal_error = fitter.get_raw_yield(0)
        signif, signif_err = fitter.get_significance(0, nsigma=3.)
        sob, sob_err = fitter.get_signal_over_background(0, nsigma=3.)
        chi2, ndf = fitter.get_chi2(), fitter.get_ndf()
        red_chi2 = chi2 / ndf if ndf > 0 else float('nan')

    chi2_line = rf"$\chi^2/\mathrm{{ndf}} = {chi2:.1f}/{ndf:.0f} = {red_chi2:.2f}$"
    info = (
        rf"$\mu = {1000 * mass:.1f} \pm {1000 * mass_error:.1f}$ MeV/$c^2$" "\n"
        rf"$\sigma = {1000 * sigma:.1f} \pm {1000 * sigma_error:.1f}$ MeV/$c^2$" "\n"
        rf"$S = {signal:.0f} \pm {signal_error:.0f}$" "\n"
        f"{chi2_line}\n"
        rf"$S/B(3\sigma) = {sob:.2f} \pm {sob_err:.2f}$" "\n"
        rf"Signif.$(3\sigma) = {signif:.1f} \pm {signif_err:.1f}$"
    )

    figure, axis = fitter.plot_mass_fit(
        show_extra_info=False, figsize=(10, 8), style="ATLAS",
        legend_loc="upper right", extra_info_loc=["lower right", "upper left"],
        extra_info_massnsigma=3, axis_title=mass_label,
    )
    axis.text(0.04, 0.97, f"{title}\n{info}", transform=axis.transAxes, ha="left", va="top", fontsize=14)
    figure.tight_layout()
    mass_pages.savefig(figure)
    plt.close(figure)

    with warnings.catch_warnings():
        warnings.filterwarnings('ignore', message='.*tuple.*')
        figure, axis = fitter.plot_raw_residuals(figsize=(10, 8), style="ATLAS")
    axis.text(0.04, 0.97, f"{title}\n{chi2_line}", transform=axis.transAxes, ha="left", va="top", fontsize=14)
    figure.tight_layout()
    residual_pages.savefig(figure)
    plt.close(figure)
