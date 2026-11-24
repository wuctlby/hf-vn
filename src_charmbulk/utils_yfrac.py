"""Yield-fraction helpers: corrected-yield I/O and the cFraction canvas."""
import numpy as np
import ROOT


def read_corrected_yields(cutvar_file, ptBins):
    """Read corrected prompt + feed-down yields and their total from one cutVar file.

    Returns ``(total, total_errors)``; total = prompt + feeddown, with the correlated
    covariance (``hCovPromptFD``) propagated into the errors.
    """
    nPtBins = len(ptBins) - 1
    with ROOT.TFile.Open(str(cutvar_file)) as source:
        prompt = source.Get('hCorrYieldPrompt')
        feeddown = source.Get('hCorrYieldFD')
        cov = source.Get('hCovPromptFD')
        if not prompt or not feeddown or not cov:
            raise KeyError(f'Missing corrected yields in {cutvar_file}')
        actual_binning = [prompt.GetBinLowEdge(i) for i in range(1, nPtBins + 2)]
        if prompt.GetNbinsX() != nPtBins or not np.allclose(actual_binning, ptBins):
            raise ValueError('Corrected yield pT bins do not match configuration')
        prompt_yields = np.array([prompt.GetBinContent(i) for i in range(1, nPtBins + 1)])
        feeddown_yields = np.array([feeddown.GetBinContent(i) for i in range(1, nPtBins + 1)])
        prompt_errors = np.array([prompt.GetBinError(i) for i in range(1, nPtBins + 1)])
        feeddown_errors = np.array([feeddown.GetBinError(i) for i in range(1, nPtBins + 1)])
        cov_values = np.array([cov.GetBinContent(i) for i in range(1, nPtBins + 1)])
    total = prompt_yields + feeddown_yields
    variances = prompt_errors ** 2 + feeddown_errors ** 2 + 2 * cov_values
    if not np.isfinite(total).all() or np.any(variances < -1e-8):
        raise ValueError('Invalid corrected yields or covariance')
    return total, np.sqrt(np.maximum(variances, 0))


def draw_fraction_canvas(yield_hist, fraction_hist, method, selection):
    """Draw one range's yield (left axis) and fraction (right axis) together."""
    canvas = ROOT.TCanvas('cFraction', f'{method} ({selection})', 800, 600)
    canvas.SetTickx(1)
    canvas.SetTicky(1)

    yield_max = yield_hist.GetMaximum()
    fraction_max = fraction_hist.GetMaximum()
    if not yield_max > 0:
        yield_max = 1.0
    if not fraction_max > 0:
        fraction_max = 1.0

    yield_hist.SetStats(0)
    yield_hist.SetLineColor(ROOT.kRed + 1)
    yield_hist.SetMarkerColor(ROOT.kRed + 1)
    yield_hist.Draw('E')

    canvas.Update()
    right_axis = ROOT.TGaxis(canvas.GetUxmax(), canvas.GetUymin(), canvas.GetUxmax(), canvas.GetUymax(),
                             0., fraction_max, 505, '+L')
    right_axis.SetTitle('fraction')
    right_axis.SetTitleColor(ROOT.kAzure + 4)
    right_axis.SetLabelColor(ROOT.kAzure + 4)
    right_axis.SetLineColor(ROOT.kAzure + 4)
    right_axis.Draw()

    fraction_scaled = fraction_hist.Clone('fraction_scaled')
    fraction_scaled.SetDirectory(0)
    fraction_scaled.SetLineColor(ROOT.kAzure + 4)
    fraction_scaled.SetMarkerColor(ROOT.kAzure + 4)
    fraction_scaled.Scale(yield_max / fraction_max)
    fraction_scaled.Draw('E same')
    canvas.Update()
    # keep the temporary primitives alive across the function return (PyROOT GC)
    ROOT.SetOwnership(right_axis, False)
    ROOT.SetOwnership(fraction_scaled, False)
    return canvas
