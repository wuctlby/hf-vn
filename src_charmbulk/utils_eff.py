import ctypes
import ROOT
import numpy as np
from ROOT import TH1F, TLegend, TCanvas  # pylint: disable=import-error,no-name-in-module
from utils_plot import SetObjectStyle, set_global_style


def eval_eff(recoCounts, genCounts, recoCountsError, genCountsError):
    '''
    Method to compute efficiency

    Parameters
    ----------
    - recoCounts: number of reconstructed D
    - genCounts: number of generated D
    - recoCountsError: error on number of reconstructed D
    - genCountsError: error on number of generated D

    Returns
    ----------
    - efficiency, error on efficiency
    '''
    # Local histograms must not replace objects in the caller's ROOT directory.
    with ROOT.TDirectory.TContext(ROOT.nullptr):
        hTmpNum = TH1F('hTmpNum', '', 1, 0, 1)
        hTmpDen = TH1F('hTmpDen', '', 1, 0, 1)
    hTmpNum.SetBinContent(1, recoCounts)
    hTmpDen.SetBinContent(1, genCounts)
    hTmpNum.SetBinError(1, recoCountsError)
    hTmpDen.SetBinError(1, genCountsError)
    hTmpNum.Divide(hTmpNum, hTmpDen, 1., 1, 'B')

    efficiency = hTmpNum.GetBinContent(1)
    error = hTmpNum.GetBinError(1)

    return efficiency, error


def compute_eff(ptBins, inputHistos):
    '''
    Method to compute efficiency from input histograms

    Parameters
    ----------
    - ptBins: D-meson pT bin edges
    - inputHistos: one dictionary per pT bin, in the order of ptBins.
      Each contains hRecoPrompt, hRecoFD, hGenPrompt and hGenFD (TH1 objects).
      The caller owns the input histograms and chooses their paths.

    Returns
    ----------
    - outputHistos: efficiency and yield histograms keyed by their ROOT names.
      They do not belong to a file; the caller chooses which to draw or write.
    - cEff: the canvas on which the efficiency histograms are drawn.
    '''
    ROOT.gROOT.SetBatch(True)
    set_global_style()
    nPtBins = len(ptBins)
    if nPtBins < 2 or len(inputHistos) != nPtBins-1:
        raise ValueError('Expected one set of input histograms per pT bin')

    #_____________________________________________________________________________________
    # define histograms
    with ROOT.TDirectory.TContext(ROOT.nullptr):
        hEffPrompt       = TH1F('hEffPrompt',       ';#it{p}_{T} (GeV/#it{c}); Efficiency',     nPtBins-1, np.asarray(ptBins, 'd'))
        hEffFD           = TH1F('hEffFD',           ';#it{p}_{T} (GeV/#it{c}); Efficiency',     nPtBins-1, np.asarray(ptBins, 'd'))
        hYieldPromptGen  = TH1F('hYieldPromptGen',  ';#it{p}_{T} (GeV/#it{c}); # Generated MC', nPtBins-1, np.asarray(ptBins, 'd'))
        hYieldFDGen      = TH1F('hYieldFDGen',      ';#it{p}_{T} (GeV/#it{c}); # Generated MC', nPtBins-1, np.asarray(ptBins, 'd'))
        hYieldPromptReco = TH1F('hYieldPromptReco', ';#it{p}_{T} (GeV/#it{c}); # Reco MC',      nPtBins-1, np.asarray(ptBins, 'd'))
        hYieldFDReco     = TH1F('hYieldFDReco',     ';#it{p}_{T} (GeV/#it{c}); # Reco MC',      nPtBins-1, np.asarray(ptBins, 'd'))

    SetObjectStyle(hEffPrompt, markerstyle=20, markercolor=ROOT.kOrange + 1, markersize=1., linecolor=ROOT.kOrange + 1)
    SetObjectStyle(hEffFD, markerstyle=21, linestyle=2, markercolor=ROOT.kAzure + 2, markersize=1., linecolor=ROOT.kAzure + 2)
    SetObjectStyle(hYieldPromptGen, color=ROOT.kRed + 1, markerstyle=20)
    SetObjectStyle(hYieldFDGen, color=ROOT.kAzure + 4, markerstyle=21, markersize=1.5, linewidth=2, linestyle=7)
    SetObjectStyle(hYieldPromptReco, color=ROOT.kRed + 1, markerstyle=20)
    SetObjectStyle(hYieldFDReco, color=ROOT.kAzure + 4, markerstyle=21, markersize=1.5, linewidth=2, linestyle=7)

    #_____________________________________________________________________________________
    # Compute efficiency
    for iPt, (ptMin, ptMax) in enumerate(zip(ptBins[:-1], ptBins[1:])):
        ## get input histograms, adjustments needed for reflections?
        hRecoPrompt = inputHistos[iPt]['hRecoPrompt']
        hRecoFD = inputHistos[iPt]['hRecoFD']
        hGenPrompt = inputHistos[iPt]['hGenPrompt']
        hGenFD = inputHistos[iPt]['hGenFD']
        if not all((hRecoPrompt, hRecoFD, hGenPrompt, hGenFD)):
            raise ValueError(f'Missing input histogram for pT bin {ptMin}-{ptMax}')

        ## load the values
        nRecoPromptUnc, nGenPromptUnc, nRecoFDUnc, nGenFDUnc = (ctypes.c_double() for _ in range(4))
        nRecoPrompt = hRecoPrompt.IntegralAndError(0, hRecoPrompt.GetNbinsX()+1, nRecoPromptUnc)
        nGenPrompt  = hGenPrompt.IntegralAndError(0, hGenPrompt.GetNbinsX()+1, nGenPromptUnc)
        nRecoFD     = hRecoFD.IntegralAndError(0, hRecoFD.GetNbinsX()+1, nRecoFDUnc)
        nGenFD      = hGenFD.IntegralAndError(0, hGenFD.GetNbinsX()+1, nGenFDUnc)

        hYieldPromptGen.SetBinContent(iPt+1, nGenPrompt)
        hYieldPromptGen.SetBinError(iPt+1, nGenPromptUnc.value)
        hYieldFDGen.SetBinContent(iPt+1, nGenFD)
        hYieldFDGen.SetBinError(iPt+1, nGenFDUnc.value)
        hYieldPromptReco.SetBinContent(iPt+1, nRecoPrompt)
        hYieldPromptReco.SetBinError(iPt+1, nRecoPromptUnc.value)
        hYieldFDReco.SetBinContent(iPt+1, nRecoFD)
        hYieldFDReco.SetBinError(iPt+1, nRecoFDUnc.value)

        ## calculate efficiency
        effPrompt, effPromptUnc = eval_eff(nRecoPrompt, nGenPrompt, nRecoPromptUnc.value, nGenPromptUnc.value)
        hEffPrompt.SetBinContent(iPt+1, effPrompt)
        hEffPrompt.SetBinError(iPt+1, effPromptUnc)
        effFD, effFDUnc = eval_eff(nRecoFD, nGenFD, nRecoFDUnc.value, nGenFDUnc.value)
        hEffFD.SetBinContent(iPt+1, effFD)
        hEffFD.SetBinError(iPt+1, effFDUnc)
    
    #_____________________________________________________________________________________
    # Draw histograms
    leg = TLegend(0.6, 0.2, 0.8, 0.4)
    leg.SetTextSize(0.045)
    leg.SetFillStyle(0)
    leg.AddEntry(hEffPrompt, "Prompt", "p")
    leg.AddEntry(hEffFD, "Feed-down", "p")

    cEff = TCanvas('cEff', '', 800, 800)
    cEff.DrawFrame(ptBins[0], 1.e-5, ptBins[-1], 1.,
                ';#it{p}_{T} (GeV/#it{c});Efficiency;')
    cEff.SetLogy()
    hEffPrompt.Draw('same')
    hEffFD.Draw('same')
    leg.Draw()
    cEff._legend = leg  # Keep the legend alive until the caller saves the canvas.

    #_____________________________________________________________________________________
    # Return output histograms
    outputHistos = {histo.GetName(): histo for histo in
                    (hEffPrompt, hEffFD, hYieldPromptGen, hYieldFDGen, hYieldPromptReco, hYieldFDReco)}

    return outputHistos, cEff
