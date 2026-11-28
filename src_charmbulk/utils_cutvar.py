"""Cut-variation minimisation: corrected prompt / feed-down yields across cutsets.

Reused verbatim from dev's ``src/cut_variation.minimise_chi2``; the only layout
adaptation is the optional ``output_dir``, which lets the caller place the
result for either the regular or the charm-bulk layout.  The analytic
minimisation (``GetMinimisation``), the skip-cut heuristic and the object
styling stay in the shared ``utils/`` library, reached the same way ``common``
reaches it.
"""
import os
import sys
from itertools import product
from pathlib import Path

import numpy as np
import yaml
from ROOT import TFile, TH1, TH1F, TH2F, TCanvas, TLegend, TLatex, gRandom  # pylint: disable=import-error,no-name-in-module
from ROOT import kBlack, kRed, kAzure, kGreen  # pylint: disable=import-error,no-name-in-module
from ROOT import kFullCircle, kFullSquare, kOpenSquare, kOpenCircle  # pylint: disable=import-error,no-name-in-module

REPOSITORY = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPOSITORY / 'utils'))
from frac_utils import GetMinimisation
from utils_log import logger
from utils_plot import SetObjectStyle

TH1.AddDirectory(False)

def suggest_skip_cuts(hRawYields, hEffPrompt, hEffFD, nPtBins):
    """Suggest cuts to skip based on zero or negative efficiencies or raw yields"""
    nCuts = len(hRawYields)
    suggested_skipped_cuts_pts = []

    EPS = 10.0
    EFF_THRESHOLD = EPS * 1e-7
    
    for iPt in range(nPtBins):
        bin_idx = iPt + 1

        rys = [hRawYields[iCut].GetBinContent(bin_idx) for iCut in range(nCuts)]
        effPs = [hEffPrompt[iCut].GetBinContent(bin_idx) for iCut in range(nCuts)]
        effFs = [hEffFD[iCut].GetBinContent(bin_idx) for iCut in range(nCuts)]
        
        suggested_skipped_cuts = []
        last_valid_ry = None

        for iCut in range(nCuts):
            ry, eP, eF = rys[iCut], effPs[iCut], effFs[iCut]

            # 1. Negative or zero raw yield or efficiencies: immediate skip
            if ry <= EPS or eP <= EFF_THRESHOLD or eF <= EFF_THRESHOLD:
                reason = "negative" if ry < 0 else "≈zero"
                logger.warning('Cut %d pt %d: %s effP=%.3g effF=%.3g ry=%.3g -> skip', iCut, bin_idx, reason, eP, eF, ry)
                suggested_skipped_cuts.append(iCut)
                continue

            # 2.1 Find the previous valid cut (with positive ry and efficiencies)
            ry_prev = last_valid_ry 
            
            ry_next = None
            # 2.2 Find the next valid cut (with positive ry and efficiencies)
            for j in range(iCut + 1, nCuts):
                if rys[j] > EPS and effPs[j] > EFF_THRESHOLD and effFs[j] > EFF_THRESHOLD:
                    ry_next = rys[j]
                    break

            skip_this_cut = False

            # 3.1 check if this cut is a "beginning valid cut" (no prev)
            if ry_prev is None:
                if ry_next is not None and abs(ry - ry_next) < EPS / 10:
                    logger.warning('Skipping cut %d pt %d: ry=%.3g ≈ next_valid=%.3g', iCut, bin_idx, ry, ry_next)
                    skip_this_cut = True
                elif ry_next is not None and (ry < 0.01 * ry_next or ry > 100 * ry_next):
                    logger.warning('Skipping cut %d pt %d: ry=%.3g extreme outlier compared to next valid=%.3g', iCut, bin_idx, ry, ry_next)
                    skip_this_cut = True
                elif ry_next is not None and abs(ry - ry_next) / max(abs(ry), EPS / 10) < 1e-3:
                    logger.warning('Skipping cut %d pt %d: ry=%.3g ≈ next_valid=%.3g', iCut, bin_idx, ry, ry_next)
                    skip_this_cut = True

            # 3.2 When as a "last valid cut" (no next)
            elif ry_next is None:
                if ry_prev is not None and abs(ry - ry_prev) / max(abs(ry), EPS / 10) < 1e-3:
                    logger.warning('Skipping cut %d pt %d: negligible change from prev valid', iCut, bin_idx)
                    skip_this_cut = True
                elif ry < 0.01 * ry_prev or ry > 100 * ry_prev:
                    logger.warning('Skipping cut %d pt %d: ry=%.3g extreme outlier compared to prev valid=%.3g', iCut, bin_idx, ry, ry_prev)
                    skip_this_cut = True
                elif ry_prev is not None and abs(ry - ry_prev) / max(abs(ry), EPS / 10) < 1e-3:
                    logger.warning('Skipping cut %d pt %d: ry=%.3g ≈ prev_valid=%.3g', iCut, bin_idx, ry, ry_prev)
                    skip_this_cut = True

            # 3.3 When this cut is "in the middle" of two valid cuts, check if it's a significant outlier compared to them
            else:
                denom = max(abs(ry), EPS / 100)
                # Negligible change compared to both neighbors
                if abs(ry - ry_prev) / denom < 1e-3 and abs(ry - ry_next) / denom < 1e-3:
                    logger.warning('Skipping cut %d pt %d: negligible change both sides', iCut, bin_idx)
                    skip_this_cut = True
                else:
                    # Significantly outside the range defined by neighbors
                    lo, hi = min(ry_prev, ry_next), max(ry_prev, ry_next)
                    if ry < 0.8 * lo or ry > 1.2 * hi:
                        logger.warning('Skipping cut %d pt %d: ry=%.3g outside [%.3g, %.3g]', iCut, bin_idx, ry, 0.8 * lo, 1.2 * hi)
                        skip_this_cut = True
                    elif ry < 0.01 * lo or ry > 100 * hi:
                        logger.warning('Skipping cut %d pt %d: ry=%.3g extreme outlier compared to neighbors', iCut, bin_idx, ry)
                        skip_this_cut = True

            # 4. If this cut is suggested to be skipped, add it to the list
            if skip_this_cut:
                suggested_skipped_cuts.append(iCut)
            else:
                # Otherwise, record it as the last valid cut for the next iterations
                last_valid_ry = ry

        suggested_skipped_cuts_pts.append(suggested_skipped_cuts)

    for iPt, cuts in enumerate(suggested_skipped_cuts_pts):
        logger.info('pT bin %d suggested skip cuts: %s', iPt + 1, cuts)
        
    return suggested_skipped_cuts_pts

def minimise_chi2(config, ptmins, ptmaxs, hRawYields, hEffPrompt, hEffFD, inputPath, cutsetFiles, systematics, output_dir=None):

    hRawYieldsVsCut, hRawYieldsVsCutReSum, hRawYieldPromptVsCut, hRawYieldFDVsCut = [], [], [], []
    hEffPromptVsCut, hEffFDVsCut = [], []
    hPromptFracVsCut, hFDFracVsCut = [], []
    hCorrMatrixCutSets = []
    cFinalResPt = []
    cFinalResAllPt = TCanvas('cFinalResAllPt', '', 1400, 800)
    cFinalResAllPt.Divide(6, int(np.ceil(len(ptmins)*2 / 3)))

    hCorrYieldPrompt = hRawYields[0].Clone('hCorrYieldPrompt')
    hCorrYieldPrompt.SetTitle(';#it{p}_{T} (GeV/#it{c}); #it{N}_{prompt}')
    SetObjectStyle(hCorrYieldPrompt, color=kRed+1, fillcolor=kRed+1, markerstyle=kFullCircle)

    hCorrYieldFD = hRawYields[0].Clone('hCorrYieldFD')
    hCorrYieldFD.SetTitle(';#it{p}_{T} (GeV/#it{c}); #it{N}_{non-prompt}')
    SetObjectStyle(hCorrYieldFD, color=kAzure+4, fillcolor=kAzure+4, markerstyle=kFullSquare)

    hCovCorrYields = [[hRawYields[0].Clone('hCovPromptPrompt'), hRawYields[0].Clone('hCovPromptFD')],
                      [hRawYields[0].Clone('hCovFDPrompt'), hRawYields[0].Clone('hCovFDFD')]]

    suggested_skipped_cuts_pts = suggest_skip_cuts(hRawYields, hEffPrompt, hEffFD, len(ptmins))
    skip_cuts_pts = config.get('minimisation', {}).get('skip_cuts', [])

    for iRow, row in enumerate(hCovCorrYields):
        for iCol, hCov in enumerate(row):
            SetObjectStyle(hCov, linecolor=kBlack)
            rowName = '#it{N}_{prompt}' if iRow == 0 else '#it{N}_{non-prompt}'
            colName  = '#it{N}_{prompt}' if iCol == 0   else '#it{N}_{non-prompt}'
            hCov.SetTitle(f';#it{{p}}_{{T}} (GeV/#it{{c}}); #sigma({rowName}, {colName})')

    for iPt, (ptMin, ptMax) in enumerate(zip(ptmins, ptmaxs)):
        listRawYield, listRawYieldUnc, listEffPrompt,\
        listEffPromptUnc, listEffFD, listEffFDUnc = ([] for i in range(6))

        oCuts = []
        last_FD_score_cut = None
        for iCut, (hRaw, hEffP, hEffF, cutsetFile) in enumerate(zip(hRawYields, hEffPrompt, hEffFD, cutsetFiles)):
            with open(cutsetFile, 'r') as csFile:
                cutsetConfig = yaml.safe_load(csFile)
                if last_FD_score_cut is None:
                    last_FD_score_cut = cutsetConfig['ScoreFD']['min'][iPt]
                else:
                    if last_FD_score_cut == cutsetConfig['ScoreFD']['min'][iPt]:
                        logger.warning('Skipping the duplicate cut set %d for pt %.1f-%.1f', iCut, ptMin, ptMax)
                        continue
                    last_FD_score_cut = cutsetConfig['ScoreFD']['min'][iPt]

            # also skip cuts as suggested by the check
            if iCut in suggested_skipped_cuts_pts[iPt] and config.get('minimisation', {}).get('apply_suggested_skips', False):
                logger.warning('Skipping cut set %d for pt %.1f-%.1f as suggested by check', iCut, ptMin, ptMax)
                continue

            Raw = hRaw.GetBinContent(iPt+1)
            EffP = hEffP.GetBinContent(iPt+1)
            EffF = hEffF.GetBinContent(iPt+1)

            # if skip_cuts is defined check if the cut number is present for that pt
            if iPt < len(skip_cuts_pts) and iCut in skip_cuts_pts[iPt]:
                logger.warning('Skipping cut set %d for pt %.1f-%.1f with raw yield %s, eff prompt %s, eff FD %s', iCut, ptMin, ptMax, Raw, EffP, EffF)
                continue

            listRawYield.append(hRaw.GetBinContent(iPt+1))
            listRawYieldUnc.append(hRaw.GetBinError(iPt+1))
            listEffPrompt.append(hEffP.GetBinContent(iPt+1))
            listEffPromptUnc.append(hEffP.GetBinError(iPt+1))
            listEffFD.append(hEffF.GetBinContent(iPt+1))
            listEffFDUnc.append(hEffF.GetBinError(iPt+1))
            oCuts.append(iCut)

        if systematics:
            logger.warning('Applying systematics: %s', systematics)
            # Remove the loosest 3 cuts if 'minus3low' or 'minus' is in systematics
            if systematics == 'minus3low' or systematics == 'minus3':
                listRawYield     = listRawYield[2:]
                listRawYieldUnc  = listRawYieldUnc[2:]
                listEffPrompt    = listEffPrompt[2:]
                listEffPromptUnc = listEffPromptUnc[2:]
                listEffFD        = listEffFD[2:]
                listEffFDUnc     = listEffFDUnc[2:]
            # Remove the tightest 3 cuts if 'minus3high' or 'minus' is in systematics
            if systematics == 'minus3high' or systematics == 'minus3':
                listRawYield     = listRawYield[:-3]
                listRawYieldUnc  = listRawYieldUnc[:-3]
                listEffPrompt    = listEffPrompt[:-3]
                listEffPromptUnc = listEffPromptUnc[:-3]
                listEffFD        = listEffFD[:-3]
                listEffFDUnc     = listEffFDUnc[:-3]
            # Remove even-indexed elements if 'even' is in systematics
            if 'even' in systematics:
                listRawYield     = [x for i, x in enumerate(listRawYield) if i % 2 != 0]
                listRawYieldUnc  = [x for i, x in enumerate(listRawYieldUnc) if i % 2 != 0]
                listEffPrompt    = [x for i, x in enumerate(listEffPrompt) if i % 2 != 0]
                listEffPromptUnc = [x for i, x in enumerate(listEffPromptUnc) if i % 2 != 0]
                listEffFD        = [x for i, x in enumerate(listEffFD) if i % 2 != 0]
                listEffFDUnc     = [x for i, x in enumerate(listEffFDUnc) if i % 2 != 0]
            # Remove odd-indexed elements if 'odd' is in systematics
            if 'odd' in systematics:
                listRawYield     = [x for i, x in enumerate(listRawYield) if i % 2 == 0]
                listRawYieldUnc  = [x for i, x in enumerate(listRawYieldUnc) if i % 2 == 0]
                listEffPrompt    = [x for i, x in enumerate(listEffPrompt) if i % 2 == 0]
                listEffPromptUnc = [x for i, x in enumerate(listEffPromptUnc) if i % 2 == 0]
                listEffFD        = [x for i, x in enumerate(listEffFD) if i % 2 == 0]
                listEffFDUnc     = [x for i, x in enumerate(listEffFDUnc) if i % 2 == 0]
            # Remove elements randomly if 'random' is in systematics
            if 'random' in systematics:
                random_bools = [gRandom.Uniform() > 0.5 for _ in range(len(listRawYield))]
                listRawYield     = [x for x, b in zip(listRawYield, random_bools) if b]
                listRawYieldUnc  = [x for x, b in zip(listRawYieldUnc, random_bools) if b]
                listEffPrompt    = [x for x, b in zip(listEffPrompt, random_bools) if b]
                listEffPromptUnc = [x for x, b in zip(listEffPromptUnc, random_bools) if b]
                listEffFD        = [x for x, b in zip(listEffFD, random_bools) if b]
                listEffFDUnc     = [x for x, b in zip(listEffFDUnc, random_bools) if b]
            # Keep 1 element every 3 '1in3' is in systematics
            if '1in3' in systematics:
                listRawYield     = [x for i, x in enumerate(listRawYield) if i % 3 == 0]
                listRawYieldUnc  = [x for i, x in enumerate(listRawYieldUnc) if i % 3 == 0]
                listEffPrompt    = [x for i, x in enumerate(listEffPrompt) if i % 3 == 0]
                listEffPromptUnc = [x for i, x in enumerate(listEffPromptUnc) if i % 3 == 0]
                listEffFD        = [x for i, x in enumerate(listEffFD) if i % 3 == 0]
                listEffFDUnc     = [x for i, x in enumerate(listEffFDUnc) if i % 3 == 0]
            # Keep 1 element every 4 '1in4' is in systematics
            if '1in4' in systematics:
                listRawYield     = [x for i, x in enumerate(listRawYield) if i % 4 == 0]
                listRawYieldUnc  = [x for i, x in enumerate(listRawYieldUnc) if i % 4 == 0]
                listEffPrompt    = [x for i, x in enumerate(listEffPrompt) if i % 4 == 0]
                listEffPromptUnc = [x for i, x in enumerate(listEffPromptUnc) if i % 4 == 0]
                listEffFD        = [x for i, x in enumerate(listEffFD) if i % 4 == 0]
                listEffFDUnc     = [x for i, x in enumerate(listEffFDUnc) if i % 4 == 0]

        nSets = len(listRawYield)
        logger.info('Pt: %.1f-%.1f, iPt: %d, number of eff files: %d', ptMin, ptMax, iPt + 1, len(listEffPrompt))
        for i in range(len(listEffPrompt)):
            logger.debug('(%d, %d) Eff Prompt: %.6f    Eff FD: %.6f    Raw Yield: %.2f', oCuts[i], i + 1, listEffPrompt[i], listEffFD[i], listRawYield[i])

        corrYields, covMatrixCorrYields, chiSquare, matrices = \
            GetMinimisation(listEffPrompt, listEffFD, listRawYield, listEffPromptUnc, listEffFDUnc, listRawYieldUnc)

        hCorrYieldPrompt.SetBinContent(iPt+1, corrYields.item(0))
        hCorrYieldPrompt.SetBinError(iPt+1, np.sqrt(covMatrixCorrYields.item(0, 0)))
        hCorrYieldFD.SetBinContent(iPt+1, corrYields.item(1))
        hCorrYieldFD.SetBinError(iPt+1, np.sqrt(covMatrixCorrYields.item(1, 1)))

        for covElem in product(range(2), range(2)):
            hCovCorrYields[covElem[0]][covElem[1]].SetBinContent(iPt+1, covMatrixCorrYields.item(covElem))
            hCovCorrYields[covElem[0]][covElem[1]].SetBinError(iPt+1, 0.)

        ptString = f'pT{ptMin:.1f}_{ptMax:.1f}'
        commonString = f'{ptMin:.1f} < #it{{p}}_{{T}} < {ptMax:.1f}  GeV/#it{{c}};cut set'
        hRawYieldsVsCut.append(TH1F(f'hRawYieldsVsCutPt_{ptString}',         f'{commonString};raw yield',           nSets, 0.5, nSets + 0.5))
        hRawYieldsVsCutReSum.append(TH1F(f'hRawYieldsVsCutReSum_{ptString}', f'{commonString};raw yield',           nSets, 0.5, nSets + 0.5))
        hRawYieldPromptVsCut.append(TH1F(f'hRawYieldPromptVsCut_{ptString}', f'{commonString};raw yield',           nSets, 0.5, nSets + 0.5))
        hRawYieldFDVsCut.append(TH1F(f'hRawYieldFDVsCut_{ptString}',         f'{commonString};raw yield',           nSets, 0.5, nSets + 0.5))
        hEffPromptVsCut.append(TH1F(f'hEffPromptVsCut_{ptString}',           f'{commonString};efficiency',          nSets, 0.5, nSets + 0.5))
        hEffFDVsCut.append(TH1F(f'hEffFDVsCut_{ptString}',                   f'{commonString};efficiency',          nSets, 0.5, nSets + 0.5))
        hPromptFracVsCut.append(TH1F(f'hPromptFracVsCut_{ptString}',         f'{commonString};#it{{f}}_{{prompt}}', nSets, 0.5, nSets + 0.5))
        hFDFracVsCut.append(TH1F(f'hFDFracVsCut_{ptString}',                 f'{commonString};#it{{f}}_{{FD}}',     nSets, 0.5, nSets + 0.5))

        SetObjectStyle(hRawYieldsVsCut[iPt],      linecolor=kBlack,     markercolor=kBlack, markerstyle=kFullCircle)
        SetObjectStyle(hRawYieldsVsCutReSum[iPt], linecolor=kGreen+2)
        SetObjectStyle(hRawYieldPromptVsCut[iPt], color=kRed+1,         fillcolor=kRed+1,   markerstyle=kOpenCircle, fillalpha=0.3, fillstyle=3145)
        SetObjectStyle(hRawYieldFDVsCut[iPt],     color=kAzure+4,       fillcolor=kAzure+4, markerstyle=kOpenSquare, fillalpha=0.3, fillstyle=3154)
        SetObjectStyle(hEffPromptVsCut[iPt],      color=kRed+1,         markerstyle=kFullCircle)
        SetObjectStyle(hEffFDVsCut[iPt],          color=kAzure+4,       markerstyle=kFullSquare)
        SetObjectStyle(hPromptFracVsCut[iPt],     color=kRed+1,         markerstyle=kFullCircle)
        SetObjectStyle(hFDFracVsCut[iPt],         color=kAzure+4,       markerstyle=kFullSquare)

        hCorrMatrixCutSets.append(TH2F(f'hCorrMatrixCutSets_{ptString}', f'{commonString};cut set', 
                                       nSets, 0.5, nSets + 0.5, nSets, 0.5, nSets + 0.5))
        
        for mEl in product(range(nSets), range(nSets)):
            hCorrMatrixCutSets[iPt].SetBinContent(mEl[0]+1, mEl[1]+1, matrices['corrMatrix'].item(mEl[0], mEl[1]))

        for iCutSet, (rawY, effP, effF, rawYunc, effPunc, effFunc) in enumerate(zip(listRawYield, listEffPrompt, listEffFD,
                                                                                listRawYieldUnc, listEffPromptUnc,
                                                                                listEffFDUnc)):
            # efficiency
            hEffPromptVsCut[iPt].SetBinContent(iCutSet+1, effP)
            hEffPromptVsCut[iPt].SetBinError(iCutSet+1, effPunc)
            hEffFDVsCut[iPt].SetBinContent(iCutSet+1, effF)
            hEffFDVsCut[iPt].SetBinError(iCutSet+1, effFunc)

            # raw yields (including prompt and non-prompt raw yields)
            hRawYieldsVsCut[iPt].SetBinContent(iCutSet+1,       rawY)
            hRawYieldsVsCut[iPt].SetBinError(iCutSet+1,         rawYunc)
            hRawYieldPromptVsCut[iPt].SetBinContent(iCutSet+1,  corrYields.item(0) * effP)
            hRawYieldPromptVsCut[iPt].SetBinError(iCutSet+1,    np.sqrt(covMatrixCorrYields.item(0, 0)) * effP)
            hRawYieldFDVsCut[iPt].SetBinContent(iCutSet+1,      corrYields.item(1) * effF)
            hRawYieldFDVsCut[iPt].SetBinError(iCutSet+1,        np.sqrt(covMatrixCorrYields.item(1, 1)) * effF)
            hRawYieldsVsCutReSum[iPt].SetBinContent(iCutSet+1,  hRawYieldPromptVsCut[iPt].GetBinContent(iCutSet+1) +
                                                                hRawYieldFDVsCut[iPt].GetBinContent(iCutSet+1))

            # prompt fraction
            fPrompt    = effP * corrYields.item(0) / (effP * corrYields.item(0) + effF * corrYields.item(1))
            defPdeNP   = (effP * (effP * corrYields.item(0) + effF * corrYields.item(1)) - effP**2 * corrYields.item(0)) \
                       / (effP * corrYields.item(0) + effF * corrYields.item(1))**2
            defPdeNF   = - effF * effP * corrYields.item(0) / (effP * corrYields.item(0) + effF * corrYields.item(1))**2
            fPromptUnc = np.sqrt(defPdeNP**2 * covMatrixCorrYields.item(0, 0) +
                                defPdeNF**2 * covMatrixCorrYields.item(1, 1) +
                                2 * defPdeNP * defPdeNF * covMatrixCorrYields.item(1, 0))

            # feed-down fraction
            fFD      = effF * corrYields.item(1) / (effP * corrYields.item(0) + effF * corrYields.item(1))
            defFdeNF = (effF * (effF * corrYields.item(1) + effP * corrYields.item(0)) - effF**2 * corrYields.item(1)) \
                     / (effP * corrYields.item(0) + effF * corrYields.item(1))**2
            defFdeNP = - effF * effP * corrYields.item(1) / (effP * corrYields.item(0) + effF * corrYields.item(1))**2
            fFDUnc   = np.sqrt(defFdeNF**2 * covMatrixCorrYields.item(1, 1) +
                            defFdeNP**2 * covMatrixCorrYields.item(0, 0) +
                            2 * defFdeNF * defFdeNP * covMatrixCorrYields.item(1, 0))

            hPromptFracVsCut[iPt].SetBinContent(iCutSet+1, fPrompt)
            hPromptFracVsCut[iPt].SetBinError(iCutSet+1, fPromptUnc)
            hFDFracVsCut[iPt].SetBinContent(iCutSet+1, fFD)
            hFDFracVsCut[iPt].SetBinError(iCutSet+1, fFDUnc)

        if iPt == 0:
            legDistr = TLegend(0.45, 0.68, 0.75, 0.89)
            legDistr.SetFillStyle(0)
            legDistr.SetBorderSize(0)
            legDistr.SetTextSize(0.045)

            legEff = TLegend(0.2, 0.2, 0.4, 0.4)
            legEff.SetFillStyle(0)
            legEff.SetBorderSize(0)
            legEff.SetTextSize(0.045)

            legFrac = TLegend(0.2, 0.79, 0.4, 0.89)
            legFrac.SetFillStyle(0)
            legFrac.SetBorderSize(0)
            legFrac.SetTextSize(0.045)

            latInfo = TLatex()
            latInfo.SetNDC()
            latInfo.SetTextSize(0.045)
            latInfo.SetTextFont(42)
            latInfo.SetTextColor(1)

            legDistr.AddEntry(hRawYieldsVsCut[iPt],      'Measured raw yield',  'lpe')
            legDistr.AddEntry(hRawYieldPromptVsCut[iPt], 'Prompt',              'f')
            legDistr.AddEntry(hRawYieldFDVsCut[iPt],     'Non-prompt',          'f')
            legDistr.AddEntry(hRawYieldsVsCutReSum[iPt], 'Prompt + non-prompt', 'l')
            legEff.AddEntry(hEffPromptVsCut[iPt],        'Prompt',              'lpe')
            legEff.AddEntry(hEffFDVsCut[iPt],            'Non-prompt',          'lpe')
            legFrac.AddEntry(hPromptFracVsCut[iPt],      'Prompt',              'lpe')
            legFrac.AddEntry(hFDFracVsCut[iPt],          'Non-prompt',          'lpe')

        cFinalResPt.append(TCanvas(f'cFinalRes_{ptString}', '', 800, 800))
        cFinalResPt[-1].Divide(2, 2)
        # top-left pad: correlation
        cFinalResPt[-1].cd(1).SetRightMargin(0.14)
        hCorrMatrixCutSets[iPt].Draw('colz text')
        # top-right: template
        hFrameDistr = cFinalResPt[-1].cd(2).DrawFrame(0.5, 0., nSets + 0.5, hRawYieldsVsCut[iPt].GetMaximum() * 1.2,
                                                      f'{commonString};raw yield')
        hFrameDistr.GetYaxis().SetDecimals()
        hRawYieldsVsCut[iPt].Draw('same')
        hRawYieldPromptVsCut[iPt].DrawCopy('histsame')
        hRawYieldFDVsCut[iPt].DrawCopy('histsame')
        hRawYieldsVsCutReSum[iPt].Draw('same')
        legDistr.Draw()
        #latInfo.DrawLatex(0.47, 0.65, f'#chi^{{2}} / ndf = {chiSquare:.3f}') # DO NOT TRUST CHI2 IN RUN 3
        # bottom-left: efficiency
        cFinalResPt[-1].cd(3).DrawFrame(0.5, hEffPromptVsCut[iPt].GetMinimum()/5, nSets + 0.5, 1., f'{commonString};efficiency')
        cFinalResPt[-1].cd(3).SetLogy()
        hEffPromptVsCut[iPt].DrawCopy('same')
        hEffFDVsCut[iPt].DrawCopy('same')
        legEff.Draw()
        # bottom-right: fraction
        cFinalResPt[-1].cd(4).DrawFrame(0.5, 0., nSets + 0.5, 1.8, f'{commonString};fraction')
        hPromptFracVsCut[iPt].DrawCopy('Esame')
        hFDFracVsCut[iPt].DrawCopy('Esame')
        legFrac.Draw()
        cFinalResPt[-1].Update()

        # fill the canvas with all pt results
        topPadIndex = iPt + 1*(1 + iPt) + 6*(iPt // 3)
        bottomPadIndex = topPadIndex + 6
        cFinalResAllPt.cd(topPadIndex)
        hCorrMatrixCutSets[iPt].Draw('colz text')
        hFrameDistrAllPt = cFinalResAllPt.cd(topPadIndex+1).DrawFrame(0.5, 0., nSets + 0.5, hRawYieldsVsCut[iPt].GetMaximum() * 1.2,
                                    f'{commonString};raw yield')
        hFrameDistrAllPt.GetYaxis().SetDecimals()
        hRawYieldsVsCut[iPt].Draw('same')
        hRawYieldPromptVsCut[iPt].DrawCopy('histsame')
        hRawYieldFDVsCut[iPt].DrawCopy('histsame')
        hRawYieldsVsCutReSum[iPt].Draw('same')
        legDistr.Draw()
        #latInfo.DrawLatex(0.47, 0.65, f'#chi^{{2}} / ndf = {chiSquare:.3f}') # DO NOT TRUST CHI2 IN RUN 3
        # bottom-left: efficiency
        cFinalResAllPt.cd(bottomPadIndex).DrawFrame(0.5, hEffPromptVsCut[iPt].GetMinimum()/5, nSets + 0.5, 1., f'{commonString};efficiency')
        cFinalResAllPt.cd(bottomPadIndex).SetLogy()
        hEffPromptVsCut[iPt].DrawCopy('same')
        hEffFDVsCut[iPt].DrawCopy('same')
        legEff.Draw()
        # bottom-right: fraction
        cFinalResAllPt.cd(bottomPadIndex+1).DrawFrame(0.5, 0., nSets + 0.5, 1.8, f'{commonString};fraction')
        hPromptFracVsCut[iPt].DrawCopy('Esame')
        hFDFracVsCut[iPt].DrawCopy('Esame')
        legFrac.Draw()
        cFinalResAllPt.Update()

    nPtBins = hCorrYieldPrompt.GetNbinsX()
    cCorrYield = TCanvas('cCorrYield', '', 800, 800)
    cCorrYield.DrawFrame(hCorrYieldPrompt.GetBinLowEdge(1), 1.,
                        hCorrYieldPrompt.GetBinLowEdge(nPtBins) + hCorrYieldPrompt.GetBinWidth(nPtBins),
                        hCorrYieldPrompt.GetMaximum() * 1.2, ';#it{p}_{T} (GeV/#it{c});corrected yield')
    cCorrYield.SetLogy()
    hCorrYieldPrompt.Draw('same')
    hCorrYieldFD.Draw('same')
    legEff.Draw()

    outDir = output_dir or (os.path.join(os.path.dirname(inputPath), 'cutVar') if not systematics else \
             os.path.join(os.path.dirname(inputPath), f'cutVar_{systematics}'))
    os.makedirs(outDir, exist_ok=True)
    outFileName = os.path.join(outDir, 'cutVar.root')
    outFile = TFile(outFileName, 'recreate')
    cCorrYield.Write()
    hCorrYieldPrompt.Write()
    hCorrYieldFD.Write()
    for covElem in product(range(2), range(2)):
        hCovCorrYields[covElem[0]][covElem[1]].Write()
    for iPt, (ptmin, ptmax) in enumerate(zip(ptmins, ptmaxs)):
        logger.info('Saving cut variation results for pt %.1f-%.1f GeV/c', ptmin, ptmax)
        outFile.mkdir(f"pt{ptmin:.1f}_{ptmax:.1f}")
        outFile.cd(f"pt{ptmin:.1f}_{ptmax:.1f}")
        cFinalResPt[iPt].Write()
        hRawYieldsVsCut[iPt].Write()
        hRawYieldPromptVsCut[iPt].Write()
        hRawYieldFDVsCut[iPt].Write()
        hRawYieldsVsCutReSum[iPt].Write()
        hEffPromptVsCut[iPt].Write()
        hEffFDVsCut[iPt].Write()
        hPromptFracVsCut[iPt].Write()
        hFDFracVsCut[iPt].Write()
        hCorrMatrixCutSets[iPt].Write()
    outFile.Close()

    for iPt in range(len(ptmins)):
        if iPt == 0:
            cFinalResPt[iPt].SaveAs(f'{outDir}/FinalResPt.pdf[')
        cFinalResPt[iPt].SaveAs(f'{outDir}/FinalResPt.pdf')
        if iPt == hRawYields[0].GetNbinsX() - 1:
            cFinalResPt[iPt].SaveAs(f'{outDir}/FinalResPt.pdf]')
        cFinalResPt[iPt].SaveAs(f'{outDir}/FinalResPt_pt{ptmins[iPt]}_{ptmaxs[iPt]}.png')
    cFinalResAllPt.SaveAs(f'{outDir}/FinalResAllPt.png')
    cFinalResAllPt.SaveAs(f'{outDir}/FinalResAllPt.pdf')
