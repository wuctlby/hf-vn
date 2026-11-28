"""Efficiencies with matching reconstructed/generated side acceptance."""
import argparse
from pathlib import Path
import shutil
from utils_common import bin_label, open_yaml, run_directory
from utils_label import SIDES
from utils_eff import compute_eff
from utils_log import elapsed, logger
from ROOT import TFile  # pylint: disable=import-error,no-name-in-module

# proj_mc writes these ROOT names (matching src/); compute_eff expects the dev key names.
INPUT_HISTOS = {
    'hRecoPrompt': 'hPromptPt',
    'hRecoFD': 'hFDPt',
    'hGenPrompt': 'hPromptGenPt',
    'hGenFD': 'hFDGenPt',
}


def compute_efficiency(config_path, inputFile, model="regular"):
    """Compute efficiencies from a regular or charm_bulk MC projection."""
    config = open_yaml(config_path)
    filename = Path(inputFile).name.replace('proj', 'eff', 1)

    #_____________________________________________________________________________________
    # regular model
    if model == "regular":
        ptBins = config["ptbins"]
        with TFile(inputFile, "READ") as f:
            inputHistos = []
            for ptMin, ptMax in zip(ptBins[:-1], ptBins[1:]):
                histos = {}
                for key, name in INPUT_HISTOS.items():
                    histos[key] = f.Get(f"{bin_label(ptMin, ptMax)}/{name}")
                inputHistos.append(histos)
            outputHistos, cEff = compute_eff(ptBins, inputHistos)
        outFileName = run_directory(config) / 'effs' / filename
        write_efficiency(outFileName, outputHistos, cEff)
        logger.info('Computed efficiencies -> %s (%s)', outFileName, elapsed())

    #_____________________________________________________________________________________
    # charm bulk model
    elif model == "charm_bulk":
        ptBins = config["ptbins"]
        meanPtBins = config.get("projections", {}).get("proj_data_charmbulk", {}).get("selections", {}).get("meanPtBins")
        if meanPtBins is None:
            raise ValueError("meanPtBins must be defined in the config for charm_bulk model")

        # compute efficiencies for each side and save to effs/<side>/eff_XX.root
        for side in SIDES:
            outFileName = run_directory(config) / 'effs' / side / filename
            with TFile(inputFile, "READ") as f:
                inputHistos = []
                for ptMin, ptMax in zip(ptBins[:-1], ptBins[1:]):
                    histos = {}
                    for key, name in INPUT_HISTOS.items():
                        histos[key] = f.Get(f"{bin_label(ptMin, ptMax)}/{side}/{name}")
                    inputHistos.append(histos)
                outputHistos, cEff = compute_eff(ptBins, inputHistos)
            write_efficiency(outFileName, outputHistos, cEff)

            #copy the side efficiency to all mean-pT ranges, effs/<side>/meanpT_<range>/eff_XX.root
            for low, high in zip(meanPtBins[:-1], meanPtBins[1:]):
                range_dir = run_directory(config) / 'effs' / side / bin_label(low, high, 100)
                range_dir.mkdir(parents=True, exist_ok=True)
                shutil.copy2(outFileName, range_dir / filename)
        logger.info('Computed charm_bulk efficiencies for %s (%s)', filename, elapsed())
    else:
        raise ValueError(f'Unknown efficiency model: {model}')

def write_efficiency(output_file, histograms, canvas):
    """Save the six efficiency histograms and the efficiency plot."""
    output_file = Path(output_file)
    output_file.parent.mkdir(parents=True, exist_ok=True)
    with TFile(str(output_file), 'RECREATE') as output:
        for name, histogram in histograms.items():
            output.WriteTObject(histogram, name)
    canvas.SaveAs(str(output_file.with_suffix('.pdf')))
    canvas.Close()

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config')
    parser.add_argument('projection')
    parser.add_argument('--model', choices=('regular', 'charm_bulk'), default='charm_bulk')
    arguments = parser.parse_args()
    compute_efficiency(arguments.config, arguments.projection, model=arguments.model)
