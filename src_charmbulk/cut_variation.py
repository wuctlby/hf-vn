"""Cut variation: minimise corrected prompt / feed-down yields across cutsets.

Mirrors ``efficiencies.py``: the numerics are reused from
``utils_cutvar.minimise_chi2`` (as in dev), and this master only resolves the
inputs for the requested layout before calling it.

  regular     raw_yields/raw_yields_XX.root + effs/eff_XX.root -> cutVar/cutVar.root
  charm_bulk  raw_yields/<side>/<range>/... + effs/<side>/<range>/... -> cutVar/<side>/<range>/cutVar.root
"""
import argparse
import sys

from alive_progress import alive_bar
import ROOT

from utils_common import (bin_label, cutset_paths, get_object, open_yaml, run_directory)
from utils_label import SIDES
from utils_log import elapsed, logger
from utils_cutvar import minimise_chi2


def cut_variation(config, model='charm_bulk'):
    """Run cut variation for a regular or charm_bulk layout."""
    config = open_yaml(config)
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    run = run_directory(config)
    cutsets = cutset_paths(config)
    suffixes = [cutset.stem.removeprefix('cutset_') for cutset in cutsets]
    ptmins, ptmaxs = config['ptbins'][:-1], config['ptbins'][1:]

    if model == 'regular':
        #TODO: funtionlize all the output paths, like run_directory, cutset_paths
        raw_yield_files = [run / 'raw_yields' / f'raw_yields_{suffix}.root' for suffix in suffixes]
        efficiency_files = [run / 'effs' / f'eff_{suffix}.root' for suffix in suffixes]
        run_minimisation(config, ptmins, ptmaxs, raw_yield_files, efficiency_files,
                         cutsets, run / 'cutVar')
        logger.info('Finished cut variation (regular) in %s', elapsed())
    elif model == 'charm_bulk':
        edges = config.get("projections", {}).get("proj_data_charmbulk", {}).get("selections", {}).get("meanPtBins")
        total = len(SIDES) * (len(edges) - 1)
        done = 0
        with alive_bar(total, title='cut_variation', receipt=False,
                       disable=not sys.stdout.isatty()) as bar:
            for side in SIDES:
                for low, high in zip(edges[:-1], edges[1:]):
                    label = bin_label(low, high, 100)
                    raw_yield_files = [run / 'raw_yields' / side / label / f'raw_yields_{suffix}.root'
                                       for suffix in suffixes]
                    efficiency_files = [run / 'effs' / side / label / f'eff_{suffix}.root'
                                        for suffix in suffixes]
                    run_minimisation(config, ptmins, ptmaxs, raw_yield_files, efficiency_files,
                                     cutsets, run / 'cutVar' / side / label)
                    done += 1
                    bar.text(f'{side}/{label}')
                    bar()
                    if not sys.stdout.isatty():
                        print(f'[STATUS] {done}/{total} {side}/{label}', flush=True)
        logger.info('Finished cut variation (%d selections) in %s', total, elapsed())
    else:
        raise ValueError(f'Unknown cut variation model: {model}')


def run_minimisation(config, ptmins, ptmaxs, raw_yield_files, efficiency_files, cutsets, output_directory):
    """Load one ordered set of yields/efficiencies and run dev's minimisation on it.

    Side and mean-pT labels are already resolved by the caller; the cutset YAML
    files are shared across every side and range.
    """
    if not len(raw_yield_files) == len(efficiency_files) == len(cutsets):
        raise ValueError('Raw yields, efficiencies and cutsets must correspond one-to-one')
    if len(cutsets) < 3:
        raise ValueError('Cut variation needs at least three distinct cutsets')
    for path in raw_yield_files + efficiency_files:
        if not path.is_file():
            raise FileNotFoundError(path)

    raw_yields, prompt_efficiencies, feeddown_efficiencies = [], [], []
    for raw_file, efficiency_file in zip(raw_yield_files, efficiency_files):
        with ROOT.TFile.Open(str(raw_file), 'READ') as source:
            hRawYields = get_object(source, 'hRawYields').Clone()
            hRawYields.SetDirectory(0)
            raw_yields.append(hRawYields)
        with ROOT.TFile.Open(str(efficiency_file), 'READ') as source:
            hEffPrompt = get_object(source, 'hEffPrompt').Clone()
            hEffFD = get_object(source, 'hEffFD').Clone()
            hEffPrompt.SetDirectory(0)
            hEffFD.SetDirectory(0)
            prompt_efficiencies.append(hEffPrompt)
            feeddown_efficiencies.append(hEffFD)
    minimise_chi2(config, ptmins, ptmaxs, raw_yields, prompt_efficiencies, feeddown_efficiencies,
                  str(output_directory), list(map(str, cutsets)), None,
                  output_dir=str(output_directory))

    return output_directory / 'cutVar.root'


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config')
    parser.add_argument('--model', choices=('regular', 'charm_bulk'), default='charm_bulk',
                        help='File layout: regular (flat raw_yields/effs) or charm_bulk (side x mean-pT)')
    arguments = parser.parse_args()
    cut_variation(arguments.config, model=arguments.model)
