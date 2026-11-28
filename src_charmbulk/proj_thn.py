"""Project the configured DATA, MC and bulk processes."""
import argparse
from pathlib import Path
import ROOT

from utils_common import open_yaml, run_directory
from utils_log import elapsed, logger
import utils_proj_data
import utils_proj_mc

import inspect
UTILS_PROJ = {}
for module in (utils_proj_data, utils_proj_mc):
    for name, func in inspect.getmembers(module, inspect.isfunction):
        if name.startswith('proj_'):
            UTILS_PROJ[name] = func

GLOBAL_PROCESSES = ['proj_data_bulk']

def project(config_path, cutset_path=None, output_dir=None, process_names=None):
    """Master of projections for the configured processes
    - if `cutset_path` is None: isolated processes from cutset loop (global) are run 
    - if `process_names` is given: only explicitly listed processes are run,
        easily allowing to test a new process 
    """
    ROOT.TH1.AddDirectory(False)

    ### CONFIG
    config = open_yaml(config_path)
    cutset = open_yaml(cutset_path)
    if cutset and (cutset['Pt']['min'] != config['ptbins'][:-1] or cutset['Pt']['max'] != config['ptbins'][1:]):
        raise ValueError('Cutset pT bins do not match analysis pT bins')

    # SELECT PROCESSES TO RUN
    operations = config.get('operations', {})
    processes = config.get('projections', {})
    selected_processes = {}
    enabled_ops = ('proj_data', 'proj_mc') if process_names else tuple(
                    op for op in ('proj_data', 'proj_mc') if operations.get(op, False))
    if not enabled_ops:
        raise ValueError('No projection operations enabled in config')
    for name, cfg in processes.items():
        # skip processes not in the enabled operations
        if not name.startswith(enabled_ops):
            continue
        # skip processes not explicitly requested
        if process_names and name not in process_names: 
            continue

        # skip processes that are run outside the cutset loop, or skip global processes that are run inside the cutset loop
        is_global = name in GLOBAL_PROCESSES
        # - When cutset is given: ONLY run cutset-dependent processes
        # - When cutset is None: ONLY run global (bulk) processes
        if (cutset is not None and is_global) or (cutset is None and not is_global): 
            continue

        if name not in UTILS_PROJ:
            raise ValueError(f"Unknown projection process '{name}' (not found in utils modules)")

        selected_processes[name] = cfg

    # CREATE OUTPUT DIRECTORY
    projs_dir = (Path(output_dir) if output_dir else run_directory(config)) / 'projs'
    projs_dir.mkdir(parents=True, exist_ok=True)
    icutset = f'{int(cutset["icutset"]):02d}' if cutset else "global"

    # RUN EACH SELECTED PROCESS (data and MC in separate subdirs)
    for name, process_cfg in selected_processes.items():
        if name in GLOBAL_PROCESSES:
            UTILS_PROJ[name](config, process_cfg)
            logger.info('Projected %s (%s)', name, elapsed())
            continue
        subdir = 'proj_data' if name.startswith('proj_data') else 'proj_mc'
        proc_dir = projs_dir / subdir
        proc_dir.mkdir(parents=True, exist_ok=True)
        output_path = proc_dir / f'proj_{icutset}.root'
        with ROOT.TFile.Open(str(output_path), 'RECREATE') as output:
            UTILS_PROJ[name](config, process_cfg, cutset, output)
        logger.info('Projected %s (%s)', output_path, elapsed())

    return projs_dir

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config')
    parser.add_argument('-cc', '--cutsetConfig')
    parser.add_argument('-o', '--outputDir')
    parser.add_argument('--process', nargs='+', help='Run only these configured process names')
    arguments = parser.parse_args()
    project(arguments.config, cutset_path=arguments.cutsetConfig if arguments.cutsetConfig else None,
            output_dir=arguments.outputDir, process_names=arguments.process)
