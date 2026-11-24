"""Per-file threaded preprocessing, pT splitting and apply pre-selection"""
from array import array
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import subprocess
import ROOT
import os
from shutil import copyfile
import yaml
from utils_thn import set_range, preserve_ranges, get_sparse, apply_selections, get_sparse_dict, select_mc_category
from utils_common import bin_label, run_directory
from utils_list import list_files


def process_file(config, input, filename, job_name, output):
    produced = set()
    nPtBins = len(config['ptbins']) - 1
    particle = config.get('Dmeson', 'Dzero')
    with ROOT.TFile.Open(str(filename), 'READ') as AR:
        for name in input['sparses']:
            ### LOAD SPARSE AND AXES ###
            if name == 'CharmBulk':
                sparse, axes = get_sparse(AR, name='CharmBulk', particle=particle, preprocessed=False)
                kept_axes = [axes[variable] for variable in get_sparse_dict('hCharmBulk', 'Dzero')]
                datatype, destination, object_name = 'DATA', 'CharmBulk', 'hCharmBulk'
            elif name == 'Bulk':
                sparse, axes = get_sparse(AR, name='Bulk', particle=particle, preprocessed=False)
                kept_axes = list(range(sparse.GetNdimensions())) # no axis selection for Bulk sparse
                datatype, destination, object_name = 'DATA', 'Bulk', 'hBulk'
            elif name in ('RecoPrompt', 'RecoFD', 'RecoRefl', 'RecoReflPrompt','RecoReflFD', 'GenPrompt', 'GenFD'):
                sparse, axes = get_sparse(AR, name, particle, preprocessed=False)
                kept_axes = list(range(sparse.GetNdimensions())) # no axis selection for MC sparse
                datatype, destination, object_name = 'MC', name, f'hSparse{name}'
            else:
                raise ValueError(f'Unknown preprocess sparse: {name}')

            ### APPLY SELECTIONS AND SPLIT BY PT ###
            for index, (low, high) in enumerate(zip(config['ptbins'][:-1], config['ptbins'][1:])):
                if name == 'Bulk' and index: # no pt splitting for Bulk sparse
                    continue

                folder = 'bulk' if name == 'Bulk' else bin_label(low, high)
                #### <output>/<ptbin|bulk>/<DATA|MC>/jobs/AnalysisResults_<input_index>_<file_index>.root ####
                directory = output / folder / datatype / 'jobs'
                directory.mkdir(parents=True, exist_ok=True)
                path = directory / f'{job_name}.root'
                with preserve_ranges(sparse):
                    if datatype == 'MC':
                        select_mc_category(sparse, axes, name)
                    if 'Pt' in axes:  # Bulk is an event sparse
                        set_range(sparse, axes, 'Pt', [low, high])
                    apply_selections(sparse, axes, input.get('selections'), index, nPtBins)
                    reduced = sparse.Projection(len(kept_axes), array('i', kept_axes), 'EO') # error and full original axis ranges
                    # First sparse in this job replaces the old file; later sparses append to it.
                    with ROOT.TFile.Open(str(path), 'UPDATE' if path in produced else 'RECREATE') as result:
                        target = result.GetDirectory(destination) or result.mkdir(destination)
                        target.WriteTObject(reduced, object_name, 'Overwrite')
                produced.add(path)
    return produced


def preprocess(config_path, workers=None):
    if workers is None:
        workers = max(1, (os.cpu_count() or 1) // 3)
    ROOT.EnableThreadSafety()
    ROOT.TH1.AddDirectory(False)
    
    with open(config_path, 'r') as cfg:
        config = yaml.safe_load(cfg)
    output = run_directory(config) / 'preprocess'
    output.mkdir(parents=True, exist_ok=True)
    tasks, manifest = [], []
    with ThreadPoolExecutor(max_workers=workers) as executor:
        for input_index, input in enumerate(config['preprocess']['inputs']):
            files = list_files(input['files'], suffix='.root')
            manifest.extend(files)
            for file_index, filename in enumerate(files):
                name = f'AnalysisResults_{input_index}_{file_index}'
                tasks.append(executor.submit(process_file, config, input, filename, name, output))
        paths = {path for task in tasks for path in task.result()}

    # Merge only this invocation, never stale files from earlier runs
    groups = {}
    for path in sorted(paths):
        groups.setdefault(path.parent.parent, []).append(path)
    for directory, files in groups.items():
        folder = directory.parent.name
        destination = directory / f'AnalysisResults_{folder}.root'
        temporary = destination.with_suffix('.partial.root')
        filelist = directory / 'files_to_hadd.txt'
        filelist.write_text(''.join(f'{path}\n' for path in files))
        with (directory / 'log_merge.txt').open('w') as log:
            subprocess.run(['hadd', '-f', str(temporary), '@' + str(filelist)],
                           stdout=log, stderr=subprocess.STDOUT, check=True)
        temporary.replace(destination)
    (output / 'inputs.txt').write_text('\n'.join(manifest) + '\n')
    saved_config = output / 'config.yaml'
    if Path(config_path).resolve() != saved_config.resolve():
        copyfile(config_path, saved_config)
    print(f'Preprocessed {len(tasks)} file jobs into {len(groups)} merged files', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('config', help="Config")
    parser.add_argument('-w', '--workers', type=int)
    arguments = parser.parse_args()
    preprocess(arguments.config, arguments.workers)
