import os
import math
from pathlib import Path
import yaml
from array import array
import ROOT
from ROOT import TFile, TH1D, TH2D
ROOT.gErrorIgnoreLevel = ROOT.kWarning

# Repository layout (single source of truth).  Moving the analysis source into
# a different folder only requires changing SRC_CHARMBULK here.
SRC_CHARMBULK = Path(__file__).resolve().parent   # src_charmbulk/
REPO = SRC_CHARMBULK.parent                         # dev-v0pT/

def check_edges(edges):
    """Return bin edges if finite and strictly increasing, else raise."""
    if len(edges) < 2 or not all(math.isfinite(float(v)) for v in edges) or any(
            high <= low for low, high in zip(edges[:-1], edges[1:])):
        raise ValueError(f'Expected finite, increasing bin edges: {edges}')
    return edges

def mean_pt_bins(config):
    """Mean-pT bin edges from the charm-bulk data projection."""
    mpb_cfg = config.get('projections', {}).get('proj_data_bulk', {}).get('meanPtBins', {})

    if mpb_cfg is None:
        raise ValueError('Missing meanPtBins configuration in projections.proj_data_bulk')
    if isinstance(mpb_cfg, dict):
        mpb_cfg['quantile_levels'] = mpb_cfg.get('quantile_levels', [0.0015, 0.9985])
        mpb_cfg['source'] = mpb_cfg.get('source', 'sym')
        mpb_cfg['nbins'] = mpb_cfg.get('nbins', 8)
    elif isinstance(mpb_cfg, int):
        mpb_cfg = {'nbins': mpb_cfg, 'quantile_levels': [0.0015, 0.9985], 'source': 'sym'}
    else:
        raise ValueError(f'Invalid meanPtBins configuration: {mpb_cfg}')

    run = run_directory(config)
    edges = run / 'mean_pt_bins' / 'edges.yml'
    with open(edges, 'r') as f:
        edges = yaml.safe_load(f)
    if edges['quantile_levels'] != mpb_cfg['quantile_levels']:
        raise ValueError(f'Quantile levels mismatch: {edges["quantile_levels"]} vs {mpb_cfg["quantile_levels"]}')
    if edges['nbins'] != mpb_cfg['nbins']:
        raise ValueError(f'Number of bins mismatch: {edges["nbins"]} vs {mpb_cfg["nbins"]}')

    return check_edges(edges['sources'][mpb_cfg['source']]['edges'])

def open_root(path, mode='READ'): # what's the benifit of this function?  it just wraps TFile.Open and raises OSError on failure
    """Open a ROOT file and raise OSError on failure."""
    source = TFile.Open(str(path), mode)
    if not source or source.IsZombie():
        raise OSError(f'Cannot open ROOT file: {path}')
    return source

def get_object(source, path): # what's the benefit of this function?  it just wraps TFile.Get and raises KeyError on failure. And if the object is not found, it returns TObject instead of None
    """Return the object at ``path`` from a ROOT file, raising KeyError if absent."""
    value = source.Get(path)
    if not value:
        raise KeyError(f'{path} missing in {source.GetName()}')
    return value

def bin_label(low, high, scale=10, name='pt'):
    """Generate a label for a bin with given low and high edges.
    The label is of the form `<name>_<low>_<high>`, scaled by the given scale factor and formatted to avoid decimal points.
    Args:
        low (float): The lower edge of the pT bin.
        high (float): The upper edge of the pT bin.
        scale (int, optional): A scaling factor to apply to the edges before formatting. Defaults to 10.
        name (str, optional): The name to use in the label. Defaults to 'pt'.
    Returns:
        str: A string label for the given bin.
    """
    def encode(value):
        number = round(value * scale, 8)
        return f'{number:g}'.replace('.', 'd')
    return f'{name}_{encode(low)}_{encode(high)}'

def run_directory(config):
    root = os.environ.get('CAS_RUNNER_ROOT')
    if root:
        return Path(root)
    return Path(config['outdir']) / f"cutvar_{config.get('suffix', '')}"

def cutset_paths(config):
    directory = run_directory(config) / 'cutsets'
    manifest = directory / 'files.txt'
    return ([directory / name for name in manifest.read_text().splitlines()]
            if manifest.exists() else sorted(directory.glob('cutset_*.yml')))

def open_yaml(path):
    """Open a YAML file or return the dictionary if already provided.
    args:
        path (str or Path or dict): The path to the YAML file or a dictionary.
    returns:
        dict: The contents of the YAML file as a dictionary, or the original dictionary if provided.
    """
    if path is None:
        return None
    if isinstance(path, (str, Path)):
        with open(path, 'r') as f:
            return yaml.safe_load(f)
    if isinstance(path, dict):
        return dict(path)  # make a copy to avoid modifying the original


def write_object(output, directory, histo, name):
    """Write a ROOT histogram to a specified directory in a ROOT file.
    Args:
        output (ROOT.TFile): The ROOT file to write to.
        directory (str): The directory path within the ROOT file where the histogram will be stored.
        histo (ROOT.TH1): The histogram object to write.
        name (str): The name of the histogram in the ROOT file.
    """
    target = output
    for component in (directory.strip('/').split('/') if directory else []):
        target = target.GetDirectory(component) or target.mkdir(component)
    target.WriteTObject(histo, name, 'Overwrite')

def histogram(name, edges, values, errors=None):
    """Create a ROOT histogram with specified bin edges, values, and optional errors.
    Args:
        name (str): The name of the histogram.
        edges (list or array): The bin edges for the histogram.
        values (list or array): The values to fill the histogram bins.
        errors (list or array, optional): The errors associated with each bin value. Defaults to None.
    Returns:
        ROOT.TH1D: The created histogram object.
    """
    histo = TH1D(name, name, len(edges) - 1, array('d', edges))
    histo.SetDirectory(0)
    for index, value in enumerate(values, 1):
        histo.SetBinContent(index, float(value))
        if errors is not None:
            histo.SetBinError(index, float(errors[index - 1]))
    return histo

def write_covariance(output, directory, name, matrix):
    """Write a covariance matrix as a TH2D under ``directory``."""
    size = len(matrix)
    result = TH2D(name, ';flat bin;flat bin', size, 0, size, size, 0, size)
    result.SetDirectory(0)
    for row in range(size):
        for column in range(size):
            result.SetBinContent(row + 1, column + 1, float(matrix[row, column]))
    write_object(output, directory, result, name)

