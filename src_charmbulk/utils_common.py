import json
import os
import math
from pathlib import Path
import yaml
from array import array
import ROOT
from ROOT import TFile, TH1D, TH2D

from utils_list import list_files
from utils_log import logger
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

DEFAULT_QUANTILE_LEVELS = (0.0015, 0.9985)  # ±3σ (2.96σ)
VALID_MEAN_PT_SOURCES = ('sym', 'a_side', 'b_side')
DEFAULT_MEAN_PT_SOURCE = 'sym'  # default source for meanPtBins if not specified
def parser_mean_pt_bins(config):
    """Return configuration for mean-pT binning, with defaults filled in.
    Aligns with make_mean_pt_bins.py and mean_pt_bins()"""
    bulk_cfg = (config.get('projections') or {}).get('proj_data_bulk') or {}
    if not bulk_cfg.get('preprocessed', False):
        raise ValueError(
            'Only preprocessed Bulk data is supported for mean-pT binning; set projections.proj_data_bulk.preprocessed: true in config'
        )
    if bulk_cfg.get('selections'):
        raise ValueError(
            'Auto meanPtBins requires empty projections.proj_data_bulk.selections '
            '(apply event-level selections in preprocess)'
        )
    mpb_cfg = bulk_cfg.get('meanPtBins')
    if mpb_cfg is None:
        raise ValueError('Missing meanPtBins configuration in projections.proj_data_bulk')

    if isinstance(mpb_cfg, dict):
        nbins = mpb_cfg.get('nbins', 8)
        quantile_levels = mpb_cfg.get('quantile_levels', DEFAULT_QUANTILE_LEVELS)
        source = mpb_cfg.get('source', DEFAULT_MEAN_PT_SOURCE)
    elif type(mpb_cfg) is int:
        nbins = mpb_cfg
        quantile_levels = DEFAULT_QUANTILE_LEVELS
        source = DEFAULT_MEAN_PT_SOURCE
    else:
        raise ValueError(f'Invalid meanPtBins configuration: {mpb_cfg!r}')

    q_low, q_high = map(float, quantile_levels)
    if not (0.0 <= q_low < q_high <= 1.0):
        raise ValueError(f'Invalid quantile levels: {quantile_levels}')
    if source not in VALID_MEAN_PT_SOURCES:
        raise ValueError(f'Invalid meanPtBins.source {source!r}; expected one of {VALID_MEAN_PT_SOURCES}')

    return {
        'nbins': nbins,
        'quantile_levels': [q_low, q_high],
        'source': source,
    }

def mean_pt_bins(config):
    """Mean-pT bin edges from the charm-bulk data projection."""
    mpb_cfg = parser_mean_pt_bins(config)
    edges_path = run_directory(config) / 'mean_pt_bins' / 'edges.yml'
    if not edges_path.is_file():
        raise FileNotFoundError(
            f'Missing {edges_path}; run make_mean_pt_bins first '
            '(set operations.make_mean_pt_bins: true)'
        )
    with open(edges_path, 'r') as f:
        edges_data = yaml.safe_load(f)
    if edges_data['quantile_levels'] != mpb_cfg['quantile_levels']:
        raise ValueError(f'Quantile levels mismatch: {edges_data["quantile_levels"]} vs {mpb_cfg["quantile_levels"]}')
    if edges_data['nbins'] != mpb_cfg['nbins']:
        raise ValueError(f'Number of bins mismatch: {edges_data["nbins"]} vs {mpb_cfg["nbins"]}')

    return check_edges(edges_data['sources'][mpb_cfg['source']]['edges'])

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

def save_json(path, payload):
    """Atomically write JSON via temp file + rename."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.tmp_{os.getpid()}')
    try:
        tmp.write_text(json.dumps(payload, indent=2, sort_keys=True, default=str), encoding='utf-8')
        tmp.replace(path)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def save_yaml(path, payload, default_flow_style=None):
    """Atomically write YAML via temp file + rename."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f'.{path.name}.tmp_{os.getpid()}')
    try:
        tmp.write_text(
            yaml.safe_dump(payload, sort_keys=True, default_flow_style=default_flow_style),
            encoding='utf-8',
        )
        tmp.replace(path)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def preprocess_dir(config):
    """Return the resolved root directory for preprocessed ROOT shards."""
    prep_cfg = config.get('preprocess') or {}
    base = prep_cfg.get('outdir') or config.get('outdir')
    if not base:
        raise ValueError("Missing 'preprocess.outdir' and 'outdir' in config")
    return (Path(base) / 'preprocess').resolve()


def preprocessed_files(config, target, pt_range=None, cuts=None):
    """Return sorted preprocessed ROOT files under ``preprocess/<target>``, warning on looser cuts."""
    target_dir = preprocess_dir(config) / target
    if not target_dir.is_dir():
        raise FileNotFoundError(f'Missing preprocessed directory: {target_dir}')
    if pt_range is None:
        return list_files(target_dir, prefix=f'AnalysisResults_{target}', suffix='.root', exfix='.partial')

    low, high = float(pt_range[0]), float(pt_range[1])
    meta_path = target_dir / 'meta.yaml'
    meta = (open_yaml(meta_path) or {}) if meta_path.is_file() else {}
    prep_pt_edges = meta.get('Pt')
    if prep_pt_edges:
        # save idxs of bins that overlap with the requested range
        idxs = [
            i for i in range(len(prep_pt_edges) - 1)
            if prep_pt_edges[i] < high - 1e-9 and prep_pt_edges[i + 1] > low + 1e-9
        ]
        # check that the requested range is fully covered by the preprocessed bins
        if not idxs or prep_pt_edges[idxs[0]] > low + 1e-9 or prep_pt_edges[idxs[-1] + 1] < high - 1e-9:
            raise FileNotFoundError(
                f'Preprocessed {target} pT {prep_pt_edges} does not cover [{low:g}, {high:g}] under {target_dir}'
            )
        dirs = [target_dir / bin_label(prep_pt_edges[i], prep_pt_edges[i + 1]) for i in idxs]
        for cut_key, cut in (cuts or {}).items():
            if cut is not None and cut_key in meta:
                prep_limit = min(meta[cut_key][i] for i in idxs)
                if float(cut) > prep_limit + 1e-9:
                    logger.warning(
                        'Requested %s=%g for %s pT [%g, %g] is looser than preprocessed limit %g (%s)',
                        cut_key, cut, target, low, high, prep_limit, [d.name for d in dirs],
                    )
    else:
        dirs = [target_dir / bin_label(low, high)]

    files = []
    for d in dirs:
        if not d.is_dir():
            raise FileNotFoundError(f'Missing preprocessed {target} directory {d}')
        files.extend(list_files(d, prefix=f'AnalysisResults_{d.name}', suffix='.root', exfix='.partial'))
    return files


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

