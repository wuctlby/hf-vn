"""Task declarations for the CAS runner, grouped by analysis workflow.

Each ``Task`` is one script invocation. The runner builds a DAG from the
selected workflow, computes a content hash per task (code + config slice +
input files) and skips tasks whose hash is already cached.

  base       preprocess + make cutset yaml files (always in the graph)
  chi2       minimal-chi2 / cut-variation yield extraction (regular: pT only)
  charmbulk  charm-bulk analysis (side x mean-pT split + v0pT observables)

Only one workflow runs at a time (selected by the ``groups`` config key), so
task names may repeat across groups. ``proj_data``/``proj_mc`` are two tasks
sharing ``proj_thn.py``, selected by ``--process``.
"""
from dataclasses import dataclass
from typing import Callable

from utils_common import SRC_CHARMBULK
from utils_data_model import PREP_TARGETS

# config dot-path read by every charm-bulk task that resolves the mean-pT layout
MEAN_PT_BINS = 'projections.proj_data_bulk.meanPtBins'


def _prefit_needed(config):
    """pre_fit produces the sigma reference; only needed when sigma comes from a file."""
    return config.get('fitConfig', {}).get('SigmaSource', 'config') == 'file'


@dataclass
class Task:
    name: str                   # unique id of the task
    script: str                 # script file under SRC_CHARMBULK
    operation: str              # operation name in config, used to gate the task
    args: tuple = ()            # static CLI flags
    deps: tuple = ()            # upstream task names
    inputs: tuple = ()          # input paths relative to run root, {cutset} placeholder
    outputs: tuple = ()         # output paths relative to run root
    config_keys: tuple = ()     # config keys hashed for this task
    expand: str = None          # None=once | 'cutset'=loop over cutsets | 'inner'=pass -w
    condition: Callable = None  # config -> bool; None = always run
    cached: bool = True         # False = run directly without CAS sandbox/cache
    prep: str = None            # preprocessed target subdir ('data'/'bulk'/'mc'), if consumed

    def __post_init__(self):
        if self.prep is not None and self.prep not in PREP_TARGETS:
            raise ValueError(
                f'Task {self.name!r}: invalid prep={self.prep!r}; expected one of {sorted(PREP_TARGETS)}')

    @property
    def script_path(self):
        return SRC_CHARMBULK / self.script


# ── base: preprocess (non-CAS) + make cutset yaml files (always in the graph) ────
TASKS_BASE = [
    Task('preprocess', 'preprocess.py',
         operation='preprocess',
         outputs=(),
         config_keys=('preprocess', 'Dmeson', 'ptbins'),
         expand='inner',
         cached=False),

    Task('make_yaml', 'make_yaml.py',
         operation='make_yaml',
         outputs=('cutsets/',),
         config_keys=('ptbins', 'cut_variation', 'minimisation')),
]

# ── minimal-chi2 (regular, no side / mean-pT) ────────────────────────────────────
TASKS_CHI2 = [
    Task('proj_data', 'proj_thn.py',
         operation='proj_data',
         args=('--process', 'proj_data'),
         deps=('make_yaml',),
         inputs=('cutsets/cutset_{cutset}.yml',),
         outputs=('projs/proj_data/',),
         config_keys=('projections.proj_data', 'ptbins', 'Dmeson'),
         expand='cutset',
         prep='data'),

    Task('proj_mc', 'proj_thn.py',
         operation='proj_mc',
         args=('--process', 'proj_mc'),
         deps=('make_yaml',),
         inputs=('cutsets/cutset_{cutset}.yml',),
         outputs=('projs/proj_mc/',),
         config_keys=('projections.proj_mc', 'ptbins', 'Dmeson'),
         expand='cutset',
         prep='mc'),

    Task('efficiencies', 'efficiencies.py',
         operation='efficiencies',
         args=('--model', 'regular'),
         deps=('proj_mc',),
         inputs=('projs/proj_mc/proj_{cutset}.root',),
         outputs=('effs/',),
         config_keys=('ptbins', 'projections.proj_mc'),
         expand='cutset'),

    Task('pre_fit', 'mass_fit.py',
         operation='mass_fit',
         args=('--prefit-sigma', '--model', 'regular'),
         deps=('proj_data',),
         inputs=('projs/proj_data/proj_00.root',),
         outputs=('sigma/',),
         config_keys=('fitConfig', 'ptbins', 'Dmeson'),
         expand='inner',
         condition=_prefit_needed),

    Task('mass_fit', 'mass_fit.py',
         operation='mass_fit',
         args=('--model', 'regular'),
         deps=('proj_data', 'pre_fit'),
         inputs=('projs/proj_data/proj_{cutset}.root', 'sigma/'),
         outputs=('raw_yields/',),
         config_keys=('fitConfig', 'ptbins', 'Dmeson'),
         expand='cutset'),

    Task('cut_variation', 'cut_variation.py',
         operation='cut_variation',
         args=('--model', 'regular'),
         deps=('mass_fit', 'efficiencies', 'make_yaml'),
         inputs=('raw_yields/', 'effs/'),
         outputs=('cutVar/',),
         config_keys=('cut_variation', 'minimisation', 'ptbins', 'Dmeson')),
]

# ── charm-bulk (side x mean-pT split + v0pT observables) ─────────────────────────
TASKS_CHARMBULK = [
    Task('make_mean_pt_bins', 'make_mean_pt_bins.py',
         operation='make_mean_pt_bins',
         outputs=('mean_pt_bins/',),
         config_keys=('projections.proj_data_bulk',),
         expand='inner',
         prep='bulk'),

    Task('proj_data_charmbulk', 'proj_thn.py',
         operation='proj_data',
         args=('--process', 'proj_data_charmbulk'),
         deps=('make_yaml', 'make_mean_pt_bins'),
         inputs=('cutsets/cutset_{cutset}.yml',),
         outputs=('projs/proj_data/',),
         config_keys=('projections.proj_data_charmbulk', MEAN_PT_BINS, 'diagnostic_same_side_binning', 'ptbins', 'Dmeson'),
         expand='cutset',
         prep='data'),

    Task('proj_mc_charmbulk', 'proj_thn.py',
         operation='proj_mc',
         args=('--process', 'proj_mc_charmbulk'),
         deps=('make_yaml',),
         inputs=('cutsets/cutset_{cutset}.yml',),
         outputs=('projs/proj_mc/',),
         config_keys=('projections.proj_mc_charmbulk', 'ptbins', 'Dmeson'),
         expand='cutset',
         prep='mc'),

    Task('proj_bulk', 'proj_thn.py',
         operation='proj_bulk',
         args=('--process', 'proj_data_bulk'),
         deps=('make_mean_pt_bins',),
         outputs=('projs/proj_bulk/',),
         config_keys=('projections.proj_data_bulk', 'diagnostic_same_side_binning'),
         prep='bulk'),

    Task('efficiencies', 'efficiencies.py',
         operation='efficiencies',
         args=('--model', 'charm_bulk'),
         deps=('proj_mc_charmbulk', 'make_mean_pt_bins'),
         inputs=('projs/proj_mc/proj_{cutset}.root',),
         outputs=('effs/',),
         config_keys=('ptbins', 'projections.proj_mc_charmbulk', MEAN_PT_BINS),
         expand='cutset'),

    Task('pre_fit', 'mass_fit.py',
         operation='mass_fit',
         args=('--prefit-sigma', '--model', 'charm_bulk'),
         deps=('proj_data_charmbulk', 'proj_mc_charmbulk', 'make_mean_pt_bins'),
         inputs=('projs/proj_data/proj_00.root', 'projs/proj_mc/proj_00.root'),
         outputs=('sigma/',),
         config_keys=('fitConfig', 'ptbins', 'Dmeson', MEAN_PT_BINS),
         expand='inner',
         condition=_prefit_needed),

    Task('mass_fit', 'mass_fit.py',
         operation='mass_fit',
         args=('--model', 'charm_bulk'),
         deps=('proj_data_charmbulk', 'proj_mc_charmbulk', 'pre_fit', 'make_mean_pt_bins'),
         inputs=('projs/proj_data/proj_{cutset}.root', 'projs/proj_mc/proj_{cutset}.root', 'sigma/'),
         outputs=('raw_yields/',),
         config_keys=('fitConfig', 'ptbins', 'Dmeson', MEAN_PT_BINS),
         expand='cutset'),

    Task('cut_variation', 'cut_variation.py',
         operation='cut_variation',
         args=('--model', 'charm_bulk'),
         deps=('mass_fit', 'efficiencies', 'make_yaml', 'make_mean_pt_bins'),
         inputs=('raw_yields/', 'effs/'),
         outputs=('cutVar/',),
         config_keys=('cut_variation', 'minimisation', 'ptbins', 'Dmeson', MEAN_PT_BINS)),

    Task('mean_pt', 'mean_pt.py',
         operation='mean_pt',
         deps=('proj_bulk', 'make_mean_pt_bins'),
         inputs=('projs/proj_bulk/proj_bulk.root',),
         outputs=('v0pT/mean_pT/',),
         config_keys=(MEAN_PT_BINS,)),

    Task('pt_fraction', 'pt_fraction.py',
         operation='pt_fraction',
         args=('--model', 'charm_bulk'),
         deps=('cut_variation', 'make_mean_pt_bins'),
         inputs=('cutVar/',),
         outputs=('v0pT/fraction/',),
         config_keys=('pt_fraction', 'ptbins', 'Dmeson', MEAN_PT_BINS)),

    Task('compute_v0pt', 'compute_v0pt.py',
         operation='compute_v0pt',
         deps=('mean_pt', 'pt_fraction', 'proj_bulk', 'make_mean_pt_bins'),
         inputs=('v0pT/mean_pT/', 'v0pT/fraction/', 'projs/proj_bulk/proj_bulk.root'),
         outputs=('v0pT/results/',),
         config_keys=('ptbins', 'pt_fraction', MEAN_PT_BINS)),
]

TASK_GROUPS = {
    'chi2': TASKS_CHI2,
    'charmbulk': TASKS_CHARMBULK,
}