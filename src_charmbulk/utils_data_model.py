"""Declarative multi-particle raw -> preprocessed sparse model; no ROOT objects or file access."""

from dataclasses import dataclass, field

# ── 1. Schema ────────────────────────────────────────────────────────────────

PREP_TARGETS = frozenset({'data', 'bulk', 'mc'})


@dataclass(frozen=True)
class SparseSpec:
    """One sparse type: where to find it raw, and how to build its preprocessed outputs.

    Every spec is constructed at module import time, so ``__post_init__`` also acts
    as the import-time self-check (all preprocessed axes and category cuts must
    exist in ``raw_axes``).
    """

    prep: str                                             # 'data' | 'bulk' | 'mc' (subdir under preprocess/)
    raw_paths: tuple[str, ...]                            # ROOT paths probed in order
    raw_axes: tuple[str, ...]                             # baseline raw axis order
    preprocessed: dict[str, tuple[str, tuple[str, ...]]]  # key -> (ROOT path, preprocessed axes)
    category_cuts: dict[str, tuple[int, int]] = field(default_factory=dict)
    auto_resolve: bool = False                            # True: adopt title-resolved indices (MC)
    pinned_axes: tuple[str, ...] = ()                     # axes always taken from raw_axes when auto_resolve=True

    def __post_init__(self):
        if self.prep not in PREP_TARGETS:
            raise ValueError(f'Invalid prep {self.prep!r}; expected one of {sorted(PREP_TARGETS)}')
        if not self.raw_paths:
            raise ValueError(f'{self.prep} sparse spec has no raw_paths')
        for path in self.raw_paths:
            if '/' not in path or any(not seg or seg.strip() != seg or seg == '..' for seg in path.split('/')):
                raise ValueError(f'raw_paths entry {path!r} is not a clean <directory>/<object> path')
        if not self.raw_axes:
            raise ValueError(f'{self.prep} sparse spec has no raw_axes')
        if len(set(self.raw_axes)) != len(self.raw_axes):
            raise ValueError(f'Duplicate raw_axes: {self.raw_axes}')
        if not self.preprocessed:
            raise ValueError(f'{self.prep} sparse spec has no preprocessed outputs')

        raw = set(self.raw_axes)
        for key, (path, axes) in self.preprocessed.items():
            if '/' not in path or any(not seg or seg.strip() != seg or seg == '..' for seg in path.split('/')):
                raise ValueError(f'preprocessed[{key!r}] path {path!r} is not <directory>/<object>')
            if not axes:
                raise ValueError(f'preprocessed[{key!r}] has no axes')
            if len(set(axes)) != len(axes):
                raise ValueError(f'preprocessed[{key!r}] repeats an axis: {axes}')
            missing = [axis for axis in axes if axis not in raw]
            if missing:
                raise ValueError(f'preprocessed[{key!r}] axes {missing} not in raw_axes')

        for variable, bounds in self.category_cuts.items():
            if variable not in raw:
                raise ValueError(f'category_cuts axis {variable!r} not in raw_axes')
            if not isinstance(bounds, tuple) or len(bounds) != 2:
                raise ValueError(f'category_cuts[{variable!r}] must be (first, last), got {bounds!r}')
            low, high = bounds
            if low > high:
                raise ValueError(f'category_cuts[{variable!r}] has low > high: {bounds!r}')

        if self.pinned_axes and not self.auto_resolve:
            raise ValueError('pinned_axes requires auto_resolve=True')
        if len(set(self.pinned_axes)) != len(self.pinned_axes):
            raise ValueError(f'Duplicate pinned_axes: {self.pinned_axes}')
        missing_pinned = [axis for axis in self.pinned_axes if axis not in raw]
        if missing_pinned:
            raise ValueError(f'pinned_axes {missing_pinned} not in raw_axes')


# ── 2. Sparse Data Model (High-Frequency Config) ─────────────────────────────

# Shared DATA sparses inherited by all particles unless overridden in PARTICLE_SPECS.
COMMON_SPECS = {
    'CharmBulk': SparseSpec(
        prep='data',
        raw_paths=('hf-task-pt-fluc-charm-hadrons/hCharmBulkCorrelations',),
        raw_axes=(
            'Mass', 'Cent', 'Pt', 'Sign', 'ScoreBkg', 'ScoreFD', 'Eta',
            'MeanPtA', 'MeanPtB', 'NTracksA', 'NTracksB',
        ),
        preprocessed={
            'CharmBulk': (
                'CharmBulk/hCharmBulk',
                ('Mass', 'Cent', 'Pt', 'ScoreBkg', 'ScoreFD', 'Eta', 'MeanPtA', 'MeanPtB'),
            ),
        },
        auto_resolve=False,
    ),
    'Bulk': SparseSpec(
        prep='bulk',
        raw_paths=('hf-task-pt-fluc-charm-hadrons/hMeanPtTrkAllColls',),
        raw_axes=('Cent', 'MeanPtA', 'MeanPtB', 'NTracksA', 'NTracksB'),
        preprocessed={
            # Axis-tuple length decides the projection kind: 2 -> TH2, 3 -> THnSparse.
            'hMeanPtAxB': ('Bulk/hMeanPtAxB', ('MeanPtA', 'MeanPtB')),
            'a_side':     ('Bulk/hBulkA',     ('MeanPtA', 'MeanPtB', 'NTracksB')),
            'b_side':     ('Bulk/hBulkB',     ('MeanPtB', 'MeanPtA', 'NTracksA')),
        },
        auto_resolve=False,
    ),
}

# Shared D0 MC raw inputs (Prompt/FD/Refl come from one Reco sparse; GenPrompt/GenFD from one Gen sparse).
_D0_RECO_PATH = 'hf-task-d0/hBdtScoreVsMassVsPtVsPtBVsYVsOriginVsD0Type'
_D0_GEN_PATH = 'hf-task-d0/hSparseAcc'
_D0_RECO_RAW_AXES = (
    'ScoreBkg', 'ScorePrompt', 'ScoreFD', 'Mass', 'Pt', 'Y', 'CandType',
    'PtBMoth', 'Origin', 'NPvContr', 'Cent', 'Occ', 'InteractionRate',
)
# _D0_GEN_RAW_AXES = ('Pt', 'PtBMoth', 'Y', 'Origin', 'NPvContr', 'Cent')
_D0_GEN_RAW_AXES = (
    'Pt', 'PtBMoth', 'Y', 'Origin', 'NPvContr', 'Cent',
    'Occ', 'GenCent', 'RecoEventStatus',
)

# 2023 pass4 O2 D0 MC swapped the *titles* of axis 1 and axis 2 while keeping the actual
# filled values as (ScoreBkg=0, ScorePrompt=1, ScoreFD=2) — identical to 2025 13-axis MC.
_D0_RECO_PINNED_AXES = ('ScorePrompt', 'ScoreFD')

# 2023 pass4 O2 D0 MC swapped the *titles* of axis 1 and axis 2 while keeping the actual
# filled values as (ScoreBkg=0, ScorePrompt=1, ScoreFD=2) — identical to 2025 13-axis MC.
_D0_RECO_PINNED_AXES = ('ScorePrompt', 'ScoreFD')

PARTICLE_SPECS = {
    'Dzero': {
        'RecoPrompt': SparseSpec(
            prep='mc',
            raw_paths=(_D0_RECO_PATH,),
            raw_axes=_D0_RECO_RAW_AXES,
            preprocessed={'RecoPrompt': ('RecoPrompt/hSparseRecoPrompt', ('ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'Y', 'Cent'))},
            category_cuts={'Origin': (2, 2), 'CandType': (1, 2)},
            auto_resolve=True,
            pinned_axes=_D0_RECO_PINNED_AXES,
        ),
        'RecoFD': SparseSpec(
            prep='mc',
            raw_paths=(_D0_RECO_PATH,),
            raw_axes=_D0_RECO_RAW_AXES,
            preprocessed={'RecoFD': ('RecoFD/hSparseRecoFD', ('ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'Y', 'PtBMoth', 'Cent'))},
            category_cuts={'Origin': (3, 3), 'CandType': (1, 2)},
            auto_resolve=True,
            pinned_axes=_D0_RECO_PINNED_AXES,
        ),
        'RecoRefl': SparseSpec(
            prep='mc',
            raw_paths=(_D0_RECO_PATH,),
            raw_axes=_D0_RECO_RAW_AXES,
            preprocessed={'RecoRefl': ('RecoRefl/hSparseRecoRefl', ('ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'Y', 'Cent'))},
            category_cuts={'CandType': (3, 4)},
            auto_resolve=True,
            pinned_axes=_D0_RECO_PINNED_AXES,
        ),
        'GenPrompt': SparseSpec(
            prep='mc',
            raw_paths=(_D0_GEN_PATH,),
            raw_axes=_D0_GEN_RAW_AXES,
            preprocessed={'GenPrompt': ('GenPrompt/hSparseGenPrompt', ('Pt', 'Y', 'Cent'))},
            category_cuts={'Origin': (2, 2)},
            auto_resolve=True,
        ),
        'GenFD': SparseSpec(
            prep='mc',
            raw_paths=(_D0_GEN_PATH,),
            raw_axes=_D0_GEN_RAW_AXES,
            preprocessed={'GenFD': ('GenFD/hSparseGenFD', ('Pt', 'PtBMoth', 'Y', 'Cent'))},
            category_cuts={'Origin': (3, 3)},
            auto_resolve=True,
        ),
    },
    # D+ / Ds store Prompt and FD as separate objects, so category_cuts stay empty.
    'Dplus': {
        'RecoPrompt': SparseSpec(
            prep='mc',
            raw_paths=('hf-task-dplus/hSparseMassPrompt',),
            raw_axes=('Mass', 'Pt', 'ScoreBkg', 'ScorePrompt', 'ScoreFD', 'Cent', 'Occ'),
            preprocessed={'RecoPrompt': ('RecoPrompt/hSparseRecoPrompt', ('ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'Cent'))},
            auto_resolve=True,
        ),
        'RecoFD': SparseSpec(
            prep='mc',
            raw_paths=('hf-task-dplus/hSparseMassFD',),
            raw_axes=('Mass', 'Pt', 'ScoreBkg', 'ScorePrompt', 'ScoreFD', 'Cent', 'PtBMoth', 'FlagBHad'),
            preprocessed={'RecoFD': ('RecoFD/hSparseRecoFD', ('ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'PtBMoth', 'Cent'))},
            auto_resolve=True,
        ),
        'GenPrompt': SparseSpec(
            prep='mc',
            raw_paths=('hf-task-dplus/hSparseMassGenPrompt',),
            raw_axes=('Pt', 'Y', 'Cent', 'Occ'),
            preprocessed={'GenPrompt': ('GenPrompt/hSparseGenPrompt', ('Pt', 'Y', 'Cent'))},
            auto_resolve=True,
        ),
        'GenFD': SparseSpec(
            prep='mc',
            raw_paths=('hf-task-dplus/hSparseMassGenFD',),
            raw_axes=('Pt', 'Y', 'Cent', 'PtBMoth', 'FlagBHad'),
            preprocessed={'GenFD': ('GenFD/hSparseGenFD', ('Pt', 'Y', 'Cent', 'PtBMoth'))},
            auto_resolve=True,
        ),
    },
    # Paths verified in git history only (b8ea606^:utils/sparse_dicts.py); re-check
    # against real O2 output before relying on them in production.
    'Ds': {
        'RecoPrompt': SparseSpec(
            prep='mc',
            raw_paths=('hf-task-ds/MC/Ds/Prompt/hSparseMass',),
            raw_axes=('Mass', 'Pt', 'Cent', 'ScoreBkg', 'ScorePrompt', 'ScoreFD', 'NPvContr'),
            preprocessed={'RecoPrompt': ('RecoPrompt/hSparseRecoPrompt', ('ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'Cent'))},
            auto_resolve=True,
        ),
        'RecoFD': SparseSpec(
            prep='mc',
            raw_paths=('hf-task-ds/MC/Ds/NonPrompt/hSparseMass',),
            raw_axes=('Mass', 'Pt', 'Cent', 'ScoreBkg', 'ScorePrompt', 'ScoreFD', 'NPvContr', 'PtBMoth', 'FlagBHad'),
            preprocessed={'RecoFD': ('RecoFD/hSparseRecoFD', ('ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'PtBMoth', 'Cent'))},
            auto_resolve=True,
        ),
        'GenPrompt': SparseSpec(
            prep='mc',
            raw_paths=('hf-task-ds/MC/Ds/Prompt/hSparseGen',),
            raw_axes=('Pt', 'Y', 'NPvContr', 'Cent'),
            preprocessed={'GenPrompt': ('GenPrompt/hSparseGenPrompt', ('Pt', 'Y', 'Cent'))},
            auto_resolve=True,
        ),
        'GenFD': SparseSpec(
            prep='mc',
            raw_paths=('hf-task-ds/MC/Ds/NonPrompt/hSparseGen',),
            raw_axes=('Pt', 'Y', 'NPvContr', 'Cent', 'PtBMoth', 'FlagBHad'),
            preprocessed={'GenFD': ('GenFD/hSparseGenFD', ('Pt', 'Y', 'Cent', 'PtBMoth'))},
            auto_resolve=True,
        ),
    },
}


# ── 3. Title-Matching & Alias Rules (Medium-Frequency Config) ────────────────

# The ORDER of this list is part of the contract: the first matching substring wins, so
# more specific substrings must come first — 'non-prompt' before 'prompt',
# '#it{p}_{T}^{B}' (PtBMoth) and ' * ' (PtProduct) before '#it{p}_{T}' (Pt).
# Do not reorder without re-checking every spec's title resolution.
AXIS_TITLE_RULES = [
    ('non-prompt', 'ScoreFD'),
    ('prompt', 'ScorePrompt'),
    ('fd score', 'ScoreFD'),
    ('bkg', 'ScoreBkg'),
    ('mass', 'Mass'),
    ('p}_{t}^{b}', 'PtBMoth'),
    (' * ', 'PtProduct'),
    ('mean pt of tracks in subevent a', 'MeanPtA'),
    ('mean #it{p}_{t} of tracks in subevent a', 'MeanPtA'),
    ('mean pt of tracks in subevent b', 'MeanPtB'),
    ('mean #it{p}_{t} of tracks in subevent b', 'MeanPtB'),
    ('n_{tracks} in subevent a', 'NTracksA'),
    ('n_{trks} in subevent a', 'NTracksA'),
    ('n_{tracks} in subevent b', 'NTracksB'),
    ('n_{trks} in subevent b', 'NTracksB'),
    ('p}_{t}', 'Pt'),
    ('d0 type', 'CandType'),
    ('origin', 'Origin'),
    ('generated centrality', 'GenCent'),
    ('centrality', 'Cent'),
    ('pv contributor', 'NPvContr'),
    ('occupancy', 'Occ'),
    ('interaction rate', 'InteractionRate'),
    ('reco event status', 'RecoEventStatus'),
]

# Exact (stripped, lowercase) titles that must not match as substrings.
AXIS_EXACT_TITLES = {'y': 'Y', 'eta': 'Eta', 'sign': 'Sign'}

# Axes whose title disagreement with ``raw_axes`` is treated as a hard error on DATA.
CORE_AXES = frozenset({
    'Mass', 'Pt', 'Cent', 'Eta', 'Y', 'MeanPtA', 'MeanPtB', 'NTracksA', 'NTracksB',
})

# Canonical particle names follow ``utils_label.PARTICLE_LABELS``.
PARTICLE_ALIASES = {
    'd0': 'Dzero', 'dzero': 'Dzero', '421': 'Dzero',
    'd+': 'Dplus', 'dplus': 'Dplus', '411': 'Dplus',
    'ds': 'Ds', 'ds+': 'Ds', '431': 'Ds',
    'lc': 'Lc', 'lc+': 'Lc', '4122': 'Lc',
}


# ── 4. Lookup & Resolution Helpers (Low-Frequency Engine) ────────────────────

def normalize_particle(particle):
    """Return the canonical particle name for any configured alias."""
    key = str(particle).strip().lower()
    try:
        return PARTICLE_ALIASES[key]
    except KeyError:
        species = sorted(set(PARTICLE_ALIASES.values()))
        raise ValueError(f'Unknown particle {particle!r}; expected one of {species}') from None


def get_sparse_spec(name, particle='Dzero'):
    """Return the SparseSpec for ``name`` and ``particle`` (particle overrides common)."""
    if not isinstance(name, str):
        raise TypeError(f'Sparse name must be a string, got {type(name).__name__}: {name!r}')
    species = normalize_particle(particle)
    spec = PARTICLE_SPECS.get(species, {}).get(name)
    if spec is None:
        spec = COMMON_SPECS.get(name)
    if spec is None:
        known = sorted(set(COMMON_SPECS) | set(PARTICLE_SPECS.get(species, {})))
        raise ValueError(f'Unknown sparse {name!r} for particle {species!r}; known: {known}')
    return spec


def resolve_axes_from_titles(titles):
    """Map axis titles to variable names, preserving axis order. Never raises or logs."""
    axes = {}
    unmatched = []
    for index, title in enumerate(titles):
        lower = title.lower().strip()
        variable = AXIS_EXACT_TITLES.get(lower)
        if variable is None:
            for substring, name in AXIS_TITLE_RULES:
                if substring in lower:
                    variable = name
                    break
        if variable is None or variable in axes:
            unmatched.append((index, title))
        else:
            axes[variable] = index
    return axes, unmatched


def diff_axes(expected_axes, resolved_axes):
    """Compare an expected raw axis order with a resolved ``{variable: index}`` map."""
    differences = []
    expected = list(expected_axes)
    expected_set = set(expected)
    for index, variable in enumerate(expected):
        if variable not in resolved_axes:
            differences.append(f'missing:{variable}')
        elif resolved_axes[variable] != index:
            differences.append(f'shifted:{variable}:{index}->{resolved_axes[variable]}')
    for variable in sorted(set(resolved_axes) - expected_set):
        differences.append(f'unexpected:{variable}')
    return differences
