"""Declarative multi-particle raw -> derived sparse model; no ROOT objects or file access."""

from dataclasses import dataclass, field

# ── 1. Schema ────────────────────────────────────────────────────────────────

DATATYPES = frozenset({'DATA', 'MC'})


@dataclass(frozen=True)
class SparseSpec:
    """One sparse type: where to find it raw, and how to derive its outputs.

    Every spec is constructed at module import time, so ``__post_init__`` also acts
    as the import-time self-check (all derived axes and category cuts must exist in
    ``raw_axes``).
    """

    datatype: str                                    # 'DATA' or 'MC'
    raw_paths: tuple[str, ...]                       # ROOT paths probed in order
    raw_axes: tuple[str, ...]                        # baseline raw axis order
    derived: dict[str, tuple[str, tuple[str, ...]]]  # key -> (ROOT path, derived axes)
    category_cuts: dict[str, tuple[int, int]] = field(default_factory=dict)
    auto_resolve: bool = False                       # True: adopt title-resolved indices (MC)

    def __post_init__(self):
        if self.datatype not in DATATYPES:
            raise ValueError(f'Invalid datatype {self.datatype!r}; expected one of {sorted(DATATYPES)}')
        if not self.raw_paths:
            raise ValueError(f'{self.datatype} sparse spec has no raw_paths')
        if not self.raw_axes:
            raise ValueError(f'{self.datatype} sparse spec has no raw_axes')
        if len(set(self.raw_axes)) != len(self.raw_axes):
            raise ValueError(f'Duplicate raw_axes: {self.raw_axes}')
        if not self.derived:
            raise ValueError(f'{self.datatype} sparse spec has no derived outputs')

        raw = set(self.raw_axes)
        for key, (path, axes) in self.derived.items():
            if not path or '/' not in path:
                raise ValueError(f'derived[{key!r}] path {path!r} is not <directory>/<object>')
            if not axes:
                raise ValueError(f'derived[{key!r}] has no axes')
            if len(set(axes)) != len(axes):
                raise ValueError(f'derived[{key!r}] repeats an axis: {axes}')
            missing = [axis for axis in axes if axis not in raw]
            if missing:
                raise ValueError(f'derived[{key!r}] axes {missing} not in raw_axes')

        for variable, bounds in self.category_cuts.items():
            if variable not in raw:
                raise ValueError(f'category_cuts axis {variable!r} not in raw_axes')
            if not isinstance(bounds, tuple) or len(bounds) != 2:
                raise ValueError(f'category_cuts[{variable!r}] must be (first, last), got {bounds!r}')
            low, high = bounds
            if low > high:
                raise ValueError(f'category_cuts[{variable!r}] has low > high: {bounds!r}')


# ── 2. Sparse Data Model (High-Frequency Config) ─────────────────────────────

# Shared DATA sparses inherited by all particles unless overridden in PARTICLE_SPECS.
COMMON_SPECS = {
    'CharmBulk': SparseSpec(
        datatype='DATA',
        raw_paths=('hf-task-pt-fluc-charm-hadrons/hCharmBulkCorrelations',),
        raw_axes=(
            'Mass', 'Cent', 'Pt', 'Sign', 'ScoreBkg', 'ScoreFD', 'Eta',
            'MeanPtA', 'MeanPtB', 'PtProduct', 'NTracksA', 'NTracksB',
        ),
        derived={
            'CharmBulk': (
                'CharmBulk/hCharmBulk',
                ('Mass', 'Cent', 'Pt', 'ScoreBkg', 'ScoreFD', 'Eta', 'MeanPtA', 'MeanPtB', 'PtProduct'),
            ),
        },
        auto_resolve=False,
    ),
    'Bulk': SparseSpec(
        datatype='DATA',
        raw_paths=('hf-task-pt-fluc-charm-hadrons/hMeanPtTrkAllColls',),
        raw_axes=('Cent', 'MeanPtA', 'MeanPtB', 'PtProduct', 'NTracksA', 'NTracksB'),
        derived={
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
_D0_GEN_RAW_AXES = ('Pt', 'PtBMoth', 'Y', 'Origin', 'NPvContr', 'Cent')

PARTICLE_SPECS = {
    'Dzero': {
        'RecoPrompt': SparseSpec(
            datatype='MC',
            raw_paths=(_D0_RECO_PATH,),
            raw_axes=_D0_RECO_RAW_AXES,
            derived={'RecoPrompt': ('RecoPrompt/hSparseRecoPrompt', ('ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'Y', 'Cent'))},
            category_cuts={'Origin': (2, 2), 'CandType': (1, 2)},
            auto_resolve=True,
        ),
        'RecoFD': SparseSpec(
            datatype='MC',
            raw_paths=(_D0_RECO_PATH,),
            raw_axes=_D0_RECO_RAW_AXES,
            derived={'RecoFD': ('RecoFD/hSparseRecoFD', ('ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'Y', 'PtBMoth', 'Cent'))},
            category_cuts={'Origin': (3, 3), 'CandType': (1, 2)},
            auto_resolve=True,
        ),
        'RecoRefl': SparseSpec(
            datatype='MC',
            raw_paths=(_D0_RECO_PATH,),
            raw_axes=_D0_RECO_RAW_AXES,
            derived={'RecoRefl': ('RecoRefl/hSparseRecoRefl', ('ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'Y', 'Cent'))},
            category_cuts={'CandType': (3, 4)},
            auto_resolve=True,
        ),
        'GenPrompt': SparseSpec(
            datatype='MC',
            raw_paths=(_D0_GEN_PATH,),
            raw_axes=_D0_GEN_RAW_AXES,
            derived={'GenPrompt': ('GenPrompt/hSparseGenPrompt', ('Pt', 'Y', 'Cent'))},
            category_cuts={'Origin': (2, 2)},
            auto_resolve=True,
        ),
        'GenFD': SparseSpec(
            datatype='MC',
            raw_paths=(_D0_GEN_PATH,),
            raw_axes=_D0_GEN_RAW_AXES,
            derived={'GenFD': ('GenFD/hSparseGenFD', ('Pt', 'PtBMoth', 'Y', 'Cent'))},
            category_cuts={'Origin': (3, 3)},
            auto_resolve=True,
        ),
    },
    # D+ / Ds store Prompt and FD as separate objects, so category_cuts stay empty.
    'Dplus': {
        'RecoPrompt': SparseSpec(
            datatype='MC',
            raw_paths=('hf-task-dplus/hSparseMassPrompt',),
            raw_axes=('Mass', 'Pt', 'ScoreBkg', 'ScorePrompt', 'ScoreFD', 'Cent', 'Occ'),
            derived={'RecoPrompt': ('RecoPrompt/hSparseRecoPrompt', ('ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'Cent'))},
            auto_resolve=True,
        ),
        'RecoFD': SparseSpec(
            datatype='MC',
            raw_paths=('hf-task-dplus/hSparseMassFD',),
            raw_axes=('Mass', 'Pt', 'ScoreBkg', 'ScorePrompt', 'ScoreFD', 'Cent', 'PtBMoth', 'FlagBHad'),
            derived={'RecoFD': ('RecoFD/hSparseRecoFD', ('ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'PtBMoth', 'Cent'))},
            auto_resolve=True,
        ),
        'GenPrompt': SparseSpec(
            datatype='MC',
            raw_paths=('hf-task-dplus/hSparseMassGenPrompt',),
            raw_axes=('Pt', 'Y', 'Cent', 'Occ'),
            derived={'GenPrompt': ('GenPrompt/hSparseGenPrompt', ('Pt', 'Y', 'Cent'))},
            auto_resolve=True,
        ),
        'GenFD': SparseSpec(
            datatype='MC',
            raw_paths=('hf-task-dplus/hSparseMassGenFD',),
            raw_axes=('Pt', 'Y', 'Cent', 'PtBMoth', 'FlagBHad'),
            derived={'GenFD': ('GenFD/hSparseGenFD', ('Pt', 'Y', 'Cent', 'PtBMoth'))},
            auto_resolve=True,
        ),
    },
    # Paths verified in git history only (b8ea606^:utils/sparse_dicts.py); re-check
    # against real O2 output before relying on them in production.
    'Ds': {
        'RecoPrompt': SparseSpec(
            datatype='MC',
            raw_paths=('hf-task-ds/MC/Ds/Prompt/hSparseMass',),
            raw_axes=('Mass', 'Pt', 'Cent', 'ScoreBkg', 'ScorePrompt', 'ScoreFD', 'NPvContr'),
            derived={'RecoPrompt': ('RecoPrompt/hSparseRecoPrompt', ('ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'Cent'))},
            auto_resolve=True,
        ),
        'RecoFD': SparseSpec(
            datatype='MC',
            raw_paths=('hf-task-ds/MC/Ds/NonPrompt/hSparseMass',),
            raw_axes=('Mass', 'Pt', 'Cent', 'ScoreBkg', 'ScorePrompt', 'ScoreFD', 'NPvContr', 'PtBMoth', 'FlagBHad'),
            derived={'RecoFD': ('RecoFD/hSparseRecoFD', ('ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'PtBMoth', 'Cent'))},
            auto_resolve=True,
        ),
        'GenPrompt': SparseSpec(
            datatype='MC',
            raw_paths=('hf-task-ds/MC/Ds/Prompt/hSparseGen',),
            raw_axes=('Pt', 'Y', 'NPvContr', 'Cent'),
            derived={'GenPrompt': ('GenPrompt/hSparseGenPrompt', ('Pt', 'Y', 'Cent'))},
            auto_resolve=True,
        ),
        'GenFD': SparseSpec(
            datatype='MC',
            raw_paths=('hf-task-ds/MC/Ds/NonPrompt/hSparseGen',),
            raw_axes=('Pt', 'Y', 'NPvContr', 'Cent', 'PtBMoth', 'FlagBHad'),
            derived={'GenFD': ('GenFD/hSparseGenFD', ('Pt', 'Y', 'Cent', 'PtBMoth'))},
            auto_resolve=True,
        ),
    },
}


# ── 3. Title-Matching & Alias Rules (Medium-Frequency Config) ────────────────

# Ordered (lowercase-substring, variable-name) rules. More specific substrings come
# first so e.g. 'non-prompt' wins over 'prompt', '#it{p}_{T}^{B}' (PtBMoth) and
# product/subevent titles win over '#it{p}_{T}' (Pt).
AXIS_TITLE_RULES = [
    ('non-prompt', 'ScoreFD'),
    ('prompt', 'ScorePrompt'),
    ('fd score', 'ScoreFD'),
    ('bkg', 'ScoreBkg'),
    ('mass', 'Mass'),
    ('p}_{t}^{b}', 'PtBMoth'),
    (' * ', 'PtProduct'),
    ('mean pt of tracks in subevent a', 'MeanPtA'),
    ('mean pt of tracks in subevent b', 'MeanPtB'),
    ('n_{tracks} in subevent a', 'NTracksA'),
    ('n_{tracks} in subevent b', 'NTracksB'),
    ('p}_{t}', 'Pt'),
    ('d0 type', 'CandType'),
    ('origin', 'Origin'),
    ('centrality', 'Cent'),
    ('pv contributor', 'NPvContr'),
    ('occupancy', 'Occ'),
    ('interaction rate', 'InteractionRate'),
]

# Exact (stripped, lowercase) titles that must not match as substrings.
AXIS_EXACT_TITLES = {'y': 'Y', 'eta': 'Eta'}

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