"""Declarative multi-particle raw -> derived sparse model; no ROOT objects or file access."""

from dataclasses import dataclass, field

# Ordered (lowercase-substring, variable-name) rules. Match order matters: longer /
# more specific substrings come first so e.g. 'non-prompt' wins over 'prompt',
# '#it{p}_{T}^{B}' (PtBMoth) wins over '#it{p}_{T}' (Pt), and the subevent-A/B
# mean-pT / track-count titles never fall through to 'Pt'.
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

# Exact (stripped, lowercase) titles that must not be matched as substrings, so that
# 'y' does not hit 'centrality'/'occupancy' and 'eta' does not hit e.g. 'delta eta'.
AXIS_EXACT_TITLES = {'y': 'Y', 'eta': 'Eta'}

# Axes whose title disagreement with ``raw_axes`` is treated as a hard error on DATA.
CORE_AXES = frozenset({
    'Mass', 'Pt', 'Cent', 'Eta', 'Y', 'MeanPtA', 'MeanPtB', 'NTracksA', 'NTracksB',
})

DATATYPES = frozenset({'DATA', 'MC'})

# Canonical particle names follow ``utils_label.PARTICLE_LABELS``.
PARTICLE_ALIASES = {
    'd0': 'Dzero', 'dzero': 'Dzero', '421': 'Dzero',
    'd+': 'Dplus', 'dplus': 'Dplus', '411': 'Dplus',
    'ds': 'Ds', 'ds+': 'Ds', '431': 'Ds',
    'lc': 'Lc', 'lc+': 'Lc', '4122': 'Lc',
}


def normalize_particle(particle):
    """Return the canonical particle name for any configured alias.

    Aliases are case-insensitive and whitespace-stripped (``D0``/``Dzero``/``421`` ->
    ``Dzero``, ``D+``/``Dplus``/``411`` -> ``Dplus``, ``Ds``/``Ds+``/``431`` ->
    ``Ds``, ``Lc``/``Lc+``/``4122`` -> ``Lc``).
    """
    key = str(particle).strip().lower()
    try:
        return PARTICLE_ALIASES[key]
    except KeyError:
        species = sorted(set(PARTICLE_ALIASES.values()))
        raise ValueError(f'Unknown particle {particle!r}; expected one of {species}') from None


def resolve_axes_from_titles(titles):
    """Map axis titles to variable names, preserving the given axis order.

    Args:
        titles (list[str]): One title per axis, in axis order.

    Returns:
        (axes, unmatched): ``axes`` maps variable name to axis index; ``unmatched``
        lists ``(index, title)`` for every unrecognized or duplicate axis. Never
        raises or logs.
    """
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
    """Compare an expected raw axis order with a resolved ``{variable: index}`` map.

    Returns a deterministically ordered list of human-readable differences, empty
    when the layouts agree:

    - ``missing:<variable>`` for an expected axis absent from ``resolved_axes``;
    - ``shifted:<variable>:<expected>-><resolved>`` for an expected axis at another
      index (e.g. the ScorePrompt/ScoreFD swap between the two upstream layouts);
    - ``unexpected:<variable>`` for a resolved axis absent from ``expected_axes``.
    """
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


@dataclass(frozen=True)
class SparseSpec:
    """One sparse type: where to find it raw, and how to derive its outputs.

    Attributes:
        datatype: ``'DATA'`` or ``'MC'``.
        raw_paths: ROOT path candidates probed in order (different O2 tasks).
        raw_axes: Baseline raw axis order, used for automatic correction and
            cross-checking.
        derived: Output key -> ``(path inside the ROOT file, derived axis order)``.
        category_cuts: Raw axis -> inclusive ``(first, last)`` fixed-bin range.
        auto_resolve: Adopt title-resolved raw indices (MC) instead of enforcing
            ``raw_axes`` (DATA).

    Every spec is constructed at module import time, so ``__post_init__`` is also the
    import-time self-check: all derived axes and category-cut keys must exist in
    ``raw_axes``.
    """

    datatype: str
    raw_paths: tuple[str, ...]
    raw_axes: tuple[str, ...]
    derived: dict[str, tuple[str, tuple[str, ...]]]
    category_cuts: dict[str, tuple[int, int]] = field(default_factory=dict)
    auto_resolve: bool = False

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


def _mc_spec(raw_paths, raw_axes, derived_axes, name, category_cuts=None):
    """Build one MC SparseSpec whose single output is ``<name>/hSparse<name>``."""
    return SparseSpec(
        datatype='MC',
        raw_paths=tuple(raw_paths),
        raw_axes=tuple(raw_axes),
        derived={name: (f'{name}/hSparse{name}', tuple(derived_axes))},
        category_cuts=dict(category_cuts or {}),
        auto_resolve=True,
    )


_D0_RECO_RAW_AXES = (
    'ScoreBkg', 'ScorePrompt', 'ScoreFD', 'Mass', 'Pt', 'Y', 'CandType',
    'PtBMoth', 'Origin', 'NPvContr', 'Cent', 'Occ', 'InteractionRate',
)
_D0_GEN_RAW_AXES = ('Pt', 'PtBMoth', 'Y', 'Origin', 'NPvContr', 'Cent')

_D0_RECO_PATH = 'hf-task-d0/hBdtScoreVsMassVsPtVsPtBVsYVsOriginVsD0Type'
_D0_GEN_PATH = 'hf-task-d0/hSparseAcc'


# DATA sparses shared by every particle (upstream only produces them for D0).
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
    ),
    'Bulk': SparseSpec(
        datatype='DATA',
        raw_paths=('hf-task-pt-fluc-charm-hadrons/hMeanPtTrkAllColls',),
        raw_axes=('Cent', 'MeanPtA', 'MeanPtB', 'PtProduct', 'NTracksA', 'NTracksB'),
        derived={
            # Axis-tuple length decides the projection kind: 2 -> TH2, 3 -> THnSparse.
            'hMeanPtAxB': ('Bulk/hMeanPtAxB', ('MeanPtA', 'MeanPtB')),
            'a_side': ('Bulk/hBulkA', ('MeanPtA', 'MeanPtB', 'NTracksB')),
            'b_side': ('Bulk/hBulkB', ('MeanPtB', 'MeanPtA', 'NTracksA')),
        },
    ),
}


PARTICLE_SPECS = {
    'Dzero': {
        'RecoPrompt': _mc_spec(
            (_D0_RECO_PATH,), _D0_RECO_RAW_AXES,
            ('ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'Y', 'Cent'),
            'RecoPrompt', {'Origin': (2, 2), 'CandType': (1, 2)},
        ),
        'RecoFD': _mc_spec(
            (_D0_RECO_PATH,), _D0_RECO_RAW_AXES,
            ('ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'Y', 'PtBMoth', 'Cent'),
            'RecoFD', {'Origin': (3, 3), 'CandType': (1, 2)},
        ),
        'RecoRefl': _mc_spec(
            (_D0_RECO_PATH,), _D0_RECO_RAW_AXES,
            ('ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'Y', 'Cent'),
            'RecoRefl', {'CandType': (3, 4)},
        ),
        'GenPrompt': _mc_spec(
            (_D0_GEN_PATH,), _D0_GEN_RAW_AXES, ('Pt', 'Y', 'Cent'),
            'GenPrompt', {'Origin': (2, 2)},
        ),
        'GenFD': _mc_spec(
            (_D0_GEN_PATH,), _D0_GEN_RAW_AXES, ('Pt', 'PtBMoth', 'Y', 'Cent'),
            'GenFD', {'Origin': (3, 3)},
        ),
    },
    # D+ / Ds store Prompt and FD as separate objects, so category_cuts stay empty.
    'Dplus': {
        'RecoPrompt': _mc_spec(
            ('hf-task-dplus/hSparseMassPrompt',),
            ('Mass', 'Pt', 'ScoreBkg', 'ScorePrompt', 'ScoreFD', 'Cent', 'Occ'),
            ('ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'Cent'), 'RecoPrompt',
        ),
        'RecoFD': _mc_spec(
            ('hf-task-dplus/hSparseMassFD',),
            ('Mass', 'Pt', 'ScoreBkg', 'ScorePrompt', 'ScoreFD', 'Cent', 'PtBMoth', 'FlagBHad'),
            ('ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'PtBMoth', 'Cent'), 'RecoFD',
        ),
        'GenPrompt': _mc_spec(
            ('hf-task-dplus/hSparseMassGenPrompt',),
            ('Pt', 'Y', 'Cent', 'Occ'),
            ('Pt', 'Y', 'Cent'), 'GenPrompt',
        ),
        'GenFD': _mc_spec(
            ('hf-task-dplus/hSparseMassGenFD',),
            ('Pt', 'Y', 'Cent', 'PtBMoth', 'FlagBHad'),
            ('Pt', 'Y', 'Cent', 'PtBMoth'), 'GenFD',
        ),
    },
    # Paths verified in git history only (b8ea606^:utils/sparse_dicts.py); re-check
    # against real O2 output before relying on them in production.
    'Ds': {
        'RecoPrompt': _mc_spec(
            ('hf-task-ds/MC/Ds/Prompt/hSparseMass',),
            ('Mass', 'Pt', 'Cent', 'ScoreBkg', 'ScorePrompt', 'ScoreFD', 'NPvContr'),
            ('ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'Cent'), 'RecoPrompt',
        ),
        'RecoFD': _mc_spec(
            ('hf-task-ds/MC/Ds/NonPrompt/hSparseMass',),
            ('Mass', 'Pt', 'Cent', 'ScoreBkg', 'ScorePrompt', 'ScoreFD', 'NPvContr', 'PtBMoth', 'FlagBHad'),
            ('ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'PtBMoth', 'Cent'), 'RecoFD',
        ),
        'GenPrompt': _mc_spec(
            ('hf-task-ds/MC/Ds/Prompt/hSparseGen',),
            ('Pt', 'Y', 'NPvContr', 'Cent'),
            ('Pt', 'Y', 'Cent'), 'GenPrompt',
        ),
        'GenFD': _mc_spec(
            ('hf-task-ds/MC/Ds/NonPrompt/hSparseGen',),
            ('Pt', 'Y', 'NPvContr', 'Cent', 'PtBMoth', 'FlagBHad'),
            ('Pt', 'Y', 'Cent', 'PtBMoth'), 'GenFD',
        ),
    },
}


def get_sparse_spec(name, particle='Dzero'):
    """Return the SparseSpec for ``name`` and ``particle``.

    Particle-specific MC specs win; DATA specs fall back to ``COMMON_SPECS`` so that
    particles without their own DATA definition inherit it.
    """
    species = normalize_particle(particle)
    spec = PARTICLE_SPECS.get(species, {}).get(name)
    if spec is None:
        spec = COMMON_SPECS.get(name)
    if spec is None:
        known = sorted(set(COMMON_SPECS) | set(PARTICLE_SPECS.get(species, {})))
        raise ValueError(f'Unknown sparse {name!r} for particle {species!r}; known: {known}')
    return spec
