"""Axis dictionaries for the charm-bulk data model; no ROOT objects or file access belong in this module."""

# Ordered (lowercase-substring, variable-name) rules. Match order matters: longer /
# more specific substrings come first so e.g. 'non-prompt' wins over 'prompt' and
# '#it{p}_{T}^{B}' (PtBMoth) wins over '#it{p}_{T}' (Pt).
AXIS_TITLE_RULES = [
    ('non-prompt', 'ScoreFD'),
    ('prompt', 'ScorePrompt'),
    ('bkg', 'ScoreBkg'),
    ('mass', 'Mass'),
    ('p}_{t}^{b}', 'PtBMoth'),
    ('p}_{t}', 'Pt'),
    ('d0 type', 'CandType'),
    ('origin', 'Origin'),
    ('centrality', 'Cent'),
    ('pv contributor', 'NPvContr'),
    ('occupancy', 'Occ'),
    ('interaction rate', 'InteractionRate'),
]


def resolve_axes_from_titles(titles):
    """Map axis titles to variable names, preserving the given axis order.

    Args:
        titles (list[str]): One title per axis, in axis order.

    Returns:
        (axes, unmatched): ``axes`` maps variable name to axis index; ``unmatched``
        lists ``(index, title)`` for every unrecognized axis. Never raises or logs.
    """
    axes = {}
    unmatched = []
    for index, title in enumerate(titles):
        lower = title.lower()
        variable = 'Y' if lower.strip() == 'y' else None  # exact match avoids 'centrality'/'occupancy'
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


derived_axes = {
    'RecoPrompt': ['ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'Y', 'Cent'],
    'RecoRefl': ['ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'Y', 'Cent'],
    'RecoFD': ['ScoreBkg', 'ScoreFD', 'Mass', 'Pt', 'Y', 'PtBMoth', 'Cent'],
    'GenPrompt': ['Pt', 'Y', 'Cent'],
    'GenFD': ['Pt', 'PtBMoth', 'Y', 'Cent'],
}


# Preprocessed 3D Bulk sparses: (same-side mean pT, opposite-side mean pT, opposite-side NTracks)
BULK_3D_AXES = {
    'a_side': ('hBulkA', ('MeanPtA', 'MeanPtB', 'NTracksB')),
    'b_side': ('hBulkB', ('MeanPtB', 'MeanPtA', 'NTracksA')),
}


def get_sparse_dict(name, dmeson):
    """DATA sparse axis dictionaries for the charm-bulk analysis (D0 only).

    MC sparses are resolved dynamically from their axis titles via
    ``resolve_axes_from_titles``; only the non-MC DATA sparses are hard-coded here.
    """
    if dmeson not in ('Dzero', 'D0'):
        raise ValueError(f'get_sparse_dict supports D0 only, got {dmeson}')
    if name == 'hCharmBulkCorrelations':  # original sparse from hf-task-pt-fluc-charm-hadrons
        return {
            'Mass': 0,
            'Cent': 1,
            'Pt': 2,
            'Sign': 3,
            'ScoreBkg': 4,
            'ScoreFD': 5,
            'Eta': 6,
            'MeanPtA': 7,
            'MeanPtB': 8,
            'PtProduct': 9,
            'NTracksA': 10,
            'NTracksB': 11,
        }
    if name == 'hCharmBulk':  # preprocessed sparse from hCharmBulkCorrelations
        return {
            'Mass': 0,
            'Cent': 1,
            'Pt': 2,
            'ScoreBkg': 3,
            'ScoreFD': 4,
            'Eta': 5,
            'MeanPtA': 6,
            'MeanPtB': 7,
            'PtProduct': 8,
        }
    if name == 'hMeanPtTrkAllColls':  # original sparse from hf-task-pt-fluc-charm-hadrons
        return {
            'Cent': 0,
            'MeanPtA': 1,
            'MeanPtB': 2,
            'MeanPtProduct': 3,
            'NTracksA': 4,
            'NTracksB': 5,
        }
    raise ValueError(f'Unknown DATA sparse: {name}')
