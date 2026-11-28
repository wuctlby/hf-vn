"""Axis dictionaries; no ROOT objects or file access belong in this module."""

def get_tree_dict(tree_name):

    if tree_name == "O2hfcandflowinfo":
        return {
            'Mass': 'fM',
            'Pt': 'fPt',
            'ScoreBkg': 'fMlScore0',
            'ScoreFD': 'fMlScore1',
            'Sp': 'fScalarProd',
            'Cent': 'fCent',
        }
    if tree_name == "O2hfcandmptinfo":
        return {
            'Mass': 'fM',
            'Pt': 'fPt',
            'ScoreBkg': 'fScoreBkg',
            'ScoreFD': 'fScoreFD',
        }
    if tree_name == "O2hfcandd0lite":
        return {
            'Mass': 'fM',
            'Pt': 'fPt',
            'FlagMcMatchRec': 'fFlagMc',
            'FlagOriginMcRec': 'fOriginMcRec',
        }
    if tree_name == "O2hfcandd0ml":
        return {
            'ScoreBkg': 'fBdtOutputBkg',
            'ScoreFD': 'fBdtOutputNonPrompt',
        }
    if tree_name == "O2hfcanddplite":
        return {
            'Mass': 'fM',
            'Pt': 'fPt',
            'Cent': 'fCentrality',
            'FlagMcMatchRec': 'fFlagMcMatchRec',
            'FlagOriginMcRec': 'fOriginMcRec',
        }
    if tree_name == "O2hfcanddpml":
        return {
            'ScoreBkg': 'fMlScore0',
            'ScoreFD': 'fMlScore1',
        }

def get_sparse_dict(sparse_name, dmeson):
    """ Get dictionary mapping variable names to their respective axis indices in the sparse.
    Args:
        sparse_name (str): Name of the sparse.
        dmeson (str): Type of D meson ('Dzero', 'Dplus', 'Ds').
    Returns:
        sparse_dict (dict): Dictionary mapping variable names to axis indices.
    """

    if sparse_name == "CorrelMaps":
        return {
                'PoolBin': 0,
                'PtTrig': 1,
                'PtAssoc': 2,
                'DeltaEta': 3,
                'DeltaPhi': 4,
                'Mass': 5,
                'ScoreBkg': 6,
                'ScoreFD': 7
                }
    elif sparse_name == "CorrelTrig":
        return {
                'Mass': 0,
                'PtTrig': 1,
                'ScoreBkg': 2,
                'ScoreFD': 3
                }
    elif sparse_name == "FlowSP":
        return {
                'Mass': 0,
                'Pt': 1,
                'Cent': 2,
                'Sp': 3,
                'ScoreBkg': 4,
                'ScoreFD': 5,
                'Qvec': 6
                }
    elif sparse_name == 'hCharmBulkCorrelations': # original sparse from hf-task-pt-fluc-charm-hadrons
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
    elif sparse_name == 'hCharmBulk': # preprocessed sparse from hCharmBulkCorrelations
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
    elif sparse_name == 'hMeanPtTrkAllColls': # original sparse from hf-task-pt-fluc-charm-hadrons
        return {
            'Cent': 0,
            'MeanPtA': 1,
            'MeanPtB': 2,
            'MeanPtProduct': 3,
            'NTracksA': 4,
            'NTracksB': 5,
        }
    elif sparse_name == 'hBulk': # preprocessed sparse from hMeanPtTrkAllColls
        return {
            'Cent': 0,
            'MeanPtA': 1,
            'MeanPtB': 2,
            'MeanPtProduct': 3,
            'NTracksA': 4,
            'NTracksB': 5,
        }
    else:
        if dmeson in ('Dzero', 'D0'):
            if sparse_name == "RecoPrompt" or sparse_name == "RecoFD" or sparse_name == "RecoRefl" or sparse_name == "RecoReflPrompt" or sparse_name == "RecoReflFD":
                return {
                    'ScoreBkg': 0,
                    'ScoreFD': 2,      # verified: BDT score non-prompt.
                    'ScorePrompt': 1,  # verified: BDT score prompt.
                    'Mass': 3,
                    'Pt': 4,
                    'Y': 5,
                    'CandType': 6,
                    'PtBMoth': 7,
                    'Origin': 8,
                    'NPvContr': 9,
                    'Cent': 10,
                    'Occ': 11,
                }
            elif sparse_name == "GenPrompt" or sparse_name == "GenFD":
                return {
                    'Pt': 0,
                    'PtBMoth': 1,
                    'Y': 2,
                    'Origin': 3,
                    'NPvContr': 4,
                    'Cent': 5,
                    'Occ': 6
                }
            else:
                raise ValueError(f'Unknown D0 sparse: {sparse_name}')
        elif dmeson == 'Dplus':
            if sparse_name == "RecoPrompt":
                return {
                    'Mass': 0,
                    'Pt': 1,
                    'ScoreBkg': 2,
                    'ScorePrompt': 3,
                    'ScoreFD': 4,
                    'Cent': 5,
                    'Occ': 6,
                }
            elif sparse_name == "RecoFD":
                return {
                    'Mass': 0,
                    'Pt': 1,
                    'ScoreBkg': 2,
                    'ScorePrompt': 3,
                    'ScoreFD': 4,
                    'Cent': 5,
                    'PtBMoth': 6,
                    'FlagBHad': 7,
                }
            elif sparse_name == "GenPrompt":
                return {
                    'Pt': 0,
                    'Y': 1,
                    'Cent': 2,
                    'Occ': 3
                }
            elif sparse_name == "GenFD":
                return {
                'Pt': 0,
                'Y': 1,
                'Cent': 2,
                'PtBMoth': 3,
                'FlagBHad': 4,
            }
            else:
                raise ValueError(f'Unknown Dplus sparse: {sparse_name}')
        elif dmeson == 'Ds':
            if sparse_name == "RecoPrompt":
                return {
                    'Mass': 0,
                    'Pt': 1,
                    'Cent': 2,
                    'ScoreBkg': 3,
                    'ScorePrompt': 4,
                    'ScoreFD': 5,
                    'NPvContr': 6
                }
            elif sparse_name == "RecoFD":
                return {
                    'Mass': 0,
                    'Pt': 1,
                    'Cent': 2,
                    'ScoreBkg': 3,
                    'ScorePrompt': 4,
                    'ScoreFD': 5,
                    'NPvContr': 6,
                    'PtBMoth': 7,
                    'FlagBHad': 8
                }
            elif sparse_name == "GenPrompt":
                return {
                    'Pt': 0,
                    'Y': 1,
                    'NPvContr': 2,
                    'Cent': 3
                }
            elif sparse_name == "GenFD":
                return {
                    'Pt': 0,
                    'Y': 1,
                    'NPvContr': 2,
                    'Cent': 3,
                    'PtBMoth': 4,
                    'FlagBHad': 5
                }
            else:
                raise ValueError(f'Unknown Ds sparse: {sparse_name}')
        else:
            raise ValueError(f'Sparse dictionary {sparse_name} not defined for Dmeson type {dmeson}')

CORR_BKG_COLUMNS = {
    'Cent': 'fCentrality',
    'ScoreBkg': 'fMlScore0',
    'ScoreFD': 'fMlScore1',
    'FlagMcMatchRec': 'fFlagMcMatchRec',
}

def get_corr_bkg_rename(tree_name):
    """
    Map TTree columns onto the names used in correlated_bkgs.py
    """

    tree_dict = get_tree_dict(tree_name)
    if tree_dict is None:
        return {}
    return {column: CORR_BKG_COLUMNS[variable]
            for variable, column in tree_dict.items()
            if variable in CORR_BKG_COLUMNS and column != CORR_BKG_COLUMNS[variable]}
