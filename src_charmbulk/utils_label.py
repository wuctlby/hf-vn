PARTICLE_LABELS = {
    "D0": r"$\mathrm{D}^{0}$",
    "Dzero": r"$\mathrm{D}^{0}$",
    "Dplus": r"$\mathrm{D}^{+}$",
    "Ds": r"$\mathrm{D}_{s}^{+}$",
    "Lc": r"$\Lambda_{c}^{+}$",
}

RAW_PART_LABELS = {
    D: label.replace('$', '') for D, label in PARTICLE_LABELS.items()
}

PARTICLE_NAMES = {
    "D0": "D0",
    "Dzero": "D0",
    "Dplus": "D+",
    "Ds": "Ds+",
    "Lc": "Lc+",
}

PARTICLE_MASSES = {
    "D0": 1.86484,      # D0 -> K- pi+          (PDG)
    "Dzero": 1.86484,
    "Dplus": 1.86966,   # D+ -> K- pi+ pi+      (PDG)
    "Ds": 1.96834,      # Ds+ -> K+ K- pi+      (PDG)
    "Lc": 2.28646,      # Lc+ -> p K- pi+       (PDG)
}

MASS_LABELS = {
    "D0": r"$M(\mathrm{K^- \pi^+})\ \mathrm{(GeV/}c^2)$",
    "Dzero": r"$M(\mathrm{K^- \pi^+})\ \mathrm{(GeV/}c^2)$",
    "Dplus": r"$M(\mathrm{\pi^+ K^- \pi^+})\ \mathrm{(GeV/}c^2)$",
    "Ds": r"$M(\mathrm{K^+ K^- \pi^+})\ \mathrm{(GeV/}c^2)$",
    "Lc": r"$M(\mathrm{p K^+ \pi^-})\ \mathrm{(GeV/}c^2)$",
}

DECAY_CHANNELS = {
    "D0": [r"$\mathrm{D}^{0} \rightarrow \mathrm{K}^{-} \pi^{+}$"],
    "Dzero": [r"$\mathrm{D}^{0} \rightarrow \mathrm{K}^{-} \pi^{+}$"],
    "Dplus": [r"$\mathrm{D}^{+} \rightarrow \mathrm{K}^{-} \pi^{+} \pi^{+}$"],
    "Ds": [r"$\mathrm{D}_{s}^{+} \rightarrow \mathrm{K}^{+} \mathrm{K}^{-} \pi^{+}$"],
    "Lc": [r"$\Lambda_{c}^{+} \rightarrow \mathrm{p} \mathrm{K}^{-} \pi^{+}$"],
}

SIDE_LABELS = {
    "a_side": "A side",
    "b_side": "B side",
}

SIDES = tuple(SIDE_LABELS)

PT_AXIS_LABEL = r"$p_{\mathrm{T}}$ (GeV/$c$)"
MEAN_PT_AXIS_LABEL = r"$\langle p_{\mathrm{T}}\rangle$ (GeV/$c$)"


def mass_axis_label(particle):
    """Axis title for the invariant mass of the given particle."""
    return MASS_LABELS.get(particle, r"$M$ (GeV/$c^2$)")


def particle_pt_label(particle, low, high):
    symbol = RAW_PART_LABELS.get(particle, "")
    momentum = r"p_{\mathrm{T}}" + (rf"^{{{symbol}}}" if symbol else "")
    return rf"${low:g} \leq {momentum} < {high:g}$ GeV/$c$"


def charm_bulk_label(side, low, high):
    """Label the opposite-side mean-pT interval for a candidate on ``side``."""
    subevent = {"a_side": "B", "b_side": "A"}[side]
    return rf"${low:g} \leq [p_{{\mathrm{{T}}}}]_{{\mathrm{{{subevent}}}}} < {high:g}$ GeV/$c$"


def centrality_label(low, high):
    """Label a centrality interval in percent, e.g. ``30-40%``."""
    return f"{low:g}-{high:g}% centrality"
