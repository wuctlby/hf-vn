"""Compute MC efficiency shape weights (pT weights now; extensible to other shape weights)."""
import argparse
from array import array
import copy
from dataclasses import dataclass, field
from datetime import datetime, timezone
import math
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import ROOT
from scipy.interpolate import InterpolatedUnivariateSpline, PchipInterpolator

SCRIPT_DIR = Path(__file__).resolve().parent
SRC_CHARMBULK_DIR = SCRIPT_DIR.parent
if str(SRC_CHARMBULK_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_CHARMBULK_DIR))

from utils_common import open_yaml, save_yaml  # noqa: E402
from utils_data_model import normalize_particle  # noqa: E402
from utils_list import list_files  # noqa: E402
from utils_log import elapsed, logger  # noqa: E402
from utils_plot import SetObjectStyle  # noqa: E402
from utils_thn import apply_selections, get_sparse, preserve_ranges, release_thn, select_mc_category  # noqa: E402

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)
ROOT.gErrorIgnoreLevel = ROOT.kWarning

# Stable infrastructure constants
PT_WEIGHT_FILE = "pt_weights.root"
FONLL_VARIATIONS = (("cent", "yCent"), ("min", "yMin"), ("max", "yMax"))
B_SPECIES_BINS = {"B+": 1, "B0": 2, "Bs": 3, "Lb": 4}
QA_PLOT_RANGE = {
    "prompt": (36.0, 5.0),
    "nonprompt": (72.0, 10.0),
}
CANVAS_SIZE = (2800, 1200)


# ── 1. Parameter Box ─────────────────────────────────────────────────────────

@dataclass
class WeightJob:
    """Validated parameter box for one entry in config_eff_weights.yaml."""

    # input
    particle: str
    mc_inputs: list[str]
    selections: list = field(default_factory=list)
    # output
    outdir: Path = Path("./weights")
    plots: bool = True
    # weight blocks (extensible: add future shape-weight dicts here)
    pt_weights: dict = field(default_factory=dict)
    # provenance
    raw_cfg: dict = field(default_factory=dict)
    resolved_mc_files: list[str] = field(default_factory=list)

    @classmethod
    def load_config(cls, cfg: dict) -> "WeightJob":
        raw_cfg = copy.deepcopy(cfg)
        particle = normalize_particle(cfg["particle"])
        mc_inputs = list(cfg.get("mc_inputs") or [])
        if not mc_inputs:
            raise ValueError("Job 'mc_inputs' cannot be empty")

        return cls(
            particle=particle,
            mc_inputs=mc_inputs,
            selections=list(cfg.get("selections") or []),
            outdir=Path(cfg["outdir"]),
            plots=bool(cfg.get("plots", True)),
            pt_weights=dict(cfg.get("pt_weights") or {}),
            raw_cfg=raw_cfg,
        )

    def get_mc_inputs(self) -> list[str]:
        if not self.resolved_mc_files:
            self.resolved_mc_files = list_files(self.mc_inputs, suffix=".root", strict=True)
        return self.resolved_mc_files

    def load_pt_theory_cfg(self) -> dict:
        pt_weights_cfg = self.pt_weights
        beauty = pt_weights_cfg.get("beauty_specie")
        if beauty not in (None, "", "B", "BsBmix"):
            raise ValueError(f"Invalid pt_weights.beauty_specie {beauty!r}; expected null, 'B', or 'BsBmix'")
        if beauty == "BsBmix" and self.particle != "Ds":
            raise ValueError(f"pt_weights.beauty_specie='BsBmix' is only supported for Ds, got {self.particle!r}")

        model = pt_weights_cfg.get("model") or {}
        base_name = str(model.get("name", "fonll")).strip() or "fonll"
        if not model.get("prompt"):
            raise ValueError("pt_weights.model.prompt is required")
        if beauty and not model.get("nonprompt"):
            raise ValueError(f"pt_weights.model.nonprompt is required when beauty_specie={beauty!r}")

        raa_models = model.get("raa") or {}
        for raa_name, raa_cfg in raa_models.items():
            if beauty == "BsBmix" and raa_cfg.get("nonprompt") and not raa_cfg.get("bs"):
                raise ValueError(f"RAA model {raa_name!r}: 'bs' path is required for Ds + BsBmix")

        return {
            "base_name": base_name,
            "prompt": model["prompt"],
            "nonprompt": model.get("nonprompt"),
            "raa": raa_models,
            "beauty": beauty,
            "use_bs_mix": self.particle == "Ds" and beauty == "BsBmix",
        }

    def is_calculated(self, kind: str) -> bool:
        block = getattr(self, kind, None)
        return bool(block) and bool(block.get("enabled", True))

    def print_summary(self, active_weights: list[str]) -> None:
        mc_files = self.get_mc_inputs()
        pt_model = (self.pt_weights.get("model") or {}) if self.is_calculated("pt_weights") else {}
        raa_names = list((pt_model.get("raa") or {}).keys())
        lines = [
            f"WeightJob [{self.particle}] -> {self.outdir}",
            f"  MC files   : {len(mc_files)} (first: {mc_files[0]})",
            f"  Selections : {self.selections}",
            f"  Weights    : {active_weights} (plots={self.plots})",
        ]
        if "pt_weights" in active_weights:
            lines.append(
                f"  pt config  : model={pt_model.get('name', 'fonll')}, raa={raa_names}, "
                f"beauty_specie={self.pt_weights.get('beauty_specie')}, "
                f"rebin={self.pt_weights.get('rebin', 1)}, smooth={self.pt_weights.get('smooth', 100)}, "
                f"pre_weights={len(self.pt_weights.get('pre_weights') or [])}"
            )
        print("\n".join(lines), flush=True)


# ── 2. Shared Sparse Projection & Weight Helpers ─────────────────────────────

def load_pre_weights(specs: list[dict]) -> dict[str, ROOT.TH1]:
    """Load optional per-axis pre-weight TH1 histograms for sequential reweighting."""
    weights: dict[str, ROOT.TH1] = {}
    for spec in specs or []:
        axis = spec["axis"]
        file_path = Path(spec["file"])
        hist_path = spec["hist"]
        if axis in weights:
            raise ValueError(f"Duplicate pre_weights entry for axis {axis!r}")
        with ROOT.TFile.Open(str(file_path), "READ") as f:
            if not f or f.IsZombie():
                raise OSError(f"Cannot open pre_weights file: {file_path}")
            hist = f.Get(hist_path)
            if not hist:
                raise KeyError(f"Histogram {hist_path!r} missing in {file_path}")
            cloned = hist.Clone(f"preweight_{axis}")
            cloned.SetDirectory(0)
            weights[axis] = cloned
    return weights


def project_sparse_1d(
    sparse,
    axes: dict[str, int],
    axis_name: str,
    pre_weights: dict[str, ROOT.TH1] | None = None,
    bin_filter: tuple[str, list[int]] | None = None,
) -> tuple[ROOT.TH1D, int]:
    """Project one axis to 1D TH1, optionally filtered on an axis and/or pre-weighted.

    Returns ``(hist, n_out_of_range)`` where ``n_out_of_range`` counts sparse bins
    falling outside a pre-weight histogram's support.
    """
    if axis_name not in axes:
        raise ValueError(f"Axis {axis_name!r} not found in sparse axes {sorted(axes)}")

    active_pw = pre_weights or {}
    for pw_axis in active_pw:
        if pw_axis not in axes:
            raise ValueError(f"Pre-weight axis {pw_axis!r} not found in sparse axes {sorted(axes)}")

    def _project_current() -> tuple[ROOT.TH1D, int]:
        if not active_pw:
            h = sparse.Projection(axes[axis_name], "E")
            h.SetDirectory(0)
            return h, 0

        variables = [axis_name] + [v for v in active_pw if v != axis_name]
        reduced = sparse.Projection(len(variables), array("i", [axes[v] for v in variables]), "EO")
        try:
            result = sparse.Projection(axes[axis_name], "E")
            result.SetDirectory(0)
            result.Reset("ICES")
            coords = array("i", [0] * len(variables))
            n_out = 0
            for idx in range(reduced.GetNbins()):
                content = reduced.GetBinContent(idx, coords)
                if content == 0.0:
                    continue
                factor = 1.0
                for pw_axis, w_hist in active_pw.items():
                    pos = variables.index(pw_axis)
                    center = reduced.GetAxis(pos).GetBinCenter(coords[pos])
                    w_bin = w_hist.FindFixBin(center)
                    if w_bin < 1 or w_bin > w_hist.GetNbinsX():
                        factor = 0.0
                        n_out += 1
                        break
                    val = float(w_hist.GetBinContent(w_bin))
                    if not math.isfinite(val) or val < 0.0:
                        raise ValueError(f"Invalid pre-weight {val!r} on axis {pw_axis!r} at {center}")
                    factor *= val
                if factor == 0.0:
                    continue
                target = coords[0]
                result.SetBinContent(target, result.GetBinContent(target) + content * factor)
                result.SetBinError(target, math.hypot(result.GetBinError(target), reduced.GetBinError(idx) * factor))
            return result, n_out
        finally:
            release_thn(reduced)
            del reduced

    if bin_filter is None:
        return _project_current()

    filter_axis, bins = bin_filter
    if filter_axis not in axes:
        raise ValueError(f"Filter axis {filter_axis!r} not found in sparse axes {sorted(axes)}")
    h_sum = None
    total_out = 0
    with preserve_ranges(sparse):
        for b in bins:
            sparse.GetAxis(axes[filter_axis]).SetRange(b, b)
            h_part, n_out = _project_current()
            total_out += n_out
            if h_sum is None:
                h_sum = h_part
            else:
                h_sum.Add(h_part)
    return h_sum, total_out


def project_mc_files(
    mc_files: list[str],
    sparse_name: str,
    particle: str,
    selections: list,
    axis_name: str,
    pre_weights: dict[str, ROOT.TH1] | None = None,
    bin_filter: tuple[str, list[int]] | None = None,
) -> ROOT.TH1:
    """Stream over raw MC files, project 1D histogram per file, and accumulate."""
    h_total = None
    total_out = 0
    for filename in mc_files:
        ar_file = ROOT.TFile.Open(str(filename), "READ")
        if not ar_file or ar_file.IsZombie():
            raise OSError(f"Cannot open MC ROOT file: {filename}")
        sparse = None
        try:
            sparse, axes = get_sparse(ar_file, name=sparse_name, particle=particle, preprocessed=False)
            select_mc_category(sparse, axes, sparse_name, particle)
            apply_selections(sparse, axes, selections, pt_index=0, nPtbins=1)
            h_file, n_out = project_sparse_1d(sparse, axes, axis_name, pre_weights=pre_weights, bin_filter=bin_filter)
            total_out += n_out
            if h_total is None:
                h_total = h_file
            else:
                h_total.Add(h_file)
        finally:
            release_thn(sparse)
            del sparse
            ar_file.Close()
    if total_out:
        logger.warning(
            "%s: %d sparse bin(s) across %d file(s) outside pre_weights range set to 0",
            sparse_name, total_out, len(mc_files),
        )
    if h_total is None:
        raise ValueError(f"No histogram accumulated for {sparse_name}")
    return h_total


def normalize_hist(histo: ROOT.TH1, name: str, rebin: int = 1) -> ROOT.TH1:
    """Detach, ensure Sumw2, optionally rebin, and normalize to unit integral."""
    histo.SetDirectory(0)
    histo.SetName(name)
    if histo.GetSumw2N() == 0:
        histo.Sumw2()
    if rebin > 1:
        histo.Rebin(rebin)
    integral = histo.Integral()
    if not math.isfinite(integral) or integral <= 0.0:
        raise ValueError(f"Histogram {name!r} has non-positive integral ({integral}); check selections/inputs")
    histo.Scale(1.0 / integral)
    return histo


def compute_ratio_weight(
    h_target: ROOT.TH1,
    h_mc: ROOT.TH1,
    name: str,
    title: str,
    smooth: int = 100,
    warn: bool = False,
) -> tuple[ROOT.TH1, ROOT.TH1]:
    """Return (h_weight, h_weight_raw) = h_target / h_mc, smoothing only over supported bins."""
    h_raw = h_target.Clone(f"{name}_raw")
    h_raw.SetDirectory(0)
    h_raw.Divide(h_target, h_mc)

    valid_bins = []
    n_zero_mc = 0
    for i in range(1, h_raw.GetNbinsX() + 1):
        val = h_raw.GetBinContent(i)
        if h_target.GetBinContent(i) > 0.0 and h_mc.GetBinContent(i) <= 0.0:
            n_zero_mc += 1
        if not math.isfinite(val) or val < 0.0:
            h_raw.SetBinContent(i, 0.0)
            h_raw.SetBinError(i, 0.0)
        elif h_target.GetBinContent(i) > 0.0 and h_mc.GetBinContent(i) > 0.0:
            valid_bins.append(i)

    if warn and n_zero_mc:
        logger.warning(
            "%s: %d supported model bin(s) had empty MC denominator (weight set to 0)",
            h_mc.GetName(), n_zero_mc,
        )

    h_weight = h_raw.Clone(name)
    h_weight.SetDirectory(0)
    h_weight.SetTitle(title)
    if smooth > 0 and len(valid_bins) >= 3:
        # Restrict TH1::Smooth to the supported bin range so boundary zeros are not smeared inward.
        h_weight.GetXaxis().SetRange(valid_bins[0], valid_bins[-1])
        h_weight.Smooth(smooth, "R")
        h_weight.GetXaxis().SetRange(0, 0)
    return h_weight, h_raw


def archive_config(outdir: Path, kind: str, job: WeightJob) -> Path:
    """Archive original job config (SSOT) + resolved file list + UTC timestamp."""
    payload = copy.deepcopy(job.raw_cfg)
    payload["_provenance"] = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "weight_kind": kind,
        "resolved_mc_files": list(job.resolved_mc_files),
    }
    out_path = outdir / f"{kind}_config_used.yaml"
    save_yaml(out_path, payload)
    return out_path


# ── 3. Theory Model Readers (Self-Contained) ─────────────────────────────────

def _interpolate_curves(pt_vals, y_cent, y_min=None, y_max=None):
    splines = {"yCent": InterpolatedUnivariateSpline(pt_vals, y_cent, ext="raise", check_finite=True)}
    if y_min is not None and any(y_min):
        splines["yMin"] = InterpolatedUnivariateSpline(pt_vals, y_min, ext="raise", check_finite=True)
    if y_max is not None and any(y_max):
        splines["yMax"] = InterpolatedUnivariateSpline(pt_vals, y_max, ext="raise", check_finite=True)
    return splines, float(min(pt_vals)), float(max(pt_vals))


def _clamp_spline(spline, pt_min: float, pt_max: float):
    """Evaluate spline saturated at [pt_min, pt_max]."""
    return lambda pt: float(spline(min(max(pt, pt_min), pt_max)))


def _build_binned_integrators(edges, areas_cent, areas_min=None, areas_max=None):
    """Build exact area-conserving bin-edge survival-function integrators via PchipInterpolator."""
    edges = np.asarray(edges, dtype=np.float64).copy()
    if -1e-6 < edges[0] < 0.0:
        edges[0] = 0.0
    integrators = {}
    for key, arr in (("yCent", areas_cent), ("yMin", areas_min), ("yMax", areas_max)):
        if arr is None or not np.any(arr):
            continue
        areas = np.asarray(arr, dtype=np.float64)
        rcdf = np.concatenate([np.cumsum(areas[::-1])[::-1], [0.0]])
        sf = PchipInterpolator(edges, rcdf, extrapolate=False)
        integrators[key] = lambda a, b, _sf=sf: float(_sf(a) - _sf(b))
    return integrators, float(edges[0]), float(edges[-1])


def read_fonll(path: str | Path, particle: str):
    """Read FONLL predictions from .txt or .root -> (integrators_dict, pt_min, pt_max)."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"FONLL file not found: {path}")

    if path.suffix == ".txt":
        df = pd.read_csv(path, sep=r"\s+", comment="#").astype("float64")
        if "pt" in df.columns:
            pt = df["pt"].to_numpy()
            y_cent = df["central"].to_numpy()
            y_min = df["min"].to_numpy() if "min" in df.columns else None
            y_max = df["max"].to_numpy() if "max" in df.columns else None
            # Anchor physical dsigma/dpT(0) = 0 when the grid begins one step above zero.
            if len(pt) >= 2 and pt[0] > 0.0 and pt[0] <= 1.5 * (pt[1] - pt[0]):
                pt = np.concatenate([[0.0], pt])
                y_cent = np.concatenate([[0.0], y_cent])
                if y_min is not None:
                    y_min = np.concatenate([[0.0], y_min])
                if y_max is not None:
                    y_max = np.concatenate([[0.0], y_max])
            splines, pt_min, pt_max = _interpolate_curves(pt, y_cent, y_min, y_max)
            return {k: sp.integral for k, sp in splines.items()}, pt_min, pt_max

        if {"ptmin", "ptmax"}.issubset(df.columns):
            ptmin = df["ptmin"].to_numpy()
            ptmax = df["ptmax"].to_numpy()
            if not np.allclose(ptmin[1:], ptmax[:-1]):
                raise ValueError(f"Non-contiguous ptmin/ptmax bins in FONLL txt: {path}")
            edges = np.concatenate([ptmin, [ptmax[-1]]])
            return _build_binned_integrators(
                edges,
                df["central"].to_numpy(),
                df["min"].to_numpy() if "min" in df.columns else None,
                df["max"].to_numpy() if "max" in df.columns else None,
            )

        raise ValueError(f"Unrecognized FONLL txt columns in {path}: {list(df.columns)}")

    if path.suffix == ".root":
        with ROOT.TFile.Open(str(path), "READ") as f:
            if not f or f.IsZombie():
                raise OSError(f"Cannot open FONLL ROOT file: {path}")

            species = particle
            # Auto-detect the known Dzero <-> Dplus swap in legacy FONLL ROOT files:
            # physically f(c->D0) / f(c->D+) ~ 2.41, so Integral(D0) must exceed Integral(D+).
            if species in ("Dzero", "Dplus"):
                h_d0 = f.Get("Prompt/Dzero/hFonllPromptDzeroCentral")
                h_dp = f.Get("Prompt/Dplus/hFonllPromptDplusCentral")
                if h_d0 and h_dp and h_dp.Integral() > h_d0.Integral():
                    swapped = "Dplus" if species == "Dzero" else "Dzero"
                    logger.warning(
                        "%s has swapped Prompt/Dzero (%.3e) vs Prompt/Dplus (%.3e); reading Prompt/%s for %s",
                        path.name, h_d0.Integral(), h_dp.Integral(), swapped, species,
                    )
                    species = swapped

            hists = {}
            for key in ("Central", "Min", "Max"):
                obj_path = (
                    f"hFonllBhadron{key}"
                    if species == "B"
                    else f"Prompt/{species}/hFonllPrompt{species}{key}"
                )
                hist = f.Get(obj_path)
                if not hist:
                    raise KeyError(f"Missing {obj_path!r} in FONLL file {path}")
                hists[key] = hist

            nbins = hists["Central"].GetNbinsX()
            edges = np.array([hists["Central"].GetBinLowEdge(i) for i in range(1, nbins + 2)], dtype=np.float64)
            widths = np.diff(edges)
            areas_cent = np.array([hists["Central"].GetBinContent(i) for i in range(1, nbins + 1)], dtype=np.float64) * widths
            areas_min = np.array([hists["Min"].GetBinContent(i) for i in range(1, nbins + 1)], dtype=np.float64) * widths
            areas_max = np.array([hists["Max"].GetBinContent(i) for i in range(1, nbins + 1)], dtype=np.float64) * widths
        return _build_binned_integrators(edges, areas_cent, areas_min, areas_max)

    raise ValueError(f"Unsupported FONLL file extension: {path} (expected .root or .txt)")


def read_raa(path: str | Path, prediction: str = "yCent"):
    """Read RAA table (.txt) and return edge-saturated callable RAA(pt)."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"RAA file not found: {path}")
    df = pd.read_csv(path, sep=r"\s+", comment="#").astype("float64")
    if "R_AA_max" in df.columns and "R_AA_min" in df.columns:
        y_cent = 0.5 * (df["R_AA_min"] + df["R_AA_max"]).to_numpy()
        splines, pt_min, pt_max = _interpolate_curves(
            df["PtCent"].to_numpy(), y_cent, df["R_AA_min"].to_numpy(), df["R_AA_max"].to_numpy()
        )
    elif "R_AA" in df.columns:
        splines, pt_min, pt_max = _interpolate_curves(df["PtCent"].to_numpy(), df["R_AA"].to_numpy())
    else:
        raise ValueError(f"Unrecognized RAA columns in {path}: {list(df.columns)}")

    if prediction not in splines:
        raise KeyError(f"RAA prediction {prediction!r} not in {path} (available: {list(splines)})")
    return _clamp_spline(splines[prediction], pt_min, pt_max)


def fill_model_shape(
    h_gen: ROOT.TH1,
    name: str,
    title: str,
    fonll_integral,
    fonll_min: float,
    fonll_max: float,
    raa_fn=None,
    warn: bool = False,
) -> ROOT.TH1:
    """Integrate FONLL(pT) over each MC bin [pt_low, pt_up], multiply by RAA(pt_cent), normalize to 1.

    Model histograms intentionally carry zero errors so ratio weights propagate MC statistics only.
    """
    histo = h_gen.Clone(name)
    histo.SetDirectory(0)
    histo.Reset("ICES")
    histo.SetTitle(title)

    n_out = 0
    n_neg = 0
    valid_edges = []
    for i in range(1, histo.GetNbinsX() + 1):
        pt_low = histo.GetBinLowEdge(i)
        pt_up = histo.GetBinLowEdge(i + 1)
        pt_cent = histo.GetBinCenter(i)
        # Require full bin coverage inside FONLL support (scipy.integral silently clips out-of-range edges).
        if pt_low < fonll_min or pt_up > fonll_max:
            if h_gen.GetBinContent(i) > 0.0:
                n_out += 1
            continue

        val = float(fonll_integral(pt_low, pt_up)) * (raa_fn(pt_cent) if raa_fn else 1.0)
        if val < 0.0:
            n_neg += 1
            val = 0.0
        histo.SetBinContent(i, val)
        histo.SetBinError(i, 0.0)
        valid_edges.append((pt_low, pt_up))

    if warn and n_out:
        cov = f"[{valid_edges[0][0]:g}, {valid_edges[-1][1]:g}]" if valid_edges else "empty"
        logger.warning(
            "%s: %d populated MC bin(s) outside FONLL support [%.4g, %.4g] set to 0 (covered pT: %s)",
            h_gen.GetName(), n_out, fonll_min, fonll_max, cov,
        )
    if n_neg:
        logger.warning("%s: %d bin(s) had negative FONLL integral (clamped to 0)", name, n_neg)

    integral = histo.Integral()
    if not math.isfinite(integral) or integral <= 0.0:
        raise ValueError(f"Model shape {name!r} has non-positive integral ({integral})")
    histo.Scale(1.0 / integral)
    return histo


# ── 4. pT Shape Weight Computer & QA Plots ───────────────────────────────────

def draw_pt_qa(
    canvas_name: str,
    flavour: str,
    particle: str,
    h_gen: ROOT.TH1,
    h_base: ROOT.TH1,
    h_model: ROOT.TH1,
    h_weight: ROOT.TH1,
    h_weight_raw: ROOT.TH1,
    base_label: str,
    model_label: str,
    smooth: int,
) -> ROOT.TCanvas:
    """Two-panel QA canvas: normalized pT shapes (left, logy) and weight ratio (right)."""
    pt_max, ratio_max = QA_PLOT_RANGE[flavour]
    x_title = "#it{p}_{T} (GeV/#it{c})" if flavour == "prompt" else "#it{p}_{T}^{B} (GeV/#it{c})"
    y_title = f"Prompt {particle}" if flavour == "prompt" else "Non-prompt B mother"
    gen_label = "MC Gen Prompt" if flavour == "prompt" else "MC Gen Non-prompt (B)"

    canv = ROOT.TCanvas(canvas_name, canvas_name, *CANVAS_SIZE)
    canv.Divide(2, 1)
    canv._keepalive = []

    # Left panel: shapes
    pad1 = canv.cd(1)
    pad1.SetLeftMargin(0.14)
    pad1.SetRightMargin(0.04)
    pad1.SetTopMargin(0.06)
    pad1.SetBottomMargin(0.12)
    pad1.SetTickx(1)
    pad1.SetTicky(1)
    pad1.SetLogy()
    frame1 = pad1.DrawFrame(0.0, 1e-7, pt_max, 0.5, f";{x_title};{y_title}")
    frame1.GetXaxis().SetTitleOffset(1.15)
    frame1.GetYaxis().SetTitleOffset(1.55)

    leg1 = ROOT.TLegend(0.45, 0.66, 0.90, 0.90)
    leg1.SetFillStyle(0)
    leg1.SetBorderSize(0)
    leg1.SetTextFont(42)
    leg1.SetTextSize(0.036)
    leg1.SetHeader(f"{particle} ({flavour})", "L")

    def _clip_positive_range(hist: ROOT.TH1) -> None:
        pos = [i for i in range(1, hist.GetNbinsX() + 1) if hist.GetBinContent(i) > 0.0]
        if pos:
            hist.GetXaxis().SetRange(pos[0], pos[-1])

    h_gen_d = h_gen.Clone(f"{canvas_name}_gen")
    h_model_d = h_model.Clone(f"{canvas_name}_model")
    h_gen_d.SetDirectory(0)
    h_model_d.SetDirectory(0)

    SetObjectStyle(h_gen_d, color=ROOT.kRed + 1, markersize=0.8, linewidth=2)
    h_gen_d.SetMarkerStyle(24)
    h_gen_d.SetFillStyle(0)

    SetObjectStyle(h_model_d, color=ROOT.kBlack, linestyle=1, linewidth=3)
    h_model_d.SetFillStyle(0)
    _clip_positive_range(h_model_d)

    h_gen_d.Draw("same pe")
    leg1.AddEntry(h_gen_d, gen_label, "lp")
    if h_model is not h_base:
        h_base_d = h_base.Clone(f"{canvas_name}_base")
        h_base_d.SetDirectory(0)
        SetObjectStyle(h_base_d, color=ROOT.kAzure + 2, linestyle=2, linewidth=3)
        h_base_d.SetFillStyle(0)
        _clip_positive_range(h_base_d)
        h_base_d.Draw("same hist l")
        leg1.AddEntry(h_base_d, base_label, "l")
        canv._keepalive.append(h_base_d)
    h_model_d.Draw("same hist l")
    leg1.AddEntry(h_model_d, model_label, "l")
    leg1.Draw()
    canv._keepalive.extend([frame1, h_gen_d, h_model_d, leg1])

    # Right panel: weights (overlay raw unsmoothed ratio when smoothing is enabled)
    pad2 = canv.cd(2)
    pad2.SetLeftMargin(0.14)
    pad2.SetRightMargin(0.04)
    pad2.SetTopMargin(0.06)
    pad2.SetBottomMargin(0.12)
    pad2.SetTickx(1)
    pad2.SetTicky(1)
    frame2 = pad2.DrawFrame(0.0, 0.0, pt_max, ratio_max, f";{x_title};Weight ({model_label} / MC)")
    frame2.GetXaxis().SetTitleOffset(1.15)
    frame2.GetYaxis().SetTitleOffset(1.55)

    ref_line = ROOT.TLine(0.0, 1.0, pt_max, 1.0)
    ref_line.SetLineColor(ROOT.kGray + 2)
    ref_line.SetLineStyle(2)
    ref_line.SetLineWidth(2)
    ref_line.Draw("same")

    leg2 = ROOT.TLegend(0.45, 0.72, 0.90, 0.90)
    leg2.SetFillStyle(0)
    leg2.SetBorderSize(0)
    leg2.SetTextFont(42)
    leg2.SetTextSize(0.036)

    h_w_d = h_weight.Clone(f"{canvas_name}_w")
    h_w_d.SetDirectory(0)
    SetObjectStyle(h_w_d, color=ROOT.kBlack, linewidth=3)
    h_w_d.SetFillStyle(0)

    if smooth > 0:
        h_raw_d = h_weight_raw.Clone(f"{canvas_name}_wraw")
        h_raw_d.SetDirectory(0)
        SetObjectStyle(h_raw_d, color=ROOT.kGray + 1, markersize=0.65, linewidth=1)
        h_raw_d.SetMarkerStyle(24)
        h_raw_d.SetFillStyle(0)
        h_raw_d.Draw("same pe")
        leg2.AddEntry(h_raw_d, "Unsmoothed ratio", "lp")
        h_w_d.Draw("same hist l")
        leg2.AddEntry(h_w_d, f"Smoothed ({smooth})", "l")
        canv._keepalive.append(h_raw_d)
    else:
        h_w_d.Draw("same pe")
        leg2.AddEntry(h_w_d, model_label, "lp")
    leg2.Draw()
    canv._keepalive.extend([frame2, ref_line, h_w_d, leg2])
    return canv


def compute_pt_weights(job: WeightJob) -> Path:
    """Compute pT shape weights for prompt (and optional non-prompt) MC."""
    pt_cfg = job.pt_weights
    rebin = int(pt_cfg.get("rebin", 1))
    smooth = int(pt_cfg.get("smooth", 100))
    mc_files = job.get_mc_inputs()
    theory = job.load_pt_theory_cfg()
    base_name = theory["base_name"]
    base_label = base_name.upper()
    beauty = theory["beauty"]
    use_bs_mix = theory["use_bs_mix"]
    raa_models = theory["raa"]

    pre_weights = load_pre_weights(pt_cfg.get("pre_weights") or [])

    # 1. Project MC generated shapes (streaming per file -> 1D TH1 accumulation)
    h_gen_prompt = project_mc_files(
        mc_files, "GenPrompt", job.particle, job.selections, "Pt", pre_weights=pre_weights
    )
    gen_raw_shapes = {"prompt": normalize_hist(h_gen_prompt, "hPtShapePrompt", rebin)}

    if beauty:
        if use_bs_mix:
            # 50% Bs + 50% (B+, B0, Lb) on FlagBHad for non-prompt Ds
            h_b = project_mc_files(
                mc_files, "GenFD", job.particle, job.selections, "PtBMoth",
                pre_weights=pre_weights,
                bin_filter=("FlagBHad", [B_SPECIES_BINS[s] for s in ("Lb", "B+", "B0")]),
            )
            h_bs = project_mc_files(
                mc_files, "GenFD", job.particle, job.selections, "PtBMoth",
                pre_weights=pre_weights,
                bin_filter=("FlagBHad", [B_SPECIES_BINS["Bs"]]),
            )
            h_b.Scale(0.5 / h_b.Integral())
            h_b.Add(h_bs, 0.5 / h_bs.Integral())
        else:
            h_b = project_mc_files(
                mc_files, "GenFD", job.particle, job.selections, "PtBMoth", pre_weights=pre_weights
            )
        gen_raw_shapes["nonprompt"] = normalize_hist(h_b, "hPtShapeNonPrompt", rebin)
    logger.info("MC generated pT shapes loaded (%s)", elapsed())

    # 2. Load base pp reference predictions (e.g. FONLL)
    fonll = {"prompt": read_fonll(theory["prompt"], job.particle)}
    if beauty:
        fonll["nonprompt"] = read_fonll(theory["nonprompt"], "B")

    # 3. Compute base model shapes & weights, then base x RAA for each configured RAA model
    root_objects: dict[str, list[ROOT.TH1]] = {"gen": list(gen_raw_shapes.values())}
    base_shapes: dict[str, ROOT.TH1] = {}
    qa_items: list[tuple[str, str, ROOT.TH1, ROOT.TH1, ROOT.TH1, str]] = []

    def _compute_flavour_set(tag: str, desc: str, flavour: str, raa_fn=None):
        integrators, f_min, f_max = fonll[flavour]
        x_title = "#it{p}_{T} (GeV/#it{c})" if flavour == "prompt" else "#it{p}_{T}^{B} (GeV/#it{c})"
        fl_label = f"Prompt {job.particle}" if flavour == "prompt" else "Non-prompt B"
        folder = f"{tag}/{flavour}"
        items = []
        cent_shape, cent_w, cent_w_raw = None, None, None
        for var, pred_key in FONLL_VARIATIONS:
            if pred_key not in integrators:
                continue
            h_shape = fill_model_shape(
                gen_raw_shapes[flavour],
                f"hPtShape_{var}",
                f"{fl_label} {desc} ({var});{x_title};Norm. Counts",
                integrators[pred_key], f_min, f_max, raa_fn=raa_fn,
                warn=(raa_fn is None and var == "cent"),
            )
            h_w, h_w_raw = compute_ratio_weight(
                h_shape, gen_raw_shapes[flavour],
                f"hPtWeight_{var}",
                f"{fl_label} pT weight {desc} ({var});{x_title};Weight",
                smooth=smooth,
                warn=(raa_fn is None and var == "cent"),
            )
            items.extend([h_shape, h_w])
            if var == "cent":
                cent_shape, cent_w, cent_w_raw = h_shape, h_w, h_w_raw
        root_objects[folder] = items
        return cent_shape, cent_w, cent_w_raw

    for fl in gen_raw_shapes:
        h_s, h_w, h_raw = _compute_flavour_set(base_name, base_label, fl, raa_fn=None)
        base_shapes[fl] = h_s
        if not raa_models:
            qa_items.append((base_name, fl, h_s, h_w, h_raw, base_label))

    for raa_name, raa_cfg in raa_models.items():
        pred = raa_cfg.get("prediction", "yCent")
        raa_fns = {"prompt": read_raa(raa_cfg["prompt"], pred)}
        if beauty:
            if raa_cfg.get("nonprompt"):
                raa_b = read_raa(raa_cfg["nonprompt"], pred)
                if use_bs_mix:
                    raa_bs = read_raa(raa_cfg["bs"], pred)
                    raa_fns["nonprompt"] = lambda pt, fb=raa_b, fbs=raa_bs: 0.5 * (fb(pt) + fbs(pt))
                else:
                    raa_fns["nonprompt"] = raa_b
            else:
                logger.warning("RAA model %r: no 'nonprompt' input; skipping nonprompt weights", raa_name)

        desc = f"{base_label} #times {raa_name} (R_{{AA}})"
        for fl, raa_fn in raa_fns.items():
            h_s, h_w, h_raw = _compute_flavour_set(raa_name, desc, fl, raa_fn=raa_fn)
            qa_items.append((raa_name, fl, h_s, h_w, h_raw, desc))
        logger.info("Computed pT weights for RAA model %s (%s)", raa_name, elapsed())

    # 4. Write ROOT file, QA plots, and config archive
    job.outdir.mkdir(parents=True, exist_ok=True)
    out_root = job.outdir / PT_WEIGHT_FILE
    with ROOT.TFile.Open(str(out_root), "RECREATE") as outfile:
        for folder, histos in root_objects.items():
            outfile.mkdir(folder, "", True)
            out_dir = outfile.GetDirectory(folder)
            for histo in histos:
                out_dir.WriteTObject(histo, histo.GetName(), "Overwrite")

        outfile.mkdir("qa", "", True)
        qa_dir = outfile.GetDirectory("qa")
        for tag, fl, h_s, h_w, h_raw, desc in qa_items:
            canv_name = f"cPt{'Prompt' if fl == 'prompt' else 'NonPrompt'}_{tag}"
            canv = draw_pt_qa(
                canv_name, fl, job.particle, gen_raw_shapes[fl], base_shapes[fl], h_s, h_w, h_raw,
                base_label, desc, smooth,
            )
            qa_dir.WriteTObject(canv, canv_name, "Overwrite")
            if job.plots:
                plot_dir = job.outdir / "plots" / "pt" / tag
                plot_dir.mkdir(parents=True, exist_ok=True)
                for ext in ("pdf", "png"):
                    canv.SaveAs(str(plot_dir / f"{fl}.{ext}"))
            canv.Close()

    archive_path = archive_config(job.outdir, "pt", job)
    logger.info("Saved pT weights -> %s (config archived: %s, %s)", out_root, archive_path, elapsed())
    return out_root


# ── 5. Dispatch & CLI ────────────────────────────────────────────────────────

# Register future shape-weight computers here (e.g. "pv_weights": compute_pv_weights)
WEIGHTS_FUNCS = {
    "pt_weights": compute_pt_weights,
}


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", nargs="?", default=str(SCRIPT_DIR / "config_eff_weights.yaml"))
    parser.add_argument("--only", nargs="+", choices=sorted(WEIGHTS_FUNCS), help="Run only selected weight kinds")
    parser.add_argument("--dry-run", action="store_true", help="Validate inputs and print job summary without running")
    args = parser.parse_args(argv)

    cfg = open_yaml(args.config)
    entries = cfg.get("weights") or []
    weights_funcs = {k: WEIGHTS_FUNCS[k] for k in args.only} if args.only else WEIGHTS_FUNCS

    n_run = 0
    for entry in entries:
        if not entry.get("enabled", False):
            continue
        job = WeightJob.load_config(entry)
        active = [name for name in weights_funcs if job.is_calculated(name)]
        if not active:
            logger.warning("Job %s has no calculated weights matching %s; skipping", job.outdir, list(weights_funcs))
            continue

        job.get_mc_inputs()
        if "pt_weights" in active:
            job.load_pt_theory_cfg()
        job.print_summary(active)
        if args.dry_run:
            logger.info("[DRY-RUN] Validation passed for %s", job.outdir)
            n_run += 1
            continue

        for name in active:
            weights_funcs[name](job)
        n_run += 1

    if n_run == 0:
        logger.warning("No enabled jobs executed from %s", args.config)


if __name__ == "__main__":
    main()
