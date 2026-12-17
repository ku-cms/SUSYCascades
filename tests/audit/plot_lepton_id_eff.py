#!/usr/bin/env python3
"""Standalone 2D (pT, eta) lepton ID efficiency diagnostic for SUSYCascades.

Monitors Gold vs. !Gold (Silver + Bronze, default) or Gold vs. Baseline
(Gold + Silver + Bronze) across TnP-aligned pT and |eta| bins in reduced ntuples,
in either single-run mode or before/after comparison mode.
"""

from __future__ import annotations

import argparse
import glob
import json
import os
import sys
from typing import Dict, List, Optional, Sequence

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot


# LepQual_lep enum from include/Particle.hh: enum LepID { kGold, kSilver, kBronze };
K_GOLD = 0
K_SILVER = 1
K_BRONZE = 2

# Systematic tree markers to exclude during nominal-tree auto-discovery
SYS_MARKERS = (
    "_Jer",
    "_Jes",
    "_JES",
    "_JER",
    "_METUncer",
    "_MET",
)
SYS_SUFFIXES = ("Up", "Down", "_up", "_down")

FLAVOR_SPECS = {
    "electron": {
        "title": "Electrons (|PDGID| = 11)",
        "pdg": 11,
        "pt_edges": [2.0, 4.0, 7.0, 10.0, 20.0, 45.0, 75.0, 500.0],
        "eta_edges_abs": [0.0, 0.8, 1.4442, 1.566, 2.5],
        "eta_edges_signed": [-2.5, -1.566, -1.4442, -0.8, 0.0, 0.8, 1.4442, 1.566, 2.5],
    },
    "muon": {
        "title": "Muons (|PDGID| = 13)",
        "pdg": 13,
        "pt_edges": [3.0, 6.0, 10.0, 20.0, 45.0, 500.0],
        "eta_edges_abs": [0.0, 0.9, 1.2, 2.1, 2.4],
        "eta_edges_signed": [-2.4, -2.1, -1.2, -0.9, 0.0, 0.9, 1.2, 2.1, 2.4],
    },
    "all_leptons": {
        "title": "All Leptons (e + mu)",
        "pdg": None,
        "pt_edges": [2.0, 4.0, 7.0, 10.0, 20.0, 45.0, 75.0, 500.0],
        "eta_edges_abs": [0.0, 0.8, 1.4442, 1.566, 2.5],
        "eta_edges_signed": [-2.5, -1.566, -1.4442, -0.8, 0.0, 0.8, 1.4442, 1.566, 2.5],
    },
}


def resolve_inputs(patterns: Sequence[str]) -> List[str]:
    """Expand files, directories, and glob patterns into sorted ROOT file paths."""
    paths: List[str] = []
    for item in patterns:
        if os.path.isdir(item):
            paths.extend(sorted(glob.glob(os.path.join(item, "*.root"))))
        else:
            matched = sorted(glob.glob(item))
            if matched:
                paths.extend(matched)
            elif os.path.exists(item):
                paths.append(item)
    deduped = list(dict.fromkeys(os.path.abspath(p) for p in paths if p.endswith(".root")))
    if not deduped:
        raise FileNotFoundError(f"No .root files resolved from inputs: {list(patterns)}")
    return deduped


def parse_edge_list(raw: Optional[str], name: str) -> Optional[List[float]]:
    """Parse a comma-separated list of strictly increasing bin edges."""
    if raw is None:
        return None
    edges = [float(x.strip()) for x in raw.split(",") if x.strip()]
    if len(edges) < 2 or any(b <= a for a, b in zip(edges[:-1], edges[1:])):
        raise ValueError(f"Invalid {name} (must be >=2 strictly increasing numbers): {raw}")
    return edges


def is_systematic_tree(name: str) -> bool:
    """Return True if a TTree name represents a systematic variation tree."""
    if any(marker in name for marker in SYS_MARKERS):
        return True
    return name.endswith(SYS_SUFFIXES)


def discover_nominal_trees(rfile: uproot.ReadOnlyDirectory, tree_override: Optional[str]) -> List[str]:
    """Return nominal physics TTree names containing PT_lep."""
    raw_keys = sorted(set(k.split(";")[0] for k in rfile.keys()))
    if tree_override:
        if tree_override not in raw_keys:
            return []
        tree = rfile[tree_override]
        return [tree_override] if "PT_lep" in tree.keys() else []

    if "KUAnalysis" in raw_keys:
        tree = rfile["KUAnalysis"]
        if getattr(tree, "classname", "") == "TTree" and "PT_lep" in tree.keys():
            return ["KUAnalysis"]

    selected: List[str] = []
    for name in raw_keys:
        if name == "EventCount" or is_systematic_tree(name):
            continue
        obj = rfile[name]
        if getattr(obj, "classname", "") == "TTree" and "PT_lep" in obj.keys():
            selected.append(name)
    return selected


def load_leptons(
    files: Sequence[str],
    tree_override: Optional[str],
    source_filter: str,
    use_weighted: bool,
) -> Dict[str, np.ndarray]:
    """Load flattened per-lepton arrays across all input files and nominal trees."""
    pts, etas, pdgs, quals, weights = [], [], [], [], []
    n_events = 0
    n_trees = 0

    for fp in files:
        with uproot.open(fp) as rf:
            trees = discover_nominal_trees(rf, tree_override)
            for tname in trees:
                t = rf[tname]
                if t.num_entries == 0:
                    continue
                n_trees += 1
                n_events += t.num_entries
                keys = set(t.keys())
                branches = ["PT_lep", "Eta_lep", "PDGID_lep", "LepQual_lep"]
                has_source = "SourceID_lep" in keys
                has_weight = use_weighted and ("weight" in keys)
                if has_source:
                    branches.append("SourceID_lep")
                if has_weight:
                    branches.append("weight")

                arr = t.arrays(branches, library="np")
                pt_ev = arr["PT_lep"]
                eta_ev = arr["Eta_lep"]
                pdg_ev = arr["PDGID_lep"]
                qual_ev = arr["LepQual_lep"]

                counts = np.array([len(x) for x in pt_ev], dtype=np.int64)
                if np.sum(counts) == 0:
                    continue

                pt_flat = np.concatenate(pt_ev).astype(np.float64)
                eta_flat = np.concatenate(eta_ev).astype(np.float64)
                pdg_flat = np.abs(np.concatenate(pdg_ev)).astype(np.int64)
                qual_flat = np.concatenate(qual_ev).astype(np.int64)

                if has_weight:
                    w_ev = np.asarray(arr["weight"], dtype=np.float64)
                    w_flat = np.repeat(w_ev, counts)
                else:
                    w_flat = np.ones_like(pt_flat, dtype=np.float64)

                if source_filter != "all" and has_source:
                    src_flat = np.concatenate(arr["SourceID_lep"]).astype(np.int64)
                    # include/Particle.hh: kSignal=0, kTau=1; >1 are non-prompt/fake
                    if source_filter == "prompt":
                        mask = src_flat <= 1
                    else:
                        mask = src_flat > 1
                    pt_flat = pt_flat[mask]
                    eta_flat = eta_flat[mask]
                    pdg_flat = pdg_flat[mask]
                    qual_flat = qual_flat[mask]
                    w_flat = w_flat[mask]

                if len(pt_flat) > 0:
                    pts.append(pt_flat)
                    etas.append(eta_flat)
                    pdgs.append(pdg_flat)
                    quals.append(qual_flat)
                    weights.append(w_flat)

    if not pts:
        empty_f = np.array([], dtype=np.float64)
        empty_i = np.array([], dtype=np.int64)
        return {
            "pt": empty_f,
            "eta": empty_f,
            "pdg": empty_i,
            "qual": empty_i,
            "weight": empty_f,
            "n_events": np.array([n_events], dtype=np.int64),
            "n_trees": np.array([n_trees], dtype=np.int64),
        }

    return {
        "pt": np.concatenate(pts),
        "eta": np.concatenate(etas),
        "pdg": np.concatenate(pdgs),
        "qual": np.concatenate(quals),
        "weight": np.concatenate(weights),
        "n_events": np.array([n_events], dtype=np.int64),
        "n_trees": np.array([n_trees], dtype=np.int64),
    }


def compute_2d_efficiency(
    data: Dict[str, np.ndarray],
    flavor: str,
    denom_mode: str,
    abs_eta: bool,
    pt_edges_override: Optional[Sequence[float]] = None,
    eta_edges_override: Optional[Sequence[float]] = None,
) -> Dict[str, object]:
    """Bin leptons in (pT, eta) and compute Gold/!Gold or Gold/Baseline ratio."""
    spec = FLAVOR_SPECS[flavor]
    pt_edges = np.array(
        pt_edges_override if pt_edges_override is not None else spec["pt_edges"],
        dtype=np.float64,
    )
    if eta_edges_override is not None:
        eta_edges = np.array(eta_edges_override, dtype=np.float64)
    else:
        eta_edges = np.array(
            spec["eta_edges_abs"] if abs_eta else spec["eta_edges_signed"],
            dtype=np.float64,
        )

    if spec["pdg"] is None:
        flav_mask = np.ones_like(data["pdg"], dtype=bool)
    else:
        flav_mask = data["pdg"] == spec["pdg"]

    pt = data["pt"][flav_mask]
    eta = np.abs(data["eta"][flav_mask]) if abs_eta else data["eta"][flav_mask]
    qual = data["qual"][flav_mask]
    w = data["weight"][flav_mask]

    # Clamp high-pT overflow into the top bin (labeled 500+)
    pt_clamped = np.clip(pt, pt_edges[0], pt_edges[-1] - 1e-6)
    eta_clamped = np.clip(eta, eta_edges[0] + 1e-6, eta_edges[-1] - 1e-6)

    is_gold = qual == K_GOLD
    is_silver = qual == K_SILVER
    is_bronze = qual == K_BRONZE
    is_nongold = is_silver | is_bronze
    is_baseline = is_gold | is_nongold
    is_denom = is_baseline if denom_mode == "baseline" else is_nongold

    h_num, _, _ = np.histogram2d(
        eta_clamped[is_gold], pt_clamped[is_gold],
        bins=[eta_edges, pt_edges], weights=w[is_gold],
    )
    h_den, _, _ = np.histogram2d(
        eta_clamped[is_denom], pt_clamped[is_denom],
        bins=[eta_edges, pt_edges], weights=w[is_denom],
    )

    with np.errstate(divide="ignore", invalid="ignore"):
        eff = np.where(h_den > 0, h_num / h_den, np.nan)

    tot_gold = float(np.sum(w[is_gold]))
    tot_silver = float(np.sum(w[is_silver]))
    tot_bronze = float(np.sum(w[is_bronze]))
    tot_nongold = float(np.sum(w[is_nongold]))
    tot_baseline = float(np.sum(w[is_baseline]))
    tot_den = float(np.sum(w[is_denom]))

    ratio_nongold = (tot_gold / tot_nongold) if tot_nongold > 0 else float("nan")
    ratio_baseline = (tot_gold / tot_baseline) if tot_baseline > 0 else float("nan")
    tot_eff = (tot_gold / tot_den) if tot_den > 0 else float("nan")

    return {
        "flavor": flavor,
        "title": spec["title"],
        "pt_edges": pt_edges.tolist(),
        "eta_edges": eta_edges.tolist(),
        "num": h_num,
        "den": h_den,
        "eff": eff,
        "totals": {
            "gold": tot_gold,
            "silver": tot_silver,
            "bronze": tot_bronze,
            "non_gold": tot_nongold,
            "baseline": tot_baseline,
            "denom": tot_den,
            "gold_over_nongold": None if np.isnan(ratio_nongold) else ratio_nongold,
            "gold_over_baseline": None if np.isnan(ratio_baseline) else ratio_baseline,
            "overall_eff": None if np.isnan(tot_eff) else tot_eff,
        },
    }


def _format_edge(val: float, is_top_pt: bool = False) -> str:
    if is_top_pt:
        return f"{int(round(val))}+"
    if abs(val - round(val)) < 1e-6:
        return str(int(round(val)))
    return f"{val:g}"


def _format_count(val: float, weighted: bool) -> str:
    return f"{val:.1f}" if weighted else f"{int(round(val))}"


def _draw_panel(
    ax: plt.Axes,
    mat: np.ndarray,
    num: np.ndarray,
    den: np.ndarray,
    pt_edges: Sequence[float],
    eta_edges: Sequence[float],
    title: str,
    cmap_name: str,
    vmin: float,
    vmax: float,
    is_delta: bool = False,
    weighted: bool = False,
) -> matplotlib.image.AxesImage:
    """Draw one 2D grid heatmap with legible uniform cell sizing."""
    cmap = plt.get_cmap(cmap_name).copy()
    cmap.set_bad(color="#e6e6e6")
    masked = np.ma.masked_invalid(mat)
    im = ax.imshow(
        masked,
        origin="lower",
        aspect="auto",
        cmap=cmap,
        vmin=vmin,
        vmax=vmax,
        interpolation="nearest",
    )

    n_eta, n_pt = mat.shape
    ax.set_xticks(np.arange(-0.5, n_pt, 1.0))
    ax.set_xticklabels(
        [_format_edge(v, i == n_pt) for i, v in enumerate(pt_edges)],
        rotation=35,
        ha="right",
        fontsize=8,
    )
    ax.set_yticks(np.arange(-0.5, n_eta, 1.0))
    ax.set_yticklabels([_format_edge(v) for v in eta_edges], fontsize=8)
    ax.set_xlabel(r"Lepton $p_T$ [GeV]", fontsize=10)
    ax.set_title(title, fontsize=11)

    for iy in range(n_eta):
        for ix in range(n_pt):
            val = mat[iy, ix]
            n_v = num[iy, ix]
            d_v = den[iy, ix]
            if np.isnan(val):
                # In Gold/!Gold mode, show inf (N_gold/0) when Gold > 0 and !Gold == 0
                if not is_delta and n_v > 0 and d_v == 0:
                    txt = f"inf\n({_format_count(n_v, weighted)}/0)"
                    ax.text(ix, iy, txt, ha="center", va="center", fontsize=6.5, color="black")
                continue
            if is_delta:
                txt = f"{val:+.2f}"
                dark_bg = abs(val) > 0.55 * max(abs(vmin), abs(vmax), 1e-6)
            else:
                count_str = f"{_format_count(n_v, weighted)}/{_format_count(d_v, weighted)}"
                txt = f"{val:.2f}\n({count_str})"
                dark_bg = (val - vmin) / max(vmax - vmin, 1e-6) < 0.45
            ax.text(
                ix, iy, txt,
                ha="center", va="center",
                fontsize=6.5 if not is_delta else 7.5,
                color="white" if dark_bg else "black",
            )
    return im


def _denom_labels(denom_mode: str) -> tuple[str, str]:
    if denom_mode == "baseline":
        return "Baseline (Gold + Silver + Bronze)", "Gold / Baseline Efficiency"
    return "!Gold (Silver + Bronze)", "Gold / !Gold Ratio"


def plot_single(
    res: Dict[str, object],
    out_png: str,
    denom_mode: str,
    abs_eta: bool,
    weighted: bool,
    label: str,
) -> None:
    eff = res["eff"]
    num = res["num"]
    den = res["den"]
    pt_edges = res["pt_edges"]
    eta_edges = res["eta_edges"]
    res_title = res["title"]
    denom_lbl, cbar_lbl = _denom_labels(denom_mode)

    fig, ax = plt.subplots(figsize=(9.5, 6.0))
    vmax = 1.0 if denom_mode == "baseline" else max(1.0, float(np.nanmax(eff)) if np.any(~np.isnan(eff)) else 1.0)
    im = _draw_panel(
        ax, eff, num, den, pt_edges, eta_edges,
        title=f"{res_title} -- Gold / {denom_lbl}\n{label}",
        cmap_name="viridis",
        vmin=0.0,
        vmax=vmax,
        is_delta=False,
        weighted=weighted,
    )
    ax.set_ylabel(r"$|\eta|$" if abs_eta else r"Lepton $\eta$", fontsize=10)
    cbar = fig.colorbar(im, ax=ax, pad=0.02)
    cbar.set_label(cbar_lbl, fontsize=10)
    fig.tight_layout()
    fig.savefig(out_png, dpi=160)
    plt.close(fig)


def plot_comparison(
    ref_res: Dict[str, object],
    test_res: Dict[str, object],
    out_png: str,
    denom_mode: str,
    abs_eta: bool,
    weighted: bool,
    ref_label: str,
    test_label: str,
) -> np.ndarray:
    pt_edges = ref_res["pt_edges"]
    eta_edges = ref_res["eta_edges"]
    ref_eff = ref_res["eff"]
    test_eff = test_res["eff"]
    res_title = ref_res["title"]
    delta = test_eff - ref_eff

    denom_lbl, _ = _denom_labels(denom_mode)
    vmax = 1.0 if denom_mode == "baseline" else max(
        1.0,
        float(np.nanmax(ref_eff)) if np.any(~np.isnan(ref_eff)) else 1.0,
        float(np.nanmax(test_eff)) if np.any(~np.isnan(test_eff)) else 1.0,
    )
    max_abs_delta = float(np.nanmax(np.abs(delta))) if np.any(~np.isnan(delta)) else 0.0
    dlim = max(0.05, max_abs_delta * 1.15)
    if denom_mode == "baseline":
        dlim = min(1.0, dlim)

    fig, axes = plt.subplots(1, 3, figsize=(21.0, 6.0), sharey=True)
    im0 = _draw_panel(
        axes[0], ref_eff, ref_res["num"], ref_res["den"], pt_edges, eta_edges,
        title=f"Ref: {ref_label}",
        cmap_name="viridis", vmin=0.0, vmax=vmax, is_delta=False, weighted=weighted,
    )
    axes[0].set_ylabel(r"$|\eta|$" if abs_eta else r"Lepton $\eta$", fontsize=10)
    fig.colorbar(im0, ax=axes[0], pad=0.02, fraction=0.046)

    im1 = _draw_panel(
        axes[1], test_eff, test_res["num"], test_res["den"], pt_edges, eta_edges,
        title=f"Test: {test_label}",
        cmap_name="viridis", vmin=0.0, vmax=vmax, is_delta=False, weighted=weighted,
    )
    fig.colorbar(im1, ax=axes[1], pad=0.02, fraction=0.046)

    im2 = _draw_panel(
        axes[2], delta, test_res["num"], test_res["den"], pt_edges, eta_edges,
        title=f"Delta ({test_label} - {ref_label})",
        cmap_name="RdBu_r", vmin=-dlim, vmax=dlim, is_delta=True, weighted=weighted,
    )
    fig.colorbar(im2, ax=axes[2], pad=0.02, fraction=0.046)

    fig.suptitle(f"{res_title} -- Gold / {denom_lbl}", fontsize=13, y=1.02)
    fig.tight_layout()
    fig.savefig(out_png, dpi=160, bbox_inches="tight")
    plt.close(fig)
    return delta


def export_root(
    root_path: str,
    denom_mode: str,
    abs_eta: bool,
    single_results: Optional[Dict[str, Dict[str, object]]] = None,
    ref_results: Optional[Dict[str, Dict[str, object]]] = None,
    test_results: Optional[Dict[str, Dict[str, object]]] = None,
) -> None:
    """Export TH2D numerator, denominator, and ratio/efficiency histograms via PyROOT."""
    import array
    import ROOT

    ROOT.gROOT.SetBatch(True)
    os.makedirs(os.path.dirname(os.path.abspath(root_path)), exist_ok=True)
    rf = ROOT.TFile.Open(root_path, "RECREATE")
    if not rf or rf.IsZombie():
        raise RuntimeError(f"Failed to open output ROOT file: {root_path}")

    eta_title = "|#eta|" if abs_eta else "#eta"
    denom_short = "Baseline (G+S+B)" if denom_mode == "baseline" else "!Gold (S+B)"
    ratio_short = "Gold / Baseline" if denom_mode == "baseline" else "Gold / !Gold"

    def write_group(results: Dict[str, Dict[str, object]], suffix: str = "") -> None:
        for flav, res in results.items():
            pt_e = array.array("d", res["pt_edges"])
            eta_e = array.array("d", res["eta_edges"])
            n_pt = len(pt_e) - 1
            n_eta = len(eta_e) - 1

            h_num = ROOT.TH2D(f"h_num_{flav}{suffix}", f"{flav} Gold;p_{{T}} [GeV];{eta_title}", n_pt, pt_e, n_eta, eta_e)
            h_den = ROOT.TH2D(f"h_den_{flav}{suffix}", f"{flav} {denom_short};p_{{T}} [GeV];{eta_title}", n_pt, pt_e, n_eta, eta_e)
            h_eff = ROOT.TH2D(f"h_eff_{flav}{suffix}", f"{flav} {ratio_short};p_{{T}} [GeV];{eta_title}", n_pt, pt_e, n_eta, eta_e)

            num = res["num"]
            den = res["den"]
            eff = res["eff"]
            for iy in range(n_eta):
                for ix in range(n_pt):
                    h_num.SetBinContent(ix + 1, iy + 1, float(num[iy, ix]))
                    h_den.SetBinContent(ix + 1, iy + 1, float(den[iy, ix]))
                    if not np.isnan(eff[iy, ix]):
                        h_eff.SetBinContent(ix + 1, iy + 1, float(eff[iy, ix]))
            h_num.Write()
            h_den.Write()
            h_eff.Write()

    if single_results is not None:
        write_group(single_results)
    if ref_results is not None:
        write_group(ref_results, "_ref")
    if test_results is not None:
        write_group(test_results, "_test")
    rf.Close()


def _serialize_res(res: Dict[str, object]) -> Dict[str, object]:
    return {
        "pt_edges": res["pt_edges"],
        "eta_edges": res["eta_edges"],
        "totals": res["totals"],
        "num": res["num"].tolist(),
        "den": res["den"].tolist(),
        "eff": [[None if np.isnan(v) else float(v) for v in row] for row in res["eff"]],
    }


def _print_summary(tag: str, results: Dict[str, Dict[str, object]]) -> None:
    print(f"\n=== {tag} ===")
    print(
        f"{'Flavor':<14} {'Gold':>8} {'Silver':>8} {'Bronze':>8} "
        f"{'!Gold':>8} {'Baseline':>10} {'Gold/!Gold':>12} {'Gold/Base':>11}"
    )
    for flav, res in results.items():
        t = res["totals"]
        ng_str = f"{t['gold_over_nongold']:.4f}" if t["gold_over_nongold"] is not None else "inf"
        bl_str = f"{t['gold_over_baseline']:.4f}" if t["gold_over_baseline"] is not None else "n/a"
        print(
            f"{flav:<14} {t['gold']:>8.1f} {t['silver']:>8.1f} {t['bronze']:>8.1f} "
            f"{t['non_gold']:>8.1f} {t['baseline']:>10.1f} {ng_str:>12} {bl_str:>11}"
        )


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", nargs="+", help="Input ROOT files, directories, or globs (single-run mode)")
    p.add_argument("--ref", nargs="+", help="Reference ROOT files/dirs/globs (comparison mode)")
    p.add_argument("--test", nargs="+", help="Test ROOT files/dirs/globs (comparison mode)")
    p.add_argument("--ref-label", default="Reference", help="Label for reference sample")
    p.add_argument("--test-label", default="Test", help="Label for test sample")
    p.add_argument("--label", default="SUSYCascades Skim", help="Label for single-run plot title")
    p.add_argument("--out-dir", required=True, help="Output directory for PNG plots and JSON summary")
    p.add_argument("--tree", default=None, help="Explicit TTree name (default: auto-discover nominal trees)")
    p.add_argument(
        "--denom", choices=["non_gold", "baseline"], default="non_gold",
        help="Denominator definition: non_gold=(Silver+Bronze) [default], baseline=(Gold+Silver+Bronze)",
    )
    p.add_argument(
        "--source", choices=["all", "prompt", "nonprompt"], default="all",
        help="Filter by SourceID_lep (prompt <= 1, nonprompt > 1, all)",
    )
    p.add_argument("--signed-eta", action="store_true", help="Use signed eta bins instead of |eta| (default: |eta|)")
    p.add_argument("--pt-edges", default=None, help="Optional comma-separated pT bin edges override")
    p.add_argument("--eta-edges", default=None, help="Optional comma-separated eta bin edges override")
    p.add_argument("--weighted", action="store_true", help="Weight leptons by event weight branch")
    p.add_argument("--root-out", default=None, help="Optional output ROOT file path for TH2D histograms")
    args = p.parse_args(argv)

    has_single = args.inputs is not None
    has_comp = args.ref is not None or args.test is not None
    if has_single and has_comp:
        p.error("Use either --inputs (single-run) OR --ref + --test (comparison), not both.")
    if not has_single and not (args.ref is not None and args.test is not None):
        p.error("Must provide either --inputs, or both --ref and --test.")
    return args


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    os.makedirs(args.out_dir, exist_ok=True)
    flavors = ["electron", "muon", "all_leptons"]
    abs_eta = not args.signed_eta
    pt_edges_override = parse_edge_list(args.pt_edges, "--pt-edges")
    eta_edges_override = parse_edge_list(args.eta_edges, "--eta-edges")

    if args.inputs is not None:
        files = resolve_inputs(args.inputs)
        data = load_leptons(files, args.tree, args.source, args.weighted)
        results = {
            f: compute_2d_efficiency(data, f, args.denom, abs_eta, pt_edges_override, eta_edges_override)
            for f in flavors
        }
        for f, res in results.items():
            plot_single(
                res,
                os.path.join(args.out_dir, f"lepton_id_eff_{f}.png"),
                args.denom,
                abs_eta,
                args.weighted,
                args.label,
            )
        summary = {
            "mode": "single",
            "denom": args.denom,
            "source": args.source,
            "abs_eta": abs_eta,
            "weighted": args.weighted,
            "n_files": len(files),
            "n_events": int(data["n_events"][0]),
            "n_trees": int(data["n_trees"][0]),
            "flavors": {f: _serialize_res(res) for f, res in results.items()},
        }
        with open(os.path.join(args.out_dir, "lepton_id_eff_summary.json"), "w") as jf:
            json.dump(summary, jf, indent=2)
        if args.root_out:
            export_root(args.root_out, args.denom, abs_eta, single_results=results)
        _print_summary(f"Single Run ({args.label}, files={len(files)}, events={data['n_events'][0]})", results)
        return 0

    ref_files = resolve_inputs(args.ref)
    test_files = resolve_inputs(args.test)
    ref_data = load_leptons(ref_files, args.tree, args.source, args.weighted)
    test_data = load_leptons(test_files, args.tree, args.source, args.weighted)

    ref_results = {
        f: compute_2d_efficiency(ref_data, f, args.denom, abs_eta, pt_edges_override, eta_edges_override)
        for f in flavors
    }
    test_results = {
        f: compute_2d_efficiency(test_data, f, args.denom, abs_eta, pt_edges_override, eta_edges_override)
        for f in flavors
    }
    deltas = {}
    for f in flavors:
        delta = plot_comparison(
            ref_results[f],
            test_results[f],
            os.path.join(args.out_dir, f"lepton_id_eff_{f}_diff.png"),
            args.denom,
            abs_eta,
            args.weighted,
            args.ref_label,
            args.test_label,
        )
        max_abs = float(np.nanmax(np.abs(delta))) if np.any(~np.isnan(delta)) else 0.0
        deltas[f] = {
            "max_abs_delta": max_abs,
            "delta": [[None if np.isnan(v) else float(v) for v in row] for row in delta],
        }

    summary = {
        "mode": "comparison",
        "denom": args.denom,
        "source": args.source,
        "abs_eta": abs_eta,
        "weighted": args.weighted,
        "ref_label": args.ref_label,
        "test_label": args.test_label,
        "ref": {
            "n_files": len(ref_files),
            "n_events": int(ref_data["n_events"][0]),
            "flavors": {f: _serialize_res(res) for f, res in ref_results.items()},
        },
        "test": {
            "n_files": len(test_files),
            "n_events": int(test_data["n_events"][0]),
            "flavors": {f: _serialize_res(res) for f, res in test_results.items()},
        },
        "diff": deltas,
    }
    with open(os.path.join(args.out_dir, "lepton_id_eff_summary.json"), "w") as jf:
        json.dump(summary, jf, indent=2)
    if args.root_out:
        export_root(args.root_out, args.denom, abs_eta, ref_results=ref_results, test_results=test_results)

    _print_summary(f"Ref: {args.ref_label} (events={ref_data['n_events'][0]})", ref_results)
    _print_summary(f"Test: {args.test_label} (events={test_data['n_events'][0]})", test_results)
    print("\n=== Max |Delta| ===")
    for f in flavors:
        print(f"  {f:<14}: {deltas[f]['max_abs_delta']:.6f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
