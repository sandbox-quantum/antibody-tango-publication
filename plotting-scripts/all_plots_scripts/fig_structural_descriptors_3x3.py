# Copyright (c) 2026 SandboxAQ. All rights reserved.
# SPDX-License-Identifier: MIT
# Supporting code for "The Good, The Bad, and The Ugly of Antibody Design:
# A Roadmap for Integrating Co-folding with Absolute Binding Free Energy
# Calculations" (SandboxAQ). See the LICENSE file for full terms.

"""
Combined 3×3 publication figure: structural descriptor distributions and charge
error analysis for the ATM antibody-antigen benchmark systems (1BJ1, 1DQJ, 3HFM).

Layout
------
Row 0 — Per-system prediction error stratified by |ΔQ| (formal charge change).
         One boxplot panel per PDB system, y-axis shared across the row.
Row 1 — Buried surface area (BSA) | Buried polar surface area (PSA)
         | Hydrophobic contact counts.
Row 2 — Total hydrogen bonds | Total ionic interactions | Total π interactions.

All inputs are read from files co-located with this script:
  - ``data_charge_by_system.json``  (charge annotation data)
  - ``sprint_2_corrected_fps/sprint2_absolute_fingerprints.csv``
  - ``sprint_2_corrected_fps/sprint2_bsa_psa_deltas.csv``

Usage
-----
    python fig_structural_descriptors_3x3.py [--output PATH] [--dpi N]
"""
from __future__ import annotations

import argparse
import json
import pathlib
from collections import defaultdict
from typing import NamedTuple

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.transforms import blended_transform_factory
from scipy import stats

_HERE = pathlib.Path(__file__).resolve().parent
_CHARGE_DATA = _HERE / "data" / "data_charge_by_system.json"
_FP_DATA = _HERE / "data" / "sprint2_absolute_fingerprints.csv"
_SASA_DATA = _HERE / "data" / "sprint2_bsa_psa_deltas.csv"
_DEFAULT_OUT = _HERE / "figures" / "fig_structural_descriptors_3x3.png"

# Canonical systems — excludes 3HFM_TRUNCATED which is an artefact of the
# equilibration pipeline and not a distinct biological system.
_SYSTEMS = ["1BJ1", "1DQJ", "3HFM"]

# Per-system palette, consistent across all three rows. Hex values reproduce
# the aq_theme web-light data_colors[:3] used in the original publication
# rendering; inlined here so this script has no internal-package dependency.
_SYSTEM_COLORS = ("#5D9D6F", "#D9663A", "#2AA1BC")  # GREEN, ORANGE, BLUE


# ------------------------------------------------------------------ #
# Data loading                                                         #
# ------------------------------------------------------------------ #


class PairwiseRecord(NamedTuple):
    """Single pairwise DDG annotation record for the charge error panels."""

    pdb_id: str
    mutation_label: str
    ddg_pred: float
    ddg_exp: float
    absolute_error: float
    delta_q: int


def _load_charge_records(path: pathlib.Path) -> list[PairwiseRecord]:
    raw = json.loads(path.read_text())
    return [PairwiseRecord(**row) for row in raw]


def _load_fingerprints(path: pathlib.Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    df["Total_HBonds"] = df["HBDonor"] + df["HBAcceptor"]
    df["Total_Ionic"] = df["Anionic"] + df["Cationic"]
    # π count: stacking + cation-π (counted from both orientations).
    df["Total_Pi"] = df["PiStacking"] + df["CationPi"] + df["PiCation"]
    return df[df["System"].isin(_SYSTEMS)]


def _load_sasa(path: pathlib.Path) -> pd.DataFrame:
    return pd.read_csv(path)[lambda df: df["System"].isin(_SYSTEMS)]


# ------------------------------------------------------------------ #
# Panel drawing helpers                                                #
# ------------------------------------------------------------------ #


def _safe_violin_arr(arr: np.ndarray) -> np.ndarray:
    """
    Guard against scipy gaussian_kde failure on constant-value arrays.

    When every mutant has the same count (e.g. zero π interactions across a whole
    system), the KDE bandwidth collapses to zero.  We add a ±ε pinch so the KDE
    has something to work with — the visual result is a very thin sliver which
    accurately communicates "no variance" to the reader.
    """
    if len(arr) < 2 or np.all(arr == arr[0]):
        eps = 1e-9
        return np.array([arr[0] - eps, arr[0], arr[0] + eps])
    return arr


def _draw_charge_panel(
    ax: plt.Axes,
    records: list[PairwiseRecord],
    pdb_id: str,
    violin_color: str,
    show_ylabel: bool,
) -> None:
    """
    Violin plot of absolute prediction error binned by |ΔQ| for one PDB system.

    Spearman rho (DDG_pred vs DDG_exp) is annotated near the top of each violin
    using a blended transform so the text always sits at axes-fraction y=0.97,
    decoupled from the data range.
    """
    sys_recs = [r for r in records if r.pdb_id == pdb_id]

    bin_errors: dict[int, list[float]] = defaultdict(list)
    bin_pairs: dict[int, list[tuple[float, float]]] = defaultdict(list)
    for rec in sys_recs:
        abs_dq = abs(rec.delta_q)
        bin_errors[abs_dq].append(rec.absolute_error)
        bin_pairs[abs_dq].append((rec.ddg_pred, rec.ddg_exp))

    abs_dqs = sorted(bin_errors)
    data = [_safe_violin_arr(np.array(bin_errors[q])) for q in abs_dqs]
    labels = [rf"$|\Delta Q|={q}$" for q in abs_dqs]

    parts = ax.violinplot(data, showmeans=True, showmedians=False, showextrema=True)
    for pc in parts["bodies"]:
        pc.set_facecolor(violin_color)
        pc.set_edgecolor("black")
        pc.set_alpha(0.75)
    for key in ("cmeans", "cbars", "cmaxes", "cmins"):
        parts[key].set_color("black")

    ax.set_xticks(range(1, len(abs_dqs) + 1))
    ax.set_xticklabels(labels)

    trans = blended_transform_factory(ax.transData, ax.transAxes)
    for violin_pos, q in enumerate(abs_dqs, start=1):
        pairs = bin_pairs[q]
        if len(pairs) < 3:
            continue
        pred_arr = np.array([p[0] for p in pairs])
        exp_arr = np.array([p[1] for p in pairs])
        rho, pval = stats.spearmanr(pred_arr, exp_arr)
        pval_str = "p<0.001" if pval < 0.001 else f"p={pval:.3f}"
        ax.text(
            violin_pos,
            0.97,
            rf"$\rho$={rho:.2f}" + "\n" + pval_str,
            transform=trans,
            ha="center",
            va="top",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.5),
        )

    y_min, y_max = ax.get_ylim()
    ax.set_ylim(y_min, y_max * 1.2)
    ax.set_title(pdb_id)
    if show_ylabel:
        ax.set_ylabel(r"$\epsilon_i$ (kcal/mol)")


def _draw_violin_panel(
    ax: plt.Axes,
    mut_data: list[np.ndarray],
    wt_values: list[float | None],
    title: str,
    ylabel: str,
    colors: list[str],
    integer_yticks: bool = False,
    show_legend: bool = False,
) -> None:
    """
    Violin plot of mutant distributions with a WT baseline marker per system.

    Each system's wild-type value is shown as a short red dashed segment across
    the violin width, making it easy to spot whether mutations generally increase
    or decrease the quantity of interest.
    """
    safe_data = [_safe_violin_arr(arr) for arr in mut_data]
    parts = ax.violinplot(safe_data, showmeans=True, showmedians=False, showextrema=True)

    for pc, color in zip(parts["bodies"], colors):
        pc.set_facecolor(color)
        pc.set_edgecolor("black")
        pc.set_alpha(0.6)
    for key in ("cmeans", "cbars", "cmaxes", "cmins"):
        parts[key].set_color("black")

    for idx, wt_val in enumerate(wt_values):
        if wt_val is None:
            continue
        label = "Wild-Type" if (idx == 0 and show_legend) else None
        ax.plot(
            [idx + 1 - 0.2, idx + 1 + 0.2],
            [wt_val, wt_val],
            color="red",
            linestyle="--",
            linewidth=2,
            zorder=5,
            label=label,
        )

    ax.set_title(title)
    ax.set_ylabel(ylabel)
    ax.set_xticks(range(1, len(_SYSTEMS) + 1))
    ax.set_xticklabels(_SYSTEMS, rotation=0)

    if integer_yticks:
        ax.set_ylim(bottom=-0.5)
        ax.yaxis.get_major_locator().set_params(integer=True)
    if show_legend:
        ax.legend(
            loc="lower right",
            framealpha=1.0,
            facecolor="white",
            edgecolor="none",
        )


# ------------------------------------------------------------------ #
# Figure assembly                                                       #
# ------------------------------------------------------------------ #


def build_figure(
    charge_records: list[PairwiseRecord],
    fp_df: pd.DataFrame,
    sasa_df: pd.DataFrame,
) -> plt.Figure:
    """
    Assemble the 3×3 figure.
    """
    fig, axes = plt.subplots(3, 3, figsize=(18, 16))

    # One distinct colour per system, consistent across all three rows.
    system_colors = list(_SYSTEM_COLORS)

    # ---- Row 0: charge error panels (one per PDB system) ------------ #
    for col_idx, (pdb_id, color) in enumerate(zip(_SYSTEMS, system_colors)):
        _draw_charge_panel(
            axes[0, col_idx],
            charge_records,
            pdb_id,
            violin_color=color,
            show_ylabel=(col_idx == 0),
        )
    # Sync y-limits across the row so the three systems are comparable.
    row0_ylims = [axes[0, col].get_ylim() for col in range(3)]
    y_min = min(lo for lo, _ in row0_ylims)
    y_max = max(hi for _, hi in row0_ylims)
    for col_idx in range(3):
        axes[0, col_idx].set_ylim(y_min, y_max)

    # ---- Row 1: SASA (BSA, PSA) + hydrophobic contacts -------------- #
    bsa_mut = [sasa_df[sasa_df["System"] == sys]["mut_BSA"].values for sys in _SYSTEMS]
    bsa_wt = [
        float(sasa_df[sasa_df["System"] == sys]["wt_BSA"].iloc[0]) for sys in _SYSTEMS
    ]
    _draw_violin_panel(
        axes[1, 0],
        bsa_mut,
        bsa_wt,
        title="Total Buried Surface Area (BSA)",
        ylabel=r"BSA (nm$^2$)",
        colors=system_colors,
        show_legend=True,
    )

    psa_mut = [
        sasa_df[sasa_df["System"] == sys]["mut_Buried_PSA"].values for sys in _SYSTEMS
    ]
    psa_wt = [
        float(sasa_df[sasa_df["System"] == sys]["wt_Buried_PSA"].iloc[0])
        for sys in _SYSTEMS
    ]
    _draw_violin_panel(
        axes[1, 1],
        psa_mut,
        psa_wt,
        title="Buried Polar Surface Area (PSA)",
        ylabel=r"Buried PSA (nm$^2$)",
        colors=system_colors,
    )

    hphob_mut = [
        fp_df[(fp_df["System"] == sys) & (fp_df["Mutation"] != "WT")][
            "Hydrophobic"
        ].values
        for sys in _SYSTEMS
    ]
    hphob_wt = [
        float(
            fp_df[(fp_df["System"] == sys) & (fp_df["Mutation"] == "WT")][
                "Hydrophobic"
            ].iloc[0]
        )
        if not fp_df[(fp_df["System"] == sys) & (fp_df["Mutation"] == "WT")].empty
        else None
        for sys in _SYSTEMS
    ]
    _draw_violin_panel(
        axes[1, 2],
        hphob_mut,
        hphob_wt,
        title="Hydrophobic Contacts",
        ylabel="Count",
        colors=system_colors,
        integer_yticks=True,
    )

    # ---- Row 2: remaining interaction fingerprint panels ------------- #
    fp_panel_specs: list[tuple[str, str, str]] = [
        ("Total_HBonds", "Total Hydrogen Bonds\n(Donor + Acceptor)", "Count"),
        ("Total_Ionic", "Total Ionic Interactions\n(Salt Bridges)", "Count"),
        (
            "Total_Pi",
            r"Total $\pi$ Interactions" + "\n" + r"($\pi$-Stacking + Cation-$\pi$)",
            "Count",
        ),
    ]
    for col_idx, (feat, title, ylabel) in enumerate(fp_panel_specs):
        mut_data = [
            fp_df[(fp_df["System"] == sys) & (fp_df["Mutation"] != "WT")][feat].values
            for sys in _SYSTEMS
        ]
        wt_vals: list[float | None] = [
            float(
                fp_df[(fp_df["System"] == sys) & (fp_df["Mutation"] == "WT")][
                    feat
                ].iloc[0]
            )
            if not fp_df[(fp_df["System"] == sys) & (fp_df["Mutation"] == "WT")].empty
            else None
            for sys in _SYSTEMS
        ]
        _draw_violin_panel(
            axes[2, col_idx],
            mut_data,
            wt_vals,
            title=title,
            ylabel=ylabel,
            colors=system_colors,
            integer_yticks=True,
            show_legend=(col_idx == 0),
        )

    fig.tight_layout(h_pad=1.5)
    return fig


# ------------------------------------------------------------------ #
# Entry point                                                          #
# ------------------------------------------------------------------ #


def _parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=pathlib.Path,
        default=_DEFAULT_OUT,
        help="Output PNG path (default: %(default)s).",
    )
    parser.add_argument(
        "--dpi",
        type=int,
        default=150,
        help="PNG resolution in DPI (default: %(default)s).",
    )
    return parser.parse_args()


def main() -> None:
    args = _parse_args()

    matplotlib.use("Agg")
    plt.rcParams["figure.facecolor"] = "white"
    plt.rcParams["axes.facecolor"] = "white"
    plt.rcParams["axes.titlecolor"] = "black"
    plt.rcParams["font.weight"] = "normal"
    plt.rcParams["axes.titleweight"] = "normal"
    plt.rcParams["axes.labelweight"] = "normal"

    charge_records = _load_charge_records(_CHARGE_DATA)
    fp_df = _load_fingerprints(_FP_DATA)
    sasa_df = _load_sasa(_SASA_DATA)

    fig = build_figure(charge_records, fp_df, sasa_df)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, bbox_inches="tight", dpi=args.dpi)
    plt.close(fig)
    print(f"Saved to {args.output}")


if __name__ == "__main__":
    main()
