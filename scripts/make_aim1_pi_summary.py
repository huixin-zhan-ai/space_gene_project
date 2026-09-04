#!/usr/bin/env python3
"""Create the PI-facing Aim 1 overview figure from canonical result tables."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "aim1"
FIGURES = ROOT / "figures" / "aim1"

COLORS = {
    "radiation": "#D55E00",
    "microgravity": "#0072B2",
    "interaction": "#7A5195",
    "neutral": "#667085",
    "light": "#EEF2F6",
}


def workflow_panel(ax: plt.Axes) -> None:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    steps = [
        (0.02, "OSD-792\n2 × 2 experiment", "Estimate radiation,\nmicrogravity, interaction"),
        (0.35, "Disentanglement\nAtlas", "Classify genes and\nGO/Reactome pathways"),
        (0.68, "OSD-104\nreal flight", "Jointly measure\nflight-like components"),
    ]
    for x, title, subtitle in steps:
        box = FancyBboxPatch(
            (x, 0.25), 0.27, 0.52,
            boxstyle="round,pad=0.018,rounding_size=0.025",
            facecolor="#F7F9FC", edgecolor="#98A2B3", linewidth=1.2,
        )
        ax.add_patch(box)
        ax.text(x + 0.135, 0.60, title, ha="center", va="center", weight="bold", fontsize=10)
        ax.text(x + 0.135, 0.38, subtitle, ha="center", va="center", fontsize=8.5, color="#475467")
    for x in (0.30, 0.63):
        ax.annotate("", xy=(x + 0.035, 0.51), xytext=(x, 0.51), arrowprops={"arrowstyle": "->", "lw": 1.5})
    ax.text(0.5, 0.07, "OSD-545 provides descriptive human ortholog/pathway support (one array per condition)",
            ha="center", va="center", fontsize=8.5, color="#475467")


def main() -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    atlas = pd.read_csv(RESULTS / "disentanglement_atlas_gene_level.csv")
    decomposition = pd.read_csv(RESULTS / "osd104_decomposition_coefficients.csv")
    pathways = pd.read_csv(RESULTS / "osd792_to_osd104_pathway_comparison.csv")

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9})
    fig = plt.figure(figsize=(13.2, 8.2), facecolor="white")
    grid = fig.add_gridspec(2, 2, height_ratios=(0.9, 1.25), hspace=0.38, wspace=0.28)
    ax_workflow = fig.add_subplot(grid[0, :])
    ax_genes = fig.add_subplot(grid[1, 0])
    right = grid[1, 1].subgridspec(2, 1, hspace=0.55)
    ax_decomp = fig.add_subplot(right[0, 0])
    ax_path = fig.add_subplot(right[1, 0])

    workflow_panel(ax_workflow)
    ax_workflow.set_title("A. Aim 1 analysis design", loc="left", weight="bold", fontsize=11)

    labels = ["Radiation", "Microgravity", "Interaction"]
    keys = ["radiation-dominant", "microgravity-dominant", "interaction-dominant"]
    counts = atlas["atlas_classification"].value_counts()
    values = [int(counts.get(key, 0)) for key in keys]
    bars = ax_genes.barh(labels, values, color=[COLORS[e] for e in ("radiation", "microgravity", "interaction")])
    ax_genes.invert_yaxis()
    ax_genes.bar_label(bars, padding=4, weight="bold")
    ax_genes.set_xlabel("Dominant responsive genes")
    ax_genes.set_title("B. OSD-792 gene-level Atlas", loc="left", weight="bold", fontsize=11)
    ax_genes.text(0.02, -0.17, f"14,724 genes tested after filtering; {int(counts.get('non-responsive', 0)):,} did not meet\nFDR < 0.05 and |log₂FC| ≥ 0.30.",
                  transform=ax_genes.transAxes, fontsize=8.5, color="#475467", va="top")
    ax_genes.spines[["top", "right", "left"]].set_visible(False)
    ax_genes.tick_params(axis="y", length=0)

    effects = decomposition.loc[decomposition["component"].isin(("radiation", "microgravity", "interaction"))].copy()
    y = np.arange(3)
    estimates = effects["coefficient"].to_numpy()
    errors = np.vstack([
        estimates - effects["permutation_ci_low"].to_numpy(),
        effects["permutation_ci_high"].to_numpy() - estimates,
    ])
    ax_decomp.errorbar(estimates, y, xerr=errors, fmt="o", capsize=3, markersize=6,
                       color="#101828", ecolor="#667085")
    ax_decomp.axvline(0, color="#98A2B3", lw=1)
    ax_decomp.set_yticks(y, labels)
    ax_decomp.invert_yaxis()
    ax_decomp.set_xlabel("Flight log₂FC per 1-SD OSD-792 effect")
    ax_decomp.set_title("C. OSD-104 joint decomposition (95% CI)", loc="left", weight="bold", fontsize=11)
    ax_decomp.text(0.99, 0.95, f"Weighted R² = {effects['weighted_model_r2'].iloc[0]:.3f}",
                   transform=ax_decomp.transAxes, ha="right", va="top", fontsize=8.5, weight="bold")
    ax_decomp.spines[["top", "right"]].set_visible(False)

    summary = pathways.groupby(["library", "effect"], as_index=False)["nes_correlation"].first()
    library_names = ["GO BP", "Reactome"]
    library_keys = ["GO_Biological_Process_2023", "Reactome_2022"]
    x = np.arange(2)
    width = 0.23
    for offset, effect in zip((-width, 0, width), ("radiation", "microgravity", "interaction")):
        vals = [float(summary.loc[(summary.library == lib) & (summary.effect == effect), "nes_correlation"].iloc[0]) for lib in library_keys]
        ax_path.bar(x + offset, vals, width, label=effect.capitalize(), color=COLORS[effect])
    ax_path.axhline(0, color="#98A2B3", lw=1)
    ax_path.set_xticks(x, library_names)
    ax_path.set_ylabel("NES correlation with flight")
    ax_path.set_title("D. Pathway-level transfer to OSD-104", loc="left", weight="bold", fontsize=11)
    ax_path.legend(frameon=False, ncol=3, fontsize=8, loc="upper left")
    ax_path.spines[["top", "right"]].set_visible(False)

    fig.suptitle("Aim 1 — Radiation and Microgravity Disentanglement", x=0.06, ha="left", fontsize=17, weight="bold")
    fig.text(0.06, 0.925, "Proposal-aligned analysis of OSD-792, OSD-104, and OSD-545", fontsize=10.5, color="#475467")
    fig.text(0.06, 0.026, "Interpretation: detectable cross-study components are present, but they explain only 2.9% of weighted flight-response variation; association is not causal attribution.",
             fontsize=8.7, color="#344054")
    fig.subplots_adjust(top=0.88, bottom=0.14, left=0.10, right=0.97)

    for extension in ("png", "pdf"):
        fig.savefig(FIGURES / f"aim1_pi_overview.{extension}", dpi=300, facecolor="white")
    plt.close(fig)
    print(f"Wrote {FIGURES / 'aim1_pi_overview.png'} and PDF")


if __name__ == "__main__":
    main()
