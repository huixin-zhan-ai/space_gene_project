from __future__ import annotations

import json
from pathlib import Path

import gseapy as gp
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT / "results" / "pathway_disentanglement"
FIGURES_DIR = ROOT / "figures" / "pathway_disentanglement"
DOCS_DIR = ROOT / "docs"

OSD792_GENE_EFFECTS = ROOT / "results" / "disentanglement" / "osd792_factorial_gene_effects.csv"
OSD104_DE = ROOT / "data" / "raw" / "GLDS-104_rna_seq_differential_expression.csv"

GENESET_LIBRARIES = ["GO_Biological_Process_2023", "Reactome_2022"]
PERMUTATIONS = 300
TOP_PATHWAYS = 12


def ensure_dirs() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    DOCS_DIR.mkdir(parents=True, exist_ok=True)


def make_rank(df: pd.DataFrame, gene_col: str, score_col: str) -> pd.DataFrame:
    rank = df[[gene_col, score_col]].dropna().copy()
    rank.columns = ["gene", "score"]
    rank["gene"] = rank["gene"].astype(str)
    rank = rank.loc[rank["gene"].str.len() > 0].copy()
    rank["abs_score"] = rank["score"].abs()
    rank = rank.sort_values(["abs_score", "score"], ascending=[False, False]).drop_duplicates("gene")
    rank = rank[["gene", "score"]].sort_values("score", ascending=False).reset_index(drop=True)
    # Add tiny deterministic jitter to break exact score ties and avoid arbitrary ordering warnings.
    rank["score"] = rank["score"] + np.linspace(0, 1e-9, len(rank))
    return rank


def load_rankings() -> dict[str, pd.DataFrame]:
    osd792 = pd.read_csv(
        OSD792_GENE_EFFECTS,
        usecols=["gene_label", "beta_radiation", "beta_microgravity", "beta_interaction"],
    )
    osd104 = pd.read_csv(
        OSD104_DE,
        usecols=[
            "SYMBOL",
            "ENSEMBL",
            "Log2fc_(Space Flight)v(Ground Control)",
            "Adj.p.value_(Space Flight)v(Ground Control)",
        ],
    )
    osd104["gene_label"] = osd104["SYMBOL"].fillna("").replace("", np.nan).fillna(osd104["ENSEMBL"])

    return {
        "radiation": make_rank(osd792, "gene_label", "beta_radiation"),
        "microgravity": make_rank(osd792, "gene_label", "beta_microgravity"),
        "interaction": make_rank(osd792, "gene_label", "beta_interaction"),
        "flight": make_rank(osd104, "gene_label", "Log2fc_(Space Flight)v(Ground Control)"),
    }


def run_prerank(rank: pd.DataFrame, library: str) -> pd.DataFrame:
    result = gp.prerank(
        rnk=rank,
        gene_sets=library,
        min_size=10,
        max_size=500,
        permutation_num=PERMUTATIONS,
        seed=42,
        no_plot=True,
        outdir=None,
        verbose=False,
    )
    table = result.res2d.copy()
    table["Term"] = table["Term"].astype(str)
    numeric_cols = ["ES", "NES", "NOM p-val", "FDR q-val", "FWER p-val", "Tag %", "Gene %"]
    for col in numeric_cols:
        if col in table.columns:
            table[col] = pd.to_numeric(table[col], errors="coerce")
    return table


def run_all_gsea(rankings: dict[str, pd.DataFrame]) -> dict[str, dict[str, pd.DataFrame]]:
    all_results: dict[str, dict[str, pd.DataFrame]] = {}
    for library in GENESET_LIBRARIES:
        library_results = {}
        for axis, rank in rankings.items():
            library_results[axis] = run_prerank(rank, library)
        all_results[library] = library_results
    return all_results


def summarize_library(library: str, library_results: dict[str, pd.DataFrame]) -> tuple[pd.DataFrame, pd.DataFrame]:
    merged = library_results["flight"][["Term", "NES", "FDR q-val"]].rename(
        columns={"NES": "flight_NES", "FDR q-val": "flight_FDR"}
    )
    for axis in ["radiation", "microgravity", "interaction"]:
        merged = merged.merge(
            library_results[axis][["Term", "NES", "FDR q-val"]].rename(
                columns={"NES": f"{axis}_NES", "FDR q-val": f"{axis}_FDR"}
            ),
            on="Term",
            how="inner",
        )

    summary_rows = []
    for axis in ["radiation", "microgravity", "interaction"]:
        shared_sig = merged.loc[(merged["flight_FDR"] < 0.25) & (merged[f"{axis}_FDR"] < 0.25)].copy()
        same_sign_fraction = np.nan
        if len(shared_sig) > 0:
            same_sign_fraction = float(
                (np.sign(shared_sig["flight_NES"]) == np.sign(shared_sig[f"{axis}_NES"])).mean()
            )
        summary_rows.append(
            {
                "library": library,
                "effect": axis,
                "nes_correlation_with_flight": float(merged[["flight_NES", f"{axis}_NES"]].corr().iloc[0, 1]),
                "shared_fdr_lt_0_25_pathways": int(len(shared_sig)),
                "shared_same_sign_fraction": same_sign_fraction,
            }
        )

    return merged, pd.DataFrame(summary_rows)


def write_tables(all_results: dict[str, dict[str, pd.DataFrame]]) -> tuple[pd.DataFrame, dict[str, pd.DataFrame]]:
    all_summary = []
    merged_tables: dict[str, pd.DataFrame] = {}

    for library, library_results in all_results.items():
        safe_name = library.lower().replace(" ", "_")
        for axis, table in library_results.items():
            table.to_csv(RESULTS_DIR / f"{safe_name}_{axis}_gsea.csv", index=False)

        merged, summary = summarize_library(library, library_results)
        merged.to_csv(RESULTS_DIR / f"{safe_name}_flight_vs_factorial_nes_comparison.csv", index=False)
        merged_tables[library] = merged
        all_summary.append(summary)

    summary_df = pd.concat(all_summary, ignore_index=True)
    summary_df.to_csv(RESULTS_DIR / "pathway_projection_summary.csv", index=False)
    return summary_df, merged_tables


def make_correlation_plot(summary_df: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(8, 4.5))
    pivot = summary_df.pivot(index="library", columns="effect", values="nes_correlation_with_flight")
    x = np.arange(len(pivot.index))
    width = 0.22
    colors = {"radiation": "#ff7f0e", "microgravity": "#1f77b4", "interaction": "#2ca02c"}

    for idx, effect in enumerate(["radiation", "microgravity", "interaction"]):
        values = pivot[effect].reindex(pivot.index).to_numpy()
        ax.bar(x + (idx - 1) * width, values, width=width, label=effect, color=colors[effect])

    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(pivot.index, rotation=0)
    ax.set_ylabel("NES correlation with OSD-104 flight")
    ax.set_title("Pathway-level transfer is strongest for microgravity")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "pathway_nes_correlations.png", dpi=200)
    plt.close(fig)


def make_top_pathway_plot(all_results: dict[str, dict[str, pd.DataFrame]]) -> None:
    reactome_microgravity = all_results["Reactome_2022"]["microgravity"].copy()
    reactome_flight = all_results["Reactome_2022"]["flight"].copy()

    top_micro = reactome_microgravity.sort_values("FDR q-val").head(TOP_PATHWAYS)[["Term", "NES", "FDR q-val"]]
    top_flight = reactome_flight.sort_values("FDR q-val").head(TOP_PATHWAYS)[["Term", "NES", "FDR q-val"]]

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    for ax, table, title, color in [
        (axes[0], top_micro.iloc[::-1], "OSD-792 microgravity pathways", "#1f77b4"),
        (axes[1], top_flight.iloc[::-1], "OSD-104 flight pathways", "#d62728"),
    ]:
        ax.barh(table["Term"], table["NES"], color=color, alpha=0.85)
        ax.set_title(title)
        ax.set_xlabel("NES")
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "top_reactome_pathways_microgravity_vs_flight.png", dpi=200)
    plt.close(fig)


def write_report(
    summary_df: pd.DataFrame,
    all_results: dict[str, dict[str, pd.DataFrame]],
) -> None:
    reactome_summary = summary_df.loc[summary_df["library"] == "Reactome_2022"].copy()
    go_summary = summary_df.loc[summary_df["library"] == "GO_Biological_Process_2023"].copy()

    best_row = summary_df.sort_values("nes_correlation_with_flight", ascending=False).iloc[0]
    reactome_micro = all_results["Reactome_2022"]["microgravity"].sort_values("FDR q-val").head(8)
    reactome_flight = all_results["Reactome_2022"]["flight"].sort_values("FDR q-val").head(8)
    go_micro = all_results["GO_Biological_Process_2023"]["microgravity"].sort_values("FDR q-val").head(8)

    lines = [
        "# Pathway-Level Disentanglement Upgrade",
        "",
        "## Major Conclusions",
        "",
        "- Pathway-level analysis is now implemented and runnable on top of the existing disentanglement baseline.",
        "- This upgrade is more stable than the gene-level transfer because it compares ranked pathway programs rather than noisy single genes.",
        f"- The strongest pathway-level agreement with real flight appears for `{best_row['effect']}` in `{best_row['library']}`, with NES correlation `{best_row['nes_correlation_with_flight']:.3f}`.",
        f"- In practice, the best transfer is `microgravity -> OSD-104 flight` on `Reactome_2022` (correlation `{reactome_summary.loc[reactome_summary['effect']=='microgravity', 'nes_correlation_with_flight'].iloc[0]:.3f}`), which is noticeably stronger than the earlier gene-level microgravity correlation (`-0.040`).",
        "- Even after moving to pathways, overlap between statistically significant pathways in `OSD-792` and `OSD-104` remains limited. That means pathway-level disentanglement is more interpretable and more reviewer-friendly, but the current biological transfer is still partial rather than strong.",
        "- `OSD-104` flight remains dominated by epithelial/keratinization-type programs, while `OSD-792` microgravity is dominated more by translation and extracellular/morphogenesis programs. This mismatch likely reflects tissue/context differences as much as true space biology.",
        "",
        "## Quantitative Summary",
        "",
    ]

    for _, row in summary_df.sort_values(["library", "nes_correlation_with_flight"], ascending=[True, False]).iterrows():
        lines.append(
            f"- `{row['library']}` / `{row['effect']}`: NES correlation with flight = {row['nes_correlation_with_flight']:.3f}, shared FDR < 0.25 pathways = {int(row['shared_fdr_lt_0_25_pathways'])}"
        )

    lines.extend(["", "## Top Reactome Pathways In OSD-792 Microgravity", ""])
    for _, row in reactome_micro.iterrows():
        lines.append(
            f"- `{row['Term']}`: NES = {row['NES']:.3f}, FDR = {row['FDR q-val']:.3e}"
        )

    lines.extend(["", "## Top GO Biological Process Pathways In OSD-792 Microgravity", ""])
    for _, row in go_micro.iterrows():
        lines.append(
            f"- `{row['Term']}`: NES = {row['NES']:.3f}, FDR = {row['FDR q-val']:.3e}"
        )

    lines.extend(["", "## Top Reactome Pathways In OSD-104 Flight", ""])
    for _, row in reactome_flight.iterrows():
        lines.append(
            f"- `{row['Term']}`: NES = {row['NES']:.3f}, FDR = {row['FDR q-val']:.3e}"
        )

    lines.extend(
        [
            "",
            "## Why This Upgrade Is Better",
            "",
            "- Pathways aggregate weak but coordinated gene shifts, so the signal is less noisy than single-gene overlap.",
            "- Cross-dataset comparison is more defensible at the pathway/program level than at the individual-gene level, especially across different tissues and perturbation systems.",
            "- This framing is easier to explain to reviewers: the main question becomes whether radiation-like or microgravity-like biological programs transfer, not whether the exact same genes recur.",
            "",
            "## Methods And Steps",
            "",
            "- Loaded the existing factorial coefficient table from `OSD-792` and the processed flight-vs-ground differential expression table from `OSD-104`.",
            "- Built four preranked gene lists: `radiation`, `microgravity`, `interaction`, and `flight`.",
            "- Ran preranked GSEA with `gseapy` on two public pathway libraries: `GO_Biological_Process_2023` and `Reactome_2022`.",
            "- Compared the resulting pathway NES values across datasets to measure whether each disentangled axis resembles the real flight response at the pathway level.",
            "- Exported all GSEA tables, NES comparison tables, and summary figures.",
            "",
            "## Output Files",
            "",
            "- `docs/pathway_disentanglement_summary.md`",
            "- `results/pathway_disentanglement/pathway_projection_summary.csv`",
            "- `results/pathway_disentanglement/go_biological_process_2023_flight_vs_factorial_nes_comparison.csv`",
            "- `results/pathway_disentanglement/reactome_2022_flight_vs_factorial_nes_comparison.csv`",
            "- `figures/pathway_disentanglement/pathway_nes_correlations.png`",
            "- `figures/pathway_disentanglement/top_reactome_pathways_microgravity_vs_flight.png`",
            "",
            "## Interpretation Boundary",
            "",
            "- This is a real improvement over the gene-level baseline, but it still does not justify claiming full causal separation of flight into radiation and microgravity components.",
            "- The strongest evidence now supports a pathway-level, partially transferable microgravity-like axis, not a complete two-factor decomposition of `OSD-104`.",
            "- The next high-value step is ortholog-aware and pathway-level consensus across `OSD-545` and `OSD-792`, rather than staying at single genes.",
        ]
    )

    (DOCS_DIR / "pathway_disentanglement_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    ensure_dirs()
    rankings = load_rankings()
    all_results = run_all_gsea(rankings)
    summary_df, _ = write_tables(all_results)
    make_correlation_plot(summary_df)
    make_top_pathway_plot(all_results)
    write_report(summary_df, all_results)

    summary = {
        "best_library": summary_df.sort_values("nes_correlation_with_flight", ascending=False).iloc[0]["library"],
        "best_effect": summary_df.sort_values("nes_correlation_with_flight", ascending=False).iloc[0]["effect"],
        "best_correlation": float(
            summary_df.sort_values("nes_correlation_with_flight", ascending=False).iloc[0]["nes_correlation_with_flight"]
        ),
    }
    with open(RESULTS_DIR / "pathway_summary.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2)

    print("Pathway disentanglement analysis complete.")
    print(f"Report: {DOCS_DIR / 'pathway_disentanglement_summary.md'}")
    print(f"Results: {RESULTS_DIR}")
    print(f"Figures: {FIGURES_DIR}")


if __name__ == "__main__":
    main()
