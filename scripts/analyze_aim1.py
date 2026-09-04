#!/usr/bin/env python3
"""Run the canonical proposal-aligned Aim 1 analysis end to end.

Stages: limma-voom factorial modeling of OSD-792, gene/pathway Atlas
classification, weighted joint decomposition of OSD-104 with residual- and
null-permutation inference, and ortholog-aware descriptive OSD-545 validation.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import subprocess
from pathlib import Path

import gseapy as gp
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DATA104 = ROOT / "data" / "osd104" / "processed"
DATA545 = ROOT / "data" / "osd545"
DATA792 = ROOT / "data" / "osd792" / "processed"
REFERENCES = ROOT / "data" / "references" / "aim1"
RESULTS = ROOT / "results" / "aim1"
FIGURES = ROOT / "figures" / "aim1"
DOCS = ROOT / "docs"
R_SCRIPT = ROOT / "scripts" / "fit_osd792_limma_voom.R"
R_EXECUTABLE = Path(os.environ.get("AIM1_RSCRIPT", ROOT / ".r-env" / "bin" / "Rscript"))

LIBRARIES = ("Reactome_2022", "GO_Biological_Process_2023")
EFFECTS = ("radiation", "microgravity", "interaction")
GSEA_PERMUTATIONS = 1_000
DECOMPOSITION_PERMUTATIONS = 2_000
SEED = 42

OSD545_MATRIX = DATA545 / "GSE136939_series_matrix.txt.gz"
OSD545_PLATFORM = DATA545 / "GPL17586_family.soft.gz"
OSD545_SAMPLES = {
    "control": "GSM4062068",
    "radiation": "GSM4062069",
    "microgravity": "GSM4062070",
    "combined": "GSM4062071",
}


def ensure_inputs() -> None:
    required = [
        R_EXECUTABLE,
        R_SCRIPT,
        DATA792 / "GLDS-688_rna_seq_RSEM_Unnormalized_Counts_GLbulkRNAseq.csv",
        DATA104 / "GLDS-104_rna_seq_differential_expression_GLbulkRNAseq.csv",
        OSD545_MATRIX,
        OSD545_PLATFORM,
        REFERENCES / "ensembl_human_mouse_orthologs.tsv",
        *(REFERENCES / f"{library}.mouse.gmt" for library in LIBRARIES),
    ]
    missing = [str(path.relative_to(ROOT)) for path in required if not path.exists()]
    if missing:
        raise FileNotFoundError("Missing Aim 1 inputs:\n- " + "\n- ".join(missing))


def run_limma_voom() -> None:
    env = os.environ.copy()
    env["TZ"] = "UTC"
    subprocess.run(
        [str(R_EXECUTABLE), str(R_SCRIPT), str(DATA792), str(RESULTS)],
        cwd=ROOT,
        env=env,
        check=True,
    )


def load_osd545_expression() -> pd.DataFrame:
    with gzip.open(OSD545_MATRIX, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("!series_matrix_table_begin"):
                break
        expression = pd.read_csv(handle, sep="\t", index_col=0, comment="!")
    expression.index.name = "probe_id"
    expression.columns = [str(column).strip('"') for column in expression.columns]
    return expression


def quantile_normalize(expression: pd.DataFrame) -> pd.DataFrame:
    """Quantile-normalize the four log-scale GEO arrays across samples."""
    values = expression.to_numpy(dtype=float)
    order = np.argsort(values, axis=0, kind="mergesort")
    sorted_values = np.take_along_axis(values, order, axis=0)
    rank_means = sorted_values.mean(axis=1)
    normalized = np.empty_like(values)
    for column in range(values.shape[1]):
        normalized[order[:, column], column] = rank_means
    return pd.DataFrame(normalized, index=expression.index, columns=expression.columns)


def load_osd545_annotation(required_probes: set[str]) -> pd.DataFrame:
    records = []
    with gzip.open(OSD545_PLATFORM, "rt", encoding="utf-8", errors="replace", newline="") as handle:
        for line in handle:
            if line.startswith("!platform_table_begin"):
                break
        for row in csv.DictReader(handle, delimiter="\t"):
            probe_id = row.get("ID", "")
            if probe_id.startswith("!platform_table_end"):
                break
            if probe_id not in required_probes:
                continue
            symbols = []
            entrez = []
            for assignment in row.get("gene_assignment", "").split(" /// "):
                fields = assignment.split(" // ")
                if len(fields) >= 2 and fields[1] not in {"", "---"}:
                    symbols.append(fields[1].upper())
                if len(fields) >= 5 and fields[4] not in {"", "---"}:
                    entrez.append(fields[4])
            records.append(
                {
                    "probe_id": probe_id,
                    "human_gene_symbol": ";".join(dict.fromkeys(symbols)),
                    "human_entrez_id": ";".join(dict.fromkeys(entrez)),
                    "probe_category": row.get("category", ""),
                }
            )
    return pd.DataFrame(records)


def build_osd545_effects() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    geo_expression = load_osd545_expression()
    expression = quantile_normalize(geo_expression)
    normalization_rows = []
    for stage, matrix in (("GEO_Expression_Console", geo_expression), ("between_array_quantile", expression)):
        for sample in matrix.columns:
            normalization_rows.append({
                "stage": stage,
                "sample": sample,
                "mean": matrix[sample].mean(),
                "standard_deviation": matrix[sample].std(),
                "minimum": matrix[sample].min(),
                "quartile_25": matrix[sample].quantile(0.25),
                "median": matrix[sample].median(),
                "quartile_75": matrix[sample].quantile(0.75),
                "maximum": matrix[sample].max(),
            })
    annotation = load_osd545_annotation(set(expression.index.astype(str)))
    probes = expression.reset_index().merge(annotation, on="probe_id", how="left")
    c = probes[OSD545_SAMPLES["control"]]
    r = probes[OSD545_SAMPLES["radiation"]]
    m = probes[OSD545_SAMPLES["microgravity"]]
    rm = probes[OSD545_SAMPLES["combined"]]
    probes["beta_radiation"] = r - c
    probes["beta_microgravity"] = m - c
    probes["beta_interaction"] = rm - r - m + c

    genes = probes.loc[probes["human_gene_symbol"].fillna("").ne("")].copy()
    genes["human_gene_symbol"] = genes["human_gene_symbol"].str.split(";")
    genes = genes.explode("human_gene_symbol")
    genes = genes.groupby("human_gene_symbol", as_index=False).agg(
        beta_radiation=("beta_radiation", "median"),
        beta_microgravity=("beta_microgravity", "median"),
        beta_interaction=("beta_interaction", "median"),
        n_probes=("probe_id", "nunique"),
    )

    orthologs = pd.read_csv(REFERENCES / "ensembl_human_mouse_orthologs.tsv", sep="\t")
    orthologs = orthologs.loc[
        orthologs["Mouse homology type"].eq("ortholog_one2one")
        & orthologs["Mouse orthology confidence [0 low, 1 high]"].eq(1)
        & orthologs["Gene name"].notna()
        & orthologs["Mouse gene name"].notna()
    ].copy()
    orthologs["human_gene_symbol"] = orthologs["Gene name"].str.upper()
    orthologs["mouse_gene_symbol"] = orthologs["Mouse gene name"].str.upper()
    orthologs = orthologs.drop_duplicates("human_gene_symbol", keep=False)
    mapped = genes.merge(
        orthologs[["human_gene_symbol", "mouse_gene_symbol", "Gene stable ID", "Mouse gene stable ID"]],
        on="human_gene_symbol",
        how="inner",
    )
    mapped = mapped.groupby("mouse_gene_symbol", as_index=False).agg(
        human_gene_symbol=("human_gene_symbol", "first"),
        human_ensembl=("Gene stable ID", "first"),
        mouse_ensembl=("Mouse gene stable ID", "first"),
        beta_radiation=("beta_radiation", "median"),
        beta_microgravity=("beta_microgravity", "median"),
        beta_interaction=("beta_interaction", "median"),
        n_probes=("n_probes", "sum"),
    )
    return probes, genes, mapped, pd.DataFrame(normalization_rows)


def build_osd545_gene_comparison(atlas: pd.DataFrame, mapped: pd.DataFrame) -> pd.DataFrame:
    mouse = atlas.loc[atlas["SYMBOL"].notna()].copy()
    mouse["mouse_gene_symbol"] = mouse["SYMBOL"].str.upper()
    mouse = mouse.groupby("mouse_gene_symbol", as_index=False).agg(
        osd792_beta_radiation=("beta_radiation", "median"),
        osd792_beta_microgravity=("beta_microgravity", "median"),
        osd792_beta_interaction=("beta_interaction", "median"),
    )
    comparison = mapped.merge(mouse, on="mouse_gene_symbol", how="inner")
    for effect in EFFECTS:
        comparison = comparison.rename(columns={f"beta_{effect}": f"osd545_beta_{effect}"})
        comparison[f"same_direction_{effect}"] = (
            np.sign(comparison[f"osd545_beta_{effect}"])
            == np.sign(comparison[f"osd792_beta_{effect}"])
        )
    return comparison


def weighted_fit(x: np.ndarray, y: np.ndarray, weights: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    design = np.column_stack([np.ones(len(x)), x])
    root_w = np.sqrt(weights)
    beta, *_ = np.linalg.lstsq(design * root_w[:, None], y * root_w, rcond=None)
    fitted = design @ beta
    residual = y - fitted
    center = np.average(y, weights=weights)
    sse = float(np.sum(weights * residual**2))
    sst = float(np.sum(weights * (y - center) ** 2))
    return beta, residual, 1.0 - sse / sst


def decompose_osd104(atlas: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    flight = pd.read_csv(DATA104 / "GLDS-104_rna_seq_differential_expression_GLbulkRNAseq.csv")
    y_col = "Log2fc_(Space Flight)v(Ground Control)"
    stat_col = "Stat_(Space Flight)v(Ground Control)"
    merged = atlas.merge(flight[["ENSEMBL", "SYMBOL", y_col, stat_col]], on="ENSEMBL", suffixes=("", "_flight"))
    merged = merged.replace([np.inf, -np.inf], np.nan).dropna(
        subset=[y_col, stat_col, *(f"beta_{effect}" for effect in EFFECTS)]
    )
    y = merged[y_col].to_numpy(float)
    raw_x = merged[[f"beta_{effect}" for effect in EFFECTS]].to_numpy(float)
    x_mean = raw_x.mean(axis=0)
    x_scale = raw_x.std(axis=0, ddof=1)
    x = (raw_x - x_mean) / x_scale

    standard_error = np.abs(y / merged[stat_col].to_numpy(float))
    valid_se = standard_error[np.isfinite(standard_error) & (standard_error > 0)]
    fallback = float(np.median(valid_se))
    standard_error[~np.isfinite(standard_error) | (standard_error <= 0)] = fallback
    weights = 1.0 / standard_error**2
    weights = np.clip(weights, np.quantile(weights, 0.01), np.quantile(weights, 0.99))

    beta, residual, model_r2 = weighted_fit(x, y, weights)
    fitted = y - residual
    rng = np.random.default_rng(SEED)
    residual_permutations = np.empty((DECOMPOSITION_PERMUTATIONS, 4))
    null_permutations = np.empty((DECOMPOSITION_PERMUTATIONS, 4))
    for index in range(DECOMPOSITION_PERMUTATIONS):
        # A sign permutation keeps each gene's residual magnitude paired with
        # its precision weight. Recenter it in the weighted metric so the
        # intercept uncertainty is not displaced by unequal weights.
        permuted_residual = residual * rng.choice((-1.0, 1.0), size=len(residual))
        permuted_residual -= np.average(permuted_residual, weights=weights)
        y_residual = fitted + permuted_residual
        residual_permutations[index] = weighted_fit(x, y_residual, weights)[0]
        permutation = rng.permutation(len(y))
        null_permutations[index] = weighted_fit(x, y[permutation], weights[permutation])[0]

    records = []
    for index, name in enumerate(("intercept", *EFFECTS)):
        null = null_permutations[:, index]
        records.append(
            {
                "component": name,
                "coefficient": beta[index],
                "permutation_ci_low": np.quantile(residual_permutations[:, index], 0.025),
                "permutation_ci_high": np.quantile(residual_permutations[:, index], 0.975),
                "null_permutation_pvalue": (np.sum(np.abs(null) >= abs(beta[index])) + 1) / (len(null) + 1),
                "n_genes": len(merged),
                "weighted_model_r2": model_r2,
                "predictor_scale": "OSD-792 effect standardized to one SD",
            }
        )

    for index, effect in enumerate(EFFECTS):
        merged[f"standardized_{effect}_reference"] = x[:, index]
        merged[f"fitted_{effect}_contribution"] = x[:, index] * beta[index + 1]
    merged["fitted_total"] = fitted
    merged["residual"] = residual
    merged["analysis_weight"] = weights
    return pd.DataFrame(records), merged


def make_rank(table: pd.DataFrame, gene_col: str, score_col: str) -> pd.DataFrame:
    rank = table[[gene_col, score_col]].dropna().copy()
    rank.columns = ["gene", "score"]
    rank["gene"] = rank["gene"].astype(str).str.strip().str.upper()
    rank = rank.loc[rank["gene"].ne("")]
    rank["magnitude"] = rank["score"].abs()
    rank = rank.sort_values(["magnitude", "gene"], ascending=[False, True]).drop_duplicates("gene")
    rank = rank.sort_values(["score", "gene"], ascending=[False, True])[["gene", "score"]].reset_index(drop=True)
    rank["score"] += np.linspace(0, 1e-9, len(rank), endpoint=False)
    return rank


def run_gsea(rankings: dict[str, pd.DataFrame]) -> pd.DataFrame:
    results = []
    for library in LIBRARIES:
        gene_sets = str(REFERENCES / f"{library}.mouse.gmt")
        for comparison, rank in rankings.items():
            print(f"GSEA: {library} / {comparison}", flush=True)
            run = gp.prerank(
                rnk=rank,
                gene_sets=gene_sets,
                min_size=10,
                max_size=500,
                permutation_num=GSEA_PERMUTATIONS,
                seed=SEED,
                no_plot=True,
                outdir=None,
                verbose=False,
            ).res2d
            run = run.rename(
                columns={"NOM p-val": "NOM_pvalue", "FDR q-val": "FDR", "FWER p-val": "FWER_pvalue"}
            )
            run["comparison"] = comparison
            run["library"] = library
            results.append(run)
    return pd.concat(results, ignore_index=True)


def leading_edge_set(value: object) -> set[str]:
    if not isinstance(value, str):
        return set()
    return {gene.strip().upper() for gene in value.split(";") if gene.strip()}


def build_pathway_outputs(gsea: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    comparisons = []
    atlas_rows = []
    for library in LIBRARIES:
        subset = gsea.loc[gsea["library"].eq(library)]
        flight = subset.loc[subset["comparison"].eq("osd104_flight"), ["Term", "NES", "FDR", "Lead_genes"]]
        flight = flight.rename(columns={"NES": "flight_NES", "FDR": "flight_FDR", "Lead_genes": "flight_leading_edge"})
        effect_tables = {}
        for effect in EFFECTS:
            osd792 = subset.loc[subset["comparison"].eq(f"osd792_{effect}"), ["Term", "NES", "FDR", "Lead_genes"]]
            osd792 = osd792.rename(columns={"NES": "osd792_NES", "FDR": "osd792_FDR", "Lead_genes": "osd792_leading_edge"})
            effect_tables[effect] = osd792
            paired = osd792.merge(flight, on="Term")
            paired["library"] = library
            paired["effect"] = effect
            paired["nes_correlation"] = paired["osd792_NES"].corr(paired["flight_NES"])
            paired["leading_edge_jaccard"] = paired.apply(
                lambda row: len(leading_edge_set(row["osd792_leading_edge"]) & leading_edge_set(row["flight_leading_edge"]))
                / max(1, len(leading_edge_set(row["osd792_leading_edge"]) | leading_edge_set(row["flight_leading_edge"]))),
                axis=1,
            )
            comparisons.append(paired)

        terms = sorted(set().union(*(set(table["Term"]) for table in effect_tables.values())))
        for term in terms:
            values = {}
            for effect, table in effect_tables.items():
                row = table.loc[table["Term"].eq(term)]
                values[effect] = None if row.empty else row.iloc[0]
            eligible = [
                effect
                for effect, row in values.items()
                if row is not None and row["osd792_FDR"] < 0.25 and abs(row["osd792_NES"]) >= 1.5
            ]
            classification = "non-responsive"
            if eligible:
                dominant = max(eligible, key=lambda effect: abs(values[effect]["osd792_NES"]))
                classification = f"{dominant}-dominant"
            record = {"library": library, "Term": term, "atlas_classification": classification}
            for effect, row in values.items():
                record[f"NES_{effect}"] = np.nan if row is None else row["osd792_NES"]
                record[f"FDR_{effect}"] = np.nan if row is None else row["osd792_FDR"]
            atlas_rows.append(record)
    return pd.concat(comparisons, ignore_index=True), pd.DataFrame(atlas_rows)


def build_osd545_consensus(gsea: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for library in LIBRARIES:
        for effect in EFFECTS:
            left = gsea.loc[
                gsea["library"].eq(library) & gsea["comparison"].eq(f"osd792_{effect}"),
                ["Term", "NES", "FDR", "Lead_genes"],
            ].rename(columns={"NES": "osd792_NES", "FDR": "osd792_FDR", "Lead_genes": "osd792_leading_edge"})
            right = gsea.loc[
                gsea["library"].eq(library) & gsea["comparison"].eq(f"osd545_{effect}_ortholog"),
                ["Term", "NES", "FDR", "Lead_genes"],
            ].rename(columns={"NES": "osd545_NES", "FDR": "osd545_FDR", "Lead_genes": "osd545_leading_edge"})
            merged = left.merge(right, on="Term")
            merged["library"] = library
            merged["effect"] = effect
            merged["same_direction"] = np.sign(merged["osd792_NES"]) == np.sign(merged["osd545_NES"])
            merged["both_fdr_lt_0_25"] = (merged["osd792_FDR"] < 0.25) & (merged["osd545_FDR"] < 0.25)
            merged["significant_same_direction"] = merged["both_fdr_lt_0_25"] & merged["same_direction"]
            merged["leading_edge_jaccard"] = merged.apply(
                lambda row: len(leading_edge_set(row["osd792_leading_edge"]) & leading_edge_set(row["osd545_leading_edge"]))
                / max(1, len(leading_edge_set(row["osd792_leading_edge"]) | leading_edge_set(row["osd545_leading_edge"]))),
                axis=1,
            )
            merged["axis_nes_correlation"] = merged["osd792_NES"].corr(merged["osd545_NES"])
            rows.append(merged)
    return pd.concat(rows, ignore_index=True)


def make_figures(atlas: pd.DataFrame, decomposition: pd.DataFrame, pathway_comparison: pd.DataFrame) -> None:
    counts = atlas["atlas_classification"].value_counts()
    fig, ax = plt.subplots(figsize=(8, 4.5))
    counts.plot.bar(ax=ax, color="#4472C4")
    ax.set_ylabel("Genes")
    ax.set_title("OSD-792 limma-voom Disentanglement Atlas")
    ax.tick_params(axis="x", rotation=25)
    fig.tight_layout()
    fig.savefig(FIGURES / "atlas_gene_classification_counts.png", dpi=200)
    plt.close(fig)

    effects = decomposition.loc[decomposition["component"].isin(EFFECTS)].copy()
    fig, ax = plt.subplots(figsize=(7, 4.5))
    error = np.vstack([
        effects["coefficient"] - effects["permutation_ci_low"],
        effects["permutation_ci_high"] - effects["coefficient"],
    ])
    ax.errorbar(effects["component"], effects["coefficient"], yerr=error, fmt="o", capsize=5)
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_ylabel("Flight log2FC per 1-SD reference effect")
    ax.set_title("OSD-104 Joint Decomposition (95% sign-permutation CI)")
    fig.tight_layout()
    fig.savefig(FIGURES / "osd104_decomposition_coefficients.png", dpi=200)
    plt.close(fig)

    summary = pathway_comparison.groupby(["library", "effect"], as_index=False)["nes_correlation"].first()
    pivot = summary.pivot(index="effect", columns="library", values="nes_correlation").reindex(EFFECTS)
    fig, ax = plt.subplots(figsize=(8, 4.5))
    pivot.plot.bar(ax=ax)
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_ylabel("Pathway NES correlation with OSD-104 flight")
    ax.set_title("Pathway-Level Transfer")
    ax.tick_params(axis="x", rotation=0)
    fig.tight_layout()
    fig.savefig(FIGURES / "pathway_transfer_correlations.png", dpi=200)
    plt.close(fig)


def make_osd545_support_figures(gene_comparison: pd.DataFrame, consensus: pd.DataFrame) -> None:
    colors = {"radiation": "#D55E00", "microgravity": "#0072B2", "interaction": "#7A5195"}
    labels = {"radiation": "Radiation", "microgravity": "Microgravity", "interaction": "Interaction"}

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5))
    for ax, effect in zip(axes, EFFECTS):
        x = gene_comparison[f"osd792_beta_{effect}"]
        y = gene_comparison[f"osd545_beta_{effect}"]
        limits = np.quantile(np.abs(np.concatenate([x.to_numpy(), y.to_numpy()])), 0.99)
        shown = (x.abs() <= limits) & (y.abs() <= limits)
        ax.hexbin(x[shown], y[shown], gridsize=45, mincnt=1, cmap="Blues", bins="log")
        ax.axhline(0, color="#98A2B3", lw=0.8)
        ax.axvline(0, color="#98A2B3", lw=0.8)
        pearson = x.corr(y, method="pearson")
        spearman = x.corr(y, method="spearman")
        concordance = gene_comparison[f"same_direction_{effect}"].mean()
        ax.text(0.04, 0.96, f"Pearson r = {pearson:.3f}\nSpearman rₛ = {spearman:.3f}\nSame direction = {concordance:.1%}",
                transform=ax.transAxes, va="top", fontsize=9,
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.85})
        ax.set_title(labels[effect], color=colors[effect], weight="bold")
        ax.set_xlabel("OSD-792 mouse effect (log₂FC)")
        if ax is axes[0]:
            ax.set_ylabel("OSD-545 human ortholog effect")
    fig.suptitle("OSD-545 vs OSD-792 ortholog-matched gene effects", fontsize=14, weight="bold")
    fig.text(0.5, 0.01, "OSD-545 is quantile-normalized and descriptive (one array per condition); axes are clipped at the 99th percentile for display.",
             ha="center", fontsize=8.5, color="#475467")
    fig.tight_layout(rect=(0, 0.05, 1, 0.94))
    for extension in ("png", "pdf"):
        fig.savefig(FIGURES / f"osd545_osd792_gene_effect_concordance.{extension}", dpi=300)
    plt.close(fig)

    fig, axes = plt.subplots(2, 3, figsize=(14, 8), sharex=True, sharey=True)
    library_rows = (("GO_Biological_Process_2023", "GO Biological Process"), ("Reactome_2022", "Reactome"))
    for row_index, (library, library_label) in enumerate(library_rows):
        for column_index, effect in enumerate(EFFECTS):
            ax = axes[row_index, column_index]
            table = consensus.loc[(consensus["library"] == library) & (consensus["effect"] == effect)]
            both = table["both_fdr_lt_0_25"]
            same_sig = table["significant_same_direction"]
            opposite_sig = both & ~table["same_direction"]
            ax.scatter(table["osd792_NES"], table["osd545_NES"], s=8, alpha=0.22, color="#667085", rasterized=True)
            ax.scatter(table.loc[same_sig, "osd792_NES"], table.loc[same_sig, "osd545_NES"],
                       s=18, alpha=0.8, color="#009E73", label="Both FDR < .25, same direction")
            ax.scatter(table.loc[opposite_sig, "osd792_NES"], table.loc[opposite_sig, "osd545_NES"],
                       s=18, alpha=0.65, color="#D55E00", label="Both FDR < .25, opposite")
            ax.axhline(0, color="#98A2B3", lw=0.8)
            ax.axvline(0, color="#98A2B3", lw=0.8)
            correlation = table["axis_nes_correlation"].iloc[0]
            all_direction = table["same_direction"].mean()
            ax.text(0.04, 0.96, f"r = {correlation:.3f}\nAll pathways same direction = {all_direction:.1%}\nJointly significant same direction = {same_sig.sum()}",
                    transform=ax.transAxes, va="top", fontsize=8.5,
                    bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.85})
            if row_index == 0:
                ax.set_title(labels[effect], color=colors[effect], weight="bold")
            if column_index == 0:
                ax.set_ylabel(f"{library_label}\nOSD-545 NES")
            if row_index == 1:
                ax.set_xlabel("OSD-792 NES")
    handles, legend_labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, legend_labels, loc="lower center", ncol=2, frameon=False)
    fig.suptitle("OSD-545 vs OSD-792 pathway-direction concordance", fontsize=14, weight="bold")
    fig.text(0.5, 0.935, "Each point is a matched pathway; green indicates jointly enriched pathways agreeing in direction.",
             ha="center", fontsize=9, color="#475467")
    fig.tight_layout(rect=(0, 0.07, 1, 0.92))
    for extension in ("png", "pdf"):
        fig.savefig(FIGURES / f"osd545_osd792_pathway_concordance.{extension}", dpi=300)
    plt.close(fig)


def write_report(
    atlas: pd.DataFrame,
    decomposition: pd.DataFrame,
    pathway_comparison: pd.DataFrame,
    osd545_mapped: pd.DataFrame,
    osd545_gene_comparison: pd.DataFrame,
    consensus: pd.DataFrame,
) -> None:
    class_counts = atlas["atlas_classification"].value_counts()
    pathway_summary = pathway_comparison.groupby(["library", "effect"], as_index=False)["nes_correlation"].first()
    consensus_summary = consensus.groupby(["library", "effect"], as_index=False).agg(
        nes_correlation=("axis_nes_correlation", "first"),
        shared_significant_pathways=("both_fdr_lt_0_25", "sum"),
        shared_significant_same_direction=(
            "significant_same_direction",
            "sum",
        ),
    )
    lines = [
        "# Aim 1: Disentanglement Atlas v1",
        "",
        "## Implementation status",
        "",
        "Aim 1 is implemented with TMM-normalized unnormalized RSEM counts, limma-voom empirical-Bayes factorial modeling, frozen GO/Reactome resources, ortholog-aware OSD-545 support, and a joint OSD-104 decomposition with permutation inference.",
        "",
        "## Gene-level Atlas",
        "",
        f"- Features entering limma-voom after expression filtering: {len(atlas):,}.",
    ]
    for label in ("radiation-dominant", "microgravity-dominant", "interaction-dominant", "non-responsive"):
        lines.append(f"- `{label}`: {int(class_counts.get(label, 0)):,} genes.")
    lines.extend(["", "## OSD-104 joint decomposition", ""])
    for _, row in decomposition.loc[decomposition["component"].isin(EFFECTS)].iterrows():
        lines.append(
            f"- `{row['component']}` coefficient = {row['coefficient']:.4f}, 95% residual sign-permutation CI "
            f"[{row['permutation_ci_low']:.4f}, {row['permutation_ci_high']:.4f}], null-permutation p = {row['null_permutation_pvalue']:.4f}."
        )
    lines.append(f"- Weighted model R² = {decomposition['weighted_model_r2'].iloc[0]:.4f} across {int(decomposition['n_genes'].iloc[0]):,} genes.")
    lines.extend(["", "## Pathway-level Atlas and flight transfer", ""])
    for _, row in pathway_summary.iterrows():
        lines.append(f"- `{row['library']}` / `{row['effect']}` NES correlation with flight = {row['nes_correlation']:.3f}.")
    lines.extend(["", "## Ortholog-aware OSD-545 support", ""])
    lines.append("- GEO reports that the four arrays were normalized from raw data with Affymetrix Expression Console. Their log-scale series matrix was then quantile-normalized across the four samples before calculating radiation, microgravity, and factorial interaction effects; pre/post distribution summaries are retained.")
    lines.append(f"- High-confidence one-to-one human-to-mouse mapping retained {len(osd545_mapped):,} OSD-545 genes; {len(osd545_gene_comparison):,} had an expressed OSD-792 symbol for direct comparison.")
    for effect in EFFECTS:
        pearson = osd545_gene_comparison[f"osd792_beta_{effect}"].corr(
            osd545_gene_comparison[f"osd545_beta_{effect}"]
        )
        direction = osd545_gene_comparison[f"same_direction_{effect}"].mean()
        lines.append(f"- `{effect}` ortholog gene-effect correlation = {pearson:.3f}; same-direction genes = {direction:.1%}.")
    for _, row in consensus_summary.iterrows():
        lines.append(
            f"- `{row['library']}` / `{row['effect']}` OSD-545-to-OSD-792 NES correlation = {row['nes_correlation']:.3f}; "
            f"shared FDR < 0.25 pathways = {int(row['shared_significant_pathways'])}, including "
            f"{int(row['shared_significant_same_direction'])} with the same direction."
        )
    lines.extend(
        [
            "",
            "## Classification and inference rules",
            "",
            "- A gene is assigned to the significant axis with the largest absolute limma coefficient when FDR < 0.05 and |log2FC| >= 0.30; otherwise it is labeled `non-responsive` at these thresholds. Multi-axis support is retained in a separate column.",
            "- Pathways use the largest eligible absolute NES when FDR < 0.25 and |NES| >= 1.5.",
            "- OSD-104 predictors are standardized OSD-792 effect vectors and fitted jointly with inverse-variance weights derived from NASA's flight contrast statistic. Weights are winsorized at the 1st and 99th percentiles.",
            f"- Confidence intervals use {DECOMPOSITION_PERMUTATIONS:,} weighted, recentered residual sign permutations; p-values use {DECOMPOSITION_PERMUTATIONS:,} paired response/precision-weight label permutations with seed {SEED}.",
            f"- GSEA uses moderated t-statistics (OSD-792), NASA's DE statistic (OSD-104), descriptive ortholog-mapped effects (OSD-545), and {GSEA_PERMUTATIONS:,} gene-set permutations with seed {SEED}.",
            "",
            "## Interpretation boundary",
            "",
            "- `Non-responsive` means not detected at the declared thresholds; it is not proof of biological absence.",
            "- OSD-545 remains descriptive because it has one array per condition. Ortholog mapping improves comparability but cannot create replication.",
            "- The decomposition quantifies linear similarity of cross-study expression-effect vectors. Tissue, species, platform, and exposure differences prevent direct causal attribution of astronaut risk.",
        ]
    )
    (DOCS / "AIM1_DISENTANGLEMENT_ATLAS.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--skip-limma", action="store_true", help="Reuse an existing limma-voom Atlas table.")
    parser.add_argument("--reuse-gsea", action="store_true", help="Reuse the checkpointed GSEA result table.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    ensure_inputs()
    RESULTS.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    if not args.skip_limma:
        run_limma_voom()

    atlas = pd.read_csv(RESULTS / "disentanglement_atlas_gene_level.csv")
    decomposition, decomposition_genes = decompose_osd104(atlas)
    probes545, genes545, mapped545, normalization545 = build_osd545_effects()
    gene_comparison545 = build_osd545_gene_comparison(atlas, mapped545)

    flight = pd.read_csv(DATA104 / "GLDS-104_rna_seq_differential_expression_GLbulkRNAseq.csv")
    rankings = {f"osd792_{effect}": make_rank(atlas, "SYMBOL", f"t_{effect}") for effect in EFFECTS}
    rankings["osd104_flight"] = make_rank(flight, "SYMBOL", "Stat_(Space Flight)v(Ground Control)")
    for effect in EFFECTS:
        rankings[f"osd545_{effect}_ortholog"] = make_rank(mapped545, "mouse_gene_symbol", f"beta_{effect}")
    gsea_path = RESULTS / "all_preranked_gsea_results.csv"
    if args.reuse_gsea:
        gsea = pd.read_csv(gsea_path)
    else:
        gsea = run_gsea(rankings)
        # Checkpoint the expensive permutation results before downstream summaries.
        gsea.to_csv(gsea_path, index=False)
    pathway_comparison, pathway_atlas = build_pathway_outputs(gsea)
    consensus = build_osd545_consensus(gsea)

    decomposition.to_csv(RESULTS / "osd104_decomposition_coefficients.csv", index=False)
    decomposition_genes.to_csv(RESULTS / "osd104_decomposition_gene_components.csv", index=False)
    probes545.to_csv(RESULTS / "osd545_factorial_probe_effects.csv", index=False)
    normalization545.to_csv(RESULTS / "osd545_normalization_summary.csv", index=False)
    genes545.to_csv(RESULTS / "osd545_factorial_human_gene_effects.csv", index=False)
    mapped545.to_csv(RESULTS / "osd545_one_to_one_mouse_ortholog_effects.csv", index=False)
    gene_comparison545.to_csv(RESULTS / "osd545_osd792_ortholog_gene_effect_comparison.csv", index=False)
    pathway_comparison.to_csv(RESULTS / "osd792_to_osd104_pathway_comparison.csv", index=False)
    pathway_atlas.to_csv(RESULTS / "disentanglement_atlas_pathway_level.csv", index=False)
    consensus.to_csv(RESULTS / "osd545_osd792_ortholog_pathway_consensus.csv", index=False)

    make_figures(atlas, decomposition, pathway_comparison)
    make_osd545_support_figures(gene_comparison545, consensus)
    write_report(atlas, decomposition, pathway_comparison, mapped545, gene_comparison545, consensus)
    summary = {
        "gene_classifications": atlas["atlas_classification"].value_counts().to_dict(),
        "weighted_decomposition_r2": float(decomposition["weighted_model_r2"].iloc[0]),
        "decomposition_genes": int(decomposition["n_genes"].iloc[0]),
        "osd545_one_to_one_ortholog_genes": int(len(mapped545)),
        "osd545_osd792_comparable_genes": int(len(gene_comparison545)),
        "osd545_osd792_gene_effect_concordance": {
            effect: {
                "pearson_correlation": float(gene_comparison545[f"osd792_beta_{effect}"].corr(gene_comparison545[f"osd545_beta_{effect}"])),
                "same_direction_fraction": float(gene_comparison545[f"same_direction_{effect}"].mean()),
            }
            for effect in EFFECTS
        },
        "osd545_osd792_pathway_nes_correlations": {
            f"{library}__{effect}": float(
                consensus.loc[(consensus["library"] == library) & (consensus["effect"] == effect), "axis_nes_correlation"].iloc[0]
            )
            for library in LIBRARIES
            for effect in EFFECTS
        },
        "gsea_permutations": GSEA_PERMUTATIONS,
        "decomposition_permutations": DECOMPOSITION_PERMUTATIONS,
        "seed": SEED,
    }
    (RESULTS / "aim1_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Aim 1 complete. Report: {DOCS / 'AIM1_DISENTANGLEMENT_ATLAS.md'}")


if __name__ == "__main__":
    main()
