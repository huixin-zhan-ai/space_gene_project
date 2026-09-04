from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests


ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data" / "osd104" / "processed"
RESULTS_DIR = ROOT / "results"
FIGURES_DIR = ROOT / "figures"
DOCS_DIR = ROOT / "docs"

SAMPLE_TABLE_PATH = DATA_DIR / "GLDS-104_rna_seq_SampleTable_GLbulkRNAseq.csv"
NORMALIZED_COUNTS_PATH = DATA_DIR / "GLDS-104_rna_seq_Normalized_Counts_GLbulkRNAseq.csv"
DESEQ_RESULTS_PATH = DATA_DIR / "GLDS-104_rna_seq_differential_expression_GLbulkRNAseq.csv"

SPACEFLIGHT_LABEL = "Space.Flight"
GROUND_LABEL = "Ground.Control"


def ensure_dirs() -> None:
    for path in [RESULTS_DIR, FIGURES_DIR, DOCS_DIR]:
        path.mkdir(parents=True, exist_ok=True)


def short_sample_name(sample_name: str) -> str:
    tokens = sample_name.split("_")
    if len(tokens) >= 3:
        return "_".join(tokens[-3:])
    return sample_name


def load_inputs() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    sample_table = pd.read_csv(SAMPLE_TABLE_PATH).rename(columns={"Unnamed: 0": "sample"})
    normalized_counts = pd.read_csv(NORMALIZED_COUNTS_PATH).rename(columns={"Unnamed: 0": "ENSEMBL"})
    deseq_results = pd.read_csv(DESEQ_RESULTS_PATH)
    return sample_table, normalized_counts, deseq_results


def prepare_deseq_results(deseq_results: pd.DataFrame) -> pd.DataFrame:
    lfc_col = "Log2fc_(Space Flight)v(Ground Control)"
    pval_col = "P.value_(Space Flight)v(Ground Control)"
    padj_col = "Adj.p.value_(Space Flight)v(Ground Control)"
    stat_col = "Stat_(Space Flight)v(Ground Control)"

    out = deseq_results[
        ["ENSEMBL", "SYMBOL", "GENENAME", lfc_col, pval_col, padj_col, stat_col]
    ].copy()
    out = out.rename(
        columns={
            lfc_col: "log2FC",
            pval_col: "pvalue",
            padj_col: "padj",
            stat_col: "stat",
        }
    )
    out["gene_label"] = out["SYMBOL"].fillna("").replace("", np.nan).fillna(out["ENSEMBL"])
    out["is_significant"] = out["padj"] < 0.05
    out["is_strong"] = out["is_significant"] & (out["log2FC"].abs() >= 1.0)
    out["direction"] = np.where(
        out["is_significant"] & (out["log2FC"] > 0),
        "up_in_spaceflight",
        np.where(out["is_significant"] & (out["log2FC"] < 0), "down_in_spaceflight", "not_significant"),
    )
    out["neg_log10_padj"] = -np.log10(out["padj"].clip(lower=1e-300))
    return out


def compute_log_expression_matrix(
    normalized_counts: pd.DataFrame, sample_table: pd.DataFrame
) -> pd.DataFrame:
    sample_order = sample_table["sample"].tolist()
    matrix = normalized_counts.set_index("ENSEMBL")[sample_order]
    return np.log2(matrix + 1.0)


def compute_pca(log_expression: pd.DataFrame, sample_table: pd.DataFrame) -> tuple[pd.DataFrame, np.ndarray]:
    sample_by_gene = log_expression.T
    centered = sample_by_gene - sample_by_gene.mean(axis=0)
    u, singular_values, _ = np.linalg.svd(centered, full_matrices=False)
    pcs = u[:, :3] * singular_values[:3]
    explained_variance_ratio = (singular_values**2) / np.sum(singular_values**2)

    pca_table = pd.DataFrame(pcs, columns=["PC1", "PC2", "PC3"])
    pca_table["sample"] = sample_table["sample"].values
    pca_table["condition"] = sample_table["condition"].values
    pca_table["sample_short"] = pca_table["sample"].map(short_sample_name)
    return pca_table, explained_variance_ratio[:3]


def compute_welch_ttest(
    log_expression: pd.DataFrame, sample_table: pd.DataFrame, deseq_summary: pd.DataFrame
) -> pd.DataFrame:
    sample_to_condition = sample_table.set_index("sample")["condition"]
    ground_samples = sample_to_condition.index[sample_to_condition == GROUND_LABEL].tolist()
    space_samples = sample_to_condition.index[sample_to_condition == SPACEFLIGHT_LABEL].tolist()

    ground = log_expression[ground_samples]
    space = log_expression[space_samples]

    results = []
    for gene_id in log_expression.index:
        gc_values = ground.loc[gene_id].values.astype(float)
        sf_values = space.loc[gene_id].values.astype(float)
        stat, pvalue = stats.ttest_ind(sf_values, gc_values, equal_var=False, nan_policy="omit")
        results.append(
            {
                "ENSEMBL": gene_id,
                "ground_mean_log2": float(np.mean(gc_values)),
                "spaceflight_mean_log2": float(np.mean(sf_values)),
                "ttest_log2FC": float(np.mean(sf_values) - np.mean(gc_values)),
                "ttest_stat": float(stat) if np.isfinite(stat) else np.nan,
                "ttest_pvalue": float(pvalue) if np.isfinite(pvalue) else np.nan,
            }
        )

    ttest_df = pd.DataFrame(results)
    valid = ttest_df["ttest_pvalue"].notna()
    ttest_df["ttest_padj"] = np.nan
    ttest_df.loc[valid, "ttest_padj"] = multipletests(
        ttest_df.loc[valid, "ttest_pvalue"], method="fdr_bh"
    )[1]
    ttest_df["ttest_significant"] = ttest_df["ttest_padj"] < 0.05

    merged = ttest_df.merge(
        deseq_summary[["ENSEMBL", "gene_label", "log2FC", "padj", "is_significant"]],
        on="ENSEMBL",
        how="left",
    )
    merged["same_direction"] = np.sign(merged["ttest_log2FC"]) == np.sign(merged["log2FC"])
    return merged.sort_values(["ttest_padj", "ttest_pvalue"], na_position="last")


def make_pca_plot(pca_table: pd.DataFrame, explained_variance_ratio: np.ndarray) -> None:
    fig, ax = plt.subplots(figsize=(8, 6))
    palette = {GROUND_LABEL: "#1f77b4", SPACEFLIGHT_LABEL: "#d62728"}

    for condition, group in pca_table.groupby("condition"):
        ax.scatter(
            group["PC1"],
            group["PC2"],
            s=90,
            alpha=0.85,
            label=condition.replace(".", " "),
            color=palette[condition],
            edgecolor="black",
            linewidth=0.5,
        )
        for _, row in group.iterrows():
            ax.annotate(row["sample_short"], (row["PC1"], row["PC2"]), fontsize=8, xytext=(4, 4), textcoords="offset points")

    ax.axhline(0, color="lightgray", linewidth=0.8)
    ax.axvline(0, color="lightgray", linewidth=0.8)
    ax.set_title("OSD-104 Soleus RNA-seq PCA")
    ax.set_xlabel(f"PC1 ({explained_variance_ratio[0] * 100:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({explained_variance_ratio[1] * 100:.1f}% variance)")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "osd104_pca_spaceflight_vs_ground.png", dpi=200)
    plt.close(fig)


def make_volcano_plot(deseq_summary: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(8, 6))

    strong_up = deseq_summary["is_significant"] & (deseq_summary["log2FC"] >= 1.0)
    strong_down = deseq_summary["is_significant"] & (deseq_summary["log2FC"] <= -1.0)
    other_sig = deseq_summary["is_significant"] & ~(strong_up | strong_down)
    nonsig = ~deseq_summary["is_significant"]

    ax.scatter(deseq_summary.loc[nonsig, "log2FC"], deseq_summary.loc[nonsig, "neg_log10_padj"], s=10, color="#c7c7c7", alpha=0.6)
    ax.scatter(deseq_summary.loc[other_sig, "log2FC"], deseq_summary.loc[other_sig, "neg_log10_padj"], s=12, color="#ffbf00", alpha=0.7)
    ax.scatter(deseq_summary.loc[strong_up, "log2FC"], deseq_summary.loc[strong_up, "neg_log10_padj"], s=12, color="#d62728", alpha=0.75)
    ax.scatter(deseq_summary.loc[strong_down, "log2FC"], deseq_summary.loc[strong_down, "neg_log10_padj"], s=12, color="#1f77b4", alpha=0.75)

    top_labels = pd.concat(
        [
            deseq_summary.loc[strong_up].sort_values(["padj", "log2FC"], ascending=[True, False]).head(8),
            deseq_summary.loc[strong_down].sort_values(["padj", "log2FC"], ascending=[True, True]).head(8),
        ]
    ).drop_duplicates(subset=["gene_label"])
    for _, row in top_labels.iterrows():
        ax.annotate(row["gene_label"], (row["log2FC"], row["neg_log10_padj"]), fontsize=8, xytext=(4, 4), textcoords="offset points")

    ax.axvline(1.0, color="black", linestyle="--", linewidth=0.8)
    ax.axvline(-1.0, color="black", linestyle="--", linewidth=0.8)
    ax.axhline(-np.log10(0.05), color="black", linestyle="--", linewidth=0.8)
    ax.set_title("OSD-104 DESeq2 Volcano Plot")
    ax.set_xlabel("log2 fold-change (Space Flight vs Ground Control)")
    ax.set_ylabel("-log10 adjusted p-value")
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "osd104_volcano_spaceflight_vs_ground.png", dpi=200)
    plt.close(fig)


def make_heatmap(
    log_expression: pd.DataFrame, sample_table: pd.DataFrame, deseq_summary: pd.DataFrame
) -> None:
    top_genes = deseq_summary.loc[deseq_summary["is_significant"]].copy()
    top_genes = top_genes.sort_values(["padj", "log2FC"], ascending=[True, False]).head(30)

    gene_ids = top_genes["ENSEMBL"].tolist()
    heatmap_data = log_expression.loc[gene_ids, sample_table["sample"]]
    heatmap_data = heatmap_data.sub(heatmap_data.mean(axis=1), axis=0)
    heatmap_data = heatmap_data.div(heatmap_data.std(axis=1).replace(0, np.nan), axis=0).fillna(0.0)

    fig, ax = plt.subplots(figsize=(10, 10))
    image = ax.imshow(heatmap_data.values, aspect="auto", cmap="coolwarm", vmin=-2.5, vmax=2.5)
    ax.set_xticks(np.arange(len(sample_table)))
    ax.set_xticklabels([short_sample_name(s) for s in sample_table["sample"]], rotation=45, ha="right", fontsize=8)
    ax.set_yticks(np.arange(len(gene_ids)))
    ax.set_yticklabels(top_genes["gene_label"], fontsize=8)
    ax.set_title("Top 30 DESeq2 Genes (row z-score)")
    plt.colorbar(image, ax=ax, fraction=0.025, pad=0.02, label="z-score")
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "osd104_top_genes_heatmap.png", dpi=200)
    plt.close(fig)


def write_output_tables(deseq_summary: pd.DataFrame, ttest_results: pd.DataFrame) -> dict[str, float]:
    top_up = (
        deseq_summary.loc[deseq_summary["is_significant"]]
        .sort_values(["log2FC", "padj"], ascending=[False, True])
        .head(50)
    )
    top_down = (
        deseq_summary.loc[deseq_summary["is_significant"]]
        .sort_values(["log2FC", "padj"], ascending=[True, True])
        .head(50)
    )

    deseq_summary.sort_values(["padj", "pvalue"], na_position="last").to_csv(
        RESULTS_DIR / "osd104_deseq2_summary_selected_columns.csv", index=False
    )
    ttest_results.to_csv(RESULTS_DIR / "osd104_log2_normalized_welch_ttest.csv", index=False)
    top_up.to_csv(RESULTS_DIR / "osd104_top_up_in_spaceflight.csv", index=False)
    top_down.to_csv(RESULTS_DIR / "osd104_top_down_in_spaceflight.csv", index=False)

    sig_deseq = set(deseq_summary.loc[deseq_summary["is_significant"], "ENSEMBL"])
    sig_ttest = set(ttest_results.loc[ttest_results["ttest_significant"], "ENSEMBL"])
    overlap = len(sig_deseq & sig_ttest)
    corr = ttest_results[["ttest_log2FC", "log2FC"]].dropna().corr().iloc[0, 1]

    summary = {
        "n_genes_tested": int(len(deseq_summary)),
        "n_significant_deseq2_fdr_lt_0_05": int(deseq_summary["is_significant"].sum()),
        "n_strong_up_in_spaceflight_fdr_lt_0_05_lfc_ge_1": int(
            ((deseq_summary["padj"] < 0.05) & (deseq_summary["log2FC"] >= 1.0)).sum()
        ),
        "n_strong_down_in_spaceflight_fdr_lt_0_05_lfc_le_neg1": int(
            ((deseq_summary["padj"] < 0.05) & (deseq_summary["log2FC"] <= -1.0)).sum()
        ),
        "n_significant_welch_ttest_fdr_lt_0_05": int(ttest_results["ttest_significant"].sum()),
        "n_overlap_significant_deseq2_and_ttest": int(overlap),
        "correlation_deseq2_vs_ttest_log2fc": float(corr),
    }

    with open(RESULTS_DIR / "osd104_summary_metrics.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2)

    return summary


def write_markdown_report(
    sample_table: pd.DataFrame,
    pca_table: pd.DataFrame,
    explained_variance_ratio: np.ndarray,
    deseq_summary: pd.DataFrame,
    ttest_results: pd.DataFrame,
    summary_metrics: dict[str, float],
) -> None:
    top_up = (
        deseq_summary.loc[deseq_summary["is_significant"]]
        .sort_values(["log2FC", "padj"], ascending=[False, True])
        .head(10)[["gene_label", "GENENAME", "log2FC", "padj"]]
    )
    top_down = (
        deseq_summary.loc[deseq_summary["is_significant"]]
        .sort_values(["log2FC", "padj"], ascending=[True, True])
        .head(10)[["gene_label", "GENENAME", "log2FC", "padj"]]
    )

    sample_counts = sample_table["condition"].value_counts().to_dict()
    pc1_means = pca_table.groupby("condition")["PC1"].mean().to_dict()
    outlier_pc3 = pca_table.iloc[pca_table["PC3"].abs().argmax()]
    concordant_fraction = (
        ttest_results.loc[ttest_results["ttest_significant"] & ttest_results["is_significant"], "same_direction"].mean()
    )
    concordant_fraction = float(concordant_fraction) if pd.notna(concordant_fraction) else np.nan

    lines = [
        "# OSD-104 Spaceflight Gene Expression Summary",
        "",
        "## Major Conclusions",
        "",
        f"- The processed OSD-104 mouse soleus RNA-seq dataset contains {sample_counts.get(GROUND_LABEL, 0)} ground control and {sample_counts.get(SPACEFLIGHT_LABEL, 0)} spaceflight samples.",
        f"- Spaceflight is associated with broad transcriptomic change: {summary_metrics['n_significant_deseq2_fdr_lt_0_05']} of {summary_metrics['n_genes_tested']} genes are significant at DESeq2 FDR < 0.05.",
        f"- Using a stronger effect-size filter, {summary_metrics['n_strong_up_in_spaceflight_fdr_lt_0_05_lfc_ge_1']} genes are up in spaceflight and {summary_metrics['n_strong_down_in_spaceflight_fdr_lt_0_05_lfc_le_neg1']} genes are down in spaceflight with |log2FC| >= 1.",
        f"- PCA separates ground and spaceflight samples strongly along PC1, which explains {explained_variance_ratio[0] * 100:.1f}% of the variance. The mean PC1 score is {pc1_means.get(GROUND_LABEL, 0):.2f} for ground controls versus {pc1_means.get(SPACEFLIGHT_LABEL, 0):.2f} for spaceflight samples.",
        f"- A simple independent Welch t-test on log2 normalized counts identifies {summary_metrics['n_significant_welch_ttest_fdr_lt_0_05']} genes at FDR < 0.05 and overlaps with DESeq2 on {summary_metrics['n_overlap_significant_deseq2_and_ttest']} genes. The two effect-size estimates are correlated (r = {summary_metrics['correlation_deseq2_vs_ttest_log2fc']:.3f}).",
        f"- One spaceflight sample (`{outlier_pc3['sample']}`) shows unusually large PC3 magnitude ({outlier_pc3['PC3']:.2f}), so spaceflight effects are clear but not perfectly homogeneous across all replicates.",
        "- The strongest spaceflight-up genes in this processed table are dominated by keratin and epithelial-like markers. That pattern could reflect true biology, tissue handling effects, or low-level contamination, so it should be interpreted cautiously rather than treated as muscle-specific adaptation by default.",
        "",
        "## Top Genes Up In Spaceflight",
        "",
    ]

    for _, row in top_up.iterrows():
        lines.append(f"- `{row['gene_label']}`: log2FC = {row['log2FC']:.3f}, FDR = {row['padj']:.3e}, gene = {row['GENENAME']}")

    lines.extend(
        [
            "",
            "## Top Genes Down In Spaceflight",
            "",
        ]
    )

    for _, row in top_down.iterrows():
        lines.append(f"- `{row['gene_label']}`: log2FC = {row['log2FC']:.3f}, FDR = {row['padj']:.3e}, gene = {row['GENENAME']}")

    lines.extend(
        [
            "",
            "## Methods And Steps",
            "",
            "- Downloaded the processed OSD-104 RNA-seq files from the public OSDR study endpoint: sample table, normalized counts, and differential expression results.",
            "- Used the `Space Flight vs Ground Control` contrast from the provided DESeq2 output table.",
            "- Computed PCA directly from `log2(normalized_counts + 1)` using singular value decomposition.",
            "- Generated a volcano plot from the provided DESeq2 log2 fold-changes and adjusted p-values.",
            "- Built a heatmap of the top 30 DESeq2 genes after row-wise z-scoring.",
            "- Ran a secondary per-gene Welch t-test on `log2(normalized_counts + 1)` as a lightweight sanity check, then corrected p-values with Benjamini-Hochberg FDR.",
            "- Saved reusable output tables in `results/` and figures in `figures/`.",
            "",
            "## Output Files",
            "",
            "- `figures/osd104_pca_spaceflight_vs_ground.png`",
            "- `figures/osd104_volcano_spaceflight_vs_ground.png`",
            "- `figures/osd104_top_genes_heatmap.png`",
            "- `results/osd104_deseq2_summary_selected_columns.csv`",
            "- `results/osd104_log2_normalized_welch_ttest.csv`",
            "- `results/osd104_top_up_in_spaceflight.csv`",
            "- `results/osd104_top_down_in_spaceflight.csv`",
            "- `results/osd104_summary_metrics.json`",
            "",
            f"Concordance note: {concordant_fraction:.3f} of genes that are significant in both DESeq2 and the independent Welch t-test change in the same direction.",
        ]
    )

    report_path = DOCS_DIR / "OSD-104_spaceflight_summary.md"
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    ensure_dirs()
    sample_table, normalized_counts, deseq_results = load_inputs()
    deseq_summary = prepare_deseq_results(deseq_results)
    log_expression = compute_log_expression_matrix(normalized_counts, sample_table)
    pca_table, explained_variance_ratio = compute_pca(log_expression, sample_table)
    ttest_results = compute_welch_ttest(log_expression, sample_table, deseq_summary)

    make_pca_plot(pca_table, explained_variance_ratio)
    make_volcano_plot(deseq_summary)
    make_heatmap(log_expression, sample_table, deseq_summary)
    summary_metrics = write_output_tables(deseq_summary, ttest_results)
    write_markdown_report(
        sample_table=sample_table,
        pca_table=pca_table,
        explained_variance_ratio=explained_variance_ratio,
        deseq_summary=deseq_summary,
        ttest_results=ttest_results,
        summary_metrics=summary_metrics,
    )

    print("Analysis complete.")
    print(f"Summary markdown: {DOCS_DIR / 'OSD-104_spaceflight_summary.md'}")
    print(f"Figures directory: {FIGURES_DIR}")
    print(f"Results directory: {RESULTS_DIR}")


if __name__ == "__main__":
    main()
