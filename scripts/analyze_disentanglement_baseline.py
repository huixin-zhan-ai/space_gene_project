from __future__ import annotations

import gzip
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests


ROOT = Path(__file__).resolve().parents[1]
DATA_OSD545 = ROOT / "data" / "osd545"
DATA_OSD792 = ROOT / "data" / "osd792"
DATA_OSD104 = ROOT / "data" / "raw"
RESULTS_DIR = ROOT / "results" / "disentanglement"
FIGURES_DIR = ROOT / "figures" / "disentanglement"
DOCS_DIR = ROOT / "docs"

FORMAL_FDR = 0.10
FORMAL_EFFECT_SIZE = 0.30
TOP_N_SCORE_GENES = 200


def ensure_dirs() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    DOCS_DIR.mkdir(parents=True, exist_ok=True)


def read_osd545_audit() -> dict[str, object]:
    matrix_path = DATA_OSD545 / "GSE136939_series_matrix.txt.gz"
    sample_titles: list[str] = []
    sample_accessions: list[str] = []
    if matrix_path.exists():
        with gzip.open(matrix_path, "rt", encoding="utf-8", errors="ignore") as handle:
            for line in handle:
                if line.startswith("!Sample_title"):
                    sample_titles = [token.strip().strip('"') for token in line.rstrip("\n").split("\t")[1:]]
                if line.startswith("!Sample_geo_accession"):
                    sample_accessions = [token.strip().strip('"') for token in line.rstrip("\n").split("\t")[1:]]
                if sample_titles and sample_accessions:
                    break

    return {
        "study_id": "OSD-545",
        "glds_id": "GLDS-545",
        "geo_series": "GSE136939",
        "technology": "DNA microarray",
        "n_arrays": len(sample_titles),
        "sample_titles": sample_titles,
        "sample_accessions": sample_accessions,
        "has_replicates": False,
        "note": (
            "OSD-545 provides a clean 2x2 design, but only one array per condition is exposed "
            "through the linked GEO matrix. It is therefore suitable for exploratory effect-direction "
            "estimation, not as the primary replicated identification dataset."
        ),
    }


def load_osd792() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    runsheet = pd.read_csv(DATA_OSD792 / "GLDS-688_rna_seq_bulkRNASeq_v2_runsheet.csv")
    counts = pd.read_csv(DATA_OSD792 / "GLDS-688_rna_seq_Normalized_Counts_GLbulkRNAseq.csv").rename(
        columns={"Unnamed: 0": "ENSEMBL"}
    )
    de_table = pd.read_csv(DATA_OSD792 / "GLDS-688_rna_seq_differential_expression_GLbulkRNAseq.csv")
    return runsheet, counts, de_table


def load_osd104() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    sample_table = pd.read_csv(DATA_OSD104 / "GLDS-104_rna_seq_SampleTable.csv").rename(
        columns={"Unnamed: 0": "sample"}
    )
    counts = pd.read_csv(DATA_OSD104 / "GLDS-104_rna_seq_Normalized_Counts.csv").rename(
        columns={"Unnamed: 0": "ENSEMBL"}
    )
    de_table = pd.read_csv(DATA_OSD104 / "GLDS-104_rna_seq_differential_expression.csv")
    return sample_table, counts, de_table


def fit_osd792_factorial_model(
    runsheet: pd.DataFrame, counts: pd.DataFrame, de_table: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame]:
    sample_names = runsheet["Sample Name"].tolist()
    expression = np.log2(counts.set_index("ENSEMBL")[sample_names].astype(float) + 1.0)

    metadata = runsheet[
        ["Sample Name", "Factor Value[Ionizing Radiation]", "Factor Value[Microgravity Simulation]"]
    ].copy()
    metadata = metadata.rename(
        columns={
            "Sample Name": "sample",
            "Factor Value[Ionizing Radiation]": "radiation_label",
            "Factor Value[Microgravity Simulation]": "microgravity_label",
        }
    )
    metadata["radiation"] = (metadata["radiation_label"] != "non-irradiated").astype(float)
    metadata["microgravity"] = (metadata["microgravity_label"] != "1G on Earth").astype(float)
    metadata["interaction"] = metadata["radiation"] * metadata["microgravity"]

    design = np.column_stack(
        [
            np.ones(len(metadata)),
            metadata["radiation"].to_numpy(dtype=float),
            metadata["microgravity"].to_numpy(dtype=float),
            metadata["interaction"].to_numpy(dtype=float),
        ]
    )
    response = np.ascontiguousarray(expression.T.to_numpy(dtype=float))

    xtx = design.T @ design
    xtx_inv = np.linalg.inv(xtx)
    xty = np.einsum("ij,ik->jk", design, response)
    betas = np.linalg.solve(xtx, xty)
    residuals = response - design.dot(betas)

    n = design.shape[0]
    p = design.shape[1]
    df = n - p
    sigma2 = (residuals**2).sum(axis=0) / df
    se = np.sqrt(np.outer(np.diag(xtx_inv), sigma2))
    t_stats = betas / se
    pvals = 2 * stats.t.sf(np.abs(t_stats), df)

    coef_names = ["intercept", "beta_radiation", "beta_microgravity", "beta_interaction"]
    result = pd.DataFrame({"ENSEMBL": expression.index})
    for idx, name in enumerate(coef_names):
        result[name] = betas[idx]
        result[f"{name}_pvalue"] = pvals[idx]
        result[f"{name}_fdr"] = multipletests(pvals[idx], method="fdr_bh")[1]

    annotation = de_table[["ENSEMBL", "SYMBOL", "GENENAME"]].copy()
    annotation["gene_label"] = annotation["SYMBOL"].fillna("").replace("", np.nan).fillna(annotation["ENSEMBL"])
    result = result.merge(annotation.drop_duplicates(subset=["ENSEMBL"]), on="ENSEMBL", how="left")

    result["radiation_signature"] = (
        (result["beta_radiation_fdr"] < FORMAL_FDR)
        & (result["beta_radiation"].abs() >= FORMAL_EFFECT_SIZE)
        & (result["beta_microgravity_fdr"] >= 0.20)
        & (result["beta_interaction_fdr"] >= 0.20)
    )
    result["microgravity_signature"] = (
        (result["beta_microgravity_fdr"] < FORMAL_FDR)
        & (result["beta_microgravity"].abs() >= FORMAL_EFFECT_SIZE)
        & (result["beta_radiation_fdr"] >= 0.20)
        & (result["beta_interaction_fdr"] >= 0.20)
    )
    result["interaction_signature"] = (
        (result["beta_interaction_fdr"] < FORMAL_FDR)
        & (result["beta_interaction"].abs() >= FORMAL_EFFECT_SIZE)
    )
    result["shared_main_effect"] = (
        (result["beta_radiation_fdr"] < FORMAL_FDR)
        & (result["beta_microgravity_fdr"] < FORMAL_FDR)
        & (np.sign(result["beta_radiation"]) == np.sign(result["beta_microgravity"]))
        & (result["beta_interaction_fdr"] >= 0.20)
    )

    return metadata, result


def summarize_projections(
    model_results: pd.DataFrame, osd104_samples: pd.DataFrame, osd104_counts: pd.DataFrame, osd104_de: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame]:
    flight_de = osd104_de[
        ["ENSEMBL", "Log2fc_(Space Flight)v(Ground Control)", "Adj.p.value_(Space Flight)v(Ground Control)"]
    ].rename(
        columns={
            "Log2fc_(Space Flight)v(Ground Control)": "flight_lfc",
            "Adj.p.value_(Space Flight)v(Ground Control)": "flight_fdr",
        }
    )

    merged = model_results.merge(flight_de, on="ENSEMBL", how="inner")

    continuous_records = []
    sample_score_records = []

    expr104 = np.log2(osd104_counts.set_index("ENSEMBL")[osd104_samples["sample"]].astype(float) + 1.0)
    expr104 = expr104.sub(expr104.mean(axis=1), axis=0)
    expr104 = expr104.div(expr104.std(axis=1).replace(0, np.nan), axis=0).fillna(0.0)
    merged_expr = model_results.merge(expr104.reset_index(), on="ENSEMBL", how="inner")

    for effect_name, beta_col in [
        ("radiation", "beta_radiation"),
        ("microgravity", "beta_microgravity"),
        ("interaction", "beta_interaction"),
    ]:
        weights = np.abs(merged[beta_col].to_numpy())
        weighted_signed_projection = float(
            np.average(np.sign(merged[beta_col].to_numpy()) * merged["flight_lfc"].to_numpy(), weights=weights)
        )
        continuous_records.append(
            {
                "effect": effect_name,
                "n_overlap_genes": int(len(merged)),
                "all_gene_correlation": float(merged[[beta_col, "flight_lfc"]].corr().iloc[0, 1]),
                "weighted_signed_projection": weighted_signed_projection,
            }
        )

        top = merged_expr.iloc[np.argsort(-np.abs(merged_expr[beta_col].to_numpy()))[:TOP_N_SCORE_GENES]].copy()
        top_weights = np.abs(top[beta_col].to_numpy())
        top_signs = np.sign(top[beta_col].to_numpy())

        sample_scores = []
        for sample_name in osd104_samples["sample"]:
            score = float(np.average(top[sample_name].to_numpy() * top_signs, weights=top_weights))
            sample_scores.append(score)

        score_df = pd.DataFrame({"sample": osd104_samples["sample"], "score": sample_scores})
        score_df["effect"] = effect_name
        score_df = score_df.merge(osd104_samples, on="sample", how="left")
        gc = score_df.loc[score_df["condition"] == "Ground.Control", "score"]
        sf = score_df.loc[score_df["condition"] == "Space.Flight", "score"]
        t_stat, pvalue = stats.ttest_ind(sf, gc, equal_var=False)
        score_df["ground_mean"] = gc.mean()
        score_df["spaceflight_mean"] = sf.mean()
        score_df["delta_spaceflight_minus_ground"] = sf.mean() - gc.mean()
        score_df["ttest_pvalue"] = pvalue
        sample_score_records.append(score_df)

    return pd.DataFrame(continuous_records), pd.concat(sample_score_records, ignore_index=True)


def write_output_tables(
    metadata792: pd.DataFrame,
    model_results: pd.DataFrame,
    projection_summary: pd.DataFrame,
    sample_score_table: pd.DataFrame,
) -> None:
    metadata792.to_csv(RESULTS_DIR / "osd792_design_matrix.csv", index=False)
    model_results.sort_values("beta_radiation_fdr").to_csv(RESULTS_DIR / "osd792_factorial_gene_effects.csv", index=False)
    projection_summary.to_csv(RESULTS_DIR / "osd792_to_osd104_projection_summary.csv", index=False)
    sample_score_table.to_csv(RESULTS_DIR / "osd104_signature_scores_from_osd792.csv", index=False)

    for effect_name, beta_col, signature_col in [
        ("radiation", "beta_radiation", "radiation_signature"),
        ("microgravity", "beta_microgravity", "microgravity_signature"),
        ("interaction", "beta_interaction", "interaction_signature"),
    ]:
        subset = model_results.loc[model_results[signature_col]].copy()
        subset = subset.sort_values(beta_col, ascending=False)
        subset.to_csv(RESULTS_DIR / f"osd792_{effect_name}_signature_genes.csv", index=False)


def make_signature_count_plot(model_results: pd.DataFrame) -> None:
    counts = pd.Series(
        {
            "Radiation": int(model_results["radiation_signature"].sum()),
            "Microgravity": int(model_results["microgravity_signature"].sum()),
            "Interaction": int(model_results["interaction_signature"].sum()),
            "Shared Main": int(model_results["shared_main_effect"].sum()),
        }
    )

    fig, ax = plt.subplots(figsize=(7, 4))
    colors = ["#ff7f0e", "#1f77b4", "#2ca02c", "#9467bd"]
    ax.bar(counts.index, counts.values, color=colors)
    ax.set_ylabel("Gene count")
    ax.set_title("OSD-792 factorial signatures")
    for idx, value in enumerate(counts.values):
        ax.text(idx, value + 0.5, str(value), ha="center", va="bottom", fontsize=9)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "osd792_signature_counts.png", dpi=200)
    plt.close(fig)


def make_effect_scatter(model_results: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.scatter(
        model_results["beta_radiation"],
        model_results["beta_microgravity"],
        s=8,
        alpha=0.25,
        color="#7f7f7f",
    )

    highlighted = model_results.loc[model_results["microgravity_signature"] | model_results["radiation_signature"]]
    ax.scatter(
        highlighted["beta_radiation"],
        highlighted["beta_microgravity"],
        s=14,
        alpha=0.8,
        color="#d62728",
    )
    ax.axhline(0, color="lightgray", linewidth=0.8)
    ax.axvline(0, color="lightgray", linewidth=0.8)
    ax.set_xlabel("Radiation coefficient")
    ax.set_ylabel("Microgravity coefficient")
    ax.set_title("OSD-792 gene-level effect decomposition")
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "osd792_radiation_vs_microgravity_scatter.png", dpi=200)
    plt.close(fig)


def make_osd104_score_plot(sample_score_table: pd.DataFrame) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharey=True)

    for ax, effect_name in zip(axes, ["radiation", "microgravity", "interaction"]):
        subset = sample_score_table.loc[sample_score_table["effect"] == effect_name].copy()
        x_pos = {"Ground.Control": 0, "Space.Flight": 1}

        for condition, group in subset.groupby("condition"):
            jitter = np.linspace(-0.08, 0.08, len(group))
            ax.scatter(
                np.full(len(group), x_pos[condition]) + jitter,
                group["score"],
                s=55,
                alpha=0.85,
                label=condition if effect_name == "radiation" else None,
            )

        means = subset.groupby("condition")["score"].mean()
        ax.plot([0, 1], [means["Ground.Control"], means["Space.Flight"]], color="black", linewidth=1.0)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["Ground", "Flight"])
        pvalue = subset["ttest_pvalue"].iloc[0]
        delta = subset["delta_spaceflight_minus_ground"].iloc[0]
        ax.set_title(f"{effect_name}\nΔ={delta:.3f}, p={pvalue:.3f}")
        ax.axhline(0, color="lightgray", linewidth=0.8)

    axes[0].set_ylabel("Signature score")
    fig.suptitle("OSD-104 sample-level projection of OSD-792 signatures")
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "osd104_signature_scores_from_osd792.png", dpi=200)
    plt.close(fig)


def write_markdown_report(
    osd545_audit: dict[str, object],
    metadata792: pd.DataFrame,
    model_results: pd.DataFrame,
    projection_summary: pd.DataFrame,
    sample_score_table: pd.DataFrame,
) -> None:
    formal_radiation = int(model_results["radiation_signature"].sum())
    formal_microgravity = int(model_results["microgravity_signature"].sum())
    formal_interaction = int(model_results["interaction_signature"].sum())
    shared_main = int(model_results["shared_main_effect"].sum())

    top_rad = (
        model_results.loc[model_results["radiation_signature"]]
        .sort_values("beta_radiation", ascending=False)
        .head(8)[["gene_label", "GENENAME", "beta_radiation", "beta_radiation_fdr"]]
    )
    top_mg = (
        model_results.loc[model_results["microgravity_signature"]]
        .sort_values("beta_microgravity", ascending=False)
        .head(8)[["gene_label", "GENENAME", "beta_microgravity", "beta_microgravity_fdr"]]
    )

    score_summary = (
        sample_score_table.groupby("effect")
        .agg(
            ground_mean=("ground_mean", "first"),
            flight_mean=("spaceflight_mean", "first"),
            delta=("delta_spaceflight_minus_ground", "first"),
            pvalue=("ttest_pvalue", "first"),
        )
        .reset_index()
    )
    projection_rank = projection_summary.sort_values("weighted_signed_projection", ascending=False)

    lines = [
        "# Radiation vs Microgravity Disentanglement Baseline",
        "",
        "## Major Conclusions",
        "",
        f"- `OSD-792` is the only replicated factorial identification dataset in the current workspace: 4 conditions x 3 replicates for mouse N38 cells.",
        f"- `OSD-545` does match the intended 2x2 design, but the public matrix linked by OSDR/GEO exposes only {osd545_audit['n_arrays']} arrays total, one per condition, so it is exploratory rather than a statistically reliable primary discovery set.",
        f"- In the `OSD-792` factorial OLS baseline, using `FDR < {FORMAL_FDR}` and `|beta| >= {FORMAL_EFFECT_SIZE}`, the model identifies {formal_radiation} radiation-specific genes, {formal_microgravity} microgravity-specific genes, {formal_interaction} interaction genes, and {shared_main} shared main-effect genes.",
        "- Under this baseline, the microgravity axis is much richer than the radiation axis, while the interaction term is weak. That suggests the current N38 dataset supports a cleaner microgravity signature than a strong interaction signature.",
        "- Projection from `OSD-792` to the real flight dataset `OSD-104` is weak overall. This is biologically plausible because the transfer crosses both tissue context (hypothalamic cells to soleus muscle) and experimental setting (ground simulation to spaceflight).",
        f"- In continuous projection against `OSD-104` flight-vs-ground log2FC, the strongest weighted signed score is for `{projection_rank.iloc[0]['effect']}` ({projection_rank.iloc[0]['weighted_signed_projection']:.3f}), but all effect-level correlations are small, so the current result should be framed as weak transfer rather than strong decomposition.",
        "- Sample-level scoring in `OSD-104` shows only a mild shift, with the largest flight-minus-ground delta appearing for the interaction-like score. This is exploratory because the corresponding interaction genes are not robustly significant in `OSD-792` itself.",
        "",
        "## Dataset Audit",
        "",
        f"- `OSD-545 / GLDS-545`: {osd545_audit['technology']}, GEO `{osd545_audit['geo_series']}`, 4 arrays total, no replicates.",
        "- `OSD-792 / GLDS-688` (OSDR accession `OSD-792`): RNA-seq, 12 samples total, replicated 2x2 factorial design.",
        "- `OSD-104 / GLDS-104`: RNA-seq, 6 ground vs 6 flight mouse soleus samples, used here only for external projection.",
        "",
        "## Top Radiation-Specific Genes From OSD-792",
        "",
    ]

    if len(top_rad) == 0:
        lines.append("- No genes met the formal radiation-specific threshold in a stable, specific way beyond the few listed in the exported table.")
    else:
        for _, row in top_rad.iterrows():
            lines.append(
                f"- `{row['gene_label']}`: beta_radiation = {row['beta_radiation']:.3f}, FDR = {row['beta_radiation_fdr']:.3e}, gene = {row['GENENAME']}"
            )

    lines.extend(["", "## Top Microgravity-Specific Genes From OSD-792", ""])

    if len(top_mg) == 0:
        lines.append("- No genes met the formal microgravity-specific threshold.")
    else:
        for _, row in top_mg.iterrows():
            lines.append(
                f"- `{row['gene_label']}`: beta_microgravity = {row['beta_microgravity']:.3f}, FDR = {row['beta_microgravity_fdr']:.3e}, gene = {row['GENENAME']}"
            )

    lines.extend(["", "## OSD-104 Projection Summary", ""])
    for _, row in projection_summary.iterrows():
        lines.append(
            f"- `{row['effect']}`: all-gene correlation = {row['all_gene_correlation']:.3f}, weighted signed projection = {row['weighted_signed_projection']:.3f}"
        )
    for _, row in score_summary.iterrows():
        lines.append(
            f"- Sample-level `{row['effect']}` score: ground mean = {row['ground_mean']:.3f}, flight mean = {row['flight_mean']:.3f}, delta = {row['delta']:.3f}, Welch p = {row['pvalue']:.3f}"
        )

    lines.extend(
        [
            "",
            "## Methods And Steps",
            "",
            "- Downloaded `OSD-792` processed normalized counts, sample table, contrast table, and metadata directly from OSDR.",
            "- Used `OSD-792` runsheet fields to encode a 2x2 factorial design: radiation, microgravity, and radiation x microgravity.",
            "- Fit a gene-wise linear model on `log2(normalized_counts + 1)` with vectorized OLS and Benjamini-Hochberg FDR correction.",
            "- Defined formal baseline signatures with `FDR < 0.10` and `|beta| >= 0.30`, plus specificity filters for the radiation-only and microgravity-only signatures.",
            "- Loaded the existing `OSD-104` flight-vs-ground processed outputs and projected the `OSD-792` coefficients onto them in two ways: continuous differential-vector projection and sample-level signature scoring.",
            "- Downloaded the linked GEO matrix for `OSD-545` and audited its sample structure. Because it has one array per condition, it was not used as the primary replicated discovery set in this baseline.",
            "",
            "## Output Files",
            "",
            "- `results/disentanglement/osd792_factorial_gene_effects.csv`",
            "- `results/disentanglement/osd792_radiation_signature_genes.csv`",
            "- `results/disentanglement/osd792_microgravity_signature_genes.csv`",
            "- `results/disentanglement/osd792_interaction_signature_genes.csv`",
            "- `results/disentanglement/osd792_to_osd104_projection_summary.csv`",
            "- `results/disentanglement/osd104_signature_scores_from_osd792.csv`",
            "- `figures/disentanglement/osd792_signature_counts.png`",
            "- `figures/disentanglement/osd792_radiation_vs_microgravity_scatter.png`",
            "- `figures/disentanglement/osd104_signature_scores_from_osd792.png`",
            "",
            "## Interpretation Boundary",
            "",
            "- This baseline demonstrates a workable disentanglement workflow, not a definitive causal separation of real flight biology.",
            "- The current cross-dataset transfer is limited by tissue mismatch, species mismatch for `OSD-545`, and the fact that `OSD-545` lacks replicates in the public matrix.",
            "- The most defensible next upgrade is pathway-level comparison and ortholog-aware transfer, not stronger causal language.",
        ]
    )

    report_path = DOCS_DIR / "disentanglement_baseline_summary.md"
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    ensure_dirs()
    osd545_audit = read_osd545_audit()
    metadata792, counts792, de792 = load_osd792()
    samples104, counts104, de104 = load_osd104()

    design792, model_results = fit_osd792_factorial_model(metadata792, counts792, de792)
    projection_summary, sample_score_table = summarize_projections(model_results, samples104, counts104, de104)

    write_output_tables(design792, model_results, projection_summary, sample_score_table)
    make_signature_count_plot(model_results)
    make_effect_scatter(model_results)
    make_osd104_score_plot(sample_score_table)
    write_markdown_report(osd545_audit, design792, model_results, projection_summary, sample_score_table)

    summary = {
        "osd545_arrays": int(osd545_audit["n_arrays"]),
        "osd792_radiation_signature_genes": int(model_results["radiation_signature"].sum()),
        "osd792_microgravity_signature_genes": int(model_results["microgravity_signature"].sum()),
        "osd792_interaction_signature_genes": int(model_results["interaction_signature"].sum()),
    }
    with open(RESULTS_DIR / "baseline_summary.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2)

    print("Disentanglement baseline complete.")
    print(f"Report: {DOCS_DIR / 'disentanglement_baseline_summary.md'}")
    print(f"Results: {RESULTS_DIR}")
    print(f"Figures: {FIGURES_DIR}")


if __name__ == "__main__":
    main()
