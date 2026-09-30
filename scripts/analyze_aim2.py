#!/usr/bin/env python3
"""Run the canonical Aim 2 terrestrial-contextualization analysis."""

from __future__ import annotations

import argparse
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
DATA295 = ROOT / "data" / "aim2" / "osd295" / "processed"
DATA237 = ROOT / "data" / "aim2" / "osd237" / "processed"
REFERENCES = ROOT / "data" / "references" / "aim1"
RESULTS = ROOT / "results" / "aim2"
FIGURES = ROOT / "figures" / "aim2"
DOCS = ROOT / "docs"
R_SCRIPT = ROOT / "scripts" / "fit_aim2_osd295.R"
GEO_R_SCRIPT = ROOT / "scripts" / "fit_aim2_geo.R"
GEO_PREP_SCRIPT = ROOT / "scripts" / "prepare_aim2_geo.py"
R_EXECUTABLE = Path(os.environ.get("AIM1_RSCRIPT", ROOT / ".r-env" / "bin" / "Rscript"))
LIBRARIES = ("GO_Biological_Process_2023", "Reactome_2022")
REFERENCE_LABELS = {
    "osd295_unloading_adult": "Hindlimb unloading (OSD-295)",
    "osd295_aging_control": "Aging (OSD-295)",
    "osd237_radiation": "Radiation (OSD-237 skin)",
    "gse226074_hypoxia": "Hypoxia (GSE226074 muscle)",
    "gse198653_oxidative": "Oxidative stress (GSE198653 C2C12)",
}
SEED = 42
GSEA_PERMUTATIONS = 1_000
BOOTSTRAP_ITERATIONS = 1_000
OSD104_OUTLIER = "Mmus_C57-6J_SLS_FLT_Rep1_M23"


def run_osd295_model() -> None:
    subprocess.run(
        [str(R_EXECUTABLE), str(R_SCRIPT), str(DATA295), str(RESULTS)],
        cwd=ROOT,
        env={**os.environ, "TZ": "UTC"},
        check=True,
    )


def run_geo_models() -> None:
    subprocess.run([str(ROOT / ".venv" / "bin" / "python"), str(GEO_PREP_SCRIPT)], cwd=ROOT, check=True)
    for accession, reference_id in (
        ("gse226074", "gse226074_hypoxia"),
        ("gse198653", "gse198653_oxidative"),
    ):
        directory = ROOT / "data" / "aim2" / accession
        subprocess.run(
            [str(R_EXECUTABLE), str(GEO_R_SCRIPT), str(directory / "counts.csv"),
             str(directory / "sample_metadata.csv"), reference_id,
             str(RESULTS / f"{reference_id}_gene_signature.csv")],
            cwd=ROOT, env={**os.environ, "TZ": "UTC"}, check=True,
        )


def prepare_and_run_local_sensitivity_models() -> None:
    """Prepare OSD-237 and outlier-excluded OSD-104 two-group count models."""
    jobs = []
    for accession, data_dir, keep_condition, treated_pattern, excluded in (
        ("osd237", DATA237, "Normally.Loaded.Control", "cobalt.57.gamma.radiation", None),
        ("osd104_no_outlier", DATA104, None, "Space.Flight", OSD104_OUTLIER),
    ):
        prefix = "GLDS-237" if accession == "osd237" else "GLDS-104"
        counts = pd.read_csv(data_dir / f"{prefix}_rna_seq_RSEM_Unnormalized_Counts_GLbulkRNAseq.csv")
        samples = pd.read_csv(data_dir / f"{prefix}_rna_seq_SampleTable_GLbulkRNAseq.csv")
        samples = samples.rename(columns={samples.columns[0]: "sample"})
        if keep_condition:
            samples = samples.loc[samples["condition"].str.contains(keep_condition, regex=False)]
        if excluded:
            samples = samples.loc[samples["sample"].ne(excluded)]
        samples["group"] = np.where(samples["condition"].str.contains(treated_pattern, regex=False), "treated", "control")
        output_dir = ROOT / "data" / "aim2" / accession
        output_dir.mkdir(parents=True, exist_ok=True)
        gene_column = counts.columns[0]
        selected = counts[[gene_column, *samples["sample"]]].copy()
        selected = selected.rename(columns={gene_column: "ENSEMBL"})
        selected.to_csv(output_dir / "counts.csv", index=False)
        samples[["sample", "group", "condition"]].to_csv(output_dir / "sample_metadata.csv", index=False)
        jobs.append((accession, output_dir))
    for accession, directory in jobs:
        subprocess.run(
            [str(R_EXECUTABLE), str(GEO_R_SCRIPT), str(directory / "counts.csv"),
             str(directory / "sample_metadata.csv"), accession,
             str(RESULTS / f"{accession}_gene_signature.csv")],
            cwd=ROOT, env={**os.environ, "TZ": "UTC"}, check=True,
        )


def load_all_signatures() -> pd.DataFrame:
    signatures = [pd.read_csv(RESULTS / "osd295_reference_signatures_gene_level.csv")]
    de = pd.read_csv(DATA237 / "GLDS-237_rna_seq_differential_expression_GLbulkRNAseq.csv")
    annotation = de[["ENSEMBL", "SYMBOL"]].dropna().drop_duplicates("ENSEMBL")
    osd237 = pd.read_csv(RESULTS / "osd237_gene_signature.csv").merge(annotation, on="ENSEMBL", how="left")
    osd237["reference_id"] = "osd237_radiation"
    signatures.append(osd237)
    for reference_id in ("gse226074_hypoxia", "gse198653_oxidative"):
        table = pd.read_csv(RESULTS / f"{reference_id}_gene_signature.csv")
        if "SYMBOL" not in table:
            table = table.merge(annotation, on="ENSEMBL", how="left")
        if "ENSEMBL" not in table:
            table["ENSEMBL"] = pd.NA
        signatures.append(table)
    combined = pd.concat(signatures, ignore_index=True, sort=False)
    combined["SYMBOL"] = combined["SYMBOL"].astype("string").str.upper().str.strip()
    combined = combined.dropna(subset=["SYMBOL", "logFC", "t"])
    combined = combined.sort_values("t", key=lambda x: x.abs(), ascending=False).drop_duplicates(["reference_id", "SYMBOL"])
    combined.to_csv(RESULTS / "all_reference_signatures_gene_level.csv", index=False)
    return combined


def cosine(x: np.ndarray, y: np.ndarray) -> float:
    denominator = np.linalg.norm(x) * np.linalg.norm(y)
    return float(np.dot(x, y) / denominator) if denominator else np.nan


def build_comparisons(signatures: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, pd.DataFrame]]:
    flight = pd.read_csv(DATA104 / "GLDS-104_rna_seq_differential_expression_GLbulkRNAseq.csv")
    flight = flight[[
        "ENSEMBL", "SYMBOL", "Log2fc_(Space Flight)v(Ground Control)",
        "Stat_(Space Flight)v(Ground Control)", "Adj.p.value_(Space Flight)v(Ground Control)",
    ]].rename(columns={
        "Log2fc_(Space Flight)v(Ground Control)": "flight_logFC",
        "Stat_(Space Flight)v(Ground Control)": "flight_stat",
        "Adj.p.value_(Space Flight)v(Ground Control)": "flight_FDR",
    })
    residual = pd.read_csv(ROOT / "results" / "aim1" / "osd104_decomposition_gene_components.csv")
    residual = residual[["ENSEMBL", "residual", "analysis_weight"]]
    targets = flight.merge(residual, on="ENSEMBL", how="left")
    targets["SYMBOL"] = targets["SYMBOL"].astype("string").str.upper().str.strip()

    rows = []
    merged_tables: dict[str, pd.DataFrame] = {}
    for reference_id, reference in signatures.groupby("reference_id"):
        merged = targets.merge(
            reference[["SYMBOL", "logFC", "t", "adj.P.Val"]],
            on="SYMBOL", how="inner",
        ).replace([np.inf, -np.inf], np.nan)
        merged_tables[reference_id] = merged
        for target_name, target_column in (("flight", "flight_logFC"), ("aim1_residual", "residual")):
            valid = merged[[target_column, "logFC"]].dropna()
            x = valid["logFC"].to_numpy(float)
            y = valid[target_column].to_numpy(float)
            rows.append({
                "reference_id": reference_id,
                "reference_label": REFERENCE_LABELS.get(reference_id, reference_id),
                "target": target_name,
                "shared_genes": len(valid),
                "cosine_similarity": cosine(x, y),
                "pearson_correlation": valid["logFC"].corr(valid[target_column], method="pearson"),
                "spearman_correlation": valid["logFC"].corr(valid[target_column], method="spearman"),
                "same_direction_fraction": float((np.sign(x) == np.sign(y)).mean()),
            })
    return pd.DataFrame(rows), merged_tables


def weighted_joint_model(signatures: pd.DataFrame, target_column: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    components = pd.read_csv(ROOT / "results" / "aim1" / "osd104_decomposition_gene_components.csv")
    base = components[["SYMBOL", "Log2fc_(Space Flight)v(Ground Control)", "residual", "analysis_weight"]].copy()
    base["SYMBOL"] = base["SYMBOL"].astype("string").str.upper().str.strip()
    for reference_id, reference in signatures.groupby("reference_id"):
        base = base.merge(reference[["SYMBOL", "logFC"]].rename(columns={"logFC": reference_id}), on="SYMBOL")
    available = set(signatures["reference_id"])
    columns = [reference_id for reference_id in REFERENCE_LABELS if reference_id in available]
    base = base.dropna(subset=[target_column, "analysis_weight", *columns])
    raw_x = base[columns].to_numpy(float)
    means = raw_x.mean(axis=0)
    scales = raw_x.std(axis=0, ddof=1)
    x = (raw_x - means) / scales
    design = np.column_stack([np.ones(len(base)), x])
    y = base[target_column].to_numpy(float)
    weights = base["analysis_weight"].to_numpy(float)
    root_w = np.sqrt(weights)
    beta, *_ = np.linalg.lstsq(design * root_w[:, None], y * root_w, rcond=None)
    fitted = design @ beta
    center = np.average(y, weights=weights)
    r2 = 1 - np.sum(weights * (y - fitted) ** 2) / np.sum(weights * (y - center) ** 2)
    coefficients = pd.DataFrame({
        "target": target_column,
        "component": ["intercept", *columns],
        "coefficient": beta,
        "weighted_model_r2": r2,
        "n_genes": len(base),
        "predictor_scale": "reference logFC standardized to one SD",
    })
    rng = np.random.default_rng(SEED)
    boot = np.empty((BOOTSTRAP_ITERATIONS, design.shape[1]))
    probabilities = weights / weights.sum()
    for iteration in range(BOOTSTRAP_ITERATIONS):
        selected = rng.choice(len(base), size=len(base), replace=True, p=probabilities)
        boot[iteration], *_ = np.linalg.lstsq(design[selected], y[selected], rcond=None)
    coefficients["bootstrap_ci_low"] = np.quantile(boot, 0.025, axis=0)
    coefficients["bootstrap_ci_high"] = np.quantile(boot, 0.975, axis=0)
    base["fitted"] = fitted
    base["model_residual"] = y - fitted
    return coefficients, base


def make_rank(table: pd.DataFrame, gene_column: str, score_column: str) -> pd.DataFrame:
    rank = table[[gene_column, score_column]].dropna().copy()
    rank.columns = ["gene", "score"]
    rank["gene"] = rank["gene"].astype(str).str.upper().str.strip()
    rank = rank.loc[rank["gene"].ne("")]
    rank["magnitude"] = rank["score"].abs()
    rank = rank.sort_values(["magnitude", "gene"], ascending=[False, True]).drop_duplicates("gene")
    return rank.sort_values(["score", "gene"], ascending=[False, True])[["gene", "score"]]


def run_gsea(signatures: pd.DataFrame) -> pd.DataFrame:
    flight = pd.read_csv(DATA104 / "GLDS-104_rna_seq_differential_expression_GLbulkRNAseq.csv")
    residual = pd.read_csv(ROOT / "results" / "aim1" / "osd104_decomposition_gene_components.csv")
    rankings = {
        "osd104_flight": make_rank(flight, "SYMBOL", "Stat_(Space Flight)v(Ground Control)"),
        "osd104_aim1_residual": make_rank(residual, "SYMBOL", "residual"),
    }
    for reference_id, table in signatures.groupby("reference_id"):
        rankings[reference_id] = make_rank(table, "SYMBOL", "t")

    results = []
    for library in LIBRARIES:
        for comparison, ranking in rankings.items():
            print(f"Aim 2 GSEA: {library} / {comparison}", flush=True)
            result = gp.prerank(
                rnk=ranking,
                gene_sets=str(REFERENCES / f"{library}.mouse.gmt"),
                min_size=10, max_size=500, permutation_num=GSEA_PERMUTATIONS,
                seed=SEED, no_plot=True, outdir=None, verbose=False,
            ).res2d.rename(columns={"NOM p-val": "NOM_pvalue", "FDR q-val": "FDR", "FWER p-val": "FWER_pvalue"})
            result["library"] = library
            result["comparison"] = comparison
            results.append(result)
    return pd.concat(results, ignore_index=True)


def compare_pathways(gsea: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for library in LIBRARIES:
        subset = gsea.loc[gsea["library"].eq(library)]
        for reference_id in REFERENCE_LABELS:
            reference = subset.loc[subset["comparison"].eq(reference_id), ["Term", "NES", "FDR"]].rename(
                columns={"NES": "reference_NES", "FDR": "reference_FDR"}
            )
            for target in ("osd104_flight", "osd104_aim1_residual"):
                target_table = subset.loc[subset["comparison"].eq(target), ["Term", "NES", "FDR"]].rename(
                    columns={"NES": "target_NES", "FDR": "target_FDR"}
                )
                merged = reference.merge(target_table, on="Term")
                merged["library"] = library
                merged["reference_id"] = reference_id
                merged["target"] = target
                merged["nes_correlation"] = merged["reference_NES"].corr(merged["target_NES"])
                merged["same_direction"] = np.sign(merged["reference_NES"]) == np.sign(merged["target_NES"])
                rows.append(merged)
    return pd.concat(rows, ignore_index=True)


def provisional_biomarkers(merged_tables: dict[str, pd.DataFrame]) -> pd.DataFrame:
    rows = []
    for reference_id, table in merged_tables.items():
        selected = table.loc[
            (table["flight_FDR"] < 0.05)
            & (table["adj.P.Val"] < 0.05)
            & (table["flight_logFC"].abs() >= 0.5)
            & (table["logFC"].abs() >= 0.5)
            & (np.sign(table["flight_logFC"]) == np.sign(table["logFC"]))
        ].copy()
        selected["reference_id"] = reference_id
        selected["combined_evidence_score"] = -np.log10(selected["flight_FDR"].clip(lower=1e-300)) + -np.log10(selected["adj.P.Val"].clip(lower=1e-300))
        rows.append(selected)
    if not rows:
        return pd.DataFrame()
    result = pd.concat(rows, ignore_index=True)
    return result.sort_values(["combined_evidence_score", "reference_id"], ascending=[False, True])


def keratin_caution_genes() -> set[str]:
    genes: set[str] = set()
    for library in LIBRARIES:
        with (REFERENCES / f"{library}.mouse.gmt").open(encoding="utf-8") as handle:
            for line in handle:
                fields = line.rstrip().split("\t")
                if "KERATIN" in fields[0].upper() or "EPITHELIAL" in fields[0].upper():
                    genes.update(g.upper() for g in fields[2:])
    return genes


def sensitivity_analysis(signatures: pd.DataFrame) -> pd.DataFrame:
    canonical, _ = build_comparisons(signatures)
    caution = keratin_caution_genes()
    filtered = signatures.loc[~signatures["SYMBOL"].isin(caution)]
    no_keratin, _ = build_comparisons(filtered)
    no_keratin["sensitivity"] = "exclude_keratin_epithelial_gene_sets"
    canonical["sensitivity"] = "canonical"

    alternate = pd.read_csv(RESULTS / "osd104_no_outlier_gene_signature.csv")
    annotation = pd.read_csv(DATA104 / "GLDS-104_rna_seq_differential_expression_GLbulkRNAseq.csv")[["ENSEMBL", "SYMBOL"]]
    alternate = alternate.merge(annotation.drop_duplicates("ENSEMBL"), on="ENSEMBL", how="left")
    alternate["SYMBOL"] = alternate["SYMBOL"].astype("string").str.upper().str.strip()
    rows = []
    for reference_id, reference in signatures.groupby("reference_id"):
        merged = alternate[["SYMBOL", "logFC"]].merge(
            reference[["SYMBOL", "logFC"]], on="SYMBOL", suffixes=("_flight", "_reference")
        ).dropna()
        x, y = merged["logFC_reference"].to_numpy(float), merged["logFC_flight"].to_numpy(float)
        rows.append({"reference_id": reference_id, "reference_label": REFERENCE_LABELS[reference_id],
                     "target": "flight", "shared_genes": len(merged), "cosine_similarity": cosine(x, y),
                     "pearson_correlation": merged["logFC_reference"].corr(merged["logFC_flight"]),
                     "spearman_correlation": merged["logFC_reference"].corr(merged["logFC_flight"], method="spearman"),
                     "same_direction_fraction": float((np.sign(x) == np.sign(y)).mean()),
                     "sensitivity": "exclude_osd104_flight_rep1"})
    return pd.concat([canonical, no_keratin, pd.DataFrame(rows)], ignore_index=True)


def leave_one_reference_out(signatures: pd.DataFrame, target_column: str) -> pd.DataFrame:
    full, _ = weighted_joint_model(signatures, target_column)
    full_r2 = float(full["weighted_model_r2"].iloc[0])
    rows = [{"target": target_column, "omitted_reference": "none", "weighted_model_r2": full_r2,
             "delta_r2_from_full": 0.0}]
    for omitted in REFERENCE_LABELS:
        reduced = signatures.loc[signatures["reference_id"].ne(omitted)]
        coefficients, _ = weighted_joint_model(reduced, target_column)
        r2 = float(coefficients["weighted_model_r2"].iloc[0])
        rows.append({"target": target_column, "omitted_reference": omitted, "weighted_model_r2": r2,
                     "delta_r2_from_full": r2 - full_r2})
    return pd.DataFrame(rows)


def pathway_shortlist(gsea: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for library in LIBRARIES:
        subset = gsea.loc[gsea["library"].eq(library)]
        refs = subset.loc[subset["comparison"].isin(REFERENCE_LABELS), ["Term", "comparison", "NES", "FDR"]]
        for target in ("osd104_flight", "osd104_aim1_residual"):
            targets = subset.loc[subset["comparison"].eq(target), ["Term", "NES", "FDR"]]
            for _, term in targets.iterrows():
                evidence = refs.loc[refs["Term"].eq(term["Term"])].copy()
                evidence["same_direction"] = np.sign(evidence["NES"].astype(float)) == np.sign(float(term["NES"]))
                supporting = evidence.loc[evidence["same_direction"] & (evidence["FDR"].astype(float) < 0.25)]
                rows.append({"target": target, "library": library, "pathway": term["Term"],
                             "target_NES": float(term["NES"]), "target_FDR": float(term["FDR"]),
                             "supporting_reference_count": len(supporting),
                             "supporting_references": ";".join(supporting["comparison"]),
                             "keratin_epithelial_caution": bool("KERATIN" in term["Term"].upper() or "EPITHELIAL" in term["Term"].upper())})
    table = pd.DataFrame(rows)
    table = table.loc[table["target_FDR"] <= 0.25].copy()
    table["rank_score"] = (table["target_FDR"] < 0.05).astype(int) * 100 + table["supporting_reference_count"] * 10 + table["target_NES"].abs()
    return (table.sort_values(["target", "keratin_epithelial_caution", "rank_score"], ascending=[True, True, False])
            .groupby("target", as_index=False).head(20).reset_index(drop=True))


def biomarker_shortlist(biomarkers: pd.DataFrame, gsea: pd.DataFrame) -> pd.DataFrame:
    caution = keratin_caution_genes()
    significant_flight = gsea.loc[(gsea["comparison"] == "osd104_flight") & (gsea["FDR"].astype(float) < 0.05)]
    pathway_counts: dict[str, int] = {}
    for genes in significant_flight["Lead_genes"].dropna().astype(str):
        for gene in genes.upper().split(";"):
            pathway_counts[gene] = pathway_counts.get(gene, 0) + 1
    rows = []
    for symbol, group in biomarkers.groupby("SYMBOL"):
        references = sorted(group["reference_id"].unique())
        first = group.sort_values("combined_evidence_score", ascending=False).iloc[0]
        rows.append({"SYMBOL": symbol, "flight_logFC": first["flight_logFC"], "flight_FDR": first["flight_FDR"],
                     "supporting_reference_count": len(references), "supporting_references": ";".join(references),
                     "max_combined_evidence_score": group["combined_evidence_score"].max(),
                     "significant_flight_pathway_count": pathway_counts.get(symbol, 0),
                     "keratin_epithelial_caution": symbol in caution or symbol.startswith(("KRT", "KRTAP"))})
    table = pd.DataFrame(rows)
    table = table.loc[~table["keratin_epithelial_caution"]]
    return table.sort_values(["supporting_reference_count", "significant_flight_pathway_count", "flight_FDR"],
                             ascending=[False, False, True]).head(30).reset_index(drop=True)


def make_figures(similarity: pd.DataFrame, coefficients: pd.DataFrame, pathways: pd.DataFrame) -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    flight = similarity.loc[similarity["target"].eq("flight")].sort_values("cosine_similarity")
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.barh(flight["reference_label"], flight["cosine_similarity"], color="#0072B2")
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel("Cosine similarity with OSD-104 flight log₂FC")
    ax.set_title("Aim 2 terrestrial-context ranking")
    fig.tight_layout()
    fig.savefig(FIGURES / "terrestrial_signature_cosine_similarity.png", dpi=250)
    plt.close(fig)

    effects = coefficients.loc[coefficients["component"].ne("intercept")]
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.barh([REFERENCE_LABELS.get(x, x) for x in effects["component"]], effects["coefficient"], color="#7A5195")
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel("Joint weighted coefficient per 1-SD reference effect")
    ax.set_title(f"Joint model (weighted R² = {effects['weighted_model_r2'].iloc[0]:.3f})")
    fig.tight_layout()
    fig.savefig(FIGURES / "terrestrial_signature_joint_coefficients.png", dpi=250)
    plt.close(fig)

    summary = pathways.groupby(["library", "reference_id", "target"], as_index=False)["nes_correlation"].first()
    flight_pathways = summary.loc[summary["target"].eq("osd104_flight")]
    pivot = flight_pathways.pivot(index="reference_id", columns="library", values="nes_correlation")
    fig, ax = plt.subplots(figsize=(8, 4.5))
    pivot.rename(index=REFERENCE_LABELS).plot.barh(ax=ax)
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel("Pathway NES correlation with OSD-104 flight")
    ax.set_ylabel("")
    ax.set_title("Pathway-level contextualization")
    fig.tight_layout()
    fig.savefig(FIGURES / "terrestrial_pathway_correlations.png", dpi=250)
    plt.close(fig)


def write_report(similarity: pd.DataFrame, coefficients: pd.DataFrame, pathways: pd.DataFrame,
                 biomarkers: pd.DataFrame, pathway_hits: pd.DataFrame, gene_hits: pd.DataFrame,
                 sensitivity: pd.DataFrame, leaveout: pd.DataFrame) -> None:
    flight = similarity.loc[similarity["target"].eq("flight")]
    pathway_summary = pathways.groupby(["library", "reference_id", "target"], as_index=False)["nes_correlation"].first()
    lines = [
        "# Aim 2 Spaceflight Response Contextualization Analysis",
        "",
        "## Status",
        "",
        "The recommended mouse skeletal-muscle-first strategy is operational with five metadata-validated perturbation signatures. OSD-295 unloading and aging are primary same-tissue references; radiation, hypoxia, and oxidative stress are explicitly secondary because their tissues or cell model differ from OSD-104 soleus.",
        "",
        "## Validated reference signatures",
        "",
        "- Adult hindlimb unloading: 4 unloaded versus 9 normally loaded adult mouse soleus samples.",
        "- Aging: 9 aged versus 9 adult normally loaded mouse soleus samples.",
        "- Both signatures were fit from NASA RSEM counts using filterByExpr, TMM normalization, limma-voom, and robust empirical-Bayes moderation.",
        "- Radiation: OSD-237, 6 normally loaded irradiated versus 6 normally loaded non-irradiated mouse skin samples; the clean within-loading contrast avoids unloading confounding.",
        "- Hypoxia: GSE226074, 4 hypoxic versus 4 weight-matched control mouse gastrocnemius samples.",
        "- Oxidative stress: GSE198653, 3 hydrogen-peroxide versus 3 vehicle C2C12 samples; ginsenoside-treated arms were excluded.",
        "- OSD-935 was excluded because its radiation, unloading, and corticosterone exposures are completely confounded. OSD-337 was excluded because it is miRNA-seq rather than gene-level mRNA RNA-seq.",
        "",
        "## Gene-level comparison with OSD-104",
        "",
    ]
    for _, row in flight.iterrows():
        lines.append(
            f"- {row['reference_label']}: cosine = {row['cosine_similarity']:.3f}, Pearson r = {row['pearson_correlation']:.3f}, "
            f"Spearman r = {row['spearman_correlation']:.3f}, same direction = {row['same_direction_fraction']:.1%} across {int(row['shared_genes']):,} genes."
        )
    lines.extend(["", "## Joint model", ""])
    for _, row in coefficients.loc[coefficients["component"].ne("intercept")].iterrows():
        lines.append(f"- {REFERENCE_LABELS.get(row['component'], row['component'])}: coefficient = {row['coefficient']:.4f} "
                     f"(gene-bootstrap 95% interval {row['bootstrap_ci_low']:.4f} to {row['bootstrap_ci_high']:.4f}) per one-SD reference effect.")
    lines.append(f"- Weighted R² = {coefficients['weighted_model_r2'].iloc[0]:.4f} across {int(coefficients['n_genes'].iloc[0]):,} genes.")
    lines.extend(["", "## Pathway-level comparison", ""])
    for _, row in pathway_summary.loc[pathway_summary["target"].eq("osd104_flight")].iterrows():
        lines.append(f"- {row['library']} / {REFERENCE_LABELS.get(row['reference_id'], row['reference_id'])}: NES correlation = {row['nes_correlation']:.3f}.")
    lines.extend([
        "", "## Residual biology", "",
    ])
    residual = similarity.loc[similarity["target"].eq("aim1_residual")].sort_values("cosine_similarity", ascending=False)
    for _, row in residual.iterrows():
        lines.append(f"- {row['reference_label']}: residual cosine = {row['cosine_similarity']:.3f}.")
    lines.extend(["", "## Pathway shortlist", ""])
    for target, description, limit in (("osd104_flight", "Flight", 8), ("osd104_aim1_residual", "Aim 1 residual (suggestive FDR <= 0.25)", 5)):
        lines.append(f"- **{description}:**")
        for _, row in pathway_hits.loc[pathway_hits["target"].eq(target)].head(limit).iterrows():
            lines.append(f"  - {row['pathway']}: NES {row['target_NES']:.2f}, FDR {row['target_FDR']:.3g}, "
                         f"supported in the same direction by {int(row['supporting_reference_count'])} reference(s).")
    lines.extend(["", "## Candidate biomarker shortlist", ""])
    for _, row in gene_hits.head(15).iterrows():
        lines.append(f"- {row['SYMBOL']}: flight log2FC {row['flight_logFC']:.2f}, FDR {row['flight_FDR']:.3g}; "
                     f"supported by {int(row['supporting_reference_count'])} reference(s) ({row['supporting_references']}); "
                     f"leading-edge member of {int(row['significant_flight_pathway_count'])} significant flight pathway(s).")
    lines.extend([
        "", "## Complete candidate screen", "",
        f"- {len(biomarkers):,} reference-gene rows currently meet the provisional same-direction flight/reference criteria.",
        "- The final shortlist collapses repeated genes, prioritizes multi-reference support, and excludes the keratin/epithelial caution set. It is a discovery shortlist, not a clinically validated biomarker panel.",
        "", "## Sensitivity and stability", "",
    ])
    canonical = sensitivity.loc[(sensitivity["sensitivity"] == "canonical") & (sensitivity["target"] == "flight")].set_index("reference_id")
    for test in ("exclude_keratin_epithelial_gene_sets", "exclude_osd104_flight_rep1"):
        tested = sensitivity.loc[(sensitivity["sensitivity"] == test) & (sensitivity["target"] == "flight")].set_index("reference_id")
        deltas = tested["cosine_similarity"] - canonical["cosine_similarity"]
        lines.append(f"- {test}: maximum absolute change in reference cosine similarity = {deltas.abs().max():.3f}; "
                     f"top positive reference = {REFERENCE_LABELS[tested['cosine_similarity'].idxmax()] }.")
    radiation = sensitivity.loc[(sensitivity["reference_id"] == "osd237_radiation") &
                                (sensitivity["target"] == "flight")].set_index("sensitivity")["cosine_similarity"]
    lines.append(f"- Radiation is outlier-sensitive: its cosine changes from {radiation['canonical']:.3f} canonically to "
                 f"{radiation['exclude_osd104_flight_rep1']:.3f} after excluding {OSD104_OUTLIER}; therefore its gene-level direction is not robust.")
    most_influential = leaveout.loc[leaveout["omitted_reference"].ne("none")].sort_values("delta_r2_from_full").iloc[0]
    lines.append(f"- Leave-one-reference-out: omitting {REFERENCE_LABELS[most_influential['omitted_reference']]} changed weighted R² by "
                 f"{most_influential['delta_r2_from_full']:.3f}, the largest reduction.")
    lines.extend([
        "", "## Interpretation boundary", "",
        "These comparisons measure transcriptomic resemblance, not causal contribution. Cross-tissue and in-vitro signatures are secondary context, and a near-zero joint coefficient does not prove that a stressor is absent in flight.",
        "The reported gene-bootstrap intervals are gene-resampling stability intervals. Because genes are correlated and the panel contains only one study per secondary stressor, they do not represent animal-level or study-to-study biological uncertainty and should not be read as conventional confidence intervals.",
    ])
    (DOCS / "AIM2_CONTEXTUALIZATION_ANALYSIS.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def update_readme_findings(similarity: pd.DataFrame, coefficients: pd.DataFrame,
                           pathway_hits: pd.DataFrame, gene_hits: pd.DataFrame,
                           sensitivity: pd.DataFrame) -> None:
    flight = similarity.loc[similarity["target"].eq("flight")].sort_values("cosine_similarity", ascending=False)
    top = flight.iloc[0]
    reactome = pathway_hits.loc[(pathway_hits["target"] == "osd104_flight") &
                                (pathway_hits["library"] == "Reactome_2022")].head(5)
    genes = ", ".join(gene_hits.head(10)["SYMBOL"])
    section = [
        "<!-- AIM2_FINDINGS_START -->", "## Findings and conclusions", "",
        "Aim 1 separates radiation-, microgravity-, and interaction-like effects; Aim 2 asks how the real OSD-104 soleus flight response relates to replicated terrestrial stress models.", "",
        f"- **Mechanical unloading is the clearest gene-level terrestrial analogue.** {top['reference_label']} has cosine similarity {top['cosine_similarity']:.3f} with flight, with {top['same_direction_fraction']:.1%} of shared genes changing in the same direction.",
        "- **Radiation is more evident at pathway than single-gene level.** The OSD-237 skin contrast is a secondary cross-tissue reference: weak gene-level agreement does not exclude convergence of coordinated Reactome programs.",
        f"- **The five-reference joint model explains {coefficients['weighted_model_r2'].iloc[0]:.1%} of weighted flight-effect variation.** Most flight-associated transcription therefore remains unaccounted for by these terrestrial signatures.",
        "- **Aging and acute peroxide stress are not global substitutes for spaceflight muscle.** Their overall gene vectors are negatively related to flight, although individual pathways or genes can still overlap.",
        "- **The Aim 1 residual retains terrestrial resemblance but remains incompletely explained.** This supports interpreting the residual as a mixture of unmodeled flight biology, tissue/context differences, and noise—not as a single new causal component.",
        "- **Sensitivity checks do not overturn the ranking.** Removing keratin/epithelial gene sets and excluding the unusual OSD-104 flight replicate are reported explicitly in the Aim 2 analysis.",
        "- **Radiation gene-level direction is not robust to the OSD-104 outlier.** Its cosine changes sign when the unusual flight replicate is excluded, so radiation conclusions rely more appropriately on pathway-level and cross-system evidence.",
        f"- **Leading discovery biomarker candidates:** {genes}. These are prioritized transcriptomic candidates, not clinically validated biomarkers.",
        "", "Representative high-priority Reactome pathways:", "",
    ]
    for _, row in reactome.iterrows():
        section.append(f"- {row['pathway']} (flight NES {row['target_NES']:.2f}, FDR {row['target_FDR']:.3g}; {int(row['supporting_reference_count'])} supporting reference signatures).")
    section.extend(["", "Overall conclusion: the real-flight soleus response is most consistently aligned with mechanical unloading, while radiation and hypoxia contribute more limited pathway-level context. The majority of the response is not reconstructed by the five terrestrial models, so the data support a multifactorial and partly flight-specific response rather than a single-stressor explanation.", "<!-- AIM2_FINDINGS_END -->"])
    path = ROOT / "README.md"
    text = path.read_text(encoding="utf-8")
    marker_start, marker_end = "<!-- AIM2_FINDINGS_START -->", "<!-- AIM2_FINDINGS_END -->"
    block = "\n".join(section)
    if marker_start in text:
        text = text[:text.index(marker_start)] + block + text[text.index(marker_end) + len(marker_end):]
    else:
        insert_at = text.index("\n## Setup")
        text = text[:insert_at] + "\n\n" + block + "\n" + text[insert_at:]
    path.write_text(text, encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--skip-osd295-model", action="store_true")
    parser.add_argument("--reuse-gsea", action="store_true")
    parser.add_argument("--skip-geo-models", action="store_true")
    args = parser.parse_args()
    RESULTS.mkdir(parents=True, exist_ok=True)
    if not args.skip_osd295_model:
        run_osd295_model()
    if not args.skip_geo_models:
        run_geo_models()
    prepare_and_run_local_sensitivity_models()
    signatures = load_all_signatures()
    similarity, merged = build_comparisons(signatures)
    flight_coefficients, flight_model = weighted_joint_model(signatures, "Log2fc_(Space Flight)v(Ground Control)")
    residual_coefficients, residual_model = weighted_joint_model(signatures, "residual")
    gsea_path = RESULTS / "all_preranked_gsea_results.csv"
    gsea = pd.read_csv(gsea_path) if args.reuse_gsea and gsea_path.exists() else run_gsea(signatures)
    gsea.to_csv(gsea_path, index=False)
    pathways = compare_pathways(gsea)
    biomarkers = provisional_biomarkers(merged)
    pathway_hits = pathway_shortlist(gsea)
    gene_hits = biomarker_shortlist(biomarkers, gsea)
    sensitivity = sensitivity_analysis(signatures)
    leaveout = pd.concat([
        leave_one_reference_out(signatures, "Log2fc_(Space Flight)v(Ground Control)"),
        leave_one_reference_out(signatures, "residual"),
    ], ignore_index=True)

    similarity.to_csv(RESULTS / "terrestrial_signature_similarity.csv", index=False)
    pd.concat([flight_coefficients, residual_coefficients], ignore_index=True).to_csv(RESULTS / "joint_regression_coefficients.csv", index=False)
    flight_model.to_csv(RESULTS / "flight_joint_regression_gene_components.csv", index=False)
    residual_model.to_csv(RESULTS / "aim1_residual_joint_regression_gene_components.csv", index=False)
    pathways.to_csv(RESULTS / "terrestrial_pathway_comparison.csv", index=False)
    biomarkers.to_csv(RESULTS / "provisional_biomarker_candidates.csv", index=False)
    pathway_hits.to_csv(RESULTS / "priority_pathway_shortlist.csv", index=False)
    gene_hits.to_csv(RESULTS / "candidate_biomarker_shortlist.csv", index=False)
    sensitivity.to_csv(RESULTS / "sensitivity_analysis.csv", index=False)
    leaveout.to_csv(RESULTS / "leave_one_reference_out.csv", index=False)
    make_figures(similarity, flight_coefficients, pathways)
    write_report(similarity, flight_coefficients, pathways, biomarkers, pathway_hits, gene_hits, sensitivity, leaveout)
    update_readme_findings(similarity, flight_coefficients, pathway_hits, gene_hits, sensitivity)
    summary = {
        "status": "recommended_reference_panel_complete_descriptive_context",
        "validated_references": list(REFERENCE_LABELS),
        "flight_joint_weighted_r2": float(flight_coefficients["weighted_model_r2"].iloc[0]),
        "gsea_permutations": GSEA_PERMUTATIONS,
        "gene_bootstrap_iterations": BOOTSTRAP_ITERATIONS,
        "seed": SEED,
    }
    (RESULTS / "aim2_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Aim 2 analysis complete: {DOCS / 'AIM2_CONTEXTUALIZATION_ANALYSIS.md'}")


if __name__ == "__main__":
    main()
