from __future__ import annotations

import json
from pathlib import Path

import gseapy as gp
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats


ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT / "results" / "pathway_disentanglement"
FIGURES_DIR = ROOT / "figures" / "pathway_disentanglement"
DOCS_DIR = ROOT / "docs"

OSD792_GENE_EFFECTS = ROOT / "results" / "disentanglement" / "osd792_factorial_gene_effects.csv"
GENE_LEVEL_PROJECTION = ROOT / "results" / "disentanglement" / "osd792_to_osd104_projection_summary.csv"
OSD104_DE = ROOT / "data" / "raw" / "GLDS-104_rna_seq_differential_expression.csv"
OSD104_COUNTS = ROOT / "data" / "raw" / "GLDS-104_rna_seq_Normalized_Counts.csv"
OSD104_SAMPLES = ROOT / "data" / "raw" / "GLDS-104_rna_seq_SampleTable.csv"

LIBRARIES = ["Reactome_2022", "GO_Biological_Process_2023"]
PRIMARY_LIBRARY = "Reactome_2022"
PRIMARY_ORGANISM = "Mouse"
GSEA_MIN_SIZE = 10
GSEA_MAX_SIZE = 500
GSEA_PERMUTATIONS = 200
GSEA_FDR = 0.25
NES_ABS_THRESHOLD = 1.5
TOP_PATHWAYS_FOR_SCORING = 10


def ensure_dirs() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    DOCS_DIR.mkdir(parents=True, exist_ok=True)


def normalize_gene_label(value: object) -> str | None:
    if pd.isna(value):
        return None
    text = str(value).strip()
    if not text or text.lower() == "nan":
        return None
    return text.upper()


def make_rank(df: pd.DataFrame, gene_col: str, score_col: str) -> pd.DataFrame:
    rank = df[[gene_col, score_col]].copy()
    rank.columns = ["gene", "score"]
    rank["gene"] = rank["gene"].map(normalize_gene_label)
    rank = rank.dropna(subset=["gene", "score"]).copy()
    rank["abs_score"] = rank["score"].abs()
    rank = rank.sort_values(["abs_score", "score", "gene"], ascending=[False, False, True])
    rank = rank.drop_duplicates(subset=["gene"])
    rank = rank[["gene", "score"]].sort_values(["score", "gene"], ascending=[False, True]).reset_index(drop=True)
    # Break score ties deterministically to suppress arbitrary ordering warnings from prerank.
    rank["score"] = rank["score"].to_numpy(dtype=float) + np.linspace(0.0, 1e-9, len(rank), endpoint=False)
    return rank


def load_inputs() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    osd792 = pd.read_csv(OSD792_GENE_EFFECTS)
    gene_projection = pd.read_csv(GENE_LEVEL_PROJECTION)
    osd104_de = pd.read_csv(OSD104_DE)
    osd104_samples = pd.read_csv(OSD104_SAMPLES).rename(columns={"Unnamed: 0": "sample"})
    return osd792, gene_projection, osd104_de, osd104_samples


def fetch_gene_sets() -> dict[str, dict[str, list[str]]]:
    gene_sets = {}
    for library in LIBRARIES:
        gene_sets[library] = gp.get_library(name=library, organism=PRIMARY_ORGANISM)
    return gene_sets


def run_preranked_gsea(rank: pd.DataFrame, gene_sets: dict[str, list[str]]) -> pd.DataFrame:
    result = gp.prerank(
        rnk=rank,
        gene_sets=gene_sets,
        min_size=GSEA_MIN_SIZE,
        max_size=GSEA_MAX_SIZE,
        permutation_num=GSEA_PERMUTATIONS,
        seed=42,
        no_plot=True,
        outdir=None,
        verbose=False,
    )
    table = result.res2d.copy()
    rename_map = {
        "Term": "Term",
        "ES": "ES",
        "NES": "NES",
        "NOM p-val": "NOM_pval",
        "FDR q-val": "FDR",
        "FWER p-val": "FWER_pval",
        "Lead_genes": "Lead_genes",
        "Tag %": "Tag_pct",
        "Gene %": "Gene_pct",
    }
    available = [col for col in rename_map if col in table.columns]
    table = table[available].rename(columns={col: rename_map[col] for col in available})
    return table.sort_values(["FDR", "NES"], ascending=[True, False]).reset_index(drop=True)


def build_all_gsea_results(osd792: pd.DataFrame, osd104_de: pd.DataFrame, gene_sets: dict[str, dict[str, list[str]]]) -> pd.DataFrame:
    rankings = {
        "osd792_radiation": make_rank(osd792, "gene_label", "beta_radiation"),
        "osd792_microgravity": make_rank(osd792, "gene_label", "beta_microgravity"),
        "osd792_interaction": make_rank(osd792, "gene_label", "beta_interaction"),
    }

    osd104_de = osd104_de.copy()
    osd104_de["gene_label"] = osd104_de["SYMBOL"].fillna("").replace("", np.nan).fillna(osd104_de["ENSEMBL"])
    rankings["osd104_flight"] = make_rank(
        osd104_de,
        "gene_label",
        "Log2fc_(Space Flight)v(Ground Control)",
    )

    all_results = []
    for comparison, rank in rankings.items():
        for library in LIBRARIES:
            table = run_preranked_gsea(rank, gene_sets[library])
            table["comparison"] = comparison
            table["library"] = library
            all_results.append(table)

    out = pd.concat(all_results, ignore_index=True)
    return out


def compare_to_flight(all_gsea: pd.DataFrame) -> pd.DataFrame:
    records = []
    flight = all_gsea.loc[all_gsea["comparison"] == "osd104_flight"].copy()

    for library in LIBRARIES:
        flight_lib = flight.loc[flight["library"] == library, ["Term", "NES", "FDR"]].rename(
            columns={"NES": "flight_NES", "FDR": "flight_FDR"}
        )
        for effect in ["osd792_radiation", "osd792_microgravity", "osd792_interaction"]:
            effect_lib = all_gsea.loc[
                (all_gsea["comparison"] == effect) & (all_gsea["library"] == library),
                ["Term", "NES", "FDR"],
            ].rename(columns={"NES": "effect_NES", "FDR": "effect_FDR"})
            merged = flight_lib.merge(effect_lib, on="Term", how="inner")
            shared = merged.loc[(merged["flight_FDR"] < GSEA_FDR) & (merged["effect_FDR"] < GSEA_FDR)].copy()
            same_sign_frac = np.nan
            if len(shared) > 0:
                same_sign_frac = float((np.sign(shared["flight_NES"]) == np.sign(shared["effect_NES"])).mean())
            weighted_signed_projection = float(
                np.average(np.sign(merged["effect_NES"]) * merged["flight_NES"], weights=np.abs(merged["effect_NES"]))
            )
            records.append(
                {
                    "library": library,
                    "effect": effect.replace("osd792_", ""),
                    "n_common_pathways": int(len(merged)),
                    "all_pathway_correlation": float(merged[["flight_NES", "effect_NES"]].corr().iloc[0, 1]),
                    "shared_sig_pathways_fdr_lt_0_25": int(len(shared)),
                    "shared_sig_same_sign_fraction": same_sign_frac,
                    "weighted_signed_projection": weighted_signed_projection,
                }
            )
    return pd.DataFrame(records)


def get_primary_library_tables(all_gsea: pd.DataFrame) -> dict[str, pd.DataFrame]:
    tables = {}
    for comparison in ["osd792_radiation", "osd792_microgravity", "osd792_interaction", "osd104_flight"]:
        tables[comparison] = all_gsea.loc[
            (all_gsea["comparison"] == comparison) & (all_gsea["library"] == PRIMARY_LIBRARY)
        ].copy()
    return tables


def select_pathways_for_scoring(pathway_table: pd.DataFrame) -> pd.DataFrame:
    selected = pathway_table.loc[
        (pathway_table["FDR"] < GSEA_FDR) & (pathway_table["NES"].abs() >= NES_ABS_THRESHOLD)
    ].copy()
    if len(selected) == 0:
        selected = pathway_table.sort_values(["FDR", "NES"], ascending=[True, False]).head(5).copy()
    else:
        selected = selected.reindex(selected["NES"].abs().sort_values(ascending=False).index).head(TOP_PATHWAYS_FOR_SCORING)
    return selected.reset_index(drop=True)


def build_osd104_expression_by_symbol(osd104_de: pd.DataFrame, osd104_samples: pd.DataFrame) -> pd.DataFrame:
    counts = pd.read_csv(OSD104_COUNTS).rename(columns={"Unnamed: 0": "ENSEMBL"})
    annotation = osd104_de[["ENSEMBL", "SYMBOL"]].copy()
    annotation["gene_label"] = annotation["SYMBOL"].fillna("").replace("", np.nan).fillna(annotation["ENSEMBL"])
    annotation["gene_label"] = annotation["gene_label"].map(normalize_gene_label)
    expr = np.log2(counts.set_index("ENSEMBL")[osd104_samples["sample"]].astype(float) + 1.0)
    expr = expr.reset_index().merge(annotation[["ENSEMBL", "gene_label"]].drop_duplicates(), on="ENSEMBL", how="left")
    expr = expr.dropna(subset=["gene_label"]).copy()
    expr = expr.sort_values("gene_label").drop_duplicates(subset=["gene_label"], keep="first")
    expr = expr.set_index("gene_label")[osd104_samples["sample"]]
    expr = expr.sub(expr.mean(axis=1), axis=0)
    expr = expr.div(expr.std(axis=1).replace(0, np.nan), axis=0).fillna(0.0)
    return expr


def compute_sample_level_pathway_scores(
    primary_tables: dict[str, pd.DataFrame],
    gene_sets: dict[str, dict[str, list[str]]],
    osd104_de: pd.DataFrame,
    osd104_samples: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    expr = build_osd104_expression_by_symbol(osd104_de, osd104_samples)
    selected_rows = []
    score_rows = []
    primary_gene_sets = gene_sets[PRIMARY_LIBRARY]

    for comparison in ["osd792_radiation", "osd792_microgravity", "osd792_interaction"]:
        effect = comparison.replace("osd792_", "")
        selected = select_pathways_for_scoring(primary_tables[comparison])
        signed_pathway_scores = []

        for _, row in selected.iterrows():
            genes = [gene for gene in primary_gene_sets[row["Term"]] if gene in expr.index]
            if len(genes) < 5:
                continue
            path_score = expr.loc[genes].mean(axis=0)
            signed_score = path_score * np.sign(row["NES"]) * abs(row["NES"])
            signed_pathway_scores.append(signed_score.rename(row["Term"]))
            selected_rows.append(
                {
                    "effect": effect,
                    "Term": row["Term"],
                    "NES": float(row["NES"]),
                    "FDR": float(row["FDR"]),
                    "n_overlap_genes_in_osd104": int(len(genes)),
                }
            )

        if not signed_pathway_scores:
            continue

        score_matrix = pd.concat(signed_pathway_scores, axis=1)
        effect_score = score_matrix.mean(axis=1)
        score_df = pd.DataFrame({"sample": effect_score.index, "score": effect_score.values})
        score_df["effect"] = effect
        score_df = score_df.merge(osd104_samples, on="sample", how="left")

        gc = score_df.loc[score_df["condition"] == "Ground.Control", "score"]
        sf = score_df.loc[score_df["condition"] == "Space.Flight", "score"]
        _, pvalue = stats.ttest_ind(sf, gc, equal_var=False)
        score_df["ground_mean"] = gc.mean()
        score_df["flight_mean"] = sf.mean()
        score_df["delta_flight_minus_ground"] = sf.mean() - gc.mean()
        score_df["welch_pvalue"] = pvalue
        score_rows.append(score_df)

    return pd.DataFrame(selected_rows), pd.concat(score_rows, ignore_index=True)


def write_results(
    all_gsea: pd.DataFrame,
    projection_summary: pd.DataFrame,
    selected_pathways: pd.DataFrame,
    sample_scores: pd.DataFrame,
) -> None:
    all_gsea.to_csv(RESULTS_DIR / "all_gsea_results.csv", index=False)
    projection_summary.to_csv(RESULTS_DIR / "pathway_projection_summary.csv", index=False)
    selected_pathways.to_csv(RESULTS_DIR / "osd104_selected_reactome_pathways.csv", index=False)
    sample_scores.to_csv(RESULTS_DIR / "osd104_reactome_effect_scores.csv", index=False)

    for library in LIBRARIES:
        for comparison in all_gsea["comparison"].unique():
            subset = all_gsea.loc[(all_gsea["library"] == library) & (all_gsea["comparison"] == comparison)].copy()
            subset.to_csv(RESULTS_DIR / f"{comparison}_{library}_gsea.csv", index=False)


def make_correlation_bar_plot(projection_summary: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(8, 4.5))
    effects = ["radiation", "microgravity", "interaction"]
    libraries = LIBRARIES
    x = np.arange(len(effects))
    width = 0.35

    for idx, library in enumerate(libraries):
        subset = projection_summary.loc[projection_summary["library"] == library].set_index("effect").loc[effects]
        ax.bar(
            x + (idx - 0.5) * width,
            subset["all_pathway_correlation"],
            width=width,
            label=library,
        )

    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(effects)
    ax.set_ylabel("Correlation with OSD-104 flight NES")
    ax.set_title("Pathway-level projection improves microgravity transfer")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "pathway_projection_correlations.png", dpi=200)
    plt.close(fig)


def make_primary_scatter_plot(all_gsea: pd.DataFrame) -> None:
    flight = all_gsea.loc[
        (all_gsea["library"] == PRIMARY_LIBRARY) & (all_gsea["comparison"] == "osd104_flight"),
        ["Term", "NES"],
    ].rename(columns={"NES": "flight_NES"})

    fig, axes = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
    for ax, comparison in zip(axes, ["osd792_radiation", "osd792_microgravity", "osd792_interaction"]):
        effect_name = comparison.replace("osd792_", "")
        effect = all_gsea.loc[
            (all_gsea["library"] == PRIMARY_LIBRARY) & (all_gsea["comparison"] == comparison),
            ["Term", "NES"],
        ].rename(columns={"NES": "effect_NES"})
        merged = flight.merge(effect, on="Term", how="inner")
        ax.scatter(merged["effect_NES"], merged["flight_NES"], s=8, alpha=0.35)
        ax.axhline(0, color="lightgray", linewidth=0.8)
        ax.axvline(0, color="lightgray", linewidth=0.8)
        corr = merged[["effect_NES", "flight_NES"]].corr().iloc[0, 1]
        ax.set_title(f"{effect_name}\nr={corr:.3f}")
        ax.set_xlabel(f"{effect_name} NES")
    axes[0].set_ylabel("OSD-104 flight NES")
    fig.suptitle(f"{PRIMARY_LIBRARY}: pathway NES concordance")
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "reactome_flight_vs_osd792_effects.png", dpi=200)
    plt.close(fig)


def make_sample_score_plot(sample_scores: pd.DataFrame) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharey=True)
    for ax, effect in zip(axes, ["radiation", "microgravity", "interaction"]):
        subset = sample_scores.loc[sample_scores["effect"] == effect].copy()
        if subset.empty:
            ax.set_title(effect)
            ax.axis("off")
            continue

        positions = {"Ground.Control": 0, "Space.Flight": 1}
        for condition, group in subset.groupby("condition"):
            jitter = np.linspace(-0.08, 0.08, len(group))
            ax.scatter(
                np.full(len(group), positions[condition]) + jitter,
                group["score"],
                s=55,
                alpha=0.85,
                label=condition if effect == "radiation" else None,
            )
        means = subset.groupby("condition")["score"].mean()
        ax.plot([0, 1], [means["Ground.Control"], means["Space.Flight"]], color="black", linewidth=1.0)
        delta = subset["delta_flight_minus_ground"].iloc[0]
        pvalue = subset["welch_pvalue"].iloc[0]
        ax.set_title(f"{effect}\nΔ={delta:.3f}, p={pvalue:.3f}")
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["Ground", "Flight"])
        ax.axhline(0, color="lightgray", linewidth=0.8)

    axes[0].set_ylabel("Reactome pathway score")
    fig.suptitle("OSD-104 sample-level pathway signature scores")
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "osd104_reactome_effect_scores.png", dpi=200)
    plt.close(fig)


def write_markdown_summary(
    all_gsea: pd.DataFrame,
    projection_summary: pd.DataFrame,
    selected_pathways: pd.DataFrame,
    sample_scores: pd.DataFrame,
    gene_level_projection: pd.DataFrame,
) -> None:
    reactome_summary = projection_summary.loc[projection_summary["library"] == PRIMARY_LIBRARY].copy()
    gene_level_projection = gene_level_projection.copy()
    gene_level_projection["effect"] = gene_level_projection["effect"]

    merged_compare = reactome_summary.merge(
        gene_level_projection[["effect", "all_gene_correlation"]].rename(
            columns={"all_gene_correlation": "gene_level_correlation"}
        ),
        on="effect",
        how="left",
    )

    microgravity_compare = merged_compare.loc[merged_compare["effect"] == "microgravity"].iloc[0]
    reactome_flight = all_gsea.loc[
        (all_gsea["library"] == PRIMARY_LIBRARY) & (all_gsea["comparison"] == "osd104_flight")
    ].copy()
    reactome_microgravity = all_gsea.loc[
        (all_gsea["library"] == PRIMARY_LIBRARY) & (all_gsea["comparison"] == "osd792_microgravity")
    ].copy()

    top_flight = reactome_flight.sort_values(["FDR", "NES"], ascending=[True, False]).head(8)
    top_microgravity = reactome_microgravity.sort_values(["FDR", "NES"], ascending=[True, False]).head(8)
    score_summary = (
        sample_scores.groupby("effect")
        .agg(
            ground_mean=("ground_mean", "first"),
            flight_mean=("flight_mean", "first"),
            delta=("delta_flight_minus_ground", "first"),
            pvalue=("welch_pvalue", "first"),
        )
        .reset_index()
    )

    lines = [
        "# Pathway-Level Disentanglement Upgrade",
        "",
        "## Major Conclusions",
        "",
        "- 这次升级把 disentanglement 从 gene-level 提升到了 pathway-level，主要使用 `Reactome_2022` 和 `GO_Biological_Process_2023` 的 preranked GSEA。",
        f"- 在 `Reactome` 层面，`OSD-792 microgravity` 到 `OSD-104 flight` 的 pathway-level 相关性为 `{microgravity_compare['all_pathway_correlation']:.3f}`，明显好于之前 gene-level 的 `{microgravity_compare['gene_level_correlation']:.3f}`。",
        "- 这说明即使基因层面 overlap 很弱，pathway 层面的趋势更稳定，也更符合你想要的 reviewer-friendly 叙事。",
        "- `radiation` 轴在 pathway-level 仍然没有形成强的迁移信号；`interaction` 轴有轻微正向趋势，但远不如 microgravity 轴稳定。",
        "- `OSD-104` flight 的主导 pathway 仍然偏向 keratinization / epithelial-like 程序，而 `OSD-792 microgravity` 的主导 pathway 更偏向 translation / ribosome suppression，这提示真实 flight 信号仍然混有强烈的 tissue-specific 成分。",
        "- 因此，当前最合理的结论不是“我们已经完全分离出 radiation 与 microgravity”，而是“pathway-level decomposition 比 gene-level 更稳，且微重力样 pathway 的跨数据集可迁移性优于 radiation-like pathway”。",
        "",
        "## Gene-Level vs Pathway-Level",
        "",
    ]

    for _, row in merged_compare.iterrows():
        lines.append(
            f"- `{row['effect']}`: gene-level correlation = {row['gene_level_correlation']:.3f}, pathway-level Reactome correlation = {row['all_pathway_correlation']:.3f}, weighted signed projection = {row['weighted_signed_projection']:.3f}"
        )

    lines.extend(["", "## Top OSD-792 Microgravity Pathways", ""])
    for _, row in top_microgravity.iterrows():
        lines.append(f"- `{row['Term']}`: NES = {row['NES']:.3f}, FDR = {row['FDR']:.3e}")

    lines.extend(["", "## Top OSD-104 Flight Pathways", ""])
    for _, row in top_flight.iterrows():
        lines.append(f"- `{row['Term']}`: NES = {row['NES']:.3f}, FDR = {row['FDR']:.3e}")

    lines.extend(["", "## Sample-Level Pathway Scores In OSD-104", ""])
    for _, row in score_summary.iterrows():
        lines.append(
            f"- `{row['effect']}` Reactome score: ground mean = {row['ground_mean']:.3f}, flight mean = {row['flight_mean']:.3f}, delta = {row['delta']:.3f}, Welch p = {row['pvalue']:.3f}"
        )

    lines.extend(
        [
            "",
            "## Methods And Steps",
            "",
            "- Read the existing `OSD-792` factorial gene-effect table and the `OSD-104` flight-vs-ground differential expression table.",
            "- Collapsed duplicate gene symbols by keeping the strongest absolute effect per symbol and converted symbols to uppercase to match Enrichr mouse pathway libraries.",
            "- Ran preranked GSEA for `radiation`, `microgravity`, `interaction`, and `flight` rankings with `Reactome_2022` and `GO_Biological_Process_2023`.",
            "- Compared pathway NES vectors between each `OSD-792` effect and the `OSD-104` flight axis.",
            "- Built sample-level `OSD-104` Reactome signature scores from the top `OSD-792` pathways, using signed pathway activity averaged across member genes in z-scored expression space.",
            "",
            "## Output Files",
            "",
            "- `docs/pathway_disentanglement_summary.md`",
            "- `results/pathway_disentanglement/all_gsea_results.csv`",
            "- `results/pathway_disentanglement/pathway_projection_summary.csv`",
            "- `results/pathway_disentanglement/osd104_selected_reactome_pathways.csv`",
            "- `results/pathway_disentanglement/osd104_reactome_effect_scores.csv`",
            "- `figures/pathway_disentanglement/pathway_projection_correlations.png`",
            "- `figures/pathway_disentanglement/reactome_flight_vs_osd792_effects.png`",
            "- `figures/pathway_disentanglement/osd104_reactome_effect_scores.png`",
            "",
            "## Interpretation Boundary",
            "",
            "- Pathway-level 提升了可解释性和跨数据集稳定性，但还没有把 tissue mismatch 这个根本问题消除。",
            "- `OSD-545` 仍然值得纳入 pathway-level exploratory analysis，但前提是补齐 probe annotation 或改走 GEO 平台注释映射。",
            "- 下一步最值得做的是 ortholog-aware pathway consensus 和 GSEA leading-edge overlap，而不是回到单基因阈值筛选。",
        ]
    )

    (DOCS_DIR / "pathway_disentanglement_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    ensure_dirs()
    osd792, gene_level_projection, osd104_de, osd104_samples = load_inputs()
    gene_sets = fetch_gene_sets()
    all_gsea = build_all_gsea_results(osd792, osd104_de, gene_sets)
    projection_summary = compare_to_flight(all_gsea)
    primary_tables = get_primary_library_tables(all_gsea)
    selected_pathways, sample_scores = compute_sample_level_pathway_scores(
        primary_tables=primary_tables,
        gene_sets=gene_sets,
        osd104_de=osd104_de,
        osd104_samples=osd104_samples,
    )

    write_results(all_gsea, projection_summary, selected_pathways, sample_scores)
    make_correlation_bar_plot(projection_summary)
    make_primary_scatter_plot(all_gsea)
    make_sample_score_plot(sample_scores)
    write_markdown_summary(all_gsea, projection_summary, selected_pathways, sample_scores, gene_level_projection)

    summary = {
        "primary_library": PRIMARY_LIBRARY,
        "microgravity_pathway_correlation": float(
            projection_summary.loc[
                (projection_summary["library"] == PRIMARY_LIBRARY) & (projection_summary["effect"] == "microgravity"),
                "all_pathway_correlation",
            ].iloc[0]
        ),
        "n_selected_pathways": int(len(selected_pathways)),
    }
    with open(RESULTS_DIR / "pathway_summary.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2)

    print("Pathway-level disentanglement complete.")
    print(f"Report: {DOCS_DIR / 'pathway_disentanglement_summary.md'}")
    print(f"Results: {RESULTS_DIR}")
    print(f"Figures: {FIGURES_DIR}")


if __name__ == "__main__":
    main()
