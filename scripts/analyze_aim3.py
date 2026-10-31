#!/usr/bin/env python3
"""Analyze Aim 3 factorial effects, transfer, and matched gene/embedding probes."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from scipy.stats import t as student_t
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests

from evaluate_aim3_probes import log_cpm


ROOT = Path(__file__).resolve().parents[1]
PREPARED = ROOT / "data" / "aim3" / "prepared"
RESULTS = ROOT / "results" / "aim3"
FIGURES = ROOT / "figures" / "aim3"
SEED = 42
COLORS = {"gene": "#4C78A8", "embedding": "#E45756", "ground": "#8E8E8E", "flight": "#54A24B"}


def read_embedding(dataset: str) -> pd.DataFrame:
    return pd.read_csv(RESULTS / f"{dataset}_bulkformer_embeddings.csv", index_col=0)


def factorial_effects(matrix: pd.DataFrame, metadata: pd.DataFrame) -> dict[str, np.ndarray]:
    indexed = metadata.set_index("sample").loc[matrix.index]
    groups = {
        (radiation, microgravity): matrix.loc[
            (indexed["radiation"].eq(radiation) & indexed["microgravity"].eq(microgravity)).to_numpy()
        ].mean(axis=0).to_numpy()
        for radiation in (0, 1) for microgravity in (0, 1)
    }
    control, radiation, microgravity, combined = groups[(0, 0)], groups[(1, 0)], groups[(0, 1)], groups[(1, 1)]
    return {
        "radiation": radiation - control,
        "microgravity": microgravity - control,
        "interaction": combined - radiation - microgravity + control,
    }


def embedding_factorial_statistics(matrix: pd.DataFrame, metadata: pd.DataFrame) -> pd.DataFrame:
    """Fit the same baseline-coded 2x2 factorial model used by Aim 1 to each embedding coordinate."""
    indexed = metadata.set_index("sample").loc[matrix.index]
    radiation = indexed["radiation"].to_numpy(dtype=float)
    microgravity = indexed["microgravity"].to_numpy(dtype=float)
    design = np.column_stack([np.ones(len(indexed)), radiation, microgravity, radiation * microgravity])
    values = matrix.to_numpy(dtype=float)
    inverse = np.linalg.inv(design.T @ design)
    coefficients = inverse @ design.T @ values
    residual = values - design @ coefficients
    degrees_freedom = len(indexed) - design.shape[1]
    variance = np.square(residual).sum(axis=0) / degrees_freedom
    rows = []
    for position, effect in enumerate(("radiation", "microgravity", "interaction"), start=1):
        standard_error = np.sqrt(inverse[position, position] * variance)
        statistic = np.divide(coefficients[position], standard_error,
                              out=np.zeros_like(standard_error), where=standard_error > 0)
        pvalue = 2 * student_t.sf(np.abs(statistic), degrees_freedom)
        fdr = multipletests(pvalue, method="fdr_bh")[1]
        rows.extend({
            "embedding_dimension": column, "effect": effect,
            "coefficient": coefficients[position, dimension],
            "standard_error": standard_error[dimension], "t_statistic": statistic[dimension],
            "pvalue": pvalue[dimension], "fdr": fdr[dimension],
            "residual_degrees_freedom": degrees_freedom,
        } for dimension, column in enumerate(matrix.columns))
    return pd.DataFrame(rows)


def cosine(left: np.ndarray, right: np.ndarray) -> float:
    denominator = np.linalg.norm(left) * np.linalg.norm(right)
    return float(np.dot(left, right) / denominator) if denominator else np.nan


def select_gene_features(x: np.ndarray, y: np.ndarray, k: int = 500) -> np.ndarray:
    group0, group1 = x[y == 0], x[y == 1]
    pooled = np.sqrt(group0.var(axis=0, ddof=1) + group1.var(axis=0, ddof=1))
    scores = np.divide(np.abs(group1.mean(axis=0) - group0.mean(axis=0)), pooled,
                       out=np.zeros_like(pooled), where=pooled > 0)
    return np.argpartition(scores, -k)[-k:]


def classifier() -> object:
    return make_pipeline(
        StandardScaler(),
        LogisticRegression(C=1.0, solver="liblinear", class_weight="balanced",
                           random_state=SEED, max_iter=5_000),
    )


def osd104_transfer() -> tuple[pd.DataFrame, pd.DataFrame]:
    metadata792 = pd.read_csv(PREPARED / "osd792_metadata.csv")
    metadata104 = pd.read_csv(PREPARED / "osd104_metadata.csv")
    gene792 = log_cpm(pd.read_csv(PREPARED / "osd792_expression.csv", index_col=0)).loc[metadata792["sample"]]
    gene104 = log_cpm(pd.read_csv(PREPARED / "osd104_expression.csv", index_col=0)).loc[metadata104["sample"]]
    emb792 = read_embedding("osd792").loc[metadata792["sample"]]
    emb104 = read_embedding("osd104").loc[metadata104["sample"]]
    predictions, metrics = [], []
    for space, train, test in (("gene", gene792, gene104), ("embedding", emb792, emb104)):
        for target in ("radiation", "microgravity"):
            y = metadata792[target].to_numpy(dtype=int)
            train_values, test_values = train.to_numpy(), test.to_numpy()
            selected_features = train.shape[1]
            if space == "gene":
                selected = select_gene_features(train_values, y)
                train_values, test_values = train_values[:, selected], test_values[:, selected]
                selected_features = len(selected)
            estimator = classifier().fit(train_values, y)
            score = estimator.decision_function(test_values)
            flight = metadata104["spaceflight"].to_numpy(dtype=int)
            for sample, truth, value in zip(metadata104["sample"], flight, score):
                predictions.append({"feature_space": space, "probe": target, "sample": sample,
                                    "spaceflight": truth, "decision_score": value})
            ground_scores, flight_scores = score[flight == 0], score[flight == 1]
            metrics.append({
                "feature_space": space, "probe": target, "train_dataset": "OSD-792",
                "test_dataset": "OSD-104", "selected_features": selected_features,
                "flight_auc": roc_auc_score(flight, score),
                "ground_mean_score": ground_scores.mean(), "flight_mean_score": flight_scores.mean(),
                "flight_minus_ground": flight_scores.mean() - ground_scores.mean(),
                "mannwhitney_pvalue_two_sided": mannwhitneyu(
                    flight_scores, ground_scores, alternative="two-sided").pvalue,
                "interpretation": "descriptive transfer; OSD-104 flight combines multiple spaceflight exposures",
            })
    return pd.DataFrame(predictions), pd.DataFrame(metrics)


def osd545_probe_transfer() -> pd.DataFrame:
    metadata792 = pd.read_csv(PREPARED / "osd792_metadata.csv")
    metadata545 = pd.read_csv(PREPARED / "osd545_metadata.csv")
    embedding792 = read_embedding("osd792").loc[metadata792["sample"]]
    embedding545 = read_embedding("osd545").loc[metadata545["sample"]]
    rows = []
    for target in ("radiation", "microgravity"):
        estimator = classifier().fit(embedding792.to_numpy(), metadata792[target].to_numpy(dtype=int))
        scores = estimator.decision_function(embedding545.to_numpy())
        for record, score in zip(metadata545.to_dict(orient="records"), scores):
            rows.append({"probe": target, **record, "decision_score": score,
                         "interpretation": "descriptive only: one microarray per factorial condition"})
    return pd.DataFrame(rows)


def osd545_probe_metrics(scores: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for probe, group in scores.groupby("probe", sort=False):
        truth = group[probe].to_numpy(dtype=int)
        rows.append({
            "feature_space": "embedding", "probe": probe, "train_dataset": "OSD-792",
            "test_dataset": "OSD-545", "n_samples": len(group),
            "descriptive_auc": roc_auc_score(truth, group["decision_score"]),
            "interpretation": "descriptive only: one microarray per factorial condition; no inferential claim",
        })
    return pd.DataFrame(rows)


def effect_similarity() -> tuple[pd.DataFrame, pd.DataFrame]:
    metadata792 = pd.read_csv(PREPARED / "osd792_metadata.csv")
    metadata545 = pd.read_csv(PREPARED / "osd545_metadata.csv")
    embedding792, embedding545, embedding104 = (read_embedding(name) for name in ("osd792", "osd545", "osd104"))
    effects792 = factorial_effects(embedding792, metadata792)
    effects545 = factorial_effects(embedding545, metadata545)
    metadata104 = pd.read_csv(PREPARED / "osd104_metadata.csv").set_index("sample").loc[embedding104.index]
    flight_effect = (
        embedding104.loc[metadata104["spaceflight"].eq(1).to_numpy()].mean(axis=0)
        - embedding104.loc[metadata104["spaceflight"].eq(0).to_numpy()].mean(axis=0)
    ).to_numpy()
    rows, vectors = [], []
    for effect in ("radiation", "microgravity", "interaction"):
        rows.extend([
            {"reference_effect": f"OSD-792 {effect}", "comparison_effect": f"OSD-545 {effect}",
             "cosine_similarity": cosine(effects792[effect], effects545[effect])},
            {"reference_effect": f"OSD-792 {effect}", "comparison_effect": "OSD-104 flight-ground",
             "cosine_similarity": cosine(effects792[effect], flight_effect)},
        ])
        vectors.extend([
            {"dataset": "OSD-792", "effect": effect, **{
                f"BF{position:03d}": value for position, value in enumerate(effects792[effect])}},
            {"dataset": "OSD-545", "effect": effect, **{
                f"BF{position:03d}": value for position, value in enumerate(effects545[effect])}},
        ])
    vectors.append({"dataset": "OSD-104", "effect": "flight_minus_ground", **{
        f"BF{position:03d}": value for position, value in enumerate(flight_effect)}})
    return pd.DataFrame(rows), pd.DataFrame(vectors)


def make_figure(transfer_predictions: pd.DataFrame, transfer_metrics: pd.DataFrame,
                similarities: pd.DataFrame) -> None:
    loo = pd.concat([pd.read_csv(RESULTS / f"{space}_space_loo_metrics.csv") for space in ("gene", "embedding")])
    loo = loo.loc[loo["metric"].eq("balanced_accuracy")]
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.6), constrained_layout=True)

    pivot = loo.pivot(index="target", columns="feature_space", values="observed").loc[["radiation", "microgravity"]]
    pivot.plot.bar(ax=axes[0], color=[COLORS[column] for column in pivot.columns], width=0.72)
    axes[0].set(title="A. OSD-792 held-out separation", ylabel="Balanced accuracy", xlabel="")
    axes[0].set_ylim(0, 1.08)
    axes[0].axhline(0.5, color="black", linestyle="--", linewidth=0.8)
    axes[0].tick_params(axis="x", rotation=0)
    axes[0].legend(title="Feature space", frameon=False)

    embed_transfer = transfer_predictions.loc[transfer_predictions["feature_space"].eq("embedding")]
    positions = {"radiation": 0, "microgravity": 1}
    rng = np.random.default_rng(SEED)
    for probe, group in embed_transfer.groupby("probe"):
        for flight, condition in ((0, "ground"), (1, "flight")):
            values = group.loc[group["spaceflight"].eq(flight), "decision_score"].to_numpy()
            x = positions[probe] + (-0.13 if flight == 0 else 0.13)
            axes[1].scatter(x + rng.normal(0, 0.025, len(values)), values, s=38,
                            color=COLORS[condition], alpha=0.85, label=condition if probe == "radiation" else None)
            axes[1].plot([x - 0.08, x + 0.08], [values.mean()] * 2, color="black", linewidth=2)
    axes[1].axhline(0, color="black", linestyle="--", linewidth=0.8)
    axes[1].set(title="B. OSD-792 probes applied to OSD-104", ylabel="Probe decision score",
                xticks=[0, 1], xticklabels=["Radiation", "Microgravity"])
    axes[1].legend(frameon=False)

    effects = ("radiation", "microgravity", "interaction")
    display = pd.DataFrame({
        "OSD-545 matched effect": [
            similarities.loc[
                similarities["reference_effect"].eq(f"OSD-792 {effect}")
                & similarities["comparison_effect"].eq(f"OSD-545 {effect}"),
                "cosine_similarity",
            ].iloc[0] for effect in effects
        ],
        "OSD-104 flight-ground": [
            similarities.loc[
                similarities["reference_effect"].eq(f"OSD-792 {effect}")
                & similarities["comparison_effect"].eq("OSD-104 flight-ground"),
                "cosine_similarity",
            ].iloc[0] for effect in effects
        ],
    }, index=[f"OSD-792 {effect}" for effect in effects])
    image = axes[2].imshow(display, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    axes[2].set(title="C. Embedding-effect direction", xticks=range(2), yticks=range(3),
                xticklabels=["545 matched", "104 flight"],
                yticklabels=["792 rad", "792 µg", "792 int"])
    axes[2].tick_params(axis="x", rotation=35)
    for row in range(3):
        for column in range(2):
            value = display.iloc[row, column]
            if np.isfinite(value):
                axes[2].text(column, row, f"{value:.2f}", ha="center", va="center",
                             color="white" if abs(value) > 0.55 else "black")
    fig.colorbar(image, ax=axes[2], label="Cosine similarity", fraction=0.046, pad=0.04)
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES / "aim3_bulkformer_feasibility.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIGURES / "aim3_bulkformer_feasibility.pdf", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    transfer_predictions, transfer_metrics = osd104_transfer()
    osd545_scores = osd545_probe_transfer()
    osd545_metrics = osd545_probe_metrics(osd545_scores)
    similarities, effect_vectors = effect_similarity()
    factorial_statistics = embedding_factorial_statistics(
        read_embedding("osd792"), pd.read_csv(PREPARED / "osd792_metadata.csv"))
    transfer_predictions.to_csv(RESULTS / "osd104_probe_transfer_scores.csv", index=False)
    transfer_metrics.to_csv(RESULTS / "osd104_probe_transfer_metrics.csv", index=False)
    osd545_scores.to_csv(RESULTS / "osd545_probe_transfer_scores.csv", index=False)
    osd545_metrics.to_csv(RESULTS / "osd545_probe_transfer_metrics.csv", index=False)
    similarities.to_csv(RESULTS / "embedding_effect_similarity.csv", index=False)
    effect_vectors.to_csv(RESULTS / "embedding_factorial_effect_vectors.csv", index=False)
    factorial_statistics.to_csv(RESULTS / "osd792_embedding_factorial_statistics.csv", index=False)
    make_figure(transfer_predictions, transfer_metrics, similarities)
    summary = {
        "primary_feasibility_result": "Frozen BulkFormer embeddings matched the gene-space OSD-792 LOO classification result.",
        "effect_similarity": similarities.to_dict(orient="records"),
        "osd104_transfer": transfer_metrics.to_dict(orient="records"),
        "osd545_transfer": osd545_metrics.to_dict(orient="records"),
        "osd792_factorial_fdr05_dimensions": factorial_statistics.loc[
            factorial_statistics["fdr"].lt(0.05)].groupby("effect").size().to_dict(),
        "limitations": [
            "All datasets are below the model authors' recommended 90% vocabulary coverage.",
            "Mouse RNA-seq required one-to-one human ortholog projection.",
            "OSD-545 is cross-modality microarray data with one sample per condition and is descriptive only.",
            "OSD-104 flight is not a pure microgravity intervention and transfer is descriptive.",
        ],
    }
    (RESULTS / "aim3_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(transfer_metrics.to_string(index=False))
    print("\nEmbedding-effect similarity:\n", similarities.to_string(index=False))


if __name__ == "__main__":
    main()
