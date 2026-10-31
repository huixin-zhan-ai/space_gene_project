#!/usr/bin/env python3
"""Evaluate leakage-safe Aim 3 linear probes in gene or embedding space."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, balanced_accuracy_score, matthews_corrcoef, roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


ROOT = Path(__file__).resolve().parents[1]
PREPARED = ROOT / "data" / "aim3" / "prepared"
RESULTS = ROOT / "results" / "aim3"
SEED = 42


def log_cpm(counts: pd.DataFrame) -> pd.DataFrame:
    values = counts.to_numpy(dtype=float)
    library = values.sum(axis=1, keepdims=True)
    if (library <= 0).any():
        raise ValueError("Every sample requires a positive library size")
    return pd.DataFrame(np.log1p(values / library * 1e6), index=counts.index, columns=counts.columns)


def model() -> object:
    steps = [
        StandardScaler(),
        LogisticRegression(C=1.0, l1_ratio=0.0, solver="liblinear", class_weight="balanced",
                           random_state=SEED, max_iter=5_000),
    ]
    return make_pipeline(
        *steps,
    )


def loo_predictions(x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    probability = np.empty(len(y))
    prediction = np.empty(len(y), dtype=int)
    for held_out in range(len(y)):
        train = np.arange(len(y)) != held_out
        train_x = x[train]
        test_x = x[[held_out]]
        if x.shape[1] > 768:
            group0, group1 = train_x[y[train] == 0], train_x[y[train] == 1]
            pooled = np.sqrt(group0.var(axis=0, ddof=1) + group1.var(axis=0, ddof=1))
            score = np.divide(np.abs(group1.mean(axis=0) - group0.mean(axis=0)), pooled,
                              out=np.zeros_like(pooled), where=pooled > 0)
            selected = np.argpartition(score, -500)[-500:]
            train_x, test_x = train_x[:, selected], test_x[:, selected]
        estimator = model()
        estimator.fit(train_x, y[train])
        probability[held_out] = estimator.predict_proba(test_x)[0, 1]
        prediction[held_out] = int(probability[held_out] >= 0.5)
    return probability, prediction


def metrics(y: np.ndarray, probability: np.ndarray, prediction: np.ndarray) -> dict[str, float]:
    return {
        "accuracy": float(accuracy_score(y, prediction)),
        "balanced_accuracy": float(balanced_accuracy_score(y, prediction)),
        "roc_auc": float(roc_auc_score(y, probability)),
        "matthews_correlation": float(matthews_corrcoef(y, prediction)),
    }


def evaluate_space(x: pd.DataFrame, metadata: pd.DataFrame, space: str,
                   permutations: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    rng = np.random.default_rng(SEED)
    metric_rows = []
    prediction_rows = []
    for target in ("radiation", "microgravity"):
        y = metadata[target].to_numpy(dtype=int)
        probability, prediction = loo_predictions(x.to_numpy(dtype=float), y)
        observed = metrics(y, probability, prediction)
        null = {name: np.empty(permutations) for name in observed}
        for iteration in range(permutations):
            permuted = rng.permutation(y)
            null_probability, null_prediction = loo_predictions(x.to_numpy(dtype=float), permuted)
            values = metrics(permuted, null_probability, null_prediction)
            for name, value in values.items():
                null[name][iteration] = value
        for name, value in observed.items():
            metric_rows.append({
                "feature_space": space, "target": target, "metric": name, "observed": value,
                "permutation_pvalue": float((1 + np.sum(null[name] >= value)) / (permutations + 1)),
                "null_mean": float(null[name].mean()), "null_sd": float(null[name].std(ddof=1)),
                "n_samples": len(y), "n_features": x.shape[1], "outer_cv": "leave-one-out",
            })
        for sample, truth, pred, prob in zip(metadata["sample"], y, prediction, probability):
            prediction_rows.append({"feature_space": space, "target": target, "sample": sample,
                                    "truth": truth, "prediction": pred, "probability": prob})
    return pd.DataFrame(metric_rows), pd.DataFrame(prediction_rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--space", choices=("gene", "embedding"), default="gene")
    parser.add_argument("--embedding-file", type=Path)
    parser.add_argument("--permutations", type=int, default=1_000)
    args = parser.parse_args()
    metadata = pd.read_csv(PREPARED / "osd792_metadata.csv")
    if args.space == "gene":
        matrix = pd.read_csv(PREPARED / "osd792_expression.csv", index_col=0)
        matrix = log_cpm(matrix).loc[metadata["sample"]]
    else:
        if args.embedding_file is None:
            parser.error("--embedding-file is required for embedding space")
        matrix = pd.read_csv(args.embedding_file, index_col=0).loc[metadata["sample"]]
    if not np.isfinite(matrix.to_numpy(dtype=float)).all():
        raise ValueError("Feature matrix contains non-finite values")
    RESULTS.mkdir(parents=True, exist_ok=True)
    metric_table, predictions = evaluate_space(matrix, metadata, args.space, args.permutations)
    metric_table.to_csv(RESULTS / f"{args.space}_space_loo_metrics.csv", index=False)
    predictions.to_csv(RESULTS / f"{args.space}_space_loo_predictions.csv", index=False)
    configuration = {
        "feature_space": args.space, "seed": SEED, "permutations": args.permutations,
        "classifier": "L2 logistic regression, C=1, class_weight=balanced; gene space uses the training-fold top 500 standardized mean-difference features",
        "feature_processing_scope": "Feature selection and StandardScaler fit independently inside each outer LOO training fold",
        "gene_normalization": "natural log(1 + counts per million)" if args.space == "gene" else None,
    }
    (RESULTS / f"{args.space}_space_probe_config.json").write_text(
        json.dumps(configuration, indent=2) + "\n", encoding="utf-8")
    print(metric_table.to_string(index=False))


if __name__ == "__main__":
    main()
