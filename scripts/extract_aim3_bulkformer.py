#!/usr/bin/env python3
"""Extract frozen BulkFormer sample embeddings for the three Aim 3 datasets."""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import psutil
import torch


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "tools" / "bulkformer-latest"
MODEL_DIR = ROOT / "data" / "aim3" / "bulkformer-latest"
PREPARED = ROOT / "data" / "aim3" / "prepared"
RESULTS = ROOT / "results" / "aim3"
COMMIT = "3a8407a7ab6b9b6c2f11929d5d53fb561123dc79"


def import_official_api():
    if not (SOURCE / "utils" / "latest" / "inference.py").is_file():
        raise FileNotFoundError(
            f"Clone https://github.com/KangBoming/bulkformer-latest at {COMMIT} into {SOURCE}")
    sys.path.insert(0, str(SOURCE))
    from utils.latest import extract_feature, load_latest_model, main_gene_selection, normalize_data
    return extract_feature, load_latest_model, main_gene_selection, normalize_data


def prepare_expression(dataset: str, frame: pd.DataFrame, vocab: pd.DataFrame,
                       normalize_data, main_gene_selection) -> tuple[pd.DataFrame, int]:
    if dataset in {"osd792", "osd104"}:
        expression = normalize_data(frame, vocab)
    else:
        # OSD-545 is quantile-normalized log microarray intensity, not RNA-seq.
        # Passing it directly is an explicitly descriptive cross-modality test.
        expression = frame
    aligned, missing, _ = main_gene_selection(expression, vocab["canonical_ensg"])
    return aligned, len(missing)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", choices=("osd792", "osd104", "osd545", "all"), default="all")
    parser.add_argument("--limit", type=int, help="Pilot on the first N samples; writes a pilot-named result")
    args = parser.parse_args()
    if args.limit is not None and args.limit < 1:
        parser.error("--limit must be positive")

    extract_feature, load_latest_model, main_gene_selection, normalize_data = import_official_api()
    started = time.perf_counter()
    model, vocab, manifest = load_latest_model(MODEL_DIR, device="cpu")
    load_seconds = time.perf_counter() - started
    datasets = ("osd792", "osd104", "osd545") if args.dataset == "all" else (args.dataset,)
    audit_rows = []
    RESULTS.mkdir(parents=True, exist_ok=True)

    for dataset in datasets:
        frame = pd.read_csv(PREPARED / f"{dataset}_expression.csv", index_col=0)
        if args.limit:
            frame = frame.iloc[:args.limit]
        aligned, globally_missing = prepare_expression(
            dataset, frame, vocab, normalize_data, main_gene_selection)
        inference_started = time.perf_counter()
        feature_rows = []
        for position, (sample, row) in enumerate(aligned.iterrows(), start=1):
            feature_rows.append(extract_feature(
                model, row.to_numpy()[None, :], output_feature_type="sample_level",
                aggregate_type="mean", batch_size=1, amp_dtype="fp32"))
            print(f"{dataset}: embedded {position}/{len(aligned)} ({sample})", flush=True)
        features = np.concatenate(feature_rows, axis=0)
        inference_seconds = time.perf_counter() - inference_started
        if features.shape != (len(frame), manifest["embedding_dimension"]):
            raise RuntimeError(f"Unexpected embedding shape for {dataset}: {features.shape}")
        if not np.isfinite(features).all():
            raise RuntimeError(f"Non-finite embedding values for {dataset}")
        columns = [f"BF{i:03d}" for i in range(features.shape[1])]
        output = pd.DataFrame(features, index=frame.index, columns=columns)
        output.index.name = "sample"
        suffix = f"_pilot{args.limit}" if args.limit else ""
        output.to_csv(RESULTS / f"{dataset}_bulkformer_embeddings{suffix}.csv")
        audit_rows.append({
            "dataset": dataset.upper(), "samples": len(frame), "embedding_dimensions": features.shape[1],
            "globally_missing_genes": globally_missing,
            "coverage_fraction": (len(vocab) - globally_missing) / len(vocab),
            "inference_seconds": inference_seconds,
            "seconds_per_sample": inference_seconds / len(frame),
            "device": "cpu", "precision": "fp32",
            "resident_memory_gib_after": psutil.Process().memory_info().rss / 1024 ** 3,
        })
        print(f"{dataset}: {len(frame)} samples in {inference_seconds:.1f}s", flush=True)

    suffix = f"_pilot{args.limit}" if args.limit else ""
    audit = {
        "model": manifest["release_name"], "checkpoint": manifest["checkpoint_id"],
        "source_commit": COMMIT, "load_seconds": load_seconds,
        "torch_version": torch.__version__, "torch_threads": torch.get_num_threads(),
        "runs": audit_rows,
        "interpretation_note": (
            "OSD-792 and OSD-104 are mouse RNA-seq projected through strict one-to-one orthologs; "
            "OSD-545 is a human microarray and is descriptive cross-modality support only."
        ),
    }
    (RESULTS / f"bulkformer_extraction_audit{suffix}.json").write_text(
        json.dumps(audit, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
