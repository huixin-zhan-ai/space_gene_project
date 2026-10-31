#!/usr/bin/env python3
"""Prepare and audit BulkFormer-aligned inputs for the three Aim 3 datasets."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from analyze_aim1 import build_osd545_effects


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
MODEL_DIR = DATA / "aim3" / "bulkformer-latest"
PREPARED = DATA / "aim3" / "prepared"
RESULTS = ROOT / "results" / "aim3"
ORTHOLOGS = DATA / "references" / "aim1" / "ensembl_human_mouse_orthologs.tsv"


def one_to_one_orthologs(vocab: set[str]) -> pd.DataFrame:
    table = pd.read_csv(ORTHOLOGS, sep="\t")
    table = table.loc[
        table["Mouse homology type"].eq("ortholog_one2one")
        & table["Mouse orthology confidence [0 low, 1 high]"].eq(1)
        & table["Gene stable ID"].isin(vocab)
        & table["Mouse gene stable ID"].notna()
    ].copy()
    table["Gene stable ID"] = table["Gene stable ID"].str.split(".").str[0]
    table["Mouse gene stable ID"] = table["Mouse gene stable ID"].str.split(".").str[0]
    return table.drop_duplicates("Gene stable ID", keep=False).drop_duplicates("Mouse gene stable ID", keep=False)


def load_mouse_counts(accession: str, filename: str, sample_filename: str,
                      orthologs: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    directory = DATA / accession / "processed"
    counts = pd.read_csv(directory / filename).rename(columns=lambda x: "mouse_ensembl" if x.startswith("Unnamed") else x)
    counts["mouse_ensembl"] = counts["mouse_ensembl"].astype(str).str.split(".").str[0]
    mapped = counts.merge(
        orthologs[["Mouse gene stable ID", "Gene stable ID"]],
        left_on="mouse_ensembl", right_on="Mouse gene stable ID", how="inner",
    ).drop(columns=["mouse_ensembl", "Mouse gene stable ID"]).rename(columns={"Gene stable ID": "human_ensembl"})
    sample_columns = [column for column in mapped if column != "human_ensembl"]
    matrix = mapped.groupby("human_ensembl", as_index=True)[sample_columns].sum().T
    matrix.index.name = "sample"
    metadata = pd.read_csv(directory / sample_filename).rename(columns=lambda x: "sample" if x.startswith("Unnamed") else x)
    metadata = metadata.set_index("sample").loc[matrix.index].reset_index()
    return matrix, metadata


def prepare_osd545(vocab: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    probes, _, _, _ = build_osd545_effects()
    sample_columns = [column for column in probes if column.startswith("GSM")]
    rows = probes.loc[probes["human_gene_symbol"].fillna("").ne(""), ["human_gene_symbol", *sample_columns]].copy()
    rows["human_gene_symbol"] = rows["human_gene_symbol"].str.split(";")
    rows = rows.explode("human_gene_symbol")
    unique_symbols = vocab.loc[~vocab["gene_symbol"].duplicated(keep=False), ["canonical_ensg", "gene_symbol"]]
    rows = rows.merge(unique_symbols, left_on="human_gene_symbol", right_on="gene_symbol", how="inner")
    matrix = rows.groupby("canonical_ensg", as_index=True)[sample_columns].median().T
    matrix.index.name = "sample"
    conditions = {
        "GSM4062068": (0, 0, "control"), "GSM4062069": (1, 0, "radiation"),
        "GSM4062070": (0, 1, "microgravity"), "GSM4062071": (1, 1, "combined"),
    }
    metadata = pd.DataFrame([
        {"sample": sample, "radiation": radiation, "microgravity": microgravity, "condition": condition}
        for sample, (radiation, microgravity, condition) in conditions.items()
    ])
    return matrix.loc[metadata["sample"]], metadata


def coverage_row(dataset: str, matrix: pd.DataFrame, vocab_size: int, modality: str,
                 mapping: str) -> dict[str, object]:
    observed = matrix.notna().sum(axis=1)
    return {
        "dataset": dataset, "samples": len(matrix), "model_vocabulary_genes": vocab_size,
        "available_genes_min": int(observed.min()), "available_genes_max": int(observed.max()),
        "coverage_fraction_min": float(observed.min() / vocab_size),
        "coverage_fraction_max": float(observed.max() / vocab_size),
        "meets_official_90pct_guidance": bool((observed / vocab_size >= 0.9).all()),
        "source_modality": modality, "mapping": mapping,
    }


def main() -> None:
    vocab_path = MODEL_DIR / "gene_vocab.csv"
    if not vocab_path.exists():
        raise FileNotFoundError(f"Download the official gene vocabulary first: {vocab_path}")
    vocab = pd.read_csv(vocab_path)
    vocab_ids = set(vocab["canonical_ensg"])
    orthologs = one_to_one_orthologs(vocab_ids)
    PREPARED.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)

    datasets: dict[str, tuple[pd.DataFrame, pd.DataFrame, str, str]] = {}
    datasets["osd792"] = (*load_mouse_counts(
        "osd792", "GLDS-688_rna_seq_RSEM_Unnormalized_Counts_GLbulkRNAseq.csv",
        "GLDS-688_rna_seq_SampleTable_GLbulkRNAseq.csv", orthologs),
        "mouse bulk RNA-seq counts", "high-confidence one-to-one mouse-to-human Ensembl orthologs")
    datasets["osd104"] = (*load_mouse_counts(
        "osd104", "GLDS-104_rna_seq_RSEM_Unnormalized_Counts_GLbulkRNAseq.csv",
        "GLDS-104_rna_seq_SampleTable_GLbulkRNAseq.csv", orthologs),
        "mouse bulk RNA-seq counts", "high-confidence one-to-one mouse-to-human Ensembl orthologs")
    datasets["osd545"] = (*prepare_osd545(vocab), "human microarray log expression",
                          "unique human gene symbols mapped to BulkFormer Ensembl vocabulary")

    coverage = []
    for dataset, (matrix, metadata, modality, mapping) in datasets.items():
        matrix = matrix.reindex(columns=[gene for gene in vocab["canonical_ensg"] if gene in matrix.columns])
        matrix.to_csv(PREPARED / f"{dataset}_expression.csv")
        if dataset == "osd792":
            metadata["radiation"] = metadata["condition"].str.startswith("proton").astype(int)
            metadata["microgravity"] = metadata["condition"].str.contains("uG.by.3D.clinostat", regex=False).astype(int)
        elif dataset == "osd104":
            metadata["spaceflight"] = metadata["condition"].eq("Space.Flight").astype(int)
        metadata.to_csv(PREPARED / f"{dataset}_metadata.csv", index=False)
        coverage.append(coverage_row(dataset.upper(), matrix, len(vocab), modality, mapping))

    coverage_table = pd.DataFrame(coverage)
    coverage_table.to_csv(RESULTS / "bulkformer_input_coverage.csv", index=False)
    summary = {
        "model": "bulkformer-latest", "checkpoint": "v1plus-stage1-epoch17-update126055",
        "source_commit": "3a8407a7ab6b9b6c2f11929d5d53fb561123dc79",
        "vocabulary_genes": len(vocab), "ortholog_pairs_used": len(orthologs),
        "official_recommended_max_missing_fraction": 0.10,
        "datasets_meeting_guidance": coverage_table.loc[coverage_table["meets_official_90pct_guidance"], "dataset"].tolist(),
    }
    (RESULTS / "aim3_input_audit.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(coverage_table.to_string(index=False))


if __name__ == "__main__":
    main()
