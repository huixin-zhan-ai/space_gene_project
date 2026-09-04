#!/usr/bin/env python3
"""Freeze pathway and human-mouse ortholog resources used by Aim 1.

The script writes immutable local GMT files from Enrichr and a one-to-one
human-to-mouse ortholog table from Ensembl BioMart, plus a SHA-256 manifest.
Analysis scripts consume only these local copies and never silently refresh them.
"""

from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import gseapy as gp
import pandas as pd
import requests


ROOT = Path(__file__).resolve().parents[1]
REFERENCE_DIR = ROOT / "data" / "references" / "aim1"
LIBRARIES = ("Reactome_2022", "GO_Biological_Process_2023")
BIOMART_URL = "https://www.ensembl.org/biomart/martservice"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_gmt(library: str) -> Path:
    gene_sets = gp.get_library(name=library, organism="Mouse")
    path = REFERENCE_DIR / f"{library}.mouse.gmt"
    with path.open("w", encoding="utf-8") as handle:
        for term in sorted(gene_sets):
            genes = sorted({str(gene).strip().upper() for gene in gene_sets[term] if str(gene).strip()})
            handle.write("\t".join([term, "Enrichr Mouse", *genes]) + "\n")
    return path


def download_orthologs() -> Path:
    query = """<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE Query>
<Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" datasetConfigVersion="0.6">
  <Dataset name="hsapiens_gene_ensembl" interface="default">
    <Attribute name="ensembl_gene_id"/>
    <Attribute name="external_gene_name"/>
    <Attribute name="mmusculus_homolog_ensembl_gene"/>
    <Attribute name="mmusculus_homolog_associated_gene_name"/>
    <Attribute name="mmusculus_homolog_orthology_type"/>
    <Attribute name="mmusculus_homolog_orthology_confidence"/>
    <Attribute name="mmusculus_homolog_perc_id"/>
  </Dataset>
</Query>"""
    response = requests.get(BIOMART_URL, params={"query": query}, timeout=180)
    response.raise_for_status()
    path = REFERENCE_DIR / "ensembl_human_mouse_orthologs.tsv"
    path.write_bytes(response.content)

    table = pd.read_csv(path, sep="\t")
    if len(table) < 10_000 or table.shape[1] != 7:
        raise RuntimeError(f"Unexpected Ensembl ortholog response shape: {table.shape}")
    return path


def main() -> None:
    REFERENCE_DIR.mkdir(parents=True, exist_ok=True)
    paths = [write_gmt(library) for library in LIBRARIES]
    paths.append(download_orthologs())
    manifest = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "sources": {
            "pathways": "Enrichr mouse libraries retrieved through gseapy",
            "orthologs": BIOMART_URL,
        },
        "files": [
            {"filename": path.name, "bytes": path.stat().st_size, "sha256": sha256(path)} for path in paths
        ],
    }
    manifest_path = REFERENCE_DIR / "reference_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Aim 1 references frozen in {REFERENCE_DIR}")


if __name__ == "__main__":
    main()
