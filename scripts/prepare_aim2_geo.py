#!/usr/bin/env python3
"""Build compact count matrices for the validated Aim 2 GEO contrasts.

The source archives and family SOFT records are official GEO downloads. Raw
archives remain ignored; the generated matrices are deterministic inputs to
the statistical model and are also kept under data/aim2 (ignored by git).
"""

from __future__ import annotations

import gzip
import re
import tarfile
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]


def soft_samples(path: Path) -> dict[str, str]:
    samples: dict[str, str] = {}
    accession = ""
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("^SAMPLE"):
                accession = line.rstrip().split(" = ", 1)[1]
            elif accession and line.startswith("!Sample_title"):
                samples[accession] = line.rstrip().split(" = ", 1)[1]
    return samples


def read_member(archive: tarfile.TarFile, member: tarfile.TarInfo, value_column: str | int) -> pd.Series:
    handle = archive.extractfile(member)
    if handle is None:
        raise RuntimeError(f"Cannot read {member.name}")
    with gzip.open(handle, "rt") as stream:
        table = pd.read_csv(stream, sep="\t", header=None if isinstance(value_column, int) else "infer")
    if isinstance(value_column, int):
        return table.set_index(0)[value_column]
    return table.set_index("gene_id")[value_column]


def prepare_hypoxia() -> None:
    directory = ROOT / "data" / "aim2" / "gse226074"
    titles = soft_samples(directory / "GSE226074_family.soft.gz")
    selected = {accession: title for accession, title in titles.items() if title.startswith("muscle,")}
    columns: dict[str, pd.Series] = {}
    metadata = []
    with tarfile.open(directory / "GSE226074_RAW.tar") as archive:
        for member in archive.getmembers():
            accession = member.name.split("_", 1)[0]
            if accession not in selected:
                continue
            columns[accession] = read_member(archive, member, 1)
            group = "treated" if "hypoxia" in selected[accession].lower() else "control"
            metadata.append({"sample": accession, "group": group, "title": selected[accession]})
    pd.DataFrame(columns).fillna(0).astype(int).rename_axis("SYMBOL").to_csv(directory / "counts.csv")
    pd.DataFrame(metadata).sort_values("sample").to_csv(directory / "sample_metadata.csv", index=False)


def prepare_oxidative() -> None:
    directory = ROOT / "data" / "aim2" / "gse198653"
    titles = soft_samples(directory / "GSE198653_family.soft.gz")
    selected = {
        accession: title for accession, title in titles.items()
        if re.search(r"Vehicle|H2O2", title) and "gRc" not in title
    }
    columns: dict[str, pd.Series] = {}
    metadata = []
    with tarfile.open(directory / "GSE198653_RAW.tar") as archive:
        for member in archive.getmembers():
            accession = member.name.split("_", 1)[0]
            if accession not in selected:
                continue
            columns[accession] = read_member(archive, member, "expected_count")
            group = "treated" if "H2O2" in selected[accession] else "control"
            metadata.append({"sample": accession, "group": group, "title": selected[accession]})
    pd.DataFrame(columns).round().astype(int).rename_axis("ENSEMBL").to_csv(directory / "counts.csv")
    pd.DataFrame(metadata).sort_values("sample").to_csv(directory / "sample_metadata.csv", index=False)


def main() -> None:
    prepare_hypoxia()
    prepare_oxidative()
    print("Prepared GSE226074 (8 muscle samples) and GSE198653 (6 untreated/gRc-free samples).")


if __name__ == "__main__":
    main()
