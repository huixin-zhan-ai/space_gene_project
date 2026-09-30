#!/usr/bin/env python3
"""Download the compact OSDR files needed by this project's count-level analyses.

The script discovers current file URLs through NASA's official OSDR Biological
Data API. It deliberately excludes FASTQ, BAM, per-sample RSEM, and rRNArm
files. Downloads are written atomically and recorded in a JSON manifest.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen


ROOT = Path(__file__).resolve().parents[1]
API_TEMPLATE = "https://visualization.osdr.nasa.gov/biodata/api/v2/dataset/{accession}/files/"
DATASETS = {
    "OSD-104": ROOT / "data" / "osd104" / "processed",
    "OSD-295": ROOT / "data" / "aim2" / "osd295" / "processed",
    "OSD-237": ROOT / "data" / "aim2" / "osd237" / "processed",
    "OSD-792": ROOT / "data" / "osd792" / "processed",
    "OSD-935": ROOT / "data" / "aim2" / "osd935" / "processed",
}
DEFAULT_DATASETS = ("OSD-104", "OSD-792")

# Exact suffixes keep similarly named rRNArm and per-sample files out.
REQUIRED_SUFFIXES = (
    "_rna_seq_RSEM_Unnormalized_Counts_GLbulkRNAseq.csv",
    "_rna_seq_Normalized_Counts_GLbulkRNAseq.csv",
    "_rna_seq_VST_Counts_GLbulkRNAseq.csv",
    "_rna_seq_SampleTable_GLbulkRNAseq.csv",
    "_rna_seq_contrasts_GLbulkRNAseq.csv",
    "_rna_seq_differential_expression_GLbulkRNAseq.csv",
    "_rna_seq_bulkRNASeq_v2_runsheet.csv",
    "_rna_seq_qc_metrics_GLbulkRNAseq.csv",
    "_rna_seq_processed_md5sum_GLbulkRNAseq.tsv",
    "_rna_seq_software_versions_GLbulkRNAseq.md",
    "_rna_seq_processing_info_GLbulkRNAseq.zip",
)

USER_AGENT = "space-gene-project-osdr-downloader/1.0"


def request_bytes(url: str, attempts: int = 3) -> bytes:
    """Fetch a URL with bounded retries and a descriptive user agent."""
    last_error: Exception | None = None
    for attempt in range(1, attempts + 1):
        try:
            request = Request(url, headers={"User-Agent": USER_AGENT})
            with urlopen(request, timeout=120) as response:
                return response.read()
        except (HTTPError, URLError, TimeoutError) as error:
            last_error = error
            if attempt < attempts:
                time.sleep(2 ** (attempt - 1))
    raise RuntimeError(f"Failed to retrieve {url}: {last_error}")


def discover_files(accession: str) -> dict[str, str]:
    """Return filename-to-download-URL mappings from the OSDR REST response."""
    api_url = API_TEMPLATE.format(accession=accession)
    try:
        payload: dict[str, Any] = json.loads(request_bytes(api_url))
        records = payload[accession]["files"]
    except (json.JSONDecodeError, KeyError, TypeError) as error:
        raise RuntimeError(f"Unexpected OSDR API response for {accession}: {error}") from error

    discovered: dict[str, str] = {}
    for filename, record in records.items():
        if not isinstance(record, dict) or not isinstance(record.get("URL"), str):
            continue
        if filename.endswith(REQUIRED_SUFFIXES):
            discovered[filename] = record["URL"]
    return dict(sorted(discovered.items()))


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download_file(url: str, destination: Path, overwrite: bool) -> str:
    """Download to a temporary sibling and atomically install the completed file."""
    if destination.exists() and not overwrite:
        return "existing"

    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(f".{destination.name}.part")
    if temporary.exists():
        temporary.unlink()

    request = Request(url, headers={"User-Agent": USER_AGENT})
    try:
        with urlopen(request, timeout=120) as response, temporary.open("wb") as output:
            while chunk := response.read(1024 * 1024):
                output.write(chunk)
        os.replace(temporary, destination)
    except Exception:
        temporary.unlink(missing_ok=True)
        raise
    return "downloaded"


def expected_suffix_status(files: dict[str, str]) -> list[str]:
    return [suffix for suffix in REQUIRED_SUFFIXES if not any(name.endswith(suffix) for name in files)]


def process_dataset(accession: str, list_only: bool, overwrite: bool) -> bool:
    destination_dir = DATASETS[accession]
    print(f"\n{accession} -> {destination_dir.relative_to(ROOT)}")
    files = discover_files(accession)
    missing = expected_suffix_status(files)

    for filename in files:
        print(f"  {'would download' if list_only else 'selected'}: {filename}")
    if missing:
        print("  API warning: expected file types not advertised:", file=sys.stderr)
        for suffix in missing:
            print(f"    *{suffix}", file=sys.stderr)

    if list_only:
        return not missing

    records = []
    for filename, url in files.items():
        destination = destination_dir / filename
        try:
            status = download_file(url, destination, overwrite)
        except Exception as error:
            print(f"  ERROR: {filename}: {error}", file=sys.stderr)
            return False
        record = {
            "filename": filename,
            "url": url,
            "status": status,
            "bytes": destination.stat().st_size,
            "sha256": sha256_file(destination),
        }
        records.append(record)
        print(f"  {status}: {filename} ({record['bytes']:,} bytes)")

    manifest = {
        "dataset": accession,
        "api_url": API_TEMPLATE.format(accession=accession),
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "selection_policy": "Compact count-level analysis inputs; excludes reads, alignments, per-sample outputs, and rRNArm variants.",
        "missing_expected_suffixes": missing,
        "files": records,
    }
    destination_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = destination_dir / "download_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"  manifest: {manifest_path.relative_to(ROOT)}")
    return not missing


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--dataset",
        action="append",
        choices=sorted(DATASETS),
        help="Dataset to process; repeat as needed. Defaults to the Aim 1 datasets OSD-104 and OSD-792.",
    )
    parser.add_argument("--list", action="store_true", help="List selected files without downloading.")
    parser.add_argument("--overwrite", action="store_true", help="Replace files already present locally.")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    accessions = args.dataset or list(DEFAULT_DATASETS)
    successes = [process_dataset(accession, args.list, args.overwrite) for accession in accessions]
    return 0 if all(successes) else 1


if __name__ == "__main__":
    raise SystemExit(main())
