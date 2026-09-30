#!/usr/bin/env python3
"""Download the compact official GEO archives and metadata used by Aim 2."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from urllib.request import Request, urlopen


ROOT = Path(__file__).resolve().parents[1]
BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series"
FILES = {
    "gse226074": {
        "GSE226074_RAW.tar": f"{BASE}/GSE226nnn/GSE226074/suppl/GSE226074_RAW.tar",
        "GSE226074_family.soft.gz": f"{BASE}/GSE226nnn/GSE226074/soft/GSE226074_family.soft.gz",
    },
    "gse198653": {
        "GSE198653_RAW.tar": f"{BASE}/GSE198nnn/GSE198653/suppl/GSE198653_RAW.tar",
        "GSE198653_family.soft.gz": f"{BASE}/GSE198nnn/GSE198653/soft/GSE198653_family.soft.gz",
    },
}


def digest(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(chunk)
    return value.hexdigest()


def main() -> None:
    for accession, files in FILES.items():
        directory = ROOT / "data" / "aim2" / accession
        directory.mkdir(parents=True, exist_ok=True)
        records = []
        for filename, url in files.items():
            destination = directory / filename
            status = "existing"
            if not destination.exists():
                temporary = destination.with_suffix(destination.suffix + ".part")
                request = Request(url, headers={"User-Agent": "space-gene-project/1.0"})
                with urlopen(request, timeout=180) as response, temporary.open("wb") as output:
                    while chunk := response.read(1024 * 1024):
                        output.write(chunk)
                temporary.replace(destination)
                status = "downloaded"
            records.append({"filename": filename, "url": url, "status": status,
                            "bytes": destination.stat().st_size, "sha256": digest(destination)})
            print(f"{accession}: {status} {filename}")
        (directory / "download_manifest.json").write_text(
            json.dumps({"accession": accession.upper(), "files": records}, indent=2) + "\n",
            encoding="utf-8",
        )


if __name__ == "__main__":
    main()
