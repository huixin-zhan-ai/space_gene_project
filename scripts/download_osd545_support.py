#!/usr/bin/env python3
"""Download the compact GEO files required for descriptive OSD-545 support."""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import tempfile
import urllib.request
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DESTINATION = ROOT / "data" / "osd545"
FILES = {
    "GSE136939_series_matrix.txt.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE136nnn/GSE136939/matrix/"
        "GSE136939_series_matrix.txt.gz"
    ),
    "GPL17586_family.soft.gz": (
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL17586&targ=self&form=text&view=full"
    ),
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def download(url: str, destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    request = urllib.request.Request(url, headers={"User-Agent": "space-gene-project/1.0"})
    with urllib.request.urlopen(request, timeout=300) as response, tempfile.NamedTemporaryFile(
        dir=destination.parent, delete=False
    ) as temporary:
        temporary_path = Path(temporary.name)
        shutil.copyfileobj(response, temporary)
    temporary_path.replace(destination)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--list", action="store_true", help="Print required files without downloading.")
    parser.add_argument("--force", action="store_true", help="Replace files that already exist.")
    args = parser.parse_args()

    if args.list:
        for filename, url in FILES.items():
            print(f"{filename}\t{url}")
        return

    records = []
    for filename, url in FILES.items():
        path = DESTINATION / filename
        status = "existing"
        if args.force or not path.exists():
            print(f"Downloading {filename}", flush=True)
            download(url, path)
            status = "downloaded"
        records.append({
            "filename": filename,
            "url": url,
            "status": status,
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
        })

    manifest = {
        "dataset": "OSD-545 / GEO GSE136939",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "selection_policy": "Compact normalized matrix and platform annotation required by canonical Aim 1; raw CEL/CHP files are optional and excluded.",
        "files": records,
    }
    (DESTINATION / "download_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {DESTINATION / 'download_manifest.json'}")


if __name__ == "__main__":
    main()
