#!/usr/bin/env python3
"""Download and verify the pinned official BulkFormer-latest model bundle."""

from __future__ import annotations

import argparse
import hashlib
import shutil
import tempfile
import urllib.request
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DESTINATION = ROOT / "data" / "aim3" / "bulkformer-latest"
BASE_URL = "https://drive.usercontent.google.com/download?id={file_id}&export=download&confirm=t"

# Official manifest for checkpoint v1plus-stage1-epoch17-update126055.
FILES = {
    "model.pt": ("1ly4CNE6XHqHKSP1a5c0UGUeaSVC0Was1", 406_165_934,
                 "0fb65ec123386ef753651cfcc43e2a64728c719307fe565a5ffe16f5d8cf3cfa"),
    "model_config.json": ("1Fm-rEBC3jwJWe-OKlnM9y5G-jHmm1jY0", 1_079,
                          "7942ecd57865791515ae8d3d3c285ed5c96c3856456c89ea8c2202231bb2dfff"),
    "gene_vocab.csv": ("1iOweEpX-Ub5pIfhBVvwvpQcQwhVkOv02", 704_213,
                       "447fcecce510e1bb81e1eebf2bcfbbfefbc21e626395b003034ff70159303e40"),
    "edge_index.pt": ("1-l-IILGstdAnK96lo6fd4IWK1xpvBa3w", 10_739_627,
                      "ce2eabbeb9b6f053eeae2cc994b2f6e0e03c46590b86b733f6035b346012ca1f"),
    "edge_weight.pt": ("1e15aL7AX2P-QFwZmryuC1kOYvt_PwFaT", 2_685_808,
                       "182f34418d07e7f6e4d487068b5e466d4410baa06e28973ca667db3b5a76e61d"),
    "manifest.json": ("1nk-Db3Xzfcbgs8Cv2AnzX-ST-H6L_o32", 1_623,
                      "37d00cd00e3a544fcd4b21e57d974196305765741bfcb9f3f527a38a85bb4b0b"),
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def valid(path: Path, size: int, digest: str) -> bool:
    return path.is_file() and path.stat().st_size == size and sha256(path) == digest


def download(destination: Path, name: str, file_id: str, size: int, digest: str) -> None:
    target = destination / name
    if valid(target, size, digest):
        print(f"verified existing {name}")
        return
    with tempfile.NamedTemporaryFile(dir=destination, prefix=f".{name}.", delete=False) as handle:
        temporary = Path(handle.name)
        request = urllib.request.Request(BASE_URL.format(file_id=file_id),
                                         headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(request, timeout=300) as response:
            shutil.copyfileobj(response, handle, length=1024 * 1024)
    if not valid(temporary, size, digest):
        actual_size = temporary.stat().st_size
        actual_digest = sha256(temporary)
        temporary.unlink()
        raise RuntimeError(f"Verification failed for {name}: size={actual_size}, sha256={actual_digest}")
    temporary.replace(target)
    print(f"downloaded and verified {name}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--destination", type=Path, default=DEFAULT_DESTINATION)
    args = parser.parse_args()
    args.destination.mkdir(parents=True, exist_ok=True)
    for name, (file_id, size, digest) in FILES.items():
        download(args.destination, name, file_id, size, digest)


if __name__ == "__main__":
    main()
