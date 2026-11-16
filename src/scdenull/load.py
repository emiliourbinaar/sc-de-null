"""Download (once) and load the Kang et al. 2018 PBMC dataset.

The file is the h5ad that pertpy.data.kang_2018() serves; we fetch it directly
so the project does not depend on pertpy. It is cached under data/ (git-ignored)
and checked against a recorded SHA-256 so every run uses identical input.
"""

from __future__ import annotations

import hashlib
import urllib.request
from pathlib import Path

import anndata as ad

URL = "https://ndownloader.figshare.com/files/34464122"
REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_PATH = REPO_ROOT / "data" / "kang_2018.h5ad"

# Column names found by looking at the object (results/inspection.md), not assumed.
DONOR_COL = "replicate"
CONDITION_COL = "label"
CELLTYPE_COL = "cell_type"
CONTROL_LEVEL = "ctrl"

# Recorded from the first download on 2026-11-12 (see LOG.md).
EXPECTED_SHA256: str | None = (
    "e6a5adac64dcdeb36eaba27db49b63e0c64bb0ed4a64c6705971506b41c39830"
)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(url: str, path: Path, expected_sha256: str | None) -> Path:
    """Download url to path unless it is already there, then check its SHA-256."""
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".part")
        req = urllib.request.Request(url, headers={"User-Agent": "python-urllib"})
        with urllib.request.urlopen(req) as r, tmp.open("wb") as f:
            while chunk := r.read(1 << 20):
                f.write(chunk)
        tmp.rename(path)
    if expected_sha256 is not None:
        got = sha256(path)
        if got != expected_sha256:
            raise RuntimeError(
                f"{path} has SHA-256 {got}, expected {expected_sha256}. "
                "Delete the file to re-download, or investigate."
            )
    return path


def ensure_downloaded(path: Path = DATA_PATH) -> Path:
    return fetch(URL, path, EXPECTED_SHA256)


def load_kang() -> ad.AnnData:
    """Return the full dataset exactly as distributed (no filtering)."""
    return ad.read_h5ad(ensure_downloaded())
