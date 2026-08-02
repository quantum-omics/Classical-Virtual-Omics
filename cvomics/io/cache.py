"""
cvomics.io.cache — one data cache, resolved in one place.

SPDX-License-Identifier: Apache-2.0
Copyright 2024-2026 Quantum Omics Foundation

Every experiment suite reads its raw measurements from a single cache directory
rather than keeping a private copy. This module is the only place that decides
where that directory is, so moving the cache is a one-line change and no script
carries a hard-coded path.

Resolution order (first match wins):

1. ``CVOMICS_DATA_DIR`` — explicit override, for a shared filesystem, a
   mounted bucket, or a scratch directory on a cluster.
2. ``HNN_REAL_DATA_DIR`` — the variable used by the previous generation of this
   code, honoured so existing job scripts keep working.
3. ``experiments/_shared/data/raw`` relative to the repository root, which is
   where a normal checkout keeps it.

The cache holds *raw and derived measurement files*, not results. It is
gitignored: see ``experiments/_shared/data/PROVENANCE.md`` for the accessions
and ``scripts/fetch_data.py`` to rebuild it.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Iterable

__all__ = [
    "REQUIRED_FILES",
    "cache_dir",
    "cache_path",
    "check_cache",
    "repo_root",
    "require",
]


def repo_root() -> Path:
    """Return the repository root (the directory holding ``cvomics/``)."""
    return Path(__file__).resolve().parents[2]


def cache_dir() -> Path:
    """Return the raw-data cache directory. Does not create it."""
    for var in ("CVOMICS_DATA_DIR", "HNN_REAL_DATA_DIR"):
        val = os.environ.get(var)
        if val:
            return Path(val).expanduser()
    return repo_root() / "experiments" / "_shared" / "data" / "raw"


def cache_path(*parts: str) -> Path:
    """Return a path inside the cache, e.g. ``cache_path("proteome", "x.npz")``."""
    return cache_dir().joinpath(*parts)


# Files the experiment suites need, with the accession each came from. Keep this
# in step with experiments/_shared/data/PROVENANCE.md.
REQUIRED_FILES: dict[str, str] = {
    "transcriptome/liver_transcriptome_genelevel.npz": "GEO GSE54650 (Zhang 2014, PMID 25349387)",
    "proteome/liver_proteome.npz": "Robles 2014 PLoS Genet 10:e1004047 S006 (PMID 24391516)",
    "proteome/measured_cascade_lag.npz":
        "Robles 2014 Table S4 (S009) — model-independent cascade target",
    "metabolome/liver_metabolome.npz": "Metabolomics Workbench ST002079 (AN003391/AN003392)",
}


def check_cache(required: Iterable[str] | None = None) -> list[str]:
    """Return the list of missing cache entries; empty means the cache is complete.

    Reports rather than raises, so a caller can print every missing file at once
    instead of failing on the first.
    """
    names = list(REQUIRED_FILES if required is None else required)
    return [n for n in names if not cache_path(*n.split("/")).exists()]


def require(relpath: str) -> Path:
    """Return a cache path, raising a directed error if the file is absent."""
    p = cache_path(*relpath.split("/"))
    if not p.exists():
        source = REQUIRED_FILES.get(relpath, "see experiments/_shared/data/PROVENANCE.md")
        raise FileNotFoundError(
            f"missing cached dataset: {p}\n"
            f"  source: {source}\n"
            f"  rebuild with: python scripts/fetch_data.py\n"
            f"  or point CVOMICS_DATA_DIR at an existing cache."
        )
    return p
