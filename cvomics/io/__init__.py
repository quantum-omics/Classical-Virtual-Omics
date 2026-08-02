"""
cvomics.io — measurement loading and the shared data cache.

SPDX-License-Identifier: Apache-2.0
Copyright 2024-2026 Quantum Omics Foundation

This is the boundary between measurements and the twin. Everything here reads
real data from one cache; the twin's own synthetic generators live in
``cvomics.core.omics`` and ``cvomics.data``.
"""

from cvomics.io.cache import (
    REQUIRED_FILES,
    cache_dir,
    cache_path,
    check_cache,
    repo_root,
    require,
)
from cvomics.io.omics import (
    OmicsLayer,
    load_cascade_lag,
    load_metabolome,
    load_proteome,
    load_transcriptome,
    load_tri_omics,
)

__all__ = [
    # cache
    "cache_dir",
    "cache_path",
    "check_cache",
    "repo_root",
    "require",
    "REQUIRED_FILES",
    # loaders
    "OmicsLayer",
    "load_transcriptome",
    "load_proteome",
    "load_metabolome",
    "load_tri_omics",
    "load_cascade_lag",
]
