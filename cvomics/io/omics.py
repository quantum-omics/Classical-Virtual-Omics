"""
cvomics.io.omics — loaders for the mouse-liver tri-omic circadian dataset.

SPDX-License-Identifier: Apache-2.0
Copyright 2024-2026 Quantum Omics Foundation

Each loader returns an :class:`OmicsLayer`: the abundance matrix, the feature
labels, and the circadian sampling times, with the time convention recorded
rather than assumed. The three layers come from different cohorts and are
aligned on circadian phase, not on the same animals — that caveat is carried on
the object (``time_convention``) so downstream code cannot silently forget it.

Time conventions
----------------
``CT`` (circadian time) for the transcriptome and proteome, both sampled in
constant darkness; ``ZT`` (zeitgeber time) for the metabolome, sampled under a
light cycle. They are not interchangeable without stating the phase offset.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal

import numpy as np

from cvomics.io.cache import require

__all__ = [
    "OmicsLayer",
    "load_cascade_lag",
    "load_metabolome",
    "load_proteome",
    "load_transcriptome",
    "load_tri_omics",
]

LayerName = Literal["genomics", "proteome", "metabolome"]


@dataclass
class OmicsLayer:
    """One measured omic layer on a circadian sampling grid.

    Attributes
    ----------
    name : the canonical layer name used throughout the data schema
    expr : (n_features, n_timepoints) abundance matrix
    features : (n_features,) feature labels — gene symbols, or metabolite ids
    time : (n_timepoints,) sampling times in hours
    time_convention : "CT" or "ZT"
    source : the accession or citation this layer was assembled from
    """

    name: str
    expr: np.ndarray
    features: np.ndarray
    time: np.ndarray
    time_convention: str
    source: str
    meta: dict = field(default_factory=dict)

    def __post_init__(self) -> None:
        if self.expr.ndim != 2:
            raise ValueError(f"{self.name}: expr must be 2-D, got shape {self.expr.shape}")
        n, t = self.expr.shape
        if len(self.features) != n:
            raise ValueError(
                f"{self.name}: {len(self.features)} feature labels for {n} rows"
            )
        if len(self.time) != t:
            raise ValueError(f"{self.name}: {len(self.time)} times for {t} columns")

    @property
    def n_features(self) -> int:
        return self.expr.shape[0]

    @property
    def n_timepoints(self) -> int:
        return self.expr.shape[1]

    @property
    def span_hours(self) -> float:
        """Total sampled span in hours — how many cycles the layer resolves."""
        return float(np.ptp(self.time))

    def __repr__(self) -> str:  # pragma: no cover - display only
        return (
            f"OmicsLayer({self.name}: {self.n_features} features x "
            f"{self.n_timepoints} tp, {self.span_hours:.0f} h {self.time_convention})"
        )


def _load(relpath: str, expr_key: str, feat_key: str, time_key: str,
          name: str, convention: str, source: str) -> OmicsLayer:
    z = np.load(require(relpath), allow_pickle=True)
    return OmicsLayer(
        name=name,
        expr=np.asarray(z[expr_key], dtype=float),
        features=np.asarray(z[feat_key]).astype(str),
        time=np.asarray(z[time_key], dtype=float),
        time_convention=convention,
        source=source,
    )


def load_transcriptome() -> OmicsLayer:
    """Gene-level mouse-liver circadian transcriptome (GEO GSE54650)."""
    return _load(
        "transcriptome/liver_transcriptome_genelevel.npz",
        "expr", "genes", "CT",
        name="genomics", convention="CT",
        source="GEO GSE54650 — Zhang et al. 2014, PNAS 111:16219 (PMID 25349387)",
    )


def load_proteome() -> OmicsLayer:
    """SILAC mouse-liver circadian proteome (Robles et al. 2014, supplement S006)."""
    return _load(
        "proteome/liver_proteome.npz",
        "expr", "genes", "CT",
        name="proteome", convention="CT",
        source="Robles, Cox & Mann 2014, PLoS Genet 10:e1004047 (PMID 24391516)",
    )


def load_metabolome() -> OmicsLayer:
    """LC-MS mouse-liver metabolome/lipidome (Metabolomics Workbench ST002079).

    Six timepoints over a single 24 h cycle. That grid cannot separate a 24 h
    period from nearby periods; see the sampling limitation in PROVENANCE.md
    before reading any period estimate from this layer.
    """
    return _load(
        "metabolome/liver_metabolome.npz",
        "expr", "metabolites", "ZT",
        name="metabolome", convention="ZT",
        source="Metabolomics Workbench ST002079 (AN003391 + AN003392)",
    )


def load_tri_omics() -> dict[str, OmicsLayer]:
    """Load all three layers, keyed by the canonical schema layer names."""
    return {
        "genomics": load_transcriptome(),
        "proteome": load_proteome(),
        "metabolome": load_metabolome(),
    }


def load_cascade_lag() -> dict[str, np.ndarray]:
    """Author-measured transcript to protein lags for 151 matched genes.

    From Robles et al. 2014 Table S4. This is measured independently of any
    model here, so it is a genuine validation target for a predicted cascade
    lag rather than a quantity the model was fitted to.
    """
    z = np.load(require("proteome/measured_cascade_lag.npz"), allow_pickle=True)
    return {
        "genes": np.asarray(z["genes"]).astype(str),
        "mrna_phase_ct": np.asarray(z["mrna_phase_ct"], dtype=float),
        "prot_phase_ct": np.asarray(z["prot_phase_ct"], dtype=float),
        "lag_hours": np.asarray(z["lag_hours"], dtype=float),
    }
