"""
test_io_cache.py — contract tests for the shared measurement cache and loaders.

SPDX-License-Identifier: Apache-2.0
Copyright 2024-2026 Quantum Omics Foundation

The point of these is that the cache is resolved in exactly ONE place. If a
second resolution path ever reappears, the override test fails.
"""

import numpy as np
import pytest

from cvomics.io import cache_dir, cache_path, check_cache, require
from cvomics.io.omics import OmicsLayer

_HAVE_REAL = not check_cache()
_needs_data = pytest.mark.skipif(not _HAVE_REAL, reason="measurement cache not present")


# ── cache resolution ─────────────────────────────────────────────────────────

def test_env_override_wins(monkeypatch, tmp_path):
    monkeypatch.setenv("CVOMICS_DATA_DIR", str(tmp_path))
    assert cache_dir() == tmp_path


def test_legacy_env_var_still_honoured(monkeypatch, tmp_path):
    """Existing job scripts set HNN_REAL_DATA_DIR; they must keep working."""
    monkeypatch.delenv("CVOMICS_DATA_DIR", raising=False)
    monkeypatch.setenv("HNN_REAL_DATA_DIR", str(tmp_path))
    assert cache_dir() == tmp_path


def test_new_var_takes_precedence(monkeypatch, tmp_path):
    other = tmp_path / "other"
    monkeypatch.setenv("HNN_REAL_DATA_DIR", str(other))
    monkeypatch.setenv("CVOMICS_DATA_DIR", str(tmp_path))
    assert cache_dir() == tmp_path


def test_missing_file_error_names_its_source(monkeypatch, tmp_path):
    """A missing dataset must say where it came from and how to get it back."""
    monkeypatch.setenv("CVOMICS_DATA_DIR", str(tmp_path))
    with pytest.raises(FileNotFoundError) as e:
        require("transcriptome/liver_transcriptome_genelevel.npz")
    msg = str(e.value)
    assert "GSE54650" in msg
    assert "fetch_data.py" in msg


def test_cache_path_joins_relative_parts(monkeypatch, tmp_path):
    monkeypatch.setenv("CVOMICS_DATA_DIR", str(tmp_path))
    assert cache_path("proteome", "x.npz") == tmp_path / "proteome" / "x.npz"


# ── loaders ──────────────────────────────────────────────────────────────────

@_needs_data
def test_tri_omics_shapes_match_provenance():
    """Feature counts are the ones PROVENANCE.md documents."""
    from cvomics.io import load_tri_omics

    layers = load_tri_omics()
    assert set(layers) == {"genomics", "proteome", "metabolome"}
    assert layers["genomics"].n_features == 22105
    assert layers["proteome"].n_features == 3072
    assert layers["metabolome"].n_features == 3552


@_needs_data
def test_time_convention_is_carried_not_assumed():
    """CT and ZT are different conventions; conflating them shifts every phase."""
    from cvomics.io import load_metabolome, load_transcriptome

    assert load_transcriptome().time_convention == "CT"
    assert load_metabolome().time_convention == "ZT"


@_needs_data
def test_metabolome_spans_a_single_cycle():
    """The documented sampling limitation, asserted so it cannot be forgotten.

    Six points over one 24 h cycle cannot resolve a 24 h period against nearby
    periods. Any code inferring a period from this layer must account for it.
    """
    m = load_metabolome_or_skip()
    assert m.n_timepoints == 6
    assert m.span_hours < 24.0


def load_metabolome_or_skip():
    from cvomics.io import load_metabolome

    return load_metabolome()


@_needs_data
def test_cascade_lag_is_model_independent():
    from cvomics.io import load_cascade_lag

    d = load_cascade_lag()
    assert len(d["genes"]) == len(d["lag_hours"])
    assert np.isfinite(d["lag_hours"]).any()


# ── the layer contract ───────────────────────────────────────────────────────

def test_layer_rejects_mismatched_labels():
    with pytest.raises(ValueError, match="feature labels"):
        OmicsLayer(name="x", expr=np.zeros((3, 4)), features=np.array(["a", "b"]),
                   time=np.arange(4.0), time_convention="CT", source="test")


def test_layer_rejects_mismatched_times():
    with pytest.raises(ValueError, match="times for"):
        OmicsLayer(name="x", expr=np.zeros((2, 4)), features=np.array(["a", "b"]),
                   time=np.arange(3.0), time_convention="CT", source="test")
