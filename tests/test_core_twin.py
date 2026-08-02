"""
test_core_twin.py — structural contracts of the twin and its deformations.

SPDX-License-Identifier: Apache-2.0
Copyright 2024-2026 Quantum Omics Foundation

These guard the properties the manuscripts argue from. The most consequential
is the order-blindness result: a library with uniform gains cannot detect
ordering however carefully it is measured, so a test that "passes" on such a
library would be measuring nothing.
"""
import numpy as np
import pytest

from cvomics.core import (
    build_dataset,
    cosinor_table,
    dataset_provenance,
    default_library,
    edit_operator,
    make_generic_cell,
    order_defect,
    reference_conditions,
    reference_state,
    viability_report,
)
from cvomics.core.omics import SamplingDesign


@pytest.fixture(scope="module")
def cell():
    return make_generic_cell()


# ── the twin's structure ─────────────────────────────────────────────────────

def test_routing_is_skew(cell):
    """J is conservative routing: it must be exactly skew-symmetric."""
    assert np.allclose(cell.J0, -cell.J0.T, atol=1e-12)


def test_dissipation_is_nonnegative(cell):
    """R >= 0 — a negative entry would be a source, not a dissipation."""
    assert (cell.Rdiag >= -1e-12).all()


def test_generic_twin_is_viable(cell):
    assert viability_report(cell, reference_state(cell))["viable"]


# ── deformations ─────────────────────────────────────────────────────────────

def test_rewiring_edit_preserves_skewness(cell):
    """An edit must map the admissible set into itself."""
    mod = list(default_library(cell, "rewire").values())[0]
    E = edit_operator([mod], np.array([0.35]))
    J = E @ cell.J0 @ E.T
    assert np.allclose(J, -J.T, atol=1e-10)


def test_gain_library_is_order_blind(cell):
    """A spatially uniform gain is a scalar multiple of the identity on its
    support, so it commutes with everything there. This is why a gain-only
    library cannot detect ordering — a design constraint, not a bug."""
    gains = list(default_library(cell, "gain").values())
    assert order_defect(cell, gains[0], gains[1], s=0.3) == pytest.approx(0.0, abs=1e-9)


def test_rewiring_library_does_detect_order(cell):
    """The channel-graded rewiring library is where ordering is measurable."""
    rews = list(default_library(cell, "rewire").values())
    assert order_defect(cell, rews[0], rews[1], s=0.3) > 1e-6


def test_order_defect_is_second_order_in_intensity(cell):
    """The defect scales as s^2; the ratio is the commutator coefficient."""
    rews = list(default_library(cell, "rewire").values())
    ratios = [order_defect(cell, rews[0], rews[1], s=s) / s ** 2
              for s in (0.1, 0.2, 0.4)]
    assert np.allclose(ratios, ratios[0], rtol=0.02)


# ── the shared synthetic datasets ────────────────────────────────────────────

def test_reference_conditions_are_the_documented_four(cell):
    assert set(reference_conditions(cell)) == {
        "reference", "specialised", "disease", "clock_arrest"}


def test_clock_arrest_actually_fails_viability(cell):
    """A 'clock arrest' condition that stayed viable would test nothing."""
    _, meta = build_dataset(reference_conditions(cell), cell, SamplingDesign())
    assert meta["reference"]["viable"]
    assert not meta["clock_arrest"]["viable"]


def test_every_synthetic_row_is_labelled_synthetic(cell):
    """A reader must never mistake generated data for a measurement."""
    df, _ = build_dataset(reference_conditions(cell), cell, SamplingDesign())
    assert (df["data_source"] == "synthetic").all()


def test_dataset_is_reproducible_from_the_seed(cell):
    d = SamplingDesign(seed=7)
    a, _ = build_dataset(reference_conditions(cell), cell, d)
    b, _ = build_dataset(reference_conditions(cell), cell, d)
    assert np.allclose(a["abundance"].to_numpy(), b["abundance"].to_numpy())


def test_rhythmicity_is_recovered_from_the_generated_data(cell):
    """The generator makes rhythmic pools; the cosinor fit must find them."""
    df, _ = build_dataset(reference_conditions(cell), cell, SamplingDesign())
    cos = cosinor_table(df, "reference")
    assert (cos.r2 > 0.30).sum() >= 15


def test_provenance_records_the_entrainment_window(cell):
    """entrain_h changes the answer and is easy to omit from a methods section."""
    p = dataset_provenance(SamplingDesign(), cell, 4)
    assert p["data_source"] == "synthetic"
    assert p["design"]["entrain_h"] == 96.0
