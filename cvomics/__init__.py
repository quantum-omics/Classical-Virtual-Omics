"""
cvomics — a port-Hamiltonian digital twin of the cell, learned from
multi-omic data.

SPDX-License-Identifier: Apache-2.0
Copyright 2024-2026 Quantum Omics Foundation

A physics-inspired port-Hamiltonian system learned from multi-omic data,
serving as a digital twin of the cell:

    dx/dt = (J(x) - R(x)) grad H(x) + G(x) u(t)

with J skew (conservative routing), R >= 0 (dissipation), H a learned scalar
storage function, and G the ports through which the metabolic drive enters.
Cell types, disease courses and therapies are deformations of (J, R, H, G).

Layout
------
core       the twin S = (J, R, H, G): state, edit algebra, viability, geometry,
           and synthetic multi-omic time courses
atlas      cell types as deformations of a generic twin — the module library
           and the ordering/reachability protocols
diseases   disorders as deformations and therapy as inversion — the six
           mechanistic generators P1-P6 and the quantities a course carries
models     the learned surrogate: GNN energy net and the pHNN model stack
data       measurement pipeline: rhythmicity gating, biological graph,
           compartments, two-layer state assembly
io         loaders and the accession-keyed data cache
training   composite physics-informed losses and the training loops
utils      validation, passivity checks, cascade prediction
viz        figure primitives with geometric self-audit

Data provenance
---------------
`core`, `atlas` and `diseases` are driven by the twin's own generator, so every
time course they produce is SYNTHETIC with exactly known ground truth. `data`
and `io` handle real measurements; see `experiments/_shared/data/PROVENANCE.md`
for accessions and retrieval.
"""

from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("cvomics")
except PackageNotFoundError:  # running from a source checkout
    __version__ = "0.1.0"

# ── The twin and its algebra ─────────────────────────────────────────────────
from cvomics.core.cell import (
    CLOCKS,
    COMPARTMENTS,
    LAYERS,
    Cell,
    CellSpec,
    make_generic_cell,
    reference_state,
)
from cvomics.core.edits import (
    default_library,
    edit_operator,
    lie_algebra_dim,
    order_defect,
    path_ordered_operator,
)
from cvomics.core.geometry import (
    excess_work,
    friction_metric,
    metric_kernel_dim,
    path_length,
    transport_cell,
)
from cvomics.core.omics import (
    SamplingDesign,
    fit_cosinor,
    generate_dataset,
    simulate_trajectory,
)
from cvomics.core.viability import (
    ViabilityThresholds,
    spectral_abscissa,
    viability_report,
    winding_number,
)

__all__ = [
    "__version__",
    # the twin
    "Cell",
    "CellSpec",
    "make_generic_cell",
    "reference_state",
    "CLOCKS",
    "COMPARTMENTS",
    "LAYERS",
    # edit algebra
    "default_library",
    "edit_operator",
    "path_ordered_operator",
    "order_defect",
    "lie_algebra_dim",
    # viability
    "ViabilityThresholds",
    "viability_report",
    "spectral_abscissa",
    "winding_number",
    # geometry
    "friction_metric",
    "metric_kernel_dim",
    "path_length",
    "excess_work",
    "transport_cell",
    # synthetic omics
    "SamplingDesign",
    "generate_dataset",
    "simulate_trajectory",
    "fit_cosinor",
]
