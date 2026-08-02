"""
cvomics.atlas — the atlas-specific layer on top of the reusable ``cvomics.core`` package.

ALL DATA IS SYNTHETIC. The generator is the port-Hamiltonian digital twin of the
theory manuscript, so the ground truth (which modules were engaged, in which
order) is known exactly and each framework claim can be tested as a numerical
prediction on the twin rather than asserted. Nothing here is a measurement, and
none of the wet-lab experiments proposed in the manuscript has been performed.

Modules
-------
library    the 17-module, five-family library with declared target sets,
           channel-graded gains, and the atlas entries as protocol words
protocols  the four-arm ordering assay and the reachability measurements
"""
from .library import (
                      ATLAS_ENTRIES,
                      ATLAS_SPEC,
                      CLOCK_AMPLITUDE,
                      CLOCK_DRIVE,
                      FAMILIES,
                      LIBRARY,
                      OBJECT_WEIGHT,
                      AtlasEntry,
                      Module,
                      atlas_library,
                      entry_twin,
                      gain_only_library,
                      graded_component,
                      grading_probe,
                      has_offdiagonal,
                      make_atlas_cell,
                      module,
                      module_generator,
                      phasor_component,
                      port_component,
                      protocol_operator,
                      route_component,
                      target_overlap,
)
from .protocols import (
                      atlas_coords,
                      commutator_coefficient_half,
                      family_pairs,
                      four_arm_assay,
                      lie_dimension_table,
                      linear_span_dim,
                      pair_order_defect_series,
)

__all__ = [
    "ATLAS_ENTRIES", "ATLAS_SPEC", "CLOCK_AMPLITUDE", "CLOCK_DRIVE",
    "FAMILIES", "LIBRARY", "OBJECT_WEIGHT", "AtlasEntry", "Module",
    "atlas_library", "entry_twin", "gain_only_library", "graded_component",
    "grading_probe", "has_offdiagonal", "make_atlas_cell", "module",
    "module_generator", "phasor_component", "port_component",
    "protocol_operator", "route_component", "target_overlap",
    "atlas_coords", "commutator_coefficient_half", "four_arm_assay",
    "family_pairs", "lie_dimension_table", "linear_span_dim",
    "pair_order_defect_series",
]

DATA_SOURCE = "synthetic"
