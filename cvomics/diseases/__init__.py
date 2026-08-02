"""
cvomics.diseases — the six mechanistic disease generators P1--P6 and the quantities a
disease course carries, built on the ``cvomics.core`` reference twin.

ALL DATA PRODUCED BY THIS PACKAGE IS SYNTHETIC. The generator of every time
course is the port-Hamiltonian twin itself, so the ground truth -- which
generators were engaged, at what intensity, in what order -- is known exactly.
Nothing here is a measurement, and no number produced here describes a patient,
a tissue or a cell line. The wet-lab experiments proposed in the manuscript have
not been performed.

Modules
-------
generators  the six classes P1--P6, each deforming exactly one object of the
            quadruple, with declared target supports and channel-graded gains
courses     words, prefixes, order defects, the turnover-floor commutator,
            reachability outside the linear span, and viability of a deformed
            twin
"""
from .courses import (
                      apply_word,
                      clipping_defect_closed_form,
                      clipping_defect_direct,
                      commutator_word,
                      displacement_vector,
                      essential_flux_of,
                      first_order_direction,
                      installed,
                      order_defect_twin,
                      prefixes,
                      span_residual,
                      viability_of_twin,
)
from .generators import (
                      CLASSES,
                      DEFORMS,
                      Generator,
                      Twin,
                      compartment_nodes,
                      make_disjoint_generators,
                      make_generators,
                      uniform_gain_generator,
)

__all__ = [
    "CLASSES", "DEFORMS", "Generator", "Twin", "compartment_nodes",
    "make_disjoint_generators", "make_generators", "uniform_gain_generator",
    "apply_word", "clipping_defect_closed_form", "clipping_defect_direct",
    "commutator_word", "displacement_vector", "essential_flux_of",
    "first_order_direction", "installed", "order_defect_twin", "prefixes",
    "span_residual",
    "viability_of_twin",
]

DATA_SOURCE = "synthetic"
