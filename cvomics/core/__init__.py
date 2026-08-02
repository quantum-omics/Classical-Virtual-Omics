"""
cvomics.core — numerical proof-of-concept package for the port-Hamiltonian theory of
cellular state transitions.

All data produced by this package is SYNTHETIC. The generator is the theory's own
port-Hamiltonian cell, so ground truth is known exactly and each theoretical
claim can be tested as a numerical prediction rather than asserted.

Modules
-------
cell       the synthetic port-Hamiltonian cell S = (J, R, H, G)
edits      the edit group, module library, path-ordered series, Lie algebra
viability  the viability conditions V1-V4 and the topology they induce
geometry   holonomy (cellular Hannay angle) and the friction metric
omics      synthetic multi-omic time courses and rhythmicity inference
"""
from .cell import CLOCKS, COMPARTMENTS, LAYERS, Cell, CellSpec, make_generic_cell, reference_state
from .datasets import build_dataset, cosinor_table, dataset_provenance, reference_conditions
from .edits import (
                   commutator_coefficient,
                   commutator_move,
                   default_library,
                   edit_operator,
                   gain_generator,
                   lie_algebra_dim,
                   max_pairwise_commutator,
                   order_defect,
                   path_ordered_operator,
                   rewire_generator,
)
from .geometry import (
                   drive_loop,
                   excess_work,
                   friction_metric,
                   metric_kernel_dim,
                   path_length,
                   phasor_direction_cost,
                   quasi_static_state,
                   transport_cell,
                   transport_clock,
                   turnover_at,
)
from .omics import SamplingDesign, assign_clock, fit_cosinor, generate_dataset, simulate_trajectory
from .viability import (
                   ViabilityThresholds,
                   connected_components,
                   essential_fluxes,
                   hessian_is_pd,
                   spectral_abscissa,
                   viability_report,
                   winding_number,
)

__all__ = [
    "build_dataset", "cosinor_table", "dataset_provenance",
    "reference_conditions",
    "CLOCKS", "COMPARTMENTS", "LAYERS", "Cell", "CellSpec",
    "make_generic_cell", "reference_state",
    "commutator_coefficient", "commutator_move", "default_library",
    "edit_operator", "gain_generator", "lie_algebra_dim",
    "max_pairwise_commutator", "order_defect", "path_ordered_operator",
    "rewire_generator",
    "drive_loop", "excess_work", "friction_metric", "metric_kernel_dim",
    "path_length", "phasor_direction_cost", "quasi_static_state",
    "transport_cell", "transport_clock", "turnover_at",
    "SamplingDesign", "assign_clock", "fit_cosinor", "generate_dataset",
    "simulate_trajectory",
    "ViabilityThresholds", "connected_components", "essential_fluxes",
    "hessian_is_pd", "spectral_abscissa", "viability_report", "winding_number",
]

DATA_SOURCE = "synthetic"
