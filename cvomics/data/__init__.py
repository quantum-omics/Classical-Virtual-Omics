"""
data/__init__.py  —  Package initializer for the hnn-omics data pipeline.

Public API
----------
generate_multi_omics()    : main data generator (synthetic, biologically grounded)
detect_all_layers()       : Lomb-Scargle rhythmicity gate
assemble_two_layer_state(): two-layer state (abundance + gated phasors)
build_biological_graph()  : sparse biological adjacency
compute_plv_prior()       : phase-locking value prior (weak regularizer)
verify_conservation()     : stoichiometric conservation check

Data Adapter (future)
---------------------
When real circadian multi-omics data (e.g., MATS, CYCLOPS, CircaDB) becomes
available, replace `generate_multi_omics` with `load_real_omics()` from
data_adapter.py while keeping all downstream interfaces identical.
The contract is that both return the same dict schema (keys: 't', 'expression',
'k_deg', 'rhythmic_mask', 'acrophase_true', 'node_class', 'u', 'state_labels',
'layer_config', 'omega_clock', 'conservation', 'dt').
"""

from .bio_graph import (
    build_biological_graph,
    compute_plv_prior,
    print_graph_summary,
)
from .omics_data_generator import (
    CLOCK_FREQ,
    CONSERVATION_GROUPS,
    DT,
    LAYER_CONFIG,
    generate_multi_omics,
    get_layer_slices,
    get_total_nodes,
)
from .rhythmicity_gate import (
    detect_all_layers,
    detect_rhythmicity,
    summarise_rhythmicity,
)
from .two_layer_state import (
    assemble_two_layer_state,
    verify_conservation,
)

__all__ = [
    # Generator
    "generate_multi_omics",
    "get_total_nodes",
    "get_layer_slices",
    "LAYER_CONFIG",
    "CONSERVATION_GROUPS",
    "CLOCK_FREQ",
    "DT",
    # Rhythmicity gate
    "detect_all_layers",
    "detect_rhythmicity",
    "summarise_rhythmicity",
    # State assembly
    "assemble_two_layer_state",
    "verify_conservation",
    # Biological graph
    "build_biological_graph",
    "compute_plv_prior",
    "print_graph_summary",
]
