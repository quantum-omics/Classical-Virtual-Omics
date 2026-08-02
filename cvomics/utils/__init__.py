"""
utils/__init__.py  —  Package initializer for the hnn-omics utilities.

Public API
----------
CascadePredictor       : Falsifiable G→P phase-cascade test
verify_passivity       : Passivity invariant check (Ḣ|_{u=0} ≤ 0)
evaluate_edge_recovery : Held-out edge AUROC above chance
evaluate_held_out_perturbation : Perturbation forecasting RMSE
print_validation_report: Formatted validation summary
"""

from .cascade_predictor import CascadePredictor
from .checkpoints import checkpoint_state_dim, load_checkpoint, state_dict_of
from .number_guard import GuardConfig, check_numbers, run_guard
from .validation import (
    evaluate_edge_recovery,
    evaluate_held_out_perturbation,
    print_validation_report,
    verify_passivity,
)

__all__ = [
    "CascadePredictor",
    "load_checkpoint", "checkpoint_state_dim", "state_dict_of",
    "GuardConfig", "check_numbers", "run_guard",
    "verify_passivity",
    "evaluate_edge_recovery",
    "evaluate_held_out_perturbation",
    "print_validation_report",
]
