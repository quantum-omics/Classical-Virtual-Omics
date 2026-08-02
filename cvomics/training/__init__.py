"""
training/__init__.py  —  Package initializer for the hnn-omics training utilities.

Public API
----------
compute_composite_loss : six-term physics-informed composite loss
LOSS_WEIGHTS           : default loss weight dict
"""

from .losses import LOSS_WEIGHTS, compute_composite_loss

__all__ = ["compute_composite_loss", "LOSS_WEIGHTS"]
