"""
cvomics.utils.checkpoints — load weights, or say why you cannot.

SPDX-License-Identifier: Apache-2.0
Copyright 2024-2026 Quantum Omics Foundation

``load_state_dict(..., strict=False)`` is the quiet failure mode of this
codebase: when a checkpoint was trained under a different state dimension, the
mismatched tensors are skipped and the model runs on *randomly initialised*
weights for those layers. Nothing raises, a figure is produced, and it is
indistinguishable from a correct one.

The helpers here refuse that. A dimension mismatch is reported with the tensors
that disagree, so the answer is either "retrain" or "use the right checkpoint",
never "a plot appeared, so it worked".
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

__all__ = ["checkpoint_state_dim", "load_checkpoint", "state_dict_of"]


def state_dict_of(obj: Any) -> dict:
    """Unwrap a torch save that may be a bare state dict or a training payload."""
    if isinstance(obj, dict):
        for key in ("model_state_dict", "state_dict", "model"):
            inner = obj.get(key)
            if isinstance(inner, dict):
                return inner
    return obj


def checkpoint_state_dim(state: dict, probe: str = "r_net.net.0.weight") -> int | None:
    """Input dimension the checkpoint was trained at, or None if unreadable."""
    t = state.get(probe)
    if t is None or not hasattr(t, "shape") or len(t.shape) < 2:
        return None
    return int(t.shape[1])


def load_checkpoint(model, path: str | Path, *, strict: bool = True):
    """Load weights into ``model``, raising a directed error on a mismatch.

    Parameters
    ----------
    strict : keep True. Passing False silently leaves mismatched layers at
             their random initialisation, which produces plausible-looking and
             completely meaningless output.
    """
    import torch

    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"checkpoint not found: {path}")

    state = state_dict_of(torch.load(path, map_location="cpu", weights_only=False))

    ckpt_dim = checkpoint_state_dim(state)
    model_dim = None
    own = model.state_dict()
    probe = "r_net.net.0.weight"
    if probe in own and len(own[probe].shape) >= 2:
        model_dim = int(own[probe].shape[1])

    if ckpt_dim is not None and model_dim is not None and ckpt_dim != model_dim:
        raise ValueError(
            f"checkpoint/model dimension mismatch for {path.name}\n"
            f"  checkpoint was trained with state dimension {ckpt_dim}\n"
            f"  the model built here has state dimension  {model_dim}\n"
            f"  This checkpoint predates the current state layout. Retrain it\n"
            f"  (experiments/foundation/codes/run_real.sh) or load a checkpoint\n"
            f"  trained at {model_dim}. Loading it with strict=False would leave\n"
            f"  the mismatched layers randomly initialised and the figure\n"
            f"  meaningless."
        )

    model.load_state_dict(state, strict=strict)
    return model
