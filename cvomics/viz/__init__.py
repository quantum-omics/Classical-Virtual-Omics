"""
cvomics.viz — figure primitives with geometric self-audit.

SPDX-License-Identifier: Apache-2.0
Copyright 2024-2026 Quantum Omics Foundation

``blockdiagram`` builds declarative block-and-arrow diagrams and refuses to
write a figure that fails its layout audit — overlapping labels, a connector
crossing a block it does not join, text wider than its box. Each check encodes
a defect that reached print before it was added, so it cannot recur silently.
"""

from cvomics.viz.blockdiagram import (
    FS_BODY,
    FS_NOTE,
    FS_TITLE,
    PALETTE,
    Diagram,
)

__all__ = ["Diagram", "PALETTE", "FS_TITLE", "FS_BODY", "FS_NOTE"]
