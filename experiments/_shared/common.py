"""
experiments._shared.common — cross-suite experiment glue.

SPDX-License-Identifier: Apache-2.0
Copyright 2024-2026 Quantum Omics Foundation

The single home for experiment *plumbing* shared by the four suites:

  * the output-path convention, so no script hard-codes ``../figs``
  * the shared raw-data cache, re-exported from ``cvomics.io``
  * run headers that record seed, versions and data provenance in each result
  * deterministic seeding

Reusable *science* does not live here. It lives in the installed
``cvomics`` package and is imported. If you find yourself writing a
function here that another suite would want to call for its own sake, it
belongs in the package instead — see CONTRIBUTING.md.
"""

from __future__ import annotations

import json
import os
import platform
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np

from cvomics.io.cache import cache_dir, check_cache, repo_root

__all__ = [
    "CACHE",
    "EXPERIMENTS",
    "ROOT",
    "cache_dir",
    "check_cache",
    "figs_dir",
    "results_dir",
    "run_header",
    "seed_everything",
    "suite_dir",
    "write_result",
]

ROOT = repo_root()
EXPERIMENTS = ROOT / "experiments"
CACHE = cache_dir()


def suite_dir(suite: str) -> Path:
    """Return ``experiments/<suite>``, checking it exists."""
    d = EXPERIMENTS / suite
    if not d.is_dir():
        raise FileNotFoundError(f"no such experiment suite: {d}")
    return d


def results_dir(suite: str) -> Path:
    """Return (and create) the results directory for a suite."""
    d = suite_dir(suite) / "results"
    d.mkdir(parents=True, exist_ok=True)
    return d


def figs_dir(suite: str) -> Path:
    """Return (and create) the figure directory for a suite.

    Figures are written next to the suite that produces them. The manuscript
    sources declare ``\\graphicspath{{./}{./figs/}}``, so a manuscript picks
    up its figures from its own ``figs/`` with no path prefix in any
    ``\\includegraphics`` call.
    """
    d = suite_dir(suite) / "figs"
    d.mkdir(parents=True, exist_ok=True)
    return d


def seed_everything(seed: int = 0) -> int:
    """Seed numpy and, when present, torch. Returns the seed for the record."""
    np.random.seed(seed)
    try:
        import torch

        torch.manual_seed(seed)
        torch.cuda.manual_seed_all(seed)
    except ImportError:
        pass
    return seed


def _git_commit() -> str:
    """Short commit hash, or "unknown" outside a git checkout."""
    try:
        out = subprocess.run(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=ROOT, capture_output=True, text=True, timeout=5,
        )
        return out.stdout.strip() or "unknown"
    except (OSError, subprocess.SubprocessError):
        return "unknown"


def run_header(suite: str, script: str, seed: int = 0,
               data_source: str = "synthetic") -> dict[str, Any]:
    """Return the provenance block stamped into every results file.

    ``data_source`` must be stated explicitly. The theory, atlas and diseases
    suites are driven by the twin's own generator and are ``"synthetic"``; the
    foundation suite reads measurements and is ``"real"``. Recording it in the
    results file means a number can never be quoted without its provenance.
    """
    if data_source not in ("synthetic", "real", "mixed"):
        raise ValueError(f"data_source must be synthetic|real|mixed, got {data_source!r}")
    import cvomics

    return {
        "suite": suite,
        "script": script,
        "seed": seed,
        "data_source": data_source,
        "cvomics_version": cvomics.__version__,
        "git_commit": _git_commit(),
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "numpy": np.__version__,
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }


def write_result(suite: str, name: str, payload: dict[str, Any], *,
                 script: str = "", seed: int = 0,
                 data_source: str = "synthetic") -> Path:
    """Write a results JSON with its provenance header attached.

    Every numeric literal quoted in a manuscript must round-trip to a value in
    one of these files — the number guard (``scripts/check_numbers.py``)
    enforces it. Writing results through one function keeps the guard's job
    well defined.
    """
    out = results_dir(suite) / (name if name.endswith(".json") else f"{name}.json")
    body = {
        "_provenance": run_header(suite, script or name, seed, data_source),
        **payload,
    }
    out.write_text(json.dumps(body, indent=2, default=_json_default) + "\n")
    return out


def _json_default(o: Any) -> Any:
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(f"not JSON-serialisable: {type(o)}")
