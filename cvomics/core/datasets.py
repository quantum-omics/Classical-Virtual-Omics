"""
cvomics.core.datasets — named synthetic multi-omic datasets.

SPDX-License-Identifier: Apache-2.0
Copyright 2024-2026 Quantum Omics Foundation

Diverse matched multi-omic time courses — several conditions, several layers,
dense circadian sampling, known ground truth — do not exist publicly at the
coverage these analyses need. The theory, atlas and diseases manuscripts
therefore run on synthetic data, and say so.

That is a deliberate design, not a fallback. The generator *is* the twin, so
the ground truth is known exactly: which modules were engaged, at what
intensity, in what order. A framework claim becomes a numerical prediction that
can fail, rather than an assertion. Nothing here is a measurement, and no number
produced from these builders describes a real cell, tissue or patient.

This module is the single home for those datasets. Before it existed, each suite
carried its own copy of the condition-building and cosinor-table code; they
drifted, and a change to the reference condition had to be made three times.

Builders
--------
reference_conditions   the four theory conditions: reference, specialised,
                       disease, clock_arrest
build_dataset          run a set of conditions into one tidy long-form table
cosinor_table          per-feature cosinor fit and clock assignment
dataset_provenance     the block every results file should carry

Every table carries a ``data_source`` column reading ``"synthetic"``, so a
downstream reader cannot mistake it for a measurement.
"""

from __future__ import annotations

from typing import Any, Mapping

import numpy as np
import pandas as pd

from cvomics.core.cell import (
    LAYERS,
    Cell,
    make_generic_cell,
    reference_state,
)
from cvomics.core.edits import default_library, edit_operator
from cvomics.core.omics import (
    SamplingDesign,
    assign_clock,
    generate_dataset,
)
from cvomics.core.viability import viability_report

__all__ = [
    "build_dataset",
    "cosinor_table",
    "dataset_provenance",
    "reference_conditions",
]

#: A condition is the keyword payload ``generate_dataset`` expects: a drive
#: ``u``, an optional routing override ``J``, an optional dissipation override
#: ``Rdiag``, and an initial state ``x0``.
Condition = dict[str, Any]


def reference_conditions(cell: Cell | None = None) -> dict[str, Condition]:
    """The four conditions the theory manuscript characterises.

    reference     the generic twin under nominal drive
    specialised   a modest viable rewiring edit — a cell type
    disease       a severe turnover lesion, scaled to actually cross a
                  viability threshold (a "disease" that stays viable tests
                  nothing)
    clock_arrest  clock amplitude driven below the V2 threshold, approaching
                  the codimension-two amplitude-death stratum
    """
    cell = make_generic_cell() if cell is None else cell
    rews = list(default_library(cell, "rewire").values())
    x0 = reference_state(cell)
    nom = np.ones(cell.G.shape[1])

    conds: dict[str, Condition] = {}
    conds["reference"] = dict(u=nom.copy(), J=None, Rdiag=None, x0=x0.copy())

    E = edit_operator([rews[0]], np.array([0.35]))
    conds["specialised"] = dict(u=nom.copy(), J=E @ cell.J0 @ E.T,
                                Rdiag=None, x0=x0.copy())

    Rd = cell.Rdiag.copy()
    Rd[np.where(cell.comp_of == 2)[0]] *= 12.0
    conds["disease"] = dict(u=3.0 * nom, J=None, Rdiag=Rd, x0=1.6 * x0)

    x_arr = x0.copy()
    x_arr[cell.sl_z] *= 0.06          # amplitude 0.06 < a_min = 0.15, so V2 fails
    conds["clock_arrest"] = dict(u=nom.copy(), J=None, Rdiag=None, x0=x_arr)
    return conds


def build_dataset(conditions: Mapping[str, Condition],
                  cell: Cell | None = None,
                  design: SamplingDesign | None = None,
                  ) -> tuple[pd.DataFrame, dict[str, dict]]:
    """Run every condition and return (tidy table, per-condition viability).

    The table is long-form — one row per (condition, replicate, time, feature) —
    which is the shape a analyst would receive from an assay, and the shape the
    downstream cosinor fit expects.
    """
    cell = make_generic_cell() if cell is None else cell
    design = SamplingDesign() if design is None else design

    frames, meta = [], {}
    for name, kw in conditions.items():
        ds = generate_dataset(cell, design, condition=name, **kw)
        frames.append(pd.DataFrame(ds["table"]))
        vr = viability_report(cell, kw["x0"], J=kw.get("J"), Rdiag=kw.get("Rdiag"))
        meta[name] = {
            "viable": vr["viable"],
            "V1": vr["V1"], "V2": vr["V2"], "V3": vr["V3"], "V4": vr["V4"],
            "alpha": vr["alpha"], "amp_min": vr["amp_min"],
            "flux_min": vr["flux_min"], "power": vr["power"],
        }
    return pd.concat(frames, ignore_index=True), meta


def cosinor_table(df: pd.DataFrame, condition: str = "reference",
                  log: bool = True) -> pd.DataFrame:
    """Per-feature cosinor fit and clock assignment for one condition.

    Replicates are averaged per timepoint, then fitted. With ``log=True`` the
    fit is on the log scale, which is where multiplicative assay noise is
    additive and where a fold-change reads as a constant amplitude.
    """
    sub_all = df[df.condition == condition]
    rows = []
    for feat, sub in sub_all.groupby("feature", sort=False):
        agg = sub.groupby("time_h")["abundance"].mean()
        t = agg.index.to_numpy(float)
        y = agg.to_numpy(float)
        y = np.log(y) if log else y
        res = assign_clock(t, y)
        fit = res["fit"]
        rows.append({
            "feature": feat,
            "layer": sub["layer"].iloc[0],
            "compartment": int(sub["compartment"].iloc[0]),
            "clock": res["clock"],
            "period": fit["period"],
            "amplitude": fit["amplitude"],
            "acrophase_rad": fit["acrophase"],
            "acrophase_h": (fit["acrophase"] % (2 * np.pi)) / (2 * np.pi) * fit["period"],
            "r2": fit["r2"],
            "margin": res["margin"],
        })
    return pd.DataFrame(rows)


def dataset_provenance(design: SamplingDesign, cell: Cell,
                       n_conditions: int) -> dict[str, Any]:
    """The provenance block a results file should carry alongside its numbers.

    Records the sampling design in full — including the entrainment window,
    which is a modelling choice that changes the answer and is easy to omit.
    """
    import inspect

    from cvomics.core.omics import simulate_trajectory

    entrain_default = inspect.signature(simulate_trajectory).parameters["entrain_h"].default
    return {
        "data_source": "synthetic",
        "generator": "cvomics.core — the port-Hamiltonian twin itself",
        "design": {
            "duration_h": design.duration_h,
            "interval_h": design.interval_h,
            "n_timepoints": int(len(design.times)),
            "n_replicate": design.n_replicate,
            "noise_cv": design.noise_cv,
            "floor_frac": design.floor_frac,
            "entrain_h": float(entrain_default),
            "seed": design.seed,
        },
        "cell": {
            "n": int(cell.spec.n_q),
            "n_layers": len(LAYERS),
            "clocks": dict(zip(("circadian", "redox"), [24.0, 20.0])),
        },
        "n_conditions": n_conditions,
    }
