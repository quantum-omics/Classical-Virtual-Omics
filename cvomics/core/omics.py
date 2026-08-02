"""
omics.py — synthetic multi-omic time-course generation.

Everything produced here is SYNTHETIC and labelled as such. No real expression
values are used, and nothing is presented as measured data. The purpose is a
proof of concept for the theory: the generator is the port-Hamiltonian cell
itself, so the ground truth (which modules were engaged, in which order, along
which path) is known exactly and the inverse problem is well posed.

What makes the output realistic rather than arbitrary:

  * three omic layers with layer-appropriate turnover (transcripts fastest,
    metabolites slowest), so the phase-cascade ordering emerges rather than
    being imposed;
  * circadian and redox rhythms of distinct period (24 h and 20 h) in the
    clock-bearing compartments only, with non-rhythmic pools carrying no phase;
  * log-normal multiplicative measurement noise, which is what abundance assays
    actually show, plus a per-layer detection floor;
  * sampling every 2 h over 48 h, matching a typical circadian design;
  * a modest number of replicates, so effect sizes and error bars are honest.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .cell import CLOCKS, LAYERS, Cell, reference_state


@dataclass
class SamplingDesign:
    """A circadian-style multi-omic sampling design."""

    duration_h: float = 48.0
    interval_h: float = 2.0
    n_replicate: int = 3
    noise_cv: float = 0.12         # multiplicative CV of the assay
    floor_frac: float = 0.02       # detection floor as a fraction of layer median
    seed: int = 0

    @property
    def times(self) -> np.ndarray:
        return np.arange(0.0, self.duration_h + 1e-9, self.interval_h)


def simulate_trajectory(cell: Cell, x0: np.ndarray, times: np.ndarray,
                        u: np.ndarray | None = None,
                        J: np.ndarray | None = None,
                        Rdiag: np.ndarray | None = None,
                        zeitgeber: bool = True,
                        entrain_h: float = 96.0) -> np.ndarray:
    """Deterministic port-Hamiltonian rollout, sampled at `times`.

    Two features are needed for the output to look like a real circadian
    experiment rather than a relaxation transient:

    ``zeitgeber``  the clock ports are driven PERIODICALLY at each clock's own
                   frequency, which is what an entraining light/feeding cycle
                   does. A passive cell has R >= 0, so without periodic drive
                   every oscillation decays and no sustained rhythm could be
                   measured -- the rhythm in real omics data is an entrained
                   steady state, not a free transient.

    ``entrain_h``  the run is started this many hours BEFORE t = 0 and the
                   pre-window is discarded, so sampling begins on the entrained
                   limit cycle instead of during the initial transient. This is
                   the standard practice of letting cultures equilibrate on a
                   light-dark schedule before the first harvest.
    """
    from scipy.integrate import solve_ivp

    u = None if u is None else np.asarray(u, float)
    n_clock = len(CLOCKS)
    periods = np.array(list(CLOCKS.values()), float)

    def u_of_t(t):
        if u is None:
            return None
        ut = u.copy()
        if zeitgeber and len(ut) >= 2 + n_clock:
            # port 2+ci drives clock ci at its own frequency
            for ci in range(n_clock):
                ut[2 + ci] = u[2 + ci] * np.cos(2 * np.pi * t / periods[ci])
        return ut

    def rhs(t, y):
        return cell.f(y, u=u_of_t(t), J=J, Rdiag=Rdiag)

    times = np.asarray(times, float)
    t_start = float(times[0]) - float(entrain_h)
    # Prepend the entrainment start only when it is strictly earlier than the
    # first requested sample; with entrain_h = 0 it would duplicate times[0] and
    # solve_ivp rejects a non-increasing t_eval.
    if t_start < times[0] - 1e-12:
        t_eval = np.concatenate([[t_start], times])
        n_drop = 1
    else:
        t_eval, n_drop = times, 0
    sol = solve_ivp(rhs, (t_start, float(times[-1])), np.asarray(x0, float),
                    t_eval=t_eval, rtol=1e-9, atol=1e-11, method="RK45")
    return sol.y.T[n_drop:]


def to_abundance(cell: Cell, X: np.ndarray, baseline: float = 100.0) -> np.ndarray:
    """Convert abundance DEVIATIONS to positive abundances on an assay scale.

    The model state is a deviation from the homeostatic set-point; an assay
    reports a positive quantity. We map deviation -> baseline * exp(deviation),
    which keeps values positive and makes the noise model multiplicative in the
    natural way.
    """
    q = np.asarray(X)[:, cell.sl_q]
    return baseline * np.exp(q)


def add_measurement_noise(A: np.ndarray, cell: Cell, design: SamplingDesign,
                          rng: np.random.Generator) -> np.ndarray:
    """Log-normal multiplicative noise plus a per-layer detection floor."""
    noisy = A * rng.lognormal(mean=-0.5 * design.noise_cv ** 2,
                              sigma=design.noise_cv, size=A.shape)
    for li in range(len(LAYERS)):
        cols = np.where(cell.layer_of == li)[0]
        if len(cols) == 0:
            continue
        floor = design.floor_frac * float(np.median(A[:, cols]))
        noisy[:, cols] = np.maximum(noisy[:, cols], floor)
    return noisy


def generate_dataset(cell: Cell, design: SamplingDesign,
                     condition: str = "reference",
                     u: np.ndarray | None = None,
                     J: np.ndarray | None = None,
                     Rdiag: np.ndarray | None = None,
                     x0: np.ndarray | None = None) -> dict:
    """One condition's multi-omic time course, with replicates.

    Returns a dict with the tidy long-form table plus the clean trajectory and
    the phasor coordinates (which an experiment would have to infer, but which
    we retain for validation).
    """
    rng = np.random.default_rng(design.seed)
    times = design.times
    x0 = reference_state(cell) if x0 is None else x0

    X = simulate_trajectory(cell, x0, times, u=u, J=J, Rdiag=Rdiag)
    A_clean = to_abundance(cell, X)

    rows = []
    for r in range(design.n_replicate):
        A = add_measurement_noise(A_clean, cell, design, rng)
        for ti, t in enumerate(times):
            for j in range(cell.spec.n_q):
                rows.append({
                    "condition": condition,
                    "replicate": r + 1,
                    "time_h": float(t),
                    "feature": cell.names[j],
                    "layer": LAYERS[cell.layer_of[j]],
                    "compartment": int(cell.comp_of[j]),
                    "abundance": float(A[ti, j]),
                    "data_source": "synthetic",
                })
    return {
        "table": rows,
        "times": times,
        "state": X,
        "abundance_clean": A_clean,
        "amplitudes": np.array([cell.amplitudes(x) for x in X]),
        "acrophases": np.array([cell.acrophases(x) for x in X]),
        "condition": condition,
    }


# ---------------------------------------------------------------------------
# rhythmicity inference (what an analyst would actually do with the table)
# ---------------------------------------------------------------------------

def fit_cosinor(times: np.ndarray, y: np.ndarray, period: float) -> dict:
    """Least-squares cosinor fit y ~ M + A cos(2 pi t / P - phi).

    Linear in (M, a, b) with A = hypot(a,b) and phi = atan2(b,a), so the fit is
    a single least-squares solve. This is the standard estimator for circadian
    amplitude and acrophase, and it is how a phasor coordinate would be
    recovered from a real assay.
    """
    w = 2 * np.pi / period
    Xd = np.column_stack([np.ones_like(times), np.cos(w * times), np.sin(w * times)])
    beta, *_ = np.linalg.lstsq(Xd, y, rcond=None)
    M, a, b = beta
    resid = y - Xd @ beta
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    ss_res = float(np.sum(resid ** 2))
    return {
        "mesor": float(M),
        "amplitude": float(np.hypot(a, b)),
        "acrophase": float(np.arctan2(b, a)),
        "r2": float(1 - ss_res / ss_tot) if ss_tot > 0 else 0.0,
        "period": float(period),
    }


def assign_clock(times: np.ndarray, y: np.ndarray,
                 clocks: dict[str, float] | None = None) -> dict:
    """Assign a pool to the clock whose period best explains its rhythm.

    Returns the winning clock, its cosinor fit, and the runner-up margin -- the
    data-driven version of the manuscript's rhythmicity gate, so clock
    membership is inferred rather than imposed.
    """
    clocks = clocks or CLOCKS
    fits = {name: fit_cosinor(times, y, P) for name, P in clocks.items()}
    order = sorted(fits.items(), key=lambda kv: -kv[1]["r2"])
    best_name, best = order[0]
    margin = best["r2"] - (order[1][1]["r2"] if len(order) > 1 else 0.0)
    return {"clock": best_name, "fit": best, "margin": float(margin), "all": fits}
