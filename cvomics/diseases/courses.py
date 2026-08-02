"""
courses.py — disease courses as words, and the quantities a course carries.

A disease course is an ordered word in the six generators of ``generators.py``
applied to a reference twin. This module supplies:

  * ``apply_word`` / ``prefixes``  -- the word and all of its prefixes, so that
    prefix admissibility can be checked at every stage rather than only at the
    endpoint;
  * ``order_defect_twin``          -- the distance between the two orders of a
    two-letter word, measured on the whole quadruple;
  * ``clipping_defect``            -- the closed form of the turnover-floor
    commutator and its direct numerical evaluation;
  * ``span_residual``              -- how much of a displacement lies OUTSIDE
    the linear span of the generators' first-order directions;
  * ``viability_of_twin``          -- the viability report for a deformed twin;
  * ``essential_flux_of``          -- the V3 quantity, used to locate the
    codimension-one wall.

Everything here operates on the synthetic twin. No quantity computed in this
module is a measurement of any biological sample.
"""
from __future__ import annotations

import numpy as np

from cvomics.core import ViabilityThresholds, viability_report

from .generators import Generator, Twin

# ---------------------------------------------------------------------------
# words and prefixes
# ---------------------------------------------------------------------------

def apply_word(twin: Twin, word: list[tuple[Generator, float]]) -> Twin:
    """Apply the letters left to right, earliest-acquired first."""
    out = twin
    for gen, s in word:
        out = gen.apply(out, s)
    return out


def prefixes(twin: Twin, word: list[tuple[Generator, float]]) -> list[Twin]:
    """The twin after 0, 1, ..., n letters: every intermediate stage."""
    out = [twin]
    cur = twin
    for gen, s in word:
        cur = gen.apply(cur, s)
        out.append(cur)
    return out


def order_defect_twin(twin: Twin, a: Generator, b: Generator, s: float) -> float:
    """|| (a then b)·S - (b then a)·S || over the whole quadruple."""
    ab = b.apply(a.apply(twin, s), s)
    ba = a.apply(b.apply(twin, s), s)
    return ab.distance(ba)


def commutator_word(twin: Twin, a: Generator, b: Generator, t: float) -> Twin:
    """Induce a, induce b, withdraw a, withdraw b: net intensity zero."""
    return apply_word(twin, [(a, t), (b, t), (a, -t), (b, -t)])


# ---------------------------------------------------------------------------
# the turnover floor
# ---------------------------------------------------------------------------

def clipping_defect_closed_form(r: float, b: float, c: float) -> float:
    """min(c, b - r) for r < b, and 0 for r >= b.

    This is Eq. (di_clipping) of the manuscript, restated here so the suite can
    check it numerically rather than re-derive it.
    """
    return float(min(c, b - r)) if r < b else 0.0


def clipping_defect_direct(r: float, b: float, c: float) -> float:
    """(l_c o l_{-b})(r) - (l_{-b} o l_c)(r), evaluated by applying the maps."""
    loss = max(r - b, 0.0)
    gain_after_loss = max(loss + c, 0.0)
    gain = max(r + c, 0.0)
    loss_after_gain = max(gain - b, 0.0)
    return float(gain_after_loss - loss_after_gain)


# ---------------------------------------------------------------------------
# reachability outside the linear span
# ---------------------------------------------------------------------------

def first_order_direction(twin: Twin, gen: Generator, eps: float = 1e-5) -> np.ndarray:
    """d/ds (gen applied at s)·S at s = 0, flattened over the quadruple."""
    plus = gen.apply(twin, eps)
    minus = gen.apply(twin, -eps)
    base = twin.blocks()
    dp, dm = plus.blocks(), minus.blocks()
    return np.concatenate([((dp[k] - dm[k]) / (2 * eps)).ravel() for k in base])


def displacement_vector(twin: Twin, other: Twin) -> np.ndarray:
    a, b = twin.blocks(), other.blocks()
    return np.concatenate([(b[k] - a[k]).ravel() for k in a])


def span_residual(twin: Twin, gens: list[Generator],
                  displaced: Twin, eps: float = 1e-5) -> dict:
    """Fraction of a displacement lying outside the generators' linear span.

    The additive account of a course says the endpoint is a weighted sum of the
    single-generator directions, so it can only ever reach the linear span of
    those directions. A displacement with a nonzero component orthogonal to that
    span is, by construction, outside anything the additive account can produce.
    """
    D = np.column_stack([first_order_direction(twin, g, eps) for g in gens])
    Q, _ = np.linalg.qr(D)
    v = displacement_vector(twin, displaced)
    nv = float(np.linalg.norm(v))
    if nv < 1e-30:
        return {"norm": 0.0, "in_span": 0.0, "out_of_span": 0.0,
                "out_of_span_fraction": 0.0, "span_dim": int(Q.shape[1])}
    proj = Q @ (Q.T @ v)
    out = v - proj
    return {
        "norm": nv,
        "in_span": float(np.linalg.norm(proj)),
        "out_of_span": float(np.linalg.norm(out)),
        "out_of_span_fraction": float(np.linalg.norm(out) / nv),
        "span_dim": int(np.linalg.matrix_rank(D, tol=1e-10)),
    }


# ---------------------------------------------------------------------------
# viability of a deformed twin
# ---------------------------------------------------------------------------

class installed:
    """Temporarily install a deformed twin's H and G onto its reference cell.

    ``cvomics.core`` reads the storage stiffness and the port matrix off the Cell
    object and accepts only J and R as overrides, so a P5 (set-point) or P6
    (drive) lesion would otherwise never reach a simulated course and the
    lesioned condition would come out identical to the reference. This context
    manager installs the deformed objects for the duration of the call and
    restores them afterwards.

        with installed(twin):
            ds = generate_dataset(twin.cell, design, ..., J=twin.J,
                                  Rdiag=twin.Rdiag)
    """

    def __init__(self, twin: Twin):
        self.twin = twin

    def __enter__(self):
        c = self.twin.cell
        self._Kq, self._G = c.Kq, c.G
        c.Kq, c.G = self.twin.Kq, self.twin.G
        return self.twin

    def __exit__(self, *exc):
        c = self.twin.cell
        c.Kq, c.G = self._Kq, self._G
        return False


def essential_flux_of(twin: Twin, x: np.ndarray, comp: int) -> float:
    """Sustained throughput of one compartment under the twin's own drive.

    This is the V3 quantity of the manuscript evaluated on a deformed twin: the
    norm of the abundance-block velocity restricted to the compartment. Two
    antagonistic lesions competing for the same pools can cancel this
    throughput, and where it vanishes the V3 wall passes.
    """
    cell = twin.cell
    gH = np.zeros(cell.n)
    gH[cell.sl_q] = twin.Kq @ np.asarray(x, float)[cell.sl_q]
    zb = np.asarray(x, float)[cell.sl_z].reshape(-1, 2)
    gH[cell.sl_z] = (cell.kz[:, None] * zb).ravel()
    dx = (twin.J - np.diag(twin.Rdiag + cell.Ramp)) @ gH + twin.G @ twin.u
    idx = np.where(cell.comp_of == comp)[0]
    return float(np.linalg.norm(dx[idx]))


def viability_of_twin(twin: Twin, x: np.ndarray,
                      th: ViabilityThresholds | None = None) -> dict:
    """V1--V4 for a deformed twin, using its own J, R and drive."""
    cell = twin.cell
    saved_Kq = cell.Kq
    try:
        cell.Kq = twin.Kq
        rep = viability_report(cell, x, J=twin.J, Rdiag=twin.Rdiag, th=th,
                               u=twin.u)
    finally:
        cell.Kq = saved_Kq
    return rep
