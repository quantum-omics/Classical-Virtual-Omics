"""
edits.py — the edit group, the module library, and the perturbation series.

Two inequivalent ways to deform a cell are implemented side by side, because
the manuscript's central algebraic claim is precisely that they differ:

  ADDITIVE (the formulation proved trivial)
      S -> S_0 + sum_a w_a dS_a      subject to class constraints
      Commutative: the endpoint depends only on the total weight vector.

  CONGRUENCE (the edit group)
      S -> E . S = (E J E^T, E R E^T, H o E^-1, E G),   E = expm(sum_a c_a X_a)
      Passivity is AUTOMATIC for every invertible E -- no projection, no
      feasibility check -- but composition does not commute, so the order of
      interventions matters and the leading discrepancy is the Lie bracket.

Module generators come in two families, and the distinction is the whole point:

  GAIN modules      X diagonal, supported on ONE compartment.
                    Diagonal matrices commute => library abelian => order-blind.

  REWIRING modules  X off-diagonal, moving flux BETWEEN two compartments and
                    sharing nodes with other modules.
                    => non-vanishing brackets => order-dependent, and
                       bracket-generating.
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import expm

from .cell import Cell

# ---------------------------------------------------------------------------
# generators
# ---------------------------------------------------------------------------

def gain_generator(cell: Cell, comp: int, scale: float = 1.0) -> np.ndarray:
    """Diagonal generator: rescale the abundance nodes of one compartment."""
    X = np.zeros((cell.n, cell.n))
    idx = np.where(cell.comp_of == comp)[0]
    X[idx, idx] = scale
    return X


def rewire_generator(cell: Cell, comp_a: int, comp_b: int,
                     n_edge: int = 4, scale: float = 1.0,
                     seed: int = 0) -> np.ndarray:
    """Off-diagonal generator: redirect flux between two compartments.

    Built antisymmetric on the chosen node pairs, which keeps the generated
    congruence orthogonal-like and the edit interpretable as a rotation of flux
    from one compartment into another.
    """
    rng = np.random.default_rng(seed)
    X = np.zeros((cell.n, cell.n))
    ia = np.where(cell.comp_of == comp_a)[0]
    ib = np.where(cell.comp_of == comp_b)[0]
    if len(ia) == 0 or len(ib) == 0:
        return X
    for _ in range(n_edge):
        i, j = int(rng.choice(ia)), int(rng.choice(ib))
        X[i, j] += 1.0
        X[j, i] -= 1.0
    nrm = np.linalg.norm(X)
    return scale * X / nrm if nrm > 0 else X


def default_library(cell: Cell, kind: str = "gain") -> dict[str, np.ndarray]:
    """A small interpretable module library.

    kind='gain'    -> disjoint-compartment gain modules (abelian; order-blind)
    kind='rewire'  -> overlapping rewiring modules (non-abelian)
    """
    if kind == "gain":
        return {
            "M1_energy_gain":      gain_generator(cell, 2, 1.0),
            "M2_clock_gain":       gain_generator(cell, 0, 1.0),
            "M3_redox_gain":       gain_generator(cell, 1, 1.0),
            "M4_signalling_gain":  gain_generator(cell, 3, 1.0),
        }
    if kind == "rewire":
        # NOTE the shared compartments: modules overlap on purpose.
        return {
            "R1_clock_to_energy":   rewire_generator(cell, 0, 2, seed=1),
            "R2_energy_to_signal":  rewire_generator(cell, 2, 3, seed=2),
            "R3_redox_to_energy":   rewire_generator(cell, 1, 2, seed=3),
        }
    raise ValueError(f"unknown library kind {kind!r}")


# ---------------------------------------------------------------------------
# the congruence (edit-group) action
# ---------------------------------------------------------------------------

def congruence(cell: Cell, E: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Apply E . S. Returns ``(J_edited, R_edited_full, E)``.

    Note what the second element is, because it is easy to misread: it is the
    FULL matrix ``E R E^T``, which is generally NOT diagonal even though the
    unedited R is. Nothing here projects it back onto a diagonal. A caller that
    needs a diagonal turnover vector -- as ``cvomics.atlas`` does, since the twin's
    dynamics take ``Rdiag`` -- must take ``np.diag(...)`` of it itself and
    decide what to do with the discarded off-diagonal part; ``cvomics.atlas`` clips
    the diagonal at zero and re-zeroes the phasor block so that ker R stays
    exactly the phasor block. The third element is the congruence transform E
    itself, returned for convenience, not a port or stiffness matrix.

    H transforms by E^-1 and is not returned.

    Admissibility is preserved identically:
      (E J E^T)^T = -E J E^T           (skew-symmetry survives congruence)
      v^T E R E^T v = ||R^{1/2} E^T v||^2 >= 0   (the PSD cone survives)
    """
    J = E @ cell.J0 @ E.T
    Rfull = E @ np.diag(cell.Rdiag) @ E.T
    return J, Rfull, E


def edit_operator(generators: list[np.ndarray], coeffs: np.ndarray) -> np.ndarray:
    """E = expm(sum_a c_a X_a): the SIMULTANEOUS (single-shot) edit."""
    X = sum(c * G for c, G in zip(coeffs, generators))
    return expm(X)


def path_ordered_operator(generators: list[np.ndarray],
                          schedule: list[tuple[int, float]]) -> np.ndarray:
    """E = P exp int X ds, realised as an ordered product of module steps.

    `schedule` is a list of (module_index, intensity) applied left to right, so
    that ``[(0, s), (1, s)]`` means "module 0 first, then module 1".
    This is the path-ordered (Dyson) exponential of the manuscript.
    """
    E = np.eye(generators[0].shape[0])
    for idx, s in schedule:
        E = expm(s * generators[idx]) @ E
    return E


def order_defect(cell: Cell, X: np.ndarray, Y: np.ndarray, s: float) -> float:
    """|| S.(X then Y) - S.(Y then X) || on the interconnection block.

    Theory: this vanishes identically iff [X,Y] = 0, and otherwise grows as
    s^2 with coefficient ||[X,Y] J + J [X,Y]^T||.
    """
    Exy = expm(s * Y) @ expm(s * X)
    Eyx = expm(s * X) @ expm(s * Y)
    Jxy = Exy @ cell.J0 @ Exy.T
    Jyx = Eyx @ cell.J0 @ Eyx.T
    return float(np.linalg.norm(Jxy - Jyx))


def commutator_coefficient(cell: Cell, X: np.ndarray, Y: np.ndarray) -> float:
    """Predicted leading coefficient of the order defect, ||[X,Y]J + J[X,Y]^T||."""
    K = X @ Y - Y @ X
    return float(np.linalg.norm(K @ cell.J0 + cell.J0 @ K.T))


# ---------------------------------------------------------------------------
# Lie algebra generated by a library
# ---------------------------------------------------------------------------

def lie_algebra_dim(generators: list[np.ndarray], tol: float = 1e-9,
                    max_dim: int = 400) -> int:
    """Dimension of the Lie algebra generated by the given matrices.

    Iterated brackets are added to an orthonormal basis (Gram-Schmidt in the
    flattened matrix space) until closure or the cap is reached.
    """
    basis: list[np.ndarray] = []

    def add(M: np.ndarray) -> bool:
        v = M.astype(float).ravel().copy()
        n0 = np.linalg.norm(v)
        if n0 < 1e-14:
            return False
        for b in basis:
            v -= (v @ b) * b
        if np.linalg.norm(v) > tol * n0:
            basis.append(v / np.linalg.norm(v))
            return True
        return False

    frontier = [G for G in generators if add(G)]
    while frontier and len(basis) < max_dim:
        new = []
        for A in frontier:
            for B in generators:
                K = A @ B - B @ A
                if add(K):
                    new.append(K)
        frontier = new
    return len(basis)


def max_pairwise_commutator(generators: list[np.ndarray]) -> float:
    """Largest ||[X_a, X_b]|| over the library. Zero <=> abelian."""
    worst = 0.0
    for a in range(len(generators)):
        for b in range(a + 1, len(generators)):
            K = generators[a] @ generators[b] - generators[b] @ generators[a]
            worst = max(worst, float(np.linalg.norm(K)))
    return worst


def commutator_move(generators: list[np.ndarray], i: int, j: int,
                    t: float) -> np.ndarray:
    """The net-zero-intensity protocol: induce i, induce j, withdraw i, withdraw j.

    Total intensity of every module is zero, so the additive account predicts no
    change at all; the group account predicts a displacement expm(t^2 [X_i,X_j]).
    """
    Xi, Xj = generators[i], generators[j]
    return (expm(-t * Xj) @ expm(-t * Xi) @ expm(t * Xj) @ expm(t * Xi))
