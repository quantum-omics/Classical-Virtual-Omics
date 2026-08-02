"""
protocols.py — the four-arm ordering assay and the reachability measurements.

All quantities computed here are properties of the SYNTHETIC twin. They are not
measurements of cells, and the wet-lab experiments the manuscript proposes have
not been performed.

The assay implements Sec.~\\ref{sec:proposal_ordering} of the atlas manuscript
literally: four arms at MATCHED TOTAL DOSE and MATCHED TOTAL EXPOSURE,

    arm X    : exp(s_tot X)                      single module, full dose
    arm Y    : exp(s_tot Y)                      single module, full dose
    arm XY   : exp((s_tot/2) Y) exp((s_tot/2) X) X first, then Y
    arm YX   : exp((s_tot/2) X) exp((s_tot/2) Y) Y first, then X

so that every arm delivers total intensity ``s_tot`` over the same window and
the only difference between the two sequential arms is which letter came first.
The contrast statistic is Eq.~(eq:at_contrast) of the manuscript, evaluated both
on the twin's interconnection block and on the atlas coordinate vector
Eq.~(eq:at_coords).
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import expm

from cvomics.core.cell import Cell, reference_state
from cvomics.core.viability import spectral_abscissa

from .library import LIBRARY, atlas_library, module, target_overlap

# ---------------------------------------------------------------------------
# atlas coordinates: the observable vector O(S) of Eq. (eq:at_coords)
# ---------------------------------------------------------------------------

def atlas_coords(cell: Cell, J: np.ndarray, Rdiag: np.ndarray,
                 x: np.ndarray) -> np.ndarray:
    """O(S) = (V1 margin, clock amplitudes, per-compartment cost, acrophases).

    This is the finite vector of dynamical summaries the manuscript locates an
    atlas entry by. The ordering contrast is evaluated on it because that is
    what an experiment could see, as opposed to the full operator.
    """
    alpha = spectral_abscissa(cell, J=J, Rdiag=Rdiag)
    amps = cell.amplitudes(x)
    acro = cell.acrophases(x)
    gH = cell.gradH(x)
    cost = []
    for c in range(int(cell.comp_of.max()) + 1):
        idx = np.where(cell.comp_of == c)[0]
        cost.append(float(gH[idx] @ (Rdiag[idx] * gH[idx])))
    return np.concatenate([[alpha], amps, np.array(cost), acro])


def _edited(cell: Cell, E: np.ndarray) -> tuple:
    """(J', Rdiag') after a congruence edit, with ker R preserved."""
    J = E @ cell.J0 @ E.T
    Rfull = E @ np.diag(cell.Rdiag) @ E.T
    Rdiag = np.clip(np.diag(Rfull), 0.0, None)
    Rdiag[cell.sl_z] = 0.0
    return J, Rdiag


# ---------------------------------------------------------------------------
# the four-arm assay
# ---------------------------------------------------------------------------

def four_arm_assay(cell: Cell, X: np.ndarray, Y: np.ndarray,
                   s_tot: float, lib: dict | None = None) -> dict:
    """Run the four matched-dose arms and return every contrast.

    ``order_defect_J``   operator-level defect on the interconnection block,
                         the quantity Theorem (thm:at_order) predicts.
    ``order_defect_O``   observable-level defect on the atlas coordinate
                         vector, the quantity Eq.~(eq:at_contrast) defines.
    ``single_vs_seq``    how far each single-module arm is from the sequential
                         arms at the same total dose, which is what makes the
                         two sequential arms a controlled comparison rather
                         than a dose comparison.
    """
    h = 0.5 * s_tot
    E_X = expm(s_tot * X)
    E_Y = expm(s_tot * Y)
    E_XY = expm(h * Y) @ expm(h * X)         # X first, then Y
    E_YX = expm(h * X) @ expm(h * Y)         # Y first, then X

    x0 = reference_state(cell)
    arms = {}
    for name, E in (("X", E_X), ("Y", E_Y), ("XY", E_XY), ("YX", E_YX)):
        J, Rd = _edited(cell, E)
        arms[name] = {"J": J, "Rdiag": Rd, "O": atlas_coords(cell, J, Rd, x0)}

    dJ = float(np.linalg.norm(arms["XY"]["J"] - arms["YX"]["J"]))
    dO = float(np.linalg.norm(arms["XY"]["O"] - arms["YX"]["O"]))
    return {
        "s_tot": float(s_tot),
        "order_defect_J": dJ,
        "order_defect_O": dO,
        "single_vs_seq_X": float(np.linalg.norm(arms["X"]["J"] - arms["XY"]["J"])),
        "single_vs_seq_Y": float(np.linalg.norm(arms["Y"]["J"] - arms["XY"]["J"])),
        "arms": arms,
    }


def commutator_coefficient_half(cell: Cell, X: np.ndarray,
                                Y: np.ndarray) -> float:
    """Predicted leading coefficient of the four-arm defect in ``s_tot``.

    Theorem (thm:at_order) is stated for two steps of intensity ``s`` each, and
    predicts a defect ``s^2 ||[X,Y] S_0 + S_0 [X,Y]^T||``. The matched-total-dose
    design runs each step at ``s = s_tot / 2``, so the coefficient of
    ``s_tot^2`` is that norm divided by four.
    """
    K = X @ Y - Y @ X
    return float(np.linalg.norm(K @ cell.J0 + cell.J0 @ K.T)) / 4.0


def pair_order_defect_series(cell: Cell, a: str, b: str,
                             doses: np.ndarray,
                             lib: dict | None = None) -> dict:
    """Dose series for one module pair, with the fitted exponent.

    The exponent is fitted only when the defect is numerically nonzero: for a
    target-disjoint pair the defect is exactly zero at every dose and an
    exponent is not defined, which is the correct null rather than a fitted
    number near anything.
    """
    lib = lib if lib is not None else atlas_library(cell)
    X, Y = lib[a], lib[b]
    rows = [four_arm_assay(cell, X, Y, float(s)) for s in doses]
    dJ = np.array([r["order_defect_J"] for r in rows])
    dO = np.array([r["order_defect_O"] for r in rows])
    n_shared, disjoint = target_overlap(a, b)
    K = X @ Y - Y @ X
    out = {
        "pair": f"{a}x{b}",
        "module_a": a, "module_b": b,
        "family_a": module(a).family, "family_b": module(b).family,
        "n_shared_targets": int(n_shared),
        "targets_disjoint": bool(disjoint),
        "commutator_norm": float(np.linalg.norm(K)),
        "predicted_coefficient": commutator_coefficient_half(cell, X, Y),
        "doses": [float(s) for s in doses],
        "defect_J": dJ.tolist(),
        "defect_O": dO.tolist(),
    }
    if dJ.max() > 1e-13:
        out["fitted_exponent_J"] = float(np.polyfit(np.log(doses), np.log(dJ), 1)[0])
        out["measured_coefficient"] = float(dJ[0] / doses[0] ** 2)
    else:
        out["fitted_exponent_J"] = None
        out["measured_coefficient"] = 0.0
    if dO.max() > 1e-13:
        out["fitted_exponent_O"] = float(np.polyfit(np.log(doses), np.log(dO), 1)[0])
    else:
        out["fitted_exponent_O"] = None
    return out


def family_pairs(fam: str) -> list:
    """All unordered within-family module pairs."""
    ids = [m.mid for m in LIBRARY if m.family == fam]
    return [(ids[i], ids[j]) for i in range(len(ids)) for j in range(i + 1, len(ids))]


# ---------------------------------------------------------------------------
# reachability: linear span versus generated Lie algebra
# ---------------------------------------------------------------------------

def _orthonormaliser(tol: float = 1e-9):
    basis: list = []

    def add(M: np.ndarray) -> bool:
        v = np.asarray(M, float).ravel().copy()
        n0 = np.linalg.norm(v)
        if n0 < 1e-14:
            return False
        for b in basis:
            v -= (v @ b) * b
        if np.linalg.norm(v) > tol * n0:
            basis.append(v / np.linalg.norm(v))
            return True
        return False

    return basis, add


def linear_span_dim(gens: list, tol: float = 1e-9) -> int:
    """dim of span{X_a}: what a simultaneous cocktail of the modules reaches."""
    basis, add = _orthonormaliser(tol)
    for G in gens:
        add(G)
    return len(basis)


def lie_dimension_table(gens: list, tol: float = 1e-9,
                        max_dim: int = 600) -> dict:
    """Bracket filtration dim g^(1) <= dim g^(2) <= ... -> dim g.

    Reports whether the algebra closed within the cap, so a truncated count is
    never presented as a closure dimension.
    """
    basis, add = _orthonormaliser(tol)
    frontier = [G for G in gens if add(G)]
    filtration = [len(basis)]
    depth = 1
    while frontier and len(basis) < max_dim:
        new = []
        for A in frontier:
            for B in gens:
                if len(basis) >= max_dim:
                    break
                K = A @ B - B @ A
                if add(K):
                    new.append(K)
        frontier = new
        depth += 1
        filtration.append(len(basis))
    return {
        "n_generators": len(gens),
        "linear_span_dim": filtration[0],
        "lie_dim": len(basis),
        "filtration": filtration,
        "bracket_depth": depth - 1,
        "closed": bool(len(basis) < max_dim),
        "bracket_generating": bool(len(basis) > filtration[0]),
    }
