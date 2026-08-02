"""
generators.py — the six mechanistic disease generators P1--P6.

Everything this module produces is SYNTHETIC. The reference twin is the
port-Hamiltonian cell of ``cvomics.core``; a disease is a deformation of that twin,
never a statement about a measured patient.

Each class of Definition (the six mechanistic generators) is encoded so that it
deforms EXACTLY ONE object of the quadruple S = (J, R, H, G):

    P1  coupling gain   J  <- D_T(s) J D_T(s),  D_T(s) = expm(s * diag(g) P_T)
                        support of J unchanged; entries on T rescaled.
    P2  topology        J  <- E J E^T,  E = expm(s X2), X2 skew, OFF-diagonal
                        inside T x T; supp J changes.
    P3  turnover        R  <- clip(R + s * dR_T, 0), the clip enforcing R >= 0.
    P4  cross-coupling  J and the interaction storage H_int, through a
                        congruence whose generator is supported ONLY on the
                        inter-compartment block T_c x T_c'.
    P5  set-point       H  <- H o E^{-1}, E = expm(s diag(g) P_T); J, R fixed.
    P6  drive           columns of G on T rescaled and phase-rotated, and the
                        input u they carry; (J, R, H) untouched.

Two design decisions carry the whole order-dependence result, and both are
deliberate.

CHANNEL GRADING.  Every diagonal generator carries a distinct weight per
channel, g_j, rather than a single scalar on its support. A spatially uniform
gain is a scalar multiple of the projector P_T, and P_T commutes with any matrix
supported inside T x T. A uniform library is therefore order-blind by
construction and no ordering experiment run on it could detect anything. The
grading is drawn once from a fixed seed and stored on the generator, so the
target set and the grading are both explicit, inspectable attributes.

DECLARED TARGET SETS.  Each generator carries its target support T as data, and
every matrix it builds has all of its nonzero entries inside T x T. Two
generators whose targets are disjoint therefore satisfy X_a X_b = X_b X_a = 0
identically, so they commute EXACTLY rather than approximately -- which is the
zero case the manuscript calls the falsifiable one.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.linalg import expm

from cvomics.core import Cell

#: the six class labels, in manuscript order
CLASSES = ("P1", "P2", "P3", "P4", "P5", "P6")

#: which object of the quadruple each class deforms
DEFORMS = {
    "P1": "J",       # entries of J at fixed support
    "P2": "J",       # support of J
    "P3": "R",       # turnover rates
    "P4": "J,H",     # inter-compartment coupling block and interaction storage
    "P5": "H",       # storage, hence the set-point
    "P6": "G",       # port columns and the input they carry
}


# ---------------------------------------------------------------------------
# the deformable twin
# ---------------------------------------------------------------------------

@dataclass
class Twin:
    """A deformed copy of the reference twin: the quadruple (J, R, H, G).

    ``cell`` is the reference cell, retained for its structural bookkeeping
    (layers, compartments, clock assignment, state layout). The four mutable
    fields are the objects a disease generator acts on.
    """

    cell: Cell
    J: np.ndarray
    Rdiag: np.ndarray
    Kq: np.ndarray
    G: np.ndarray
    u: np.ndarray

    @staticmethod
    def reference(cell: Cell, u: np.ndarray | None = None) -> "Twin":
        m = cell.G.shape[1]
        return Twin(cell=cell, J=cell.J0.copy(), Rdiag=cell.Rdiag.copy(),
                    Kq=cell.Kq.copy(), G=cell.G.copy(),
                    u=np.ones(m) if u is None else np.asarray(u, float).copy())

    def copy(self) -> "Twin":
        return Twin(self.cell, self.J.copy(), self.Rdiag.copy(),
                    self.Kq.copy(), self.G.copy(), self.u.copy())

    # -- admissibility -----------------------------------------------------
    def skew_error(self) -> float:
        return float(np.abs(self.J + self.J.T).max())

    def r_min(self) -> float:
        return float(np.min(self.Rdiag))

    def hess_min_eig(self) -> float:
        return float(np.linalg.eigvalsh(0.5 * (self.Kq + self.Kq.T)).min())

    def is_admissible(self, tol: float = 1e-9) -> bool:
        """J skew and R positive semidefinite: the class constraints."""
        return bool(self.skew_error() <= tol and self.r_min() >= -tol)

    # -- distance in the quadruple ----------------------------------------
    def blocks(self) -> dict[str, np.ndarray]:
        return {"J": self.J, "R": np.diag(self.Rdiag), "H": self.Kq, "G": self.G}

    def distance(self, other: "Twin") -> float:
        """Frobenius distance on the stacked quadruple.

        Every block is compared in the same norm, so the number answers
        'how far apart are these two twins', not 'how far apart is one block'.
        """
        a, b = self.blocks(), other.blocks()
        return float(np.sqrt(sum(np.linalg.norm(a[k] - b[k]) ** 2 for k in a)))

    def support(self, tol: float = 1e-10) -> np.ndarray:
        """Boolean support of J: the object a P2 lesion changes and P1 does not."""
        return np.abs(self.J) > tol


# ---------------------------------------------------------------------------
# generator base
# ---------------------------------------------------------------------------

@dataclass
class Generator:
    """One mechanistic disease generator with a declared target support."""

    label: str                      # P1 ... P6
    name: str                       # human-readable mechanism name
    target: np.ndarray              # declared target support T (state indices)
    X: np.ndarray                   # the gl(n) generator, zero outside T x T
    deforms: str                    # which object of the quadruple it moves
    dR: np.ndarray | None = None    # P3 only: the turnover increment on T
    dG: np.ndarray | None = None    # P6 only: the port-column increment
    meta: dict = field(default_factory=dict)

    # -- the action --------------------------------------------------------
    def apply(self, twin: Twin, s: float) -> Twin:
        """Return the twin deformed at intensity s, leaving `twin` untouched."""
        out = twin.copy()
        if self.label == "P1":
            D = expm(s * self.X)                       # diagonal, graded
            out.J = D @ twin.J @ D
        elif self.label == "P2":
            E = expm(s * self.X)
            out.J = E @ twin.J @ E.T
        elif self.label == "P3":
            out.Rdiag = np.maximum(twin.Rdiag + s * self.dR, 0.0)
        elif self.label == "P4":
            E = expm(s * self.X)
            Ei = np.linalg.inv(E)
            out.J = E @ twin.J @ E.T
            Eq = Ei[twin.cell.sl_q, twin.cell.sl_q]
            out.Kq = Eq.T @ twin.Kq @ Eq            # H_int pullback
        elif self.label == "P5":
            E = expm(s * self.X)
            Ei = np.linalg.inv(E)[twin.cell.sl_q, twin.cell.sl_q]
            out.Kq = Ei.T @ twin.Kq @ Ei            # H o E^{-1}
        elif self.label == "P6":
            out.G = twin.G + s * self.dG
        else:
            raise ValueError(f"unknown generator label {self.label!r}")
        return out

    def targets_disjoint(self, other: "Generator") -> bool:
        return len(np.intersect1d(self.target, other.target)) == 0


# ---------------------------------------------------------------------------
# construction of the six generators
# ---------------------------------------------------------------------------

def _graded_diag(cell: Cell, target: np.ndarray, rng: np.random.Generator,
                 scale: float = 1.0) -> np.ndarray:
    """Diagonal generator with a DISTINCT weight per channel on the target.

    The grading is the ingredient that keeps the library from being order-blind:
    a uniform weight would make this a multiple of the projector P_T, which
    commutes with every matrix supported inside T x T.
    """
    X = np.zeros((cell.n, cell.n))
    g = scale * (0.4 + 1.2 * rng.random(len(target)))
    X[target, target] = g
    return X


def _skew_within(cell: Cell, target: np.ndarray, rng: np.random.Generator,
                 n_edge: int = 5, scale: float = 1.0) -> np.ndarray:
    """Skew off-diagonal generator supported strictly inside T x T."""
    X = np.zeros((cell.n, cell.n))
    if len(target) < 2:
        return X
    for _ in range(n_edge):
        i, j = rng.choice(target, size=2, replace=False)
        w = rng.standard_normal()
        X[i, j] += w
        X[j, i] -= w
    nrm = np.linalg.norm(X)
    return scale * X / nrm if nrm > 0 else X


def _skew_between(cell: Cell, ta: np.ndarray, tb: np.ndarray,
                  rng: np.random.Generator, n_edge: int = 5,
                  scale: float = 1.0) -> np.ndarray:
    """Skew generator supported ONLY on the inter-compartment block ta x tb."""
    X = np.zeros((cell.n, cell.n))
    if len(ta) == 0 or len(tb) == 0:
        return X
    for _ in range(n_edge):
        i, j = int(rng.choice(ta)), int(rng.choice(tb))
        w = rng.standard_normal()
        X[i, j] += w
        X[j, i] -= w
    nrm = np.linalg.norm(X)
    return scale * X / nrm if nrm > 0 else X


def compartment_nodes(cell: Cell, comp: int) -> np.ndarray:
    """Abundance-block state indices belonging to one functional compartment."""
    return np.where(cell.comp_of == comp)[0]


def make_generators(cell: Cell, seed: int = 11) -> dict[str, Generator]:
    """The six generators on a SHARED target set (compartments 0 and 1).

    P1, P2, P4 and P5 all touch compartment 0, so the pairs among them that act
    on a common object do not commute. P3 and P6 also target compartment 0 but
    act on R and G respectively, which no other class touches.
    """
    rng = np.random.default_rng(seed)
    c0 = compartment_nodes(cell, 0)
    c1 = compartment_nodes(cell, 1)
    shared = np.union1d(c0, c1)

    # P1 -- coupling gain, graded, at fixed support of J
    X1 = _graded_diag(cell, c0, rng, scale=1.0)

    # P2 -- topology, off-diagonal inside the same compartment
    X2 = _skew_within(cell, c0, rng, n_edge=5, scale=1.0)

    # P3 -- turnover: an increment on the same compartment's turnover rates
    dR = np.zeros(cell.n)
    dR[c0] = -(0.4 + 0.9 * rng.random(len(c0)))       # a capacity LOSS

    # P4 -- cross-compartment coupling only
    X4 = _skew_between(cell, c0, c1, rng, n_edge=5, scale=1.0)

    # P5 -- set-point, graded, on the same compartment
    X5 = _graded_diag(cell, c0, rng, scale=0.6)

    # P6 -- drive: rescale and phase-rotate the port columns reaching T
    dG = np.zeros_like(cell.G)
    reach = np.where(np.abs(cell.G).sum(axis=1) > 0)[0]
    for j in range(cell.G.shape[1]):
        col = np.where(np.abs(cell.G[:, j]) > 0)[0]
        if len(col):
            dG[col, j] = 0.5 * cell.G[col, j]

    return {
        "P1": Generator("P1", "coupling gain", c0, X1, DEFORMS["P1"]),
        "P2": Generator("P2", "topology", c0, X2, DEFORMS["P2"]),
        "P3": Generator("P3", "turnover", c0, np.zeros((cell.n, cell.n)),
                        DEFORMS["P3"], dR=dR),
        "P4": Generator("P4", "cross-compartment coupling", shared, X4,
                        DEFORMS["P4"], meta={"block": (0, 1)}),
        "P5": Generator("P5", "set-point", c0, X5, DEFORMS["P5"]),
        "P6": Generator("P6", "drive", np.intersect1d(c0, reach),
                        np.zeros((cell.n, cell.n)), DEFORMS["P6"], dG=dG),
    }


def make_disjoint_generators(cell: Cell, seed: int = 23) -> dict[str, Generator]:
    """A target-DISJOINT counterpart library: the zero case of the order theorem.

    Same six classes and the same construction, but each generator is confined
    to compartment 2 or 3 with no shared node, so every cross-class pair between
    the two libraries satisfies T ∩ T' = empty.
    """
    rng = np.random.default_rng(seed)
    c2 = compartment_nodes(cell, 2)
    c3 = compartment_nodes(cell, 3)

    X1 = _graded_diag(cell, c2, rng, scale=1.0)
    X2 = _skew_within(cell, c2, rng, n_edge=5, scale=1.0)
    dR = np.zeros(cell.n)
    dR[c2] = -(0.4 + 0.9 * rng.random(len(c2)))
    X4 = _skew_between(cell, c2, c3, rng, n_edge=5, scale=1.0)
    X5 = _graded_diag(cell, c2, rng, scale=0.6)
    dG = np.zeros_like(cell.G)

    return {
        "P1": Generator("P1", "coupling gain", c2, X1, DEFORMS["P1"]),
        "P2": Generator("P2", "topology", c2, X2, DEFORMS["P2"]),
        "P3": Generator("P3", "turnover", c2, np.zeros((cell.n, cell.n)),
                        DEFORMS["P3"], dR=dR),
        "P4": Generator("P4", "cross-compartment coupling", np.union1d(c2, c3),
                        X4, DEFORMS["P4"], meta={"block": (2, 3)}),
        "P5": Generator("P5", "set-point", c2, X5, DEFORMS["P5"]),
        "P6": Generator("P6", "drive", np.array([], int),
                        np.zeros((cell.n, cell.n)), DEFORMS["P6"], dG=dG),
    }


def uniform_gain_generator(cell: Cell, comp: int = 0) -> Generator:
    """The UNGRADED control: a spatially uniform gain on one compartment.

    Kept explicitly so the numerics can show what channel grading buys. This
    generator is a scalar multiple of the projector P_T, so it commutes with
    every generator supported inside T x T and the ordering measurement on it
    returns exactly zero regardless of mechanism.
    """
    t = compartment_nodes(cell, comp)
    X = np.zeros((cell.n, cell.n))
    X[t, t] = 1.0
    return Generator("P1", "uniform coupling gain (control)", t, X, "J")
