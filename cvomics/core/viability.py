"""
viability.py — the viability conditions and the topology they induce.

Passivity says the cell cannot manufacture free energy. Viability says the cell
is alive, and is strictly stronger. The manuscript's conditions:

  V1  homeostatic margin   spectral abscissa of (J - R) Hess(H) <= -mu,
                           with Hess(H) > 0 at the set-point
  V2  clock integrity      each clock amplitude >= a > 0
  V3  essential flux       each essential flux >= phi > 0
  V4  bounded budget       dissipated power <= Pi_max

Codimension is what controls the topology, and it is fixed by the FORM of each
condition, not by how hard it is to satisfy:

  V1, V3, V4   one scalar inequality  -> boundary is codimension 1 -> a WALL
                                         that DISCONNECTS the viable set
  V2           amplitude of a complex phasor vanishes, i.e. Re z = 0 AND
               Im z = 0 -> codimension 2 -> a PUNCTURE, which does not
               disconnect but creates non-contractible loops (pi_1 = Z)

The asymmetry is not an assumption. It follows from the phasor representation:
a phase exists only where an amplitude does not vanish.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .cell import Cell


@dataclass
class ViabilityThresholds:
    mu: float = 0.005        # V1 required stability margin
    a_min: float = 0.15      # V2 minimum clock amplitude
    phi_min: float = 0.05    # V3 minimum essential flux
    pi_max: float = 25.0     # V4 maximum dissipated power


def spectral_abscissa(cell: Cell, J: np.ndarray | None = None,
                      Rdiag: np.ndarray | None = None) -> float:
    """max Re spec((J - R) Hess H): the linear relaxation rate at the set-point."""
    Jm = cell.J0 if J is None else J
    Rd = cell.Rdiag if Rdiag is None else Rdiag
    A = (Jm - np.diag(Rd + cell.Ramp)) @ cell.hessH()
    return float(np.max(np.linalg.eigvals(A).real))


def hessian_is_pd(cell: Cell) -> tuple[bool, float]:
    """Is the storage function convex at the set-point? (Required by V1.)"""
    ev = np.linalg.eigvalsh(cell.hessH())
    return bool(ev.min() > 0), float(ev.min())


def essential_fluxes(cell: Cell, x: np.ndarray, J: np.ndarray | None = None,
                     Rdiag: np.ndarray | None = None,
                     u: np.ndarray | None = None) -> np.ndarray:
    """Magnitude of sustained flux through each compartment: the V3 quantity.

    An essential flux is a *maintained throughput* -- biosynthesis, ATP
    regeneration -- so it must be evaluated on the DRIVEN cell, not at the
    undriven reference where every abundance deviation is zero and hence all
    velocities vanish trivially. We therefore use the nominal housekeeping drive
    (``u = 1`` on every port) unless the caller supplies one, and report the
    per-compartment norm of the abundance-block velocity.

    A lesion that shuts a compartment down, or that removes its drive, sends the
    corresponding entry toward zero -- which is the codimension-one wall of V3.
    """
    if u is None:
        u = np.ones(cell.G.shape[1])
    dx = cell.f(x, u=u, J=J, Rdiag=Rdiag)
    out = []
    for c in range(int(cell.comp_of.max()) + 1):
        idx = np.where(cell.comp_of == c)[0]
        out.append(float(np.linalg.norm(dx[idx])))
    return np.array(out)


def dissipated_power(cell: Cell, x: np.ndarray,
                     Rdiag: np.ndarray | None = None) -> float:
    Rd = cell.Rdiag if Rdiag is None else Rdiag
    gH = cell.gradH(x)
    return float(gH @ (Rd * gH))


def viability_report(cell: Cell, x: np.ndarray, J=None, Rdiag=None,
                     th: ViabilityThresholds | None = None,
                     u: np.ndarray | None = None) -> dict:
    """Evaluate V1-V4 and return both the raw margins and the verdict.

    ``u`` is the drive under which the essential fluxes (V3) are assessed;
    it defaults to the nominal housekeeping drive.
    """
    th = th or ViabilityThresholds()
    alpha = spectral_abscissa(cell, J, Rdiag)
    pd, hmin = hessian_is_pd(cell)
    amps = cell.amplitudes(x)
    flux = essential_fluxes(cell, x, J, Rdiag, u=u)
    power = dissipated_power(cell, x, Rdiag)

    v1 = bool(pd and alpha <= -th.mu)
    v2 = bool(amps.min() >= th.a_min)
    v3 = bool(flux.min() >= th.phi_min)
    v4 = bool(power <= th.pi_max)
    return {
        "alpha": alpha, "hess_min": hmin, "hess_pd": pd,
        "amp_min": float(amps.min()), "flux_min": float(flux.min()),
        "power": power,
        "V1": v1, "V2": v2, "V3": v3, "V4": v4,
        "viable": bool(v1 and v2 and v3 and v4),
        # signed margins: negative means violated, useful for locating strata
        "m_V1": float(-th.mu - alpha),
        "m_V2": float(amps.min() - th.a_min),
        "m_V3": float(flux.min() - th.phi_min),
        "m_V4": float(th.pi_max - power),
    }


# ---------------------------------------------------------------------------
# empirical topology of the viable set
# ---------------------------------------------------------------------------

def connected_components(points: np.ndarray, viable: np.ndarray,
                         radius: float) -> tuple[int, np.ndarray]:
    """Number of connected components of the viable sample cloud.

    Builds a proximity graph on the viable samples (edge iff distance < radius)
    and returns the component count plus a label per viable point. This is the
    empirical stand-in for pi_0(V): if two cell states land in different
    components, no viability-preserving path between them was found.
    """
    idx = np.where(viable)[0]
    if len(idx) == 0:
        return 0, np.array([], int)
    P = points[idx]
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
    adj = D < radius
    label = -np.ones(len(idx), int)
    cur = 0
    for s in range(len(idx)):
        if label[s] >= 0:
            continue
        stack, label[s] = [s], cur
        while stack:
            v = stack.pop()
            for w in np.where(adj[v] & (label < 0))[0]:
                label[w] = cur
                stack.append(w)
        cur += 1
    return cur, label


def winding_number(phases: np.ndarray) -> float:
    """Total turning of a phase sequence, in units of 2*pi.

    Applied to the acrophase along a closed loop, this is the class of the loop
    in pi_1 of the punctured viable set -- the invariant that exists only
    because amplitude death is codimension 2.
    """
    return float((np.unwrap(phases)[-1] - np.unwrap(phases)[0]) / (2 * np.pi))
