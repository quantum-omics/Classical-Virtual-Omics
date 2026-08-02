"""
geometry.py — holonomy (the cellular Hannay angle) and the friction metric.

HOLONOMY.  A rhythmic pool driven by a slowly varying complex forcing F(lambda)
relaxes onto the adiabatic branch z_ss = F / (1 - i*Delta/gamma). The response
phase is defined only where F != 0, so F = 0 is a codimension-2 point in the
drive plane -- the amplitude-death locus. Transporting the cell slowly around a
closed loop in the drive plane returns every parameter to its starting value but
winds the acrophase by 2*pi times the winding number of the loop about F = 0.

That is the cellular Hannay angle, and it is the same defect that generates
pi_1 in viability.py: the curvature is sourced exactly on the stratum where a
clock dies.

Predictions this module is built to test (manuscript P4-P6, P8):
  * rate-independent within the adiabatic window
  * odd under reversing the loop
  * additive over repeated turns
  * ZERO for a loop that does not enclose F = 0 (the control)
  * independent for each clock (independent curvatures)

METRIC.  The friction metric g_kl = (d x*/d lambda_k)^T R (d x*/d lambda_l)
inherits ker R. Because R is exactly zero on the phasor block, moving a clock's
phase at fixed amplitude costs nothing: the metric is degenerate and the
geometry sub-Riemannian, so minimum-cost paths are not straight lines and
phase-timed interventions are thermodynamically free.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp

from .cell import CLOCKS, Cell

# ---------------------------------------------------------------------------
# holonomy
# ---------------------------------------------------------------------------

def drive_loop(t: float, T: float, centre: complex = 0j, radius: float = 0.9,
               orientation: int = 1, turns: int = 1) -> complex:
    """A closed loop in the complex drive plane, traversed `turns` times in T."""
    theta = orientation * turns * 2 * np.pi * t / T
    return centre + radius * np.exp(1j * theta)


def transport_clock(T: float, gamma: float = 0.06, detuning: float = 0.0,
                    centre: complex = 0j, radius: float = 0.9,
                    orientation: int = 1, turns: int = 1,
                    n_out: int = 4000) -> dict:
    """Adiabatically transport one clock around a loop; return its holonomy.

    Rotating-frame amplitude equation (the frame in which "acrophase" means
    phase relative to a fixed 24 h reference, so there is no dynamical phase to
    subtract):

        zdot = (i*Delta - gamma) z + gamma * F(lambda(t))
    """
    def rhs(t, y):
        z = y[0] + 1j * y[1]
        F = drive_loop(t, T, centre, radius, orientation, turns)
        dz = (1j * detuning - gamma) * z + gamma * F
        return [dz.real, dz.imag]

    z0 = drive_loop(0, T, centre, radius, orientation, turns) / (1 - 1j * detuning / gamma)
    sol = solve_ivp(rhs, (0.0, T), [z0.real, z0.imag], rtol=1e-11, atol=1e-13,
                    t_eval=np.linspace(0.0, T, n_out))
    z = sol.y[0] + 1j * sol.y[1]
    ph = np.unwrap(np.angle(z))
    return {
        "t": sol.t, "z": z,
        "holonomy_rad": float(ph[-1] - ph[0]),
        "holonomy_turns": float((ph[-1] - ph[0]) / (2 * np.pi)),
        "amp_min": float(np.abs(z).min()),
        "amp_max": float(np.abs(z).max()),
    }


def transport_cell(cell: Cell, T: float, radii: dict[str, float] | None = None,
                   centres: dict[str, complex] | None = None,
                   orientation: int = 1, turns: int = 1) -> dict:
    """Transport every clock in the bank around its own loop.

    Each clock has its own relaxation rate and its own loop, so the holonomies
    are independent -- the manuscript's prediction that |Omega| integers exist,
    one per clock, rather than a single locked phase.
    """
    radii = radii or {name: 0.9 for name in CLOCKS}
    centres = centres or {name: 0j for name in CLOCKS}
    out = {}
    for ci, name in enumerate(CLOCKS):
        # relaxation rate tied to that clock's stiffness in the cell
        ks = np.where(cell.clock_of == ci)[0]
        gam = float(np.mean(cell.kz[ks])) * 0.1 if len(ks) else 0.06
        out[name] = transport_clock(T, gamma=gam, centre=centres[name],
                                    radius=radii[name], orientation=orientation,
                                    turns=turns)
    return out


# ---------------------------------------------------------------------------
# friction metric and thermodynamic length
# ---------------------------------------------------------------------------

def turnover_at(cell: Cell, x: np.ndarray, saturation: float = 0.35) -> np.ndarray:
    """State-dependent turnover R(x), still diagonal and still PSD.

    Real degradation saturates: as a pool accumulates, its proteasomal or
    enzymatic clearance approaches capacity, so the per-unit turnover rate falls.
    We model this with a Michaelis-Menten-like factor

        r_j(x) = r_j / (1 + saturation * |q_j|)      >= 0,

    which keeps R PSD at every state (so passivity is untouched) while making the
    friction metric genuinely STATE-DEPENDENT. With a constant R and a quadratic
    H the quasi-static map is linear and the metric constant, in which case
    straight lines in parameter space are already geodesics and the geodesic
    prediction has no content. Saturating turnover is the minimal physically
    motivated ingredient that gives the metric curvature.
    """
    R = cell.Rdiag.copy()
    q = np.abs(np.asarray(x, float)[cell.sl_q])
    R[cell.sl_q] = cell.Rdiag[cell.sl_q] / (1.0 + saturation * q)
    return R


def quasi_static_state(cell: Cell, u: np.ndarray, state_dependent: bool = True,
                       n_iter: int = 40) -> np.ndarray:
    """Set-point x*(u) solving (J - R(x)) grad H(x) + G u = 0.

    With state-dependent turnover the equation is nonlinear, so we solve it by
    fixed-point iteration: freeze R at the current x, solve the linear system,
    repeat. Converges quickly because the saturation factor is mild.
    """
    Gu = -cell.G @ np.asarray(u, float)
    Hs = cell.hessH()
    x = np.zeros(cell.n)
    for _ in range(n_iter if state_dependent else 1):
        Rd = turnover_at(cell, x) if state_dependent else cell.Rdiag
        A = (cell.J0 - np.diag(Rd + cell.Ramp)) @ Hs
        x_new = np.linalg.lstsq(A, Gu, rcond=None)[0]
        if np.linalg.norm(x_new - x) < 1e-12:
            x = x_new
            break
        x = x_new
    return x


def friction_metric(cell: Cell, u0: np.ndarray, eps: float = 1e-4) -> np.ndarray:
    """g_kl = (dx*/du_k)^T R (dx*/du_l), by central differences on the set-point."""
    u0 = np.asarray(u0, float)
    m = len(u0)
    dX = np.zeros((cell.n, m))
    for k in range(m):
        up, um = u0.copy(), u0.copy()
        up[k] += eps
        um[k] -= eps
        dX[:, k] = (quasi_static_state(cell, up) - quasi_static_state(cell, um)) / (2 * eps)
    R = turnover_at(cell, quasi_static_state(cell, u0)) + 0.0 * cell.Ramp
    return dX.T @ (R[:, None] * dX)


def metric_kernel_dim(cell: Cell, tol: float = 1e-12) -> tuple[int, int]:
    """(dim ker R, n_phi): confirms ker R is exactly the phasor block."""
    return int(np.sum(cell.Rdiag <= tol)), cell.spec.n_phi


def phasor_direction_cost(cell: Cell, n_dir: int = 200,
                          seed: int = 0) -> dict:
    """Thermodynamic cost of state-space directions lying in the phasor block.

    This is the DIRECT test of the manuscript's claim that phase repositioning is
    thermodynamically free. The claim concerns tangent directions in ker R, i.e.
    displacements of the phasor coordinates at fixed abundance.

    It is NOT equivalent to driving the clock ports: in a cell where clocks gate
    transcription, a clock port also moves abundances, so a port-realised phase
    shift does cost something. Both numbers are reported, because the difference
    between them is itself the useful statement -- phase motion is free, but
    reaching it through a gated port is not.
    """
    rng = np.random.default_rng(seed)
    R = cell.Rdiag
    costs_phase, costs_abund = [], []
    for _ in range(n_dir):
        v = np.zeros(cell.n)
        v[cell.sl_z] = rng.standard_normal(cell.spec.n_phi)
        v /= np.linalg.norm(v)
        costs_phase.append(float(v @ (R * v)))

        w = np.zeros(cell.n)
        w[cell.sl_q] = rng.standard_normal(cell.spec.n_q)
        w /= np.linalg.norm(w)
        costs_abund.append(float(w @ (R * w)))
    return {
        "phasor_cost_max": float(np.max(costs_phase)),
        "phasor_cost_mean": float(np.mean(costs_phase)),
        "abundance_cost_min": float(np.min(costs_abund)),
        "abundance_cost_mean": float(np.mean(costs_abund)),
        "n_directions": n_dir,
    }


def path_length(us: np.ndarray, cell: Cell) -> float:
    """Thermodynamic length L = int sqrt(du^T g du) along a protocol in u-space."""
    us = np.asarray(us, float)
    total = 0.0
    for i in range(len(us) - 1):
        mid = 0.5 * (us[i] + us[i + 1])
        du = us[i + 1] - us[i]
        g = friction_metric(cell, mid)
        total += float(np.sqrt(max(du @ g @ du, 0.0)))
    return total


def excess_work(cell: Cell, us: np.ndarray, tau: float) -> float:
    """Excess dissipation int du^T g du dt for a protocol traversed in time tau."""
    us = np.asarray(us, float)
    n = len(us) - 1
    dt = tau / n
    total = 0.0
    for i in range(n):
        mid = 0.5 * (us[i] + us[i + 1])
        dudt = (us[i + 1] - us[i]) / dt
        g = friction_metric(cell, mid)
        total += float(dudt @ g @ dudt) * dt
    return total
