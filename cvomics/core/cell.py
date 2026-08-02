"""
cell.py — a small synthetic port-Hamiltonian cell.

The cell is the quadruple S = (J, R, H, G) of the manuscript:

    xdot = (J(x) - R(x)) grad H(x) + G u,     J = -J^T,  R >= 0.

State layout (n = n_q + n_phi):
    [0 : n_q)                abundance deviations q_j   (omic pools)
    [n_q : n_q + n_phi)      phasor coordinates, stored as INTERLEAVED
                             (Re z, Im z) pairs for n_z = n_phi/2 rhythmic pools

Design choices that matter for the theory, and why:

  * Phasors are stored as (Re, Im) PAIRS, not as an angle. A phase is defined
    only where the amplitude is nonzero, so amplitude death is the vanishing of
    a point in a plane -- TWO real conditions, codimension 2. Storing an angle
    would silently smuggle in a codimension-1 picture and destroy the topology
    the manuscript is about.

  * R is strictly positive on the abundance block and EXACTLY zero on the
    phasor block. Turnover dissipates; rotating a clock at fixed amplitude does
    no thermodynamic work. This makes ker R exactly the phasor block, hence the
    friction metric degenerate and the geometry sub-Riemannian.

  * Amplitude regulation is carried by a SEPARATE operator ``Ramp``, not by R.
    Biologically these are different mechanisms: R is molecular turnover, which
    consumes free energy per unit of abundance flux, whereas amplitude
    regulation is a homeostatic feedback that pins a clock to its limit cycle.
    Keeping them separate is what lets the cell be simultaneously
      (i) V1-viable  -- the phasor block relaxes, so the spectral abscissa is
          strictly negative and the reference set-point is stable, and
      (ii) sub-Riemannian -- ker R is still exactly the phasor block, so a pure
          phase rotation at fixed amplitude is still thermodynamically free.
    Merging them would force a choice between a stable cell and a degenerate
    metric, and the theory needs both.

  * H is a sum over functional compartments plus an interaction term, and is
    built to be CONVEX on the abundance block (unlike the learned backbone of
    the companion model, whose Hessian is indefinite) so that the viability
    condition V1 can actually hold at the reference.

Sizes are deliberately small (n = 32 by default) so every experiment in this
package runs in seconds on a laptop.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

# ---------------------------------------------------------------------------
# layer / compartment bookkeeping
# ---------------------------------------------------------------------------

#: omic layer of each abundance pool
LAYERS = ("transcript", "protein", "metabolite")

#: functional compartments (the "clock bank" assigns clocks to a subset)
COMPARTMENTS = ("core_clock", "redox", "energy", "signalling")

#: the clock bank Omega: name -> period in hours
CLOCKS = {"circadian": 24.0, "redox": 20.0}


@dataclass
class CellSpec:
    """Sizes and structure of the synthetic cell."""

    n_transcript: int = 12
    n_protein: int = 8
    n_metabolite: int = 4
    n_rhythmic: int = 4          # rhythmic pools -> 2*n_rhythmic phasor coords
    seed: int = 0

    @property
    def n_q(self) -> int:
        return self.n_transcript + self.n_protein + self.n_metabolite

    @property
    def n_phi(self) -> int:
        return 2 * self.n_rhythmic

    @property
    def n(self) -> int:
        return self.n_q + self.n_phi


@dataclass
class Cell:
    """A synthetic port-Hamiltonian cell S = (J, R, H, G)."""

    spec: CellSpec
    J0: np.ndarray                      # (n,n) skew interconnection
    Rdiag: np.ndarray                   # (n,)  dissipation diagonal, >= 0
    Ramp: np.ndarray                    # (n,)  amplitude-regulation diagonal, >= 0
    Kq: np.ndarray                       # (n_q,n_q) SPD abundance stiffness (H)
    kz: np.ndarray                       # (n_rhythmic,) phasor stiffnesses
    G: np.ndarray                        # (n,m) port map
    layer_of: np.ndarray                 # (n_q,) index into LAYERS
    comp_of: np.ndarray                  # (n_q,) index into COMPARTMENTS
    clock_of: np.ndarray                 # (n_rhythmic,) index into CLOCKS
    names: list = field(default_factory=list)

    # -- geometry of the state vector ---------------------------------------
    @property
    def n(self) -> int:
        return self.spec.n

    @property
    def sl_q(self) -> slice:
        return slice(0, self.spec.n_q)

    @property
    def sl_z(self) -> slice:
        return slice(self.spec.n_q, self.spec.n)

    def z_of(self, x: np.ndarray) -> np.ndarray:
        """Complex phasor vector (n_rhythmic,) from a state vector."""
        blk = np.asarray(x)[self.sl_z].reshape(-1, 2)
        return blk[:, 0] + 1j * blk[:, 1]

    def amplitudes(self, x: np.ndarray) -> np.ndarray:
        return np.abs(self.z_of(x))

    def acrophases(self, x: np.ndarray) -> np.ndarray:
        return np.angle(self.z_of(x))

    # -- the four objects ---------------------------------------------------
    def H(self, x: np.ndarray) -> float:
        """Storage function: quadratic, convex, compartment-additive."""
        x = np.asarray(x, float)
        q = x[self.sl_q]
        z = self.z_of(x)
        return float(0.5 * q @ self.Kq @ q + 0.5 * np.sum(self.kz * np.abs(z) ** 2))

    def gradH(self, x: np.ndarray) -> np.ndarray:
        x = np.asarray(x, float)
        g = np.zeros(self.n)
        g[self.sl_q] = self.Kq @ x[self.sl_q]
        zb = x[self.sl_z].reshape(-1, 2)
        g[self.sl_z] = (self.kz[:, None] * zb).ravel()
        return g

    def hessH(self) -> np.ndarray:
        """Constant Hessian (H is quadratic by construction)."""
        Hs = np.zeros((self.n, self.n))
        Hs[self.sl_q, self.sl_q] = self.Kq
        Hs[self.sl_z, self.sl_z] = np.diag(np.repeat(self.kz, 2))
        return Hs

    def R(self) -> np.ndarray:
        return np.diag(self.Rdiag)

    # -- dynamics ----------------------------------------------------------
    def f(self, x: np.ndarray, u: np.ndarray | None = None,
          J: np.ndarray | None = None, Rdiag: np.ndarray | None = None) -> np.ndarray:
        """Right-hand side of the port-Hamiltonian dynamics."""
        Jm = self.J0 if J is None else J
        Rd = self.Rdiag if Rdiag is None else Rdiag
        gH = self.gradH(x)
        # total damping = turnover (R, metric-bearing) + amplitude regulation
        dx = (Jm - np.diag(Rd + self.Ramp)) @ gH
        if u is not None:
            dx = dx + self.G @ np.asarray(u, float)
        return dx

    def Hdot(self, x, u=None, J=None, Rdiag=None) -> float:
        """Power balance. Must be <= 0 when u = 0."""
        gH = self.gradH(x)
        Rd = self.Rdiag if Rdiag is None else Rdiag
        val = -float(gH @ ((Rd + self.Ramp) * gH))
        if u is not None:
            val += float(gH @ (self.G @ np.asarray(u, float)))
        return val

    # -- admissibility checks (the class constraints) -----------------------
    def check_admissible(self, J=None, Rdiag=None, tol=1e-10) -> dict:
        Jm = self.J0 if J is None else J
        Rd = self.Rdiag if Rdiag is None else Rdiag
        skew_err = float(np.abs(Jm + Jm.T).max())
        rmin = float(np.min(Rd))
        assert skew_err <= tol, f"J not skew: {skew_err:.2e}"
        assert rmin >= -tol, f"R not PSD: {rmin:.2e}"
        return {"skew_err": skew_err, "R_min": rmin}


# ---------------------------------------------------------------------------
# construction of the generic cell
# ---------------------------------------------------------------------------

def _skew(A: np.ndarray) -> np.ndarray:
    return 0.5 * (A - A.T)


def make_generic_cell(spec: CellSpec | None = None) -> Cell:
    """Build the generic cell S_0 of the manuscript: the housekeeping backbone.

    Structure encoded:
      * central dogma: transcript j -> protein j as a near-diagonal mass bond
      * within-compartment interconnection (skew)
      * a modulated, zero-net-power port coupling the two clocks
      * dissipation from measured-style turnover rates, zero on phasors
    """
    spec = spec or CellSpec()
    rng = np.random.default_rng(spec.seed)
    nq, nz, n = spec.n_q, spec.n_rhythmic, spec.n

    # ---- layer and compartment assignment ----
    layer_of = np.concatenate([
        np.zeros(spec.n_transcript, int),
        np.ones(spec.n_protein, int),
        np.full(spec.n_metabolite, 2, int),
    ])
    comp_of = np.array([i % len(COMPARTMENTS) for i in range(nq)], int)

    # rhythmic pools live in the clock-bearing compartments; alternate clocks
    clock_of = np.array([i % len(CLOCKS) for i in range(nz)], int)

    names = (
        [f"tx_{i:02d}" for i in range(spec.n_transcript)]
        + [f"pr_{i:02d}" for i in range(spec.n_protein)]
        + [f"mb_{i:02d}" for i in range(spec.n_metabolite)]
    )

    # ---- interconnection J ----
    A = np.zeros((n, n))
    # central dogma mass bonds: transcript i <-> protein i
    for i in range(min(spec.n_transcript, spec.n_protein)):
        A[i, spec.n_transcript + i] += 0.9
    # within-compartment couplings on the abundance block
    for c in range(len(COMPARTMENTS)):
        idx = np.where(comp_of == c)[0]
        for a in range(len(idx)):
            for b in range(a + 1, len(idx)):
                A[idx[a], idx[b]] += 0.35 * rng.standard_normal()
    # metabolite -> signalling feedback
    mb = np.where(layer_of == 2)[0]
    sg = np.where(comp_of == COMPARTMENTS.index("signalling"))[0]
    for i in mb:
        for j in sg[:2]:
            A[i, j] += 0.25 * rng.standard_normal()
    # clock rotation: each phasor pair rotates at its own angular frequency
    J0 = _skew(A)
    for k in range(nz):
        w = 2 * np.pi / list(CLOCKS.values())[clock_of[k]]
        i = nq + 2 * k
        J0[i, i + 1] += w
        J0[i + 1, i] -= w
    # modulated inter-clock port (zero net power, skew by construction)
    if nz >= 2:
        i, j = nq, nq + 2
        gamma = 0.15
        J0[i, j] += gamma
        J0[j, i] -= gamma

    # ---- clock -> abundance gating (skew, hence power-conserving) ----
    # Each clock gates the pools of the compartments it serves. Without this the
    # phasor block would be dynamically isolated and therefore UNOBSERVABLE in
    # any omics assay, so no cosinor fit could recover a rhythm. The coupling is
    # entered skew-symmetrically, so it transmits rhythm without creating energy.
    # Gating strength is graded by layer: transcripts are gated most directly,
    # proteins and metabolites inherit the rhythm through the network.
    gate_by_layer = np.array([0.55, 0.30, 0.18])
    for k in range(nz):
        ci = clock_of[k]
        # compartments served by this clock (clock 0 -> core_clock+energy, etc.)
        served = np.where(comp_of % len(CLOCKS) == ci)[0]
        for jq in served:
            g = gate_by_layer[layer_of[jq]] * (0.6 + 0.8 * rng.random())
            J0[jq, nq + 2 * k] += g
            J0[nq + 2 * k, jq] -= g

    # ---- dissipation R: turnover on abundance, EXACTLY zero on phasors ----
    # transcripts turn over fastest, metabolites slowest (illustrative but
    # ordered as measured half-lives usually are)
    base = np.array([0.30, 0.12, 0.05])[layer_of]
    Rdiag = np.zeros(n)
    Rdiag[:nq] = base * (1.0 + 0.25 * rng.random(nq))
    # phasor block left at exactly 0.0  -> ker R = phasor block

    # amplitude regulation: small, on the PHASOR block only. This makes the
    # reference set-point attracting (so V1 can hold) without putting any
    # dissipation into R, so ker R -- and hence the metric degeneracy -- is
    # untouched.
    Ramp = np.zeros(n)
    Ramp[nq:] = 0.05

    # ---- storage H: SPD on the abundance block (so V1 can hold) ----
    M = rng.standard_normal((nq, nq)) * 0.20
    Kq = np.eye(nq) + M @ M.T                      # symmetric positive definite
    kz = 0.6 + 0.2 * rng.random(nz)

    # ---- ports G: nutrient, signalling agonist, and one per clock ----
    m = 2 + len(CLOCKS)
    G = np.zeros((n, m))
    G[np.where(layer_of == 2)[0], 0] = 0.8          # nutrient -> metabolites
    G[sg[: max(1, len(sg) // 2)], 1] = 0.6          # agonist -> signalling
    for ci in range(len(CLOCKS)):
        ks = np.where(clock_of == ci)[0]
        for k in ks:
            G[nq + 2 * k, 2 + ci] = 0.5             # drive the Re part of that clock

    cell = Cell(spec=spec, J0=J0, Rdiag=Rdiag, Ramp=Ramp, Kq=Kq, kz=kz, G=G,
                layer_of=layer_of, comp_of=comp_of, clock_of=clock_of, names=names)
    cell.check_admissible()
    return cell


def reference_state(cell: Cell, amp: float = 1.0) -> np.ndarray:
    """A clock-running reference state: zero abundance deviation, unit phasors."""
    x = np.zeros(cell.n)
    for k in range(cell.spec.n_rhythmic):
        ph = 2 * np.pi * k / max(1, cell.spec.n_rhythmic)
        x[cell.spec.n_q + 2 * k] = amp * np.cos(ph)
        x[cell.spec.n_q + 2 * k + 1] = amp * np.sin(ph)
    return x
