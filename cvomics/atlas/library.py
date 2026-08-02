"""
library.py — the atlas module library: 17 modules in five families.

ALL DATA PRODUCED BY THIS PACKAGE IS SYNTHETIC. The generator is the
port-Hamiltonian twin of the theory manuscript, so ground truth is known
exactly. Nothing here is a measurement, and no wet-lab experiment proposed in
the manuscript has been performed.

What this module encodes
------------------------
Each library entry of Sec.~\\ref{sec:library_entries} of the atlas manuscript is
written down as

    (family, id, declared TARGET SET, declared pH OBJECTS deformed)

and turned into a generator ``X`` of the edit group. Two design constraints are
load-bearing and both are enforced here rather than assumed.

1. **Support confinement.** Every generator is supported strictly inside its
   declared target set, rows *and* columns. Two modules with disjoint target
   sets therefore satisfy ``X_a X_b = X_b X_a = 0`` exactly, which is the
   hypothesis of the order-blindness corollary. Family D can then be a genuine
   negative control: it is order-blind because its targets are disjoint, not
   because of a numerical accident.

2. **Channel grading.** A gain acting *uniformly* on its support is a scalar
   multiple of the identity there, so it commutes with every operator that maps
   the support into itself. A library built from uniform gains is order-blind by
   construction and no ordering experiment run on it could detect anything. All
   diagonal components here are therefore **channel-graded**: each node in the
   target set gets its own coefficient. ``uniform_variant()`` builds the
   degenerate library for the explicit control comparison.

Object-to-component map, following the assignment rule of
Sec.~\\ref{sec:library_object}:

    J-topology   -> ``route``      antisymmetric edges *created* inside the
                                   target set (a new route of material exchange)
    J-gain       -> ``graded``     channel-graded diagonal (rate of an existing
                                   route rescaled)
    R-turnover   -> ``graded``     channel-graded diagonal, distinct profile
    H-set-point  -> ``graded``     channel-graded diagonal, distinct profile
    G-port       -> ``port``       antisymmetric star from the target set's
                                   port-facing node to the remainder
    phasor       -> ``phasor``     block rotation generator on the phasor block
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from cvomics.core.cell import Cell, CellSpec, make_generic_cell

# ---------------------------------------------------------------------------
# the twin the atlas is built on
# ---------------------------------------------------------------------------

#: Larger than the theory's demonstration cell, because the library declares 48
#: abundance targets across five families. Two clocks, as in the theory.
ATLAS_SPEC = CellSpec(n_transcript=24, n_protein=14, n_metabolite=10,
                      n_rhythmic=4, seed=7)


def make_atlas_cell() -> Cell:
    """The generic twin S_0 that every atlas entry is an edit of."""
    return make_generic_cell(ATLAS_SPEC)


# ---------------------------------------------------------------------------
# declared library
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Module:
    """One library entry: what it is, what it touches, what it deforms."""

    mid: str
    family: str
    name: str
    targets: tuple = ()          # abundance-node indices; empty => phasor block
    objects: tuple = ()          # subset of the five pH objects
    dominant_in: str = ""
    phasor: bool = False


#: Target sets are index blocks of the abundance coordinates. Overlaps are
#: chosen to reproduce the declared overlap structure of Table~\ref{tab:overlap}:
#: strong within-family sharing for A, B and C, disjointness for D except the
#: two pairs the table itself marks partial (D2xD4, D3xD4).
LIBRARY: tuple = (
    # --- family A: haematopoietic branch (shared erythroid/myeloid enhancers)
    Module("A1", "A", "Erythroid program",
           tuple(range(0, 6)), ("J-topology", "H-set-point"), "erythroblast"),
    Module("A2", "A", "Myeloid program",
           tuple(range(3, 9)), ("J-topology", "G-port"), "macrophage"),
    Module("A3", "A", "B-lymphoid program",
           (5, 7, 8, 9, 10, 11), ("J-topology", "G-port"), "B cell"),
    # --- family B: mesenchymal and skeletal branch
    Module("B1", "B", "Myogenic program",
           (12, 13, 14, 15), ("H-set-point", "J-gain"), "skeletal myocyte"),
    Module("B2", "B", "Osteogenic program",
           (15, 16, 17, 18, 19), ("R-turnover", "H-set-point"), "osteoblast"),
    Module("B3", "B", "Chondrogenic program",
           (17, 18, 19, 20), ("R-turnover", "H-set-point"), "chondrocyte"),
    Module("B4", "B", "Adipogenic program",
           (18, 19, 20, 21, 22, 23),
           ("R-turnover", "G-port", "H-set-point"), "adipocyte"),
    # --- family C: helper-T polarisation
    Module("C1", "C", "T_H1 program",
           (24, 25, 26, 27), ("G-port", "J-topology"), "T_H1 cell"),
    Module("C2", "C", "T_H2 program",
           (26, 27, 28, 29), ("G-port", "J-topology"), "T_H2 cell"),
    Module("C3", "C", "T_H17 program",
           (27, 30, 31, 32), ("G-port",), "T_H17 cell"),
    Module("C4", "C", "Regulatory-T program",
           (29, 31, 32, 33), ("G-port", "R-turnover"), "regulatory T cell"),
    # --- family D: terminal effector programs, the negative control
    Module("D1", "D", "Cardiac contractile program",
           (34, 35, 36), ("J-gain", "H-set-point"), "cardiomyocyte"),
    Module("D2", "D", "Hepatic xenobiotic program",
           (37, 38, 39), ("R-turnover", "G-port"), "hepatocyte"),
    Module("D3", "D", "Neuroelectric program",
           (40, 41), ("J-topology", "G-port"), "neuron"),
    Module("D4", "D", "Endocrine secretory program",
           (39, 41, 42, 43),
           ("G-port", "H-set-point", "R-turnover"), "beta cell"),
    Module("D5", "D", "Barrier program",
           (44, 45, 46, 47), ("J-topology", "H-set-point"), "keratinocyte"),
    # --- family E: rhythmic program, acts on the phasor block
    Module("E1", "E", "Circadian program", (), ("phasor",), "", phasor=True),
)

FAMILIES = ("A", "B", "C", "D", "E")

#: relative weight of each declared object inside a module's generator
OBJECT_WEIGHT = {
    "J-topology": 1.00,
    "G-port": 0.85,
    "J-gain": 0.70,
    "R-turnover": 0.70,
    "H-set-point": 0.60,
    "phasor": 1.00,
}


# ---------------------------------------------------------------------------
# generator components
# ---------------------------------------------------------------------------

def _grading(targets: tuple, salt: int, uniform: bool) -> np.ndarray:
    """Per-channel coefficients on a target set.

    Channel-graded (the library as declared): each node carries its own
    coefficient, drawn once and deterministically from the target set and a
    per-object salt, with mean one and a spread wide enough that the diagonal is
    not close to a multiple of the identity.

    Uniform (the degenerate control): every node carries the same coefficient,
    so the component is a scalar multiple of the projector on its support and
    commutes with everything mapping that support into itself.
    """
    k = len(targets)
    if uniform:
        return np.ones(k)
    rng = np.random.default_rng(1000 * salt + sum(targets) + 7 * k)
    g = 0.45 + 1.10 * rng.random(k)          # in [0.45, 1.55], mean ~1
    return g / g.mean()


def graded_component(cell: Cell, targets: tuple, salt: int,
                     uniform: bool = False) -> np.ndarray:
    """Diagonal component supported on the declared target set."""
    X = np.zeros((cell.n, cell.n))
    idx = np.asarray(targets, int)
    X[idx, idx] = _grading(targets, salt, uniform)
    return X / np.linalg.norm(X)


def route_component(cell: Cell, targets: tuple, salt: int) -> np.ndarray:
    """Antisymmetric edges created *inside* the target set.

    A J-topology edit opens routes of material exchange between pools the
    program controls. Edges are laid on a deterministic chord pattern of the
    target set so the support never leaves it.
    """
    X = np.zeros((cell.n, cell.n))
    idx = np.asarray(targets, int)
    k = len(idx)
    if k < 2:
        return X
    rng = np.random.default_rng(2000 * salt + sum(targets))
    w = 0.6 + 0.8 * rng.random(k)
    for a in range(k):
        i, j = idx[a], idx[(a + 1) % k]
        X[i, j] += w[a]
        X[j, i] -= w[a]
    if k >= 4:                                # one long chord, still inside T
        i, j = idx[0], idx[k // 2]
        X[i, j] += 0.7
        X[j, i] -= 0.7
    return X / np.linalg.norm(X)


def port_component(cell: Cell, targets: tuple, salt: int) -> np.ndarray:
    """Antisymmetric star from the target set's port-facing node.

    A G-port edit changes what the environment can manipulate. In the twin this
    couples the pool that faces the port to the rest of the program's pools; the
    support stays inside the target set so disjoint modules still commute
    exactly.
    """
    X = np.zeros((cell.n, cell.n))
    idx = np.asarray(targets, int)
    k = len(idx)
    if k < 2:
        return X
    rng = np.random.default_rng(3000 * salt + sum(targets))
    hub = idx[-1]
    for j in idx[:-1]:
        w = 0.5 + 0.9 * rng.random()
        X[hub, j] += w
        X[j, hub] -= w
    return X / np.linalg.norm(X)


def phasor_component(cell: Cell) -> np.ndarray:
    """Rotation generator on the phasor block: pure acrophase motion.

    Supported entirely on the phasor coordinates, hence disjoint from every
    abundance target set. E1 therefore commutes with A--D as matrices, and its
    distinguishing property is not ordering but cost: the phasor block is
    ker R, so this direction is free in the friction metric.
    """
    X = np.zeros((cell.n, cell.n))
    for k in range(cell.spec.n_rhythmic):
        i = cell.spec.n_q + 2 * k
        X[i, i + 1] += 1.0
        X[i + 1, i] -= 1.0
    return X / np.linalg.norm(X)


def module_generator(cell: Cell, mod: Module, uniform_gains: bool = False) -> np.ndarray:
    """Assemble one module's generator from its declared objects."""
    if mod.phasor:
        return phasor_component(cell)
    salt = 1 + LIBRARY.index(mod)
    X = np.zeros((cell.n, cell.n))
    for oi, obj in enumerate(mod.objects):
        w = OBJECT_WEIGHT[obj]
        s = salt * 10 + oi
        if obj == "J-topology":
            X += w * route_component(cell, mod.targets, s)
        elif obj == "G-port":
            X += w * port_component(cell, mod.targets, s)
        else:                                   # J-gain, R-turnover, H-set-point
            X += w * graded_component(cell, mod.targets, s, uniform=uniform_gains)
    nrm = np.linalg.norm(X)
    return X / nrm if nrm > 0 else X


def atlas_library(cell: Cell, uniform_gains: bool = False) -> dict:
    """The whole library as {module id: generator}, unit Frobenius norm each."""
    return {m.mid: module_generator(cell, m, uniform_gains) for m in LIBRARY}


def gain_only_library(cell: Cell, uniform: bool = True) -> dict:
    """The degenerate control library: one diagonal gain per program.

    Every module is replaced by a diagonal generator on its own declared target
    set --- the "one module per compartment" library the order-blindness
    corollary rules out. Diagonal matrices commute, so this library is abelian
    whatever the grading, and no ordering experiment run on it can detect
    anything. It exists here to be measured rather than asserted.
    """
    out = {}
    for i, m in enumerate(LIBRARY):
        if m.phasor:
            out[m.mid] = phasor_component(cell)
        else:
            out[m.mid] = graded_component(cell, m.targets, 900 + i, uniform=uniform)
    return out


def grading_probe(cell: Cell) -> list:
    """Does channel grading, on its own, break commutation on shared support?

    For each module declaring an off-diagonal object, build two gain generators
    on that module's own target set --- one spatially UNIFORM, one
    CHANNEL-GRADED --- and commute each against the module's route or port
    component. A uniform gain on a target set is a scalar multiple of the
    projector there, so it commutes exactly with any operator mapping that set
    into itself; a graded gain does not. This isolates the grading from the
    support overlap, which is the distinction the library's design turns on.
    """
    out = []
    for i, m in enumerate(LIBRARY):
        if m.phasor or not any(o in ("J-topology", "G-port") for o in m.objects):
            continue
        obj = "J-topology" if "J-topology" in m.objects else "G-port"
        S = (route_component(cell, m.targets, 400 + i) if obj == "J-topology"
             else port_component(cell, m.targets, 400 + i))
        Gu = graded_component(cell, m.targets, 500 + i, uniform=True)
        Gg = graded_component(cell, m.targets, 500 + i, uniform=False)
        out.append({
            "module": m.mid,
            "structural_object": obj,
            "n_targets": len(m.targets),
            "commutator_uniform_gain": float(np.linalg.norm(Gu @ S - S @ Gu)),
            "commutator_graded_gain": float(np.linalg.norm(Gg @ S - S @ Gg)),
        })
    return out


def module(mid: str) -> Module:
    for m in LIBRARY:
        if m.mid == mid:
            return m
    raise KeyError(mid)


def target_overlap(a: str, b: str) -> tuple:
    """(size of declared target intersection, disjoint?) for two module ids."""
    ta, tb = set(module(a).targets), set(module(b).targets)
    return len(ta & tb), bool(len(ta & tb) == 0)


def has_offdiagonal(mid: str) -> bool:
    """Does this module declare an object with off-diagonal content?"""
    return any(o in ("J-topology", "G-port") for o in module(mid).objects)


# ---------------------------------------------------------------------------
# atlas entries: cell types as protocols over the library
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class AtlasEntry:
    """One row of the atlas: a cell type, its protocol, its clock amplitude."""

    name: str
    protocol: tuple                  # ordered (module id, intensity) word
    clock: str                       # 'high' | 'med' | 'absent'


#: Amplitude of the phasor block at the entry's reference state, by clock class.
CLOCK_AMPLITUDE = {"high": 1.30, "med": 1.00, "absent": 0.02}

#: Multiplier on the entraining clock-port drive, by clock class. The initial
#: phasor amplitude alone is not observable in a time course, because the
#: entrainment pre-window discards the transient and the sampled rhythm is the
#: entrained steady state. Clock class is therefore carried by how strongly the
#: twin couples to its zeitgeber, which is the modelled counterpart of the
#: established observation that the oscillator is absent in pluripotent cells
#: and develops during differentiation.
CLOCK_DRIVE = {"high": 1.60, "med": 1.00, "absent": 0.02}

#: Exemplar cell types of Table~\ref{tab:celltypes_real}, written as protocols.
#: Intensities are illustrative synthetic doses, not fitted weights.
ATLAS_ENTRIES: tuple = (
    AtlasEntry("erythroblast", (("A1", 0.60),), "med"),
    AtlasEntry("macrophage", (("A2", 0.60),), "med"),
    AtlasEntry("B_cell", (("A3", 0.60),), "med"),
    AtlasEntry("skeletal_myocyte", (("B1", 0.60),), "med"),
    AtlasEntry("osteoblast", (("B2", 0.60),), "med"),
    AtlasEntry("chondrocyte", (("B3", 0.60),), "med"),
    AtlasEntry("adipocyte", (("B4", 0.60),), "high"),
    AtlasEntry("T_H1_cell", (("C1", 0.60),), "med"),
    AtlasEntry("T_H2_cell", (("C2", 0.60),), "med"),
    AtlasEntry("T_H17_cell", (("C3", 0.60),), "med"),
    AtlasEntry("regulatory_T_cell", (("C4", 0.60),), "med"),
    AtlasEntry("cardiomyocyte", (("D1", 0.60), ("E1", 0.20)), "high"),
    AtlasEntry("hepatocyte", (("D2", 0.60), ("E1", 0.20)), "high"),
    AtlasEntry("neuron", (("D3", 0.60),), "med"),
    AtlasEntry("beta_cell", (("D4", 0.60), ("E1", 0.20)), "high"),
    AtlasEntry("keratinocyte", (("D5", 0.60), ("E1", 0.20)), "high"),
    AtlasEntry("plasma_cell", (("A3", -0.60), ("D4", 0.60)), "med"),
    AtlasEntry("fibroblast", (), "med"),
    AtlasEntry("pluripotent_stem_cell", (), "absent"),
)


def protocol_operator(cell: Cell, protocol: tuple,
                      lib: dict | None = None) -> np.ndarray:
    """Path-ordered edit operator for a protocol word, applied left to right."""
    from scipy.linalg import expm
    lib = lib if lib is not None else atlas_library(cell)
    E = np.eye(cell.n)
    for mid, s in protocol:
        E = expm(s * lib[mid]) @ E
    return E


def entry_twin(cell: Cell, entry: AtlasEntry, lib: dict | None = None) -> dict:
    """Deform the generic twin into one atlas entry.

    Returns the edited interconnection and dissipation together with the
    reference state whose clock amplitude is that entry's declared class.
    """
    from cvomics.core.cell import CLOCKS, reference_state
    E = protocol_operator(cell, entry.protocol, lib)
    J = E @ cell.J0 @ E.T
    Rfull = E @ np.diag(cell.Rdiag) @ E.T
    Rdiag = np.clip(np.diag(Rfull), 0.0, None)
    Rdiag[cell.sl_z] = 0.0                     # ker R stays the phasor block
    x = reference_state(cell, amp=CLOCK_AMPLITUDE[entry.clock])
    u = np.ones(cell.G.shape[1])
    u[2:2 + len(CLOCKS)] *= CLOCK_DRIVE[entry.clock]
    return {"E": E, "J": J, "Rdiag": Rdiag, "x0": x, "u": u,
            "name": entry.name, "clock": entry.clock}
