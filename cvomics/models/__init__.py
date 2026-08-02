"""
cvomics.models — the learned surrogate and its integrators.

SPDX-License-Identifier: Apache-2.0
Copyright 2024-2026 Quantum Omics Foundation

The twin's deterministic drift is a port-Hamiltonian vector field whose
Hamiltonian, dissipation and routing are learned from multi-omic measurements:

    f(x) = (J(x) - R(x)) grad H(x) + G u

Deterministic model
-------------------
Generic_pHNN           the full GNN-surrogate port-Hamiltonian model
AbundanceGNN_EnergyNet H(x), a Lyapunov energy network with sparse GNN layers
State_Dependent_R_Net  the dissipation operator R(x), initialised from k_deg
Sparse_Dynamic_J_Net   the biologically sparse state-dependent skew J(x)
ModulatedPort_Net      zero-net-power enzymatic/feedback ports

Stochastic model
----------------
The fluctuation-dissipation theorem pairs the *same* learned R with the noise,
giving a port-Hamiltonian Langevin equation

    dx = [(J - R) grad H + G u] dt + sqrt(2 T R(x)) dW

whose stationary density is Gibbs, p(x) proportional to exp(-H(x)/T). Noise
increments are projected into the null space of the stoichiometry, so moiety
conservation survives sampling exactly.

phsde_step, phsde_rollout, conservation_projector implement it; ``integrator``
carries the deterministic structure-preserving step.

Note on passivity
-----------------
The passivity statement Hdot = -grad H^T R grad H <= 0 holds for the *pure*
port-Hamiltonian part with the drive inactive. It is not the invariant that
makes a twin a model of a living system: a twin that has relaxed to a silent
fixed point satisfies it perfectly. Viability — sustained oscillation, bounded
storage, orbital stability of a reference orbit — is the operative condition,
and lives in ``cvomics.core.viability``.
"""

from .energy_net import (
    NODE_FEAT_DIM,
    AbundanceGNN_EnergyNet,
)
from .phnn import (
    Generic_pHNN,
    ModulatedPort_Net,
    Sparse_Dynamic_J_Net,
    State_Dependent_R_Net,
)
from .phsde import (
    conservation_projector,
    phsde_rollout,
    phsde_step,
)

__all__ = [
    # deterministic
    "Generic_pHNN",
    "State_Dependent_R_Net",
    "Sparse_Dynamic_J_Net",
    "ModulatedPort_Net",
    "AbundanceGNN_EnergyNet",
    "NODE_FEAT_DIM",
    # stochastic
    "phsde_step",
    "phsde_rollout",
    "conservation_projector",
]
