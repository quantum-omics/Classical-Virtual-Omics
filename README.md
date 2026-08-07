<div align="center">

# Classical Virtual Omics

**A port-Hamiltonian digital twin of the cell, learned from multi-omic data.**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21832044.svg)](https://doi.org/10.5281/zenodo.21832044)
[![bioRxiv Preprint](https://img.shields.io/badge/bioRxiv-10.64898%2F2026.07.11.737972v3-b31b1b.svg)](https://www.biorxiv.org/content/10.64898/2026.07.11.737972v3)
[![License: Apache 2.0](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)
[![Python](https://img.shields.io/badge/python-3.10%20|%203.11%20|%203.12-blue.svg)](https://www.python.org/downloads/)
[![Framework: PyTorch](https://img.shields.io/badge/Framework-PyTorch-ee4c2c.svg)](https://pytorch.org/)
[![Stewarded by Quantum Omics Foundation](https://img.shields.io/badge/stewarded%20by-Quantum%20Omics%20Foundation-8a90ff.svg)](https://github.com/quantum-omics)

</div>

---

## The model

A physics-inspired **port-Hamiltonian system learned from multi-omic data**,
serving as a digital twin of the cell. The state evolves as

$$\dot{x} = (J(x) - R(x)) \nabla H(x) + G(x) u(t)$$

| Object | Constraint | Role |
|---|---|---|
| $J$ | skew, $J = -J^\top$ | conservative routing — moves energy without creating it |
| $R$ | $R \succeq 0$ | dissipation — irreversible decay, initialised from measured degradation rates |
| $H$ | $H \ge 0$ | learned scalar storage function |
| $G$ | — | ports through which the metabolic drive enters |

Constraining the fit to this form buys three things a black-box model does not
give you.

**Deformations are the vocabulary.** Cell types, disease courses and therapies
are all deformations of the quadruple $(J, R, H, G)$. "How does one cell type
become another" becomes a question about paths in a space of operators, with an
algebra that says when order matters and a geometry that says what a path costs.

**Structure is preserved by construction.** Conserved moiety pools stay exactly
conserved, enforced by $Jc = 0$ rather than by a penalty term. Dissipation stays
non-negative. The stochastic generator's noise is set by the same learned $R$
that damps the drift, so its stationary density is Gibbs rather than an artefact
of the integrator.

**Viability is measurable.** The invariant is not passivity — a twin satisfying
$\dot H \le 0$ with the drive inactive has relaxed to a silent fixed point.
`cvomics.core.viability` implements the operative conditions: sustained
oscillation (V1), bounded storage (V2), and Floquet orbital stability of a
reference orbit (V3), not a set-point.

## Installation

Requires Python 3.10 or newer.

```bash
git clone <repo> Classical-Virtual-Omics && cd Classical-Virtual-Omics
pip install -e .
```

The core install needs only numpy, scipy, pandas and matplotlib — enough to run
the theory, atlas and diseases suites end to end. The learned surrogate needs
PyTorch:

| Extra | Adds | For |
|---|---|---|
| `models` | torch, scikit-learn | the GNN-pHNN surrogate and the foundation suite |
| `data` | openpyxl, h5py | rebuilding the measurement cache from raw supplements |
| `dev` | pytest, black, ruff, mypy | development |
| `docs` | mkdocs-material, mkdocstrings | building the documentation |
| `notebooks` | jupyter, ipykernel | the NB01–NB25 series |

```bash
pip install -e ".[models,dev]"
```

## Quick start

```python
import numpy as np
from cvomics import make_generic_cell, reference_state, viability_report
from cvomics.core import default_library, edit_operator

cell = make_generic_cell()
x0 = reference_state(cell)

# the generic twin is viable
print(viability_report(cell, x0)["viable"])          # True

# a cell type is a deformation: apply one rewiring module at intensity 0.35
module = list(default_library(cell, "rewire").values())[0]
E = edit_operator([module], np.array([0.35]))
print(viability_report(cell, x0, J=E @ cell.J0 @ E.T)["viable"])   # True
```

Whether two deformations commute is a computation, not an opinion:

```python
from cvomics.core import order_defect

gens = list(default_library(cell, "rewire").values())
print(order_defect(cell, gens[0], gens[1], s=0.2))    # > 0: order matters
```

## Package layout

| Module | Contents |
|---|---|
| `cvomics.core` | the twin $(J,R,H,G)$, the edit group and its Lie algebra, viability conditions, holonomy and the friction metric, synthetic multi-omic generation |
| `cvomics.atlas` | cell types as deformations — the 17-module channel-graded library and the ordering/reachability protocols |
| `cvomics.diseases` | the six mechanistic disease generators P1–P6, admissible prefixes, the clipping bracket, therapy as inversion |
| `cvomics.models` | the learned surrogate: GNN energy net, pHNN stack, and the port-Hamiltonian Langevin SDE |
| `cvomics.data` | measurement pipeline: rhythmicity gating, biological graph, compartments, two-layer state |
| `cvomics.io` | measurement loaders and the one shared data cache |
| `cvomics.training` | composite physics-informed losses and training loops |
| `cvomics.utils` | validation, checkpoint loading, the manuscript number guard |
| `cvomics.viz` | figure primitives with geometric self-audit |

## Experiments

Four suites live under `experiments/<suite>/`: `foundation`, `theory`, `atlas`
and `diseases`. Each imports the installed package, writes its numbers to its
own `results/`, and is driven by `codes/run_all.py`.

```bash
make check          # verify environment and data cache; runs nothing
make reproduce      # every suite
make repro-theory   # one suite (theory|atlas|diseases|foundation)
```

Every suite ends with a number guard: each numeric literal quoted in the
corresponding write-up must round-trip to a value in that suite's
`results/*.json` at the precision written, or the guard fails with the nearest
candidates.

**Synthetic data.** `theory`, `atlas` and `diseases` generate their data from
the twin itself, so ground truth is known exactly and each claim becomes a
numerical prediction that can fail. The builders live in one place,
`cvomics.core.datasets`, and every generated table carries a `data_source`
column reading `synthetic`. No number produced from them describes a real cell,
tissue or patient. `foundation` reads real mouse-liver tri-omic measurements
through `cvomics.io`.

## Testing

```bash
pip install -e ".[dev]"
pytest
```

## Contributing

See [`CONTRIBUTING.md`](CONTRIBUTING.md) for the core-versus-experiment decision
rule and the number-guard discipline. Commits carry a DCO sign-off:

```bash
git commit -s -m "feat: your change"
```

## Citing

See [`CITATION.cff`](CITATION.cff).

## Licence

Apache-2.0 — see [`LICENSE`](LICENSE), [`NOTICE`](NOTICE) and
[`LICENSING.md`](LICENSING.md). Datasets are not redistributed here and carry
their own terms.
