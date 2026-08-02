# Changelog

All notable changes to **Classical Virtual Omics** are documented in this file.

Format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).
Version numbers follow [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Planned
- Retrain `model_seed0.pt` at the current state dimension (see Known issues).
- Floquet orbital-stability (V3) measurement on a reference orbit for the
  trained surrogate, replacing the set-point passivity report.
- Hosted documentation and a Zenodo DOI.

## [0.1.0] — 2026-08-02

First release: one installable package, four reproducible experiment
suites, Apache-2.0.

### Added

**`cvomics.core`** — the twin $(J, R, H, G)$ and the mathematics of
deforming it: state and reference construction, the edit group with its
path-ordered series and Lie algebra, order defect and commutator coefficients,
viability conditions V1–V4, holonomy (the cellular geometric phase), the
friction metric with its kernel and dissipation bound, and synthetic multi-omic
generation with cosinor-based clock assignment.

**`cvomics.core.datasets`** — named synthetic datasets shared by every
suite: the four reference conditions, the tidy-table builder, the cosinor table,
and a provenance block that records the full sampling design including the
entrainment window.

**`cvomics.atlas`** — cell types as deformations: the 17-module,
five-family library with declared target sets and channel-graded gains, plus the
four-arm ordering assay and reachability measurements.

**`cvomics.diseases`** — the six mechanistic generators P1–P6, each
deforming exactly one object of the quadruple, with admissible prefixes, the
turnover-floor clipping bracket, boundary analysis, and therapy as inversion.

**`cvomics.models`** — the learned surrogate: a compartmental GNN energy
net, state-dependent dissipation and sparse dynamic routing, zero-net-power
modulated ports, and the port-Hamiltonian Langevin SDE whose diffusion is set by
the same learned dissipation that damps the drift.

**`cvomics.io`** — one measurement cache with a single path resolver, and
loaders returning typed layers that carry their time convention (CT versus ZT)
and source, so a cross-cohort alignment caveat cannot be silently dropped.

**`cvomics.data`, `.training`, `.utils`, `.viz`** — rhythmicity gating,
biological graph construction, compartments, two-layer state assembly, the
composite physics-informed loss, validation and cascade prediction, and figure
primitives with a nine-check geometric self-audit.

**Experiment suites** — `foundation`, `theory`, `atlas`, `diseases`, each with a
`run_all.py` driver, and `generative-omics` carrying the released model bundle.

Each suite ends with a **number guard**: every numeric literal in that
manuscript's numerics section must round-trip to a value in the suite's
`results/*.json` at the precision written. Checkpoint loading is strict, so a
dimension mismatch reports the disagreeing tensors rather than leaving layers
randomly initialised behind a plausible-looking figure.

### Known issues
- **`model_seed0.pt` disagrees with seeds 1 and 2** — 220 input dimensions
  against 181. It predates the current state layout (the mismatch is present in
  the original source tree and is not introduced here). Figures needing it now
  fail loudly rather than silently; the fix is to retrain via `run_real.sh`.
- The metabolome layer has six timepoints over one 24 h cycle, which cannot
  resolve a 24 h period against nearby periods. Documented in `PROVENANCE.md`;
  the reconstructed "redox clock" at the 20 h band edge is a sampling artefact.
- Passivity is reported for the trained model at a set-point. The corresponding
  viability claim needs a Floquet measurement on an orbit, which has not been
  run for the large trained model.
