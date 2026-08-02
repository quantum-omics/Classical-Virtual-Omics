# Toward a Complete Generic Cell Model
### Biological grounding of clocks, cycles, non-clock events, and compartments in the composite port-Hamiltonian

**Status:** design/discussion document — *no code or manuscript changes in this pass.*
This is the scientific groundwork for a future upgrade. It answers three questions:
(1) how close is the current model to true cell biology; (2) which clocks and
compartments are we missing; (3) what would a *complete generic cell* require, and
what new mathematics (not just more parameters) each addition demands.

---

## 1. Where we are now (exact current state on disk)

**Clock bank** (`codes/data/compartments.py`, `CLOCK_BANK`):

| clock | ω (rad/h) | period | mechanism | transcription? |
|---|---|---|---|---|
| circadian | 2π/24 ≈ 0.262 | 24 h | BMAL1/CLOCK–PER/CRY TTFL | dependent |
| redox | 2π/20 ≈ 0.314 | 20 h (PoC) | peroxiredoxin / NADPH | **independent** |

Coupled by a single zero-net-power NAD⁺/SIRT1 modulated port.

**Compartments** (`COMPARTMENT_CONFIG`, 5 *functional* modules):

| id | name | clock | members |
|---|---|---|---|
| 1 | core_clock | circadian | G[0:12], P[0:12] |
| 2 | redox | redox | P[12:20], M[12:20] |
| 3 | energy | none | P[20:28], M[0:12] |
| 4 | signalling | none | G[12:24], P[28:35] |
| 5 | biosynthesis | none | G[24:40], M[20:25] |

**Dynamical vocabulary we currently support:** exactly one kind of oscillation —
the **limit cycle**, reduced to a phasor `z = A e^{iφ}` via the Stuart–Landau
normal form. Everything non-rhythmic is a base-layer abundance variable `q`
coupled through `J` and dissipated through `R`. Conservation (moiety invariants)
and passivity hold by construction.

**One-line assessment:** the *skeleton* is biologically correct (conservation,
passivity, two distinct clock classes, mass-bond vs modulated-port distinction),
but the *flesh* is thin — 2 of the cell's ~dozen oscillators, 5 functional
modules and **zero physical organelles**, a single timescale band (~20–24 h), and
a single dynamical type (limit cycle). It is a proof-of-concept scaffold, not a
cell.

---

## 2. The cell's clocks and cycles — the complete taxonomy

The central realization: **"add more clocks" is partly "add more mathematics."**
Biological oscillators are not all limit cycles. They fall into distinct
dynamical classes, and only one of them (the limit cycle) maps onto our current
phasor machinery.

### 2.1 By timescale (spans ~9 orders of magnitude)

| band | examples | typical period |
|---|---|---|
| fast / signalling | Ca²⁺ spikes, cAMP, membrane potential, phospho-relays | ms – seconds |
| ultradian (fast) | glycolytic oscillations, mitochondrial ΔΨ flickers | seconds – minutes |
| ultradian | NF-κB (~100 min), p53 pulses (~5.5 h), Wnt/segmentation (~2 h), yeast metabolic cycle (~4–5 h) | minutes – hours |
| **circadian** | TTFL (BMAL1/CLOCK), peroxiredoxin/redox | ~24 h |
| infradian / developmental | **cell cycle** (context-dependent), hormonal ultradian-to-daily pulses | hours – days |

We currently occupy **only the ~24 h band**. A complete model is inherently
**multi-scale**, which raises a stiffness/integration problem the current
single-band ODE does not face.

### 2.2 By dynamical type (this is the load-bearing distinction)

| class | biological examples | reduced form | maps to our phasor? |
|---|---|---|---|
| **limit cycle** (autonomous) | circadian TTFL, redox, glycolytic, segmentation | Stuart–Landau `ż=(λ+iω)z−β|z|²z` | **yes (current)** |
| **relaxation oscillator** | **cell cycle** (CDK–cyclin, checkpoint sawtooth) | van der Pol / fast–slow with resets | **no** — phase is not smooth on a torus |
| **excitable / pulsatile** | p53, NF-κB, Ca²⁺ spikes | FitzHugh–Nagumo / integrate-and-fire | **no** — pulses, not sinusoids; "phase" undefined between pulses |
| **damped / driven** | many signalling rhythms that decay without forcing | driven linear oscillator | partial — needs an explicit drive port |
| **stochastic / noise-induced** | single-cell circadian jitter, coherence resonance | SDE limit cycle | partial — needs the stochastic pH extension |

**Implication for the framework.** The phasor/torus geometry is correct *only* for
the limit-cycle row. To be a complete cell model we must add at least:
- a **relaxation-oscillator primitive** for the cell cycle (fast–slow variables,
  checkpoint gates as state-dependent thresholds), and
- an **excitable primitive** for p53/NF-κB/Ca²⁺ (a slow recovery variable + a fast
  activator; pulses emitted when a threshold is crossed).
Both can live inside the port-Hamiltonian frame as base-layer `q` dynamics with
purpose-built `H`, `J`, `R` structure — but neither should be forced onto a
phasor. This directly extends the existing rhythmicity-gate philosophy: the gate
must classify a pool not just as rhythmic/non-rhythmic but by **oscillator type**.

### 2.3 What we have vs. what's missing

| clock/oscillator | in model? | priority | new machinery needed |
|---|---|---|---|
| circadian TTFL | ✅ | — | — |
| redox / peroxiredoxin | ✅ | — | (fix PoC 20 h → real ~24 h with phase offset) |
| **cell cycle** | ❌ | **highest** | relaxation oscillator + checkpoint gating + circadian→cell-cycle coupling |
| metabolic / glycolytic (ultradian) | ❌ | high | limit cycle (fits current machinery) at a faster band → multi-scale integrator |
| Ca²⁺ / cAMP signalling | ❌ | medium | excitable primitive; very fast band |
| p53 pulses | ❌ | medium | excitable primitive; DNA-damage input port |
| NF-κB | ❌ | medium | excitable/damped; cytokine input port |
| segmentation / developmental | ❌ | low (context-specific) | limit cycle; only in developmental cells |

**The single most important omission is the cell cycle** — a canonical oscillator,
tightly coupled to the circadian clock (circadian gating of mitosis is
well-established), and a *relaxation* oscillator that our phasor cannot represent.

---

## 3. Compartments — the complete taxonomy

Our five compartments are **functional process-modules**. Real cells are organized
on **two axes simultaneously**, and a complete model should decompose the
Hamiltonian along both.

### 3.1 Axis A — spatial / organelle (physical, currently absent)

| compartment | role | dynamical relevance |
|---|---|---|
| nucleus | transcription, chromatin, splicing | seat of the TTFL circadian clock |
| cytosol | translation, glycolysis, signalling | glycolytic oscillator, Ca²⁺ transients |
| **mitochondrion** | OXPHOS, TCA, ROS, Ca²⁺ buffer | own genome + own membrane potential; ROS ties to redox clock |
| peroxisome | β-oxidation, redox | **physical seat of part of the redox clock** |
| endoplasmic reticulum | folding, lipid synth, Ca²⁺ store | source of the excitable Ca²⁺ clock |
| Golgi | PTM, trafficking | post-translational timing |
| lysosome | degradation, mTOR hub, autophagy | nutrient-sensing signalling node |
| plasma membrane | transport, receptors, potential | input ports (Zeitgeber, drug, nutrient) live here |
| nucleolus | ribosome biogenesis | biosynthesis rate control |

Spatial compartments exchange mass through **defined transporters and
membrane-contact sites** (nuclear pores, mitochondrial carriers, ER–mito contacts).
These are **conservative mass bonds** — they fit the existing skew-symmetric
`J` mass-bond machinery cleanly and carry passivity. This is the *natural* next
extension because it requires no new dynamical primitive, only new nodes and
bonds.

### 3.2 Axis B — functional / process (what we have)

core_clock, redox, energy, signalling, biosynthesis — plus the missing ones a
complete cell needs: **cell-cycle/proliferation, stress/DNA-damage response,
protein homeostasis (proteostasis), autophagy/degradation, transport/secretion,
epigenetic/chromatin state**.

### 3.3 The two-axis (tensor) view

A molecular pool has *both* a location and a function: mitochondrial-TCA,
nuclear-transcription, cytosolic-glycolysis. The cleanest formalism is a
**compartment tensor** `H = Σ_{s,f} H_{s,f} + H_int`, where `s` indexes spatial
and `f` functional. Not every (s,f) cell is populated (sparse tensor), and
`H_int` carries the inter-compartment bonds (transport = mass bonds; signalling =
modulated ports). This generalizes the current flat 5-compartment sum without
discarding it — the present model is the `s`-marginalized (function-only) slice.

### 3.4 What we have vs. what's missing (compartments)

| compartment | in model? | priority | mapping |
|---|---|---|---|
| functional modules (5) | ✅ | — | current flat sum |
| **mitochondrion** | ❌ | **high** | spatial node set + transport mass bonds + ROS/Ca²⁺ ports |
| nucleus / cytosol split | ❌ | high | spatial split of existing pools; nuclear-pore mass bonds |
| ER + Ca²⁺ store | ❌ | medium | enables the excitable Ca²⁺ clock |
| peroxisome | ❌ | medium | anchors redox clock to a physical site |
| lysosome / autophagy | ❌ | medium | mTOR/nutrient signalling ports |
| cell-cycle module | ❌ | **high** | functional module hosting the relaxation oscillator |

---

## 4. Non-clock (aperiodic) events

Not everything with dynamics is a clock. A complete cell must also represent
events with **no phase at all** — and some of these need `H` shapes we do not
currently use.

| event class | examples | current handling | gap |
|---|---|---|---|
| **monotonic** | differentiation (pseudotime), aging | base-layer `q`, no phasor (design rule R3 already forbids phasor here) | ✅ representable; needs a drift/aging port |
| **transient pulse** | stress response, DNA-damage response, heat shock | base-layer `q` + input port | ✅ representable; overlaps with excitable clocks |
| **bistable switch** | cell-fate commitment, EMT, competence | **not representable** — needs a **double-well `H`** | ❌ current `H` is single-basin |
| **irreversible transition** | apoptosis, senescence, terminal differentiation | **not representable** — needs a **one-way / absorbing `H`** and possibly non-passive drive | ❌ conflicts with strict passivity |

The bistable and irreversible rows are the deepest conceptual gap: a cell that can
*commit* to a fate or *die* is not a single-basin passive system. Representing
fate decisions means a multi-well storage function (Waddington landscape as `H`),
and representing apoptosis means an absorbing state — both are real extensions of
the pH energy landscape, not just new nodes.

---

## 5. How each addition maps onto the port-Hamiltonian structure

Sorted by how much new mathematics each requires (least → most):

**Tier 0 — fits current machinery, just add nodes/bonds:**
- Spatial organelle compartments (Axis A) → new node sets + transport **mass bonds** (skew `J`), passivity preserved.
- Additional limit-cycle clocks (glycolytic, segmentation) → existing phasor, new `ω` in the clock bank. *Caveat:* fast bands make the ODE **multi-scale/stiff** → needs an implicit or multi-rate integrator.
- Monotonic and transient non-clock events → base-layer `q` + input ports (already supported).

**Tier 1 — new dynamical primitive, still inside pH:**
- **Cell cycle** (relaxation oscillator) → fast–slow `q` block with checkpoint gates as state-dependent thresholds; couple to circadian via a modulated (gating) port. Passivity needs care at the reset.
- **Excitable clocks** (p53, NF-κB, Ca²⁺) → activator/recovery `q` pair (FitzHugh–Nagumo embedded in `H`,`R`); pulse emission via threshold. The rhythmicity gate must be upgraded to a **dynamical-class classifier** (limit-cycle vs excitable vs relaxation vs monotonic).

**Tier 2 — extends the energy landscape itself:**
- **Bistable fate switches** → multi-well `H` (Waddington landscape); phase is undefined, geometry is the basin structure.
- **Irreversible transitions** (apoptosis/senescence) → absorbing states; may break strict global passivity and require an explicit driven, non-conservative port with honest accounting.

---

## 6. Honest assessment: how close are we to true biology?

- **Formal structure:** close. pH + conservation + passivity + two clock classes +
  two edge types is the right backbone and is genuinely more principled than a
  black-box surrogate.
- **Biological coverage:** far. We model ~2 of a dozen oscillators, 5 functional
  modules and no organelles, one timescale band, one dynamical class, and cannot
  yet represent fate commitment or death.
- **What the current model legitimately claims:** that a compartmental,
  multi-clock port-Hamiltonian *can be learned* and yields a falsifiable
  cross-omic cascade — a proof of concept for the *architecture*, on synthetic
  data.
- **What it does not yet claim:** to be a faithful model of any real cell.

The gap is not a flaw to hide; it is the roadmap.

---

## 7. Phased roadmap toward a complete generic cell

Each phase gated on the previous; every phase stays synthetic PoC until Phase E,
consistent with the standing "synthetic now, real data later" decision.

**Phase F — Spatial compartments (Tier 0).** Add Axis A organelles (start:
nucleus / cytosol / mitochondrion) as node sets with transport mass bonds.
Refactor `COMPARTMENT_CONFIG` to a sparse (spatial × functional) tensor;
generalize the flat sum to `H = Σ_{s,f} H_{s,f} + H_int`. Gate: passivity + all
conservation invariants still hold; current 5-module model recovered as the
function-only marginal.

**Phase G — Cell-cycle clock (Tier 1).** Add a relaxation-oscillator primitive
and a cell-cycle functional module; implement circadian→cell-cycle gating as a
modulated port. Upgrade the rhythmicity gate to classify oscillator *type*. Gate:
recover the known circadian-gating-of-mitosis phenomenology on synthetic data;
passivity honored across resets.

**Phase H — Excitable signalling clocks (Tier 1).** Add the FitzHugh–Nagumo
excitable primitive (p53, NF-κB, Ca²⁺) with damage/cytokine input ports and a
fast band. Introduce a multi-rate integrator for the timescale spread. Gate:
pulse statistics (frequency, refractory period) match target; no phasor assigned
to excitable pools.

**Phase I — Fate landscape (Tier 2).** Extend `H` to multi-well (bistable
commitment) and add absorbing states (apoptosis/senescence) with explicit,
honestly-accounted non-conservative drive. Gate: bistable switching and
irreversible commitment reproduced; energy bookkeeping remains consistent.

**Phase J — Multi-scale + real data.** Couple all bands with a stiff/multi-rate
solver; begin replacing synthetic pools with real multi-omic + organelle-resolved
data where it exists. Gate: cross-scale coupling stable; first real-data cascade
test.

---

## 8. What stays synthetic vs. needs real data

- **Synthetic-first (Phases F–I):** every new primitive (spatial bonds, relaxation
  and excitable oscillators, multi-well `H`) is validated on structured synthetic
  data with known ground truth first — this is how each dynamical class earns its
  place before real data arrives.
- **Needs real data (Phase J onward):** organelle-resolved abundances (spatial
  proteomics, mito-omics), true clock periods and phase offsets, measured
  degradation rates per compartment, and matched multi-omic time courses. Matched
  single-cell multi-omic circadian data remain scarce; near-term real grounding
  runs through bulk/pseudo-bulk circadian multi-omics plus independently measured
  turnover rates.

---

## 9. Open scientific questions / risks

1. **Multi-scale stiffness.** Coupling ms Ca²⁺ to day-scale cell cycle in one ODE
   is numerically stiff; may force implicit/multi-rate integration and complicate
   the passivity certificate.
2. **Passivity vs. life.** A cell that divides, commits, and dies is not globally
   passive. We must decide where strict passivity is a feature (homeostatic
   sub-systems) and where it must be relaxed to an explicit driven port (growth,
   apoptosis) — with honest energy accounting, not a hidden negative damping.
3. **Identifiability.** More compartments and clocks mean more parameters; without
   organelle-resolved and time-resolved data, many will be unidentifiable. The
   sparse-prior discipline must scale with the model.
4. **Oscillator-type classification.** The gate must reliably distinguish
   limit-cycle from excitable from relaxation from monotonic on noisy data — a
   hard inference problem and a single point of failure for the whole taxonomy.
5. **Scope discipline.** A "complete cell" is unbounded; each phase must define a
   concrete, testable increment rather than chasing completeness for its own sake.

---

*Prepared as groundwork for the next upgrade cycle. No code or manuscript was
modified in producing this document.*
