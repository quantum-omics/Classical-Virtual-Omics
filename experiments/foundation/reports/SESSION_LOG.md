# HNN-Omics — Session Log

Chronological log of all work sessions on the manuscript figures and experiments.
Each session records what was done, what files changed, and what the next steps are.

---

## Session 2026-07-14  (Local Mac, Antigravity AI pair programming)

### Goal
Upgrade manuscript figures from the initial set (4 figures, minimal results) to
a full publication-quality figure set matching the port-Hamiltonian narrative.
New constraint: **max 2 panels per figure, legends must not overlap data**.

### What was done

#### 1. Data exploration & new figure scripts written

All scripts live in `experiments/codes/`. They are run from the `codes/` directory:

```bash
cd codes && PYTHONPATH=. python experiments/codes/<script>.py
```

| Script | Output(s) | Description |
|--------|-----------|-------------|
| `fig5_data_overview.py` | `fig5a_heatmap.png` | Standalone: tri-omic z-score heatmap across 48 h (100 nodes × 48 timepoints), circadian banding visible. Layer labels placed in axes-fraction coordinates to avoid colorbar overlap. |
| | `fig5b_amplitude.png` | 2-panel: cosinor amplitude violin per omic layer + clock-gene fold-amplitude bar (Per2, Arntl, Dbp, Nr1d1) |
| `fig6_rhythmicity_gate.py` | `fig6a_periodogram.png` | 2-panel: Lomb–Scargle periodogram (rhythmic vs. non-rhythmic pool) + gate-assignment bar chart (Circadian / Redox / Non-rhythmic per layer) |
| | `fig6b_acrophase.png` | 2-panel: acrophase strip plot per layer + gate decision boundary in amplitude–SNR space |
| `fig8_connectome_analysis.py` | `fig8a_J_heatmap.png` | Standalone: learned skew-symmetric \|J\| coupling matrix (block-diagonal, 100×100), colorbar on right, block separators in white |
| | `fig8b_R_rates.png` | 2-panel: per-node out-coupling strength violin + per-node dissipation rate bar with published k_deg reference lines |

Previously existing scripts (unchanged, still produce their original outputs):

| Script | Output(s) |
|--------|-----------|
| `fig9_cascade_mechanism.py` | `fig9_cascade_mechanism.png` |
| `fig10_compartment_energy.py` | `fig10_compartment_energy.png` |

Training outputs (already existed from prior run):

| Script/Command | Output(s) |
|----------------|-----------|
| `train_surrogate.py --source real --epochs 300 --seed {0,1,2}` | `checkpoints/model_seed{0,1,2}.pt`, `fig1_two_clock_phase.png`, `fig2_dual_cascade.png`, `fig3_loss.png`, `fig4_validation.png`, `results/results_real_summary.json` |

#### 2. Figure layout rules established (applies to all new/future scripts)

- **Maximum 2 panels per figure file.**
- **No legend inside plot axes** — use `bbox_to_anchor` below the axes, or text annotations in axes-fraction coordinates (`transform=ax.transAxes`).
- **Small legend font**: `fontsize=7–7.5`, explained fully in the LaTeX caption.
- **Heatmaps / standalone plots** are single-figure, full-page for maximum clarity.
- **DPI**: always `dpi=300` on `savefig`.
- All `rcParams` set at top of each script via `apply_style()`.

#### 3. Manuscript LaTeX updated

File: `hnn-omics-manuscript/main.tex`

Changes:
- Replaced `\includegraphics{fig5_data_overview.png}` (3-panel composite) with two
  separate `\begin{figure}` environments: `fig5a_heatmap.png` and `fig5b_amplitude.png`.
- Replaced `\includegraphics{fig6_rhythmicity_gate.png}` (4-panel composite) with two
  separate environments: `fig6a_periodogram.png` and `fig6b_acrophase.png`.
- Replaced `\includegraphics{fig8_learned_connectome.png}` (3-panel composite) with two
  separate environments: `fig8a_J_heatmap.png` and `fig8b_R_rates.png`.
- Updated all figure captions with detailed, per-panel text.
- Fixed undefined `\textcolor{darkgreen}` → `\textcolor{green!60!black}` (fig10 caption).
- Updated cross-references: `fig:data_overview` → `fig:data_heatmap` + `fig:data_amplitude`.
- **PDF compiles cleanly** (two-pass pdflatex, 30 pages, 0 errors).

#### 4. Old composite figures archived

Moved to `experiments/figures/archive/`:
- `fig5_data_overview.png` (was 3-panel)
- `fig6_rhythmicity_gate.png` (was 4-panel)
- `fig8_learned_connectome.png` (was 3-panel)

#### 5. Key engineering decisions / lessons

- **Generic_pHNN constructor** takes `(N_total, N_rhythmic, hidden_dim, n_ports)` — **not** `n_nodes`, `d_hidden`, `n_layers_H` etc. Always read from the checkpoint keys: `state['N_total']`, `state['N_rhythmic']`, `state['hidden_dim']`, `state['n_ports']`.
- **state_dim** ≠ `N_total`. The checkpoint stores `state['state_dim']` (= 181 for the 100-node run). Use this as the input width when calling sub-networks.
- **J sub-matrices** are output as upper-triangular vectors by `dynamic_j.j_GG(enc)` etc. Reconstruct with `np.triu_indices(n, k=1)` then skew-symmetrise.
- **R rates** are raw logits; apply `F.softplus` to get positive rates in h⁻¹.
- Learned rates ≈ 0.6–0.8 h⁻¹, which is ~40–50× higher than published protein turnover (0.015 h⁻¹) — this is the mechanistic cause of the shortened predicted phase lag (1.5–1.9 h vs 5.8 h from published half-lives). Documented as known limitation in manuscript.

---

### Current figure inventory (`experiments/figures/`)

| File | Status | Panels | In manuscript as |
|------|--------|--------|-----------------|
| `fig1_two_clock_phase.png` | ✅ stable | 2 | `fig:two_torus` |
| `fig2_dual_cascade.png` | ✅ stable | 2 | `fig:dual_cascade` |
| `fig3_loss.png` | ✅ stable | 1 | `fig:loss` |
| `fig4_validation.png` | ✅ stable | 2 | `fig:validation` |
| `fig5a_heatmap.png` | ✅ new | 1 (standalone) | `fig:data_heatmap` |
| `fig5b_amplitude.png` | ✅ new | 2 | `fig:data_amplitude` |
| `fig6a_periodogram.png` | ✅ new | 2 | `fig:rhythmicity_gate` |
| `fig6b_acrophase.png` | ✅ new | 2 | `fig:acrophase_gate` |
| `fig8a_J_heatmap.png` | ✅ new | 1 (standalone) | `fig:J_heatmap` |
| `fig8b_R_rates.png` | ✅ new | 2 | `fig:learned_connectome` |
| `fig9_cascade_mechanism.png` | ⚠️ pending refactor | 2 | `fig:cascade_mechanism` |
| `fig10_compartment_energy.png` | ⚠️ pending refactor | 2 | `fig:compartment_energy` |
| `archive/fig5_data_overview.png` | 🗄 archived | — | — |
| `archive/fig6_rhythmicity_gate.png` | 🗄 archived | — | — |
| `archive/fig8_learned_connectome.png` | 🗄 archived | — | — |

---

### Next session — What to do next

**Priority 1 — Verify fig9 and fig10 still follow max-2-panel rule**

```bash
cd codes && PYTHONPATH=. python experiments/codes/fig9_cascade_mechanism.py
cd codes && PYTHONPATH=. python experiments/codes/fig10_compartment_energy.py
```

If either produces > 2 panels in a single figure, split it using the same pattern
as fig5/fig6/fig8 (see `fig5_data_overview.py` for the template).

**Priority 2 — GPU scale-up run (GCP)**

See `reports/SCALE_UP_PLAN.md`. Once auth is resolved:
- Run ≥ 10 seeds × ≥ 1000 epochs
- Update `results/results_real_summary.json` (same schema, just more seeds)
- Re-render all figure scripts against new checkpoints (scripts are seed-agnostic)
- No LaTeX changes needed

**Priority 3 — Additional figures for manuscript discussion**

Possible additions:
- Fig 7: free-integration trajectory overlaid on real data (requires `model.integrate()`)
- Extended fig 8: cross-omic coupling blocks (G–P, G–M, P–M) if architecture is updated
- Supplement: seed-to-seed variability (already have 3 seeds, can overlay distributions)

---

## Session history (earlier)

| Date | Event |
|------|-------|
| Pre-2026-07-14 | Initial model trained (3 seeds × 300 epochs, local Mac). Baseline figures fig1–fig4 generated. Manuscript draft written. |
| 2026-07-14 | Major figure refactor session (this session). See above. |
