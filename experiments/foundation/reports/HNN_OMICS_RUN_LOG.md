# HNN-Omics — Run Log

Composite compartmental port-Hamiltonian (metriplectic GNN-pHNN) model of cell
dynamics fit to a **real mouse-liver tri-omic circadian dataset** assembled from
public repositories. Manuscript: *"Learning the Cellular Dynamics as a
Port-Hamiltonian System"*.

---

## Data

Cross-cohort, phase-aligned (see `codes/data/real/PROVENANCE.md`):

| Layer | Source | Accession | Sampling |
|---|---|---|---|
| Transcriptome | Zhang et al. 2014, PNAS 111:16219 (PMID 25349387) | GEO GSE54650 | CT18–64, 2 h (48 h, 2 cycles), 22,105 genes |
| Proteome | Robles, Cox & Mann 2014, PLoS Genet 10:e1004047 (PMID 24391516) | SILAC + Table S4 | CT0–45, 3 h (48 h), 3,072 proteins |
| Metabolome | Metabolomics Workbench ST002079 (Baylor) | AN003391/AN003392 | ZT0–20, 4 h (24 h, 1 cycle), 3,552 features |

- Layers matched by gene/protein symbol, aligned on circadian phase (CT/ZT), **not** same-animal.
- Raw scales normalized by monotone per-layer transform (`_normalize_layer`): log2 then robust affine to O(1–10). Preserves phase and relative amplitude.
- Clock-gene QC (transcriptome fold amplitude): Nr1d1 27.8×, Dbp 20.5×, Arntl 11.9×, Per2 6.2×.

---

## Model-Independent Validation Targets (not learned)

- **Transcript→protein lag** from published half-lives (Schwanhäusser 2011, PMID 21593866): protein k_deg ≈ 0.015/h → arctan(ω/k_deg) ≈ 5.8 h.
- **Author-measured lag** (Robles Table S4): 139 matched genes, median ≈ 5.7 h; 27 co-selected transcript→protein pairs used as the scored cascade target.

---

## Training Run (Local Mac, No GPU)

**Command:**
```bash
cd codes
PYTHONPATH=. python train_surrogate.py --source real --epochs 300 --seed {0,1,2} --total_hours 48
```
Or via launcher: `bash experiments/codes/run_real.sh`

**Model:** Generic_pHNN, 1,616,349 params, 100 nodes (40 G + 35 P + 25 M), hidden_dim=128, 3 ports.
**Duration:** ~20 min total (3 seeds × 300 epochs; ~14 min seed-0 with one-time import/font-cache overhead, then ~3 min/seed).
**Conservation:** moiety conservation < 1e-15 throughout.

---

## Validation Ladder (mean ± SD, n=3 seeds)

| Rung | Test | Result | Verdict |
|---|---|---|---|
| Passivity | max(Ḣ)\|_{u=0} ≤ 0 | −1.8×10⁻³ ± 0.8×10⁻³, 0% violating | **PASS** |
| Edge recovery | AUROC vs permuted null | 0.941 ± 0.012 (z = 5.6 ± 1.2) | **PASS** |
| Held-out forecast | last 20% trajectory | RMSE 0.324 ± 0.0002, energy r 0.79 ± 0.09 | **PASS** |
| Cascade (aggregate) | predicted vs measured lag | 5.69 ± 0.03 h vs 4.90 h, RMSE 2.40 h | **PASS** |
| Cascade (per-gene) | Pearson r | −0.06 ± 0.06 (n.s., p > 0.37) | **FAIL** |
| Internal dual cascade | circadian G→P, redox P→M | too few rhythmic pairs | **INCONCLUSIVE** |

Machine-readable: `experiments/results/results_real_summary.json`

---

## Honest Caveats (stated in manuscript)

- Aggregate cascade physics correct (mammalian half-lives, untuned); no per-gene skill because k_deg is a layer-level prior, not per-gene measurements.
- Metabolome sampling limit: 6 pts / 4 h / single cycle cannot resolve 24 h; the gate assigns reconstructed metabolite pools to the 20 h band — a sampling artifact, not a genuine redox clock.
- Redox proteins largely non-rhythmic at abundance level (~2/8 curated enzymes pass cosinor p<0.05) — consistent with post-translational redox oscillator.
- Cross-cohort alignment (three cohorts, phase-matched only).

---

## Outputs

| Artefact | Location |
|----------|----------|
| Model checkpoints (3 seeds) | `experiments/checkpoints/model_seed{0,1,2}.pt` |
| **Training figures** (fig1–fig4) | `experiments/figures/fig{1,2,3,4}_*.png` |
| **Data heatmap** (fig5a) | `experiments/figures/fig5a_heatmap.png` |
| **Rhythmicity amplitudes** (fig5b) | `experiments/figures/fig5b_amplitude.png` |
| **Periodogram + gate** (fig6a) | `experiments/figures/fig6a_periodogram.png` |
| **Acrophase + SNR** (fig6b) | `experiments/figures/fig6b_acrophase.png` |
| **J coupling heatmap** (fig8a) | `experiments/figures/fig8a_J_heatmap.png` |
| **Dissipation rates** (fig8b) | `experiments/figures/fig8b_R_rates.png` |
| **Phase-lag mechanism** (fig9) | `experiments/figures/fig9_cascade_mechanism.png` |
| **Compartment energy** (fig10) | `experiments/figures/fig10_compartment_energy.png` |
| Validation summary JSON | `experiments/results/results_real_summary.json` |
| J matrix (learned connectome) | `experiments/results/J_Omics_100nodes.csv` |
| R matrix (dissipation) | `experiments/results/R_Omics_100nodes.csv` |
| Manuscript (LaTeX + PDF) | `hnn-omics-manuscript/main.tex` / `main.pdf` |
| Old composite figures (archived) | `experiments/figures/archive/` |

---

## Pending — Extended GPU Runs (GCP L4 VM)

See `experiments/reports/SCALE_UP_PLAN.md` for the blocking issue (GCP org
reauth), the fix (service-account key), and the extended run plan (≥10 seeds ×
≥1000 epochs, hyperparameter sweep). Results from the GPU run will replace the
local numbers above as a drop-in with no changes to the file layout or JSON schema.
