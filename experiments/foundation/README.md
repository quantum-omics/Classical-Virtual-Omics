# HNN-Omics — Experiments

This directory is the **canonical, self-contained record** of all experiments for:

> *Learning the Cellular Dynamics as a Port-Hamiltonian System*
> — mouse-liver tri-omic circadian data, real data only.

> [!IMPORTANT]
> This entire `experiments/` folder is **gitignored** — it contains raw data files,
> model checkpoints, and large outputs that are not tracked by git. Everything needed
> to reproduce or continue the work lives here. Copy or transfer this folder to any
> new machine before starting work.

For a detailed session diary see [`reports/SESSION_LOG.md`](reports/SESSION_LOG.md).

---

## Directory Layout

```
experiments/
├── README.md                          ← this file (start here)
│
├── data/                              ← ALL experiment data (gitignored, self-contained)
│   ├── README.md                      ← data provenance, accessions, path discovery
│   └── real/                          ← mouse-liver tri-omic circadian dataset
│       ├── PROVENANCE.md
│       ├── real_omics_bundle.tar.gz   ← full archive for transfer/backup
│       ├── transcriptome/             ← Zhang 2014 (GEO GSE54650)
│       ├── proteome/                  ← Robles 2014 (SILAC + Table S4)
│       └── metabolome/                ← Metabolomics Workbench ST002079
│
├── codes/                             ← experiment scripts
│   ├── README.md                      ← script table + one-loop regeneration command
│   ├── run_real.sh                    ← main launcher: train + render figures
│   ├── fig5_data_overview.py          → fig5a_heatmap.png + fig5b_amplitude.png
│   ├── fig6_rhythmicity_gate.py       → fig6a_periodogram.png + fig6b_acrophase.png
│   ├── fig8_connectome_analysis.py    → fig8a_J_heatmap.png + fig8b_R_rates.png
│   ├── fig9_cascade_mechanism.py      → fig9_cascade_mechanism.png
│   ├── fig10_compartment_energy.py    → fig10_compartment_energy.png
│   └── config/
│       ├── run_real_seed0.yaml
│       ├── run_real_seed1.yaml
│       └── run_real_seed2.yaml
│
├── figures/                           ← publication figures (source of truth for manuscript)
│   ├── fig1_two_clock_phase.png       ← two-clock gate: detected acrophase circles
│   ├── fig2_dual_cascade.png          ← transcript→protein cascade validation
│   ├── fig3_loss.png                  ← training convergence curves
│   ├── fig4_validation.png            ← held-out forecast + AUROC
│   ├── fig5a_heatmap.png              ← standalone: tri-omic abundance heatmap (48 h)
│   ├── fig5b_amplitude.png            ← 2-panel: cosinor amplitudes + clock gene QC
│   ├── fig6a_periodogram.png          ← 2-panel: Lomb-Scargle + gate assignment bars
│   ├── fig6b_acrophase.png            ← 2-panel: acrophase strip + SNR decision boundary
│   ├── fig8a_J_heatmap.png            ← standalone: learned |J| coupling matrix
│   ├── fig8b_R_rates.png              ← 2-panel: coupling violin + dissipation rates
│   ├── fig9_cascade_mechanism.png     ← arctan phase-lag mechanism + learned vs. published
│   ├── fig10_compartment_energy.png   ← Hamiltonian energy decomposition + passivity
│   └── archive/                       ← old composite figures (kept for reference)
│
├── results/                           ← numerical outputs
│   ├── results_real_summary.json      ← validation ladder (mean ± SD, n=3 seeds)
│   ├── J_Omics_100nodes.csv           ← learned J matrix (100×100)
│   └── R_Omics_100nodes.csv           ← learned R matrix (100 diagonal entries)
│
├── checkpoints/                       ← trained model weights
│   ├── model_seed0.pt                 ← seed 0, 300 epochs, local Mac CPU
│   ├── model_seed1.pt
│   └── model_seed2.pt
│
└── reports/                           ← all narrative documents
    ├── SESSION_LOG.md                 ← per-session work diary ← START HERE NEXT TIME
    ├── HNN_OMICS_RUN_LOG.md           ← training run details, validation ladder table
    ├── SCALE_UP_PLAN.md               ← GCP GPU scale-up plan
    ├── SCIENTIFIC_PLAN.md             ← scientific roadmap (biology, compartments, clocks)
    └── FINDINGS.md                    ← key findings and caveats summary
```

---

## Reproducing the Results

### Prerequisites

The `experiments/` folder must be present with data intact. If starting from a fresh
clone, either:
- Transfer the full `experiments/` folder, OR
- Extract from the bundle: `cd experiments/data/real && tar xzf real_omics_bundle.tar.gz`

### Step 1 — Retrain (if needed)

```bash
cd codes        # always run from the codes/ directory

# Full run — 3 seeds × 300 epochs, ~20 min on Mac CPU:
bash experiments/codes/run_real.sh

# Single seed:
PYTHONPATH=. python train_surrogate.py \
  --source real --epochs 300 --seed 0 --total_hours 48
```

### Step 2 — Regenerate figures

```bash
cd codes

for script in \
  experiments/codes/fig5_data_overview.py \
  experiments/codes/fig6_rhythmicity_gate.py \
  experiments/codes/fig8_connectome_analysis.py \
  experiments/codes/fig9_cascade_mechanism.py \
  experiments/codes/fig10_compartment_energy.py ; do
    echo "=== $script ===" && PYTHONPATH=. python "$script"
done
```

### Step 3 — Sync figures to manuscript and compile PDF

```bash
# From repository root:
cp codes/experiments/figures/fig*.png hnn-omics-manuscript/

cd hnn-omics-manuscript
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode main.tex   # second pass for cross-references
```

---

## GCP GPU Scale-Up

For large runs (≥10 seeds, ≥1000 epochs) on GCP, set `HNN_REAL_DATA_DIR` to point
to the data on a GCS-mounted bucket or attached disk:

```bash
# Mount GCS bucket (once):
gcsfuse hnn-omics-data /mnt/gcs

# Then run — no code changes needed:
export HNN_REAL_DATA_DIR=/mnt/gcs/data/real
cd codes && bash experiments/codes/run_real.sh --seed 0
```

Results write to `experiments/` on local disk. Sync back when done:
```bash
gsutil -m cp -r experiments/checkpoints/ gs://hnn-omics-results/
gsutil -m cp -r experiments/results/     gs://hnn-omics-results/
```

See [`reports/SCALE_UP_PLAN.md`](reports/SCALE_UP_PLAN.md) for the full GCP setup checklist.

---

## Model Architecture Quick-Reference

```
Generic_pHNN(N_total, N_rhythmic, hidden_dim, n_ports)
  ├── energy_net   (AbundanceGNN_EnergyNet)
  ├── dynamic_j    (Sparse_Dynamic_J_Net: encoder → j_GG, j_PP, j_MM)
  ├── r_net        (State_Dependent_R_Net: → F.softplus → rates h⁻¹)
  └── port_net     (ModulatedPort_Net)

Checkpoint keys:
  state['N_total']    = 100   (= n_G + n_P + n_M = 40 + 35 + 25)
  state['N_rhythmic'] = 27
  state['state_dim']  = 181   ← use THIS as input width (≠ N_total)
  state['hidden_dim'] = 128
  state['n_ports']    = 3
  state['epochs']     = 300
  state['seed']       = 0/1/2
```

> [!WARNING]
> Use `state['state_dim']` (= 181) as the network input width, NOT `N_total` (= 100).

---

## Validation Ladder (local Mac draft, n = 3 seeds × 300 epochs)

| Rung | Test | Result | Verdict |
|------|------|--------|---------|
| Passivity | max(Ḣ)\|_{u=0} ≤ 0 | −1.8×10⁻³ ± 0.8×10⁻³, 0% violating | **PASS** |
| Edge recovery | AUROC vs permuted null | 0.941 ± 0.012 (z = 5.6 ± 1.2) | **PASS** |
| Held-out forecast | last 20% trajectory | RMSE 0.324 ± 0.0002, energy r = 0.79 ± 0.09 | **PASS** |
| Cascade (aggregate) | predicted vs measured lag | 5.69 ± 0.03 h vs 4.90 h, RMSE 2.40 h | **PASS** |
| Cascade (per-gene) | Pearson r | −0.06 ± 0.06 (n.s., p > 0.37) | **FAIL** |
| Internal dual cascade | G→P, P→M | too few rhythmic pairs | **INCONCLUSIVE** |

Machine-readable: [`results/results_real_summary.json`](results/results_real_summary.json)

---

## Figure Layout Rules (enforced in all scripts)

1. **Max 2 panels per figure file.** Heatmaps = 1 panel.
2. **No legend overlapping plot data** — use `bbox_to_anchor` below axes.
3. **Legend font** ≤ 7.5 pt. Full explanation in LaTeX caption.
4. **DPI**: always `dpi=300` on `savefig`.
5. **Panel letter**: `ax.text(-0.12, 1.06, 'a', transform=ax.transAxes, fontsize=13, fontweight='bold')`.

---

## Next Steps (priority order)

1. **GPU scale-up** — ≥10 seeds × ≥1000 epochs on GCP L4 → see `reports/SCALE_UP_PLAN.md`
2. **Verify fig9 / fig10** still obey max-2-panel rule (may already be compliant)
3. **Optional new figures** — free-integration trajectory overlay, seed variability supplement
4. **Manuscript expansion** — expand Results & Discussion once GPU numbers are in
