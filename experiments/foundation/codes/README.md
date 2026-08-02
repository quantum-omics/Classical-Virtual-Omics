# experiments/codes — Figure & Experiment Scripts

All scripts must be run from the `codes/` directory (one level above this folder):

```bash
cd codes   # repository codes root — ALWAYS run from here
PYTHONPATH=. python experiments/codes/<script>.py
```

---

## Scripts

| Script | Output(s) | Panels | Description |
|--------|-----------|--------|-------------|
| `fig5_data_overview.py` | `fig5a_heatmap.png` | 1 | Tri-omic z-score abundance heatmap, 100 nodes × 48 h |
| | `fig5b_amplitude.png` | 2 | Cosinor amplitude violin + clock-gene fold-amplitude bar |
| `fig6_rhythmicity_gate.py` | `fig6a_periodogram.png` | 2 | Lomb-Scargle periodogram + gate-assignment bar chart |
| | `fig6b_acrophase.png` | 2 | Acrophase strip plot + amplitude/SNR gate boundary |
| `fig8_connectome_analysis.py` | `fig8a_J_heatmap.png` | 1 | Learned \|J\| coupling matrix heatmap (100 × 100) |
| | `fig8b_R_rates.png` | 2 | Per-node coupling violin + dissipation rate bar |
| `fig9_cascade_mechanism.py` | `fig9_cascade_mechanism.png` | 2 | arctan phase-lag mechanism + learned vs. published lags |
| `fig10_compartment_energy.py` | `fig10_compartment_energy.png` | 2 | Hamiltonian energy fractions + passivity per compartment |

Training figures (fig1–fig4) are written directly by `train_surrogate.py` (in `codes/`).

---

## Regenerate All Figures

```bash
cd codes
for script in \
  experiments/codes/fig5_data_overview.py \
  experiments/codes/fig6_rhythmicity_gate.py \
  experiments/codes/fig8_connectome_analysis.py \
  experiments/codes/fig9_cascade_mechanism.py \
  experiments/codes/fig10_compartment_energy.py ; do
    echo "=== $script ==="
    PYTHONPATH=. python "$script"
done
```

---

## Figure Layout Rules

1. **Max 2 panels per output file.** Standalone heatmaps = 1 panel.
2. **No legend overlapping data** — use `bbox_to_anchor` below the axes, or
   `ax.text(x, y, ..., transform=ax.transAxes)` for annotations.
3. **Legend font**: `fontsize=7–7.5`. Full explanation goes in the LaTeX caption.
4. **Save**: always `fig.savefig(..., dpi=300, bbox_inches='tight')`.
5. **Panel letter**: `ax.text(-0.12, 1.06, 'a', transform=ax.transAxes, fontsize=13, fontweight='bold')`.

---

## Config

`config/` contains per-seed YAML files used by `run_real.sh`:

```yaml
# run_real_seed0.yaml
source: real
seed: 0
epochs: 300
total_hours: 48.0
```
