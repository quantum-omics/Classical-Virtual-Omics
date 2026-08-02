"""
fig5_data_overview.py  — Split into two figures (max 2 panels each)

  fig5a_heatmap.png   — standalone abundance heatmap, tall and clear
  fig5b_amplitude.png — 2-panel: cosinor amplitude | clock-gene fold amplitude

Usage:
    cd codes && PYTHONPATH=. python experiments/codes/fig5_data_overview.py
"""
import os
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

_THIS = os.path.dirname(os.path.abspath(__file__))
_SUITE = os.path.dirname(_THIS)                 # experiments/foundation
RES = os.path.join(_SUITE, "results")
FIG = os.path.join(_SUITE, "figures")
os.makedirs(FIG, exist_ok=True)

CIRC = "#c0392b";  PROT = "#2471a3";  META = "#1e8449"


def apply_style():
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.size": 9.0,
        "axes.titlesize": 10.0, "axes.labelsize": 9.0,
        "xtick.labelsize": 8.0, "ytick.labelsize": 8.0,
        "legend.fontsize": 7.5,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.8, "figure.dpi": 150, "savefig.dpi": 300,
    })


def panel_letter(ax, letter):
    ax.text(-0.12, 1.06, letter, transform=ax.transAxes,
            fontsize=13, fontweight="bold", va="top", ha="left")


def fit_cosinor(q, t, omega):
    A_mat = np.column_stack([np.cos(omega * t), np.sin(omega * t), np.ones_like(t)])
    c, _, _, _ = np.linalg.lstsq(A_mat, q, rcond=None)
    return np.sqrt(c[0]**2 + c[1]**2)


def main():
    apply_style()
    print("[fig5] Loading real omics data...")
    try:
        from cvomics.data.data_adapter import load_real_omics
    except ImportError:
        print("  ERROR: run from codes/ with PYTHONPATH=.")
        sys.exit(1)

    omics = load_real_omics(total_hours=48.0, seed=0)
    t  = omics["t"]
    eG = omics["expression"]["genomics"]
    eP = omics["expression"]["proteome"]
    eM = omics["expression"]["metabolome"]
    w  = omics["omega_clock"]

    N_G, N_P, N_M, T = 40, 35, 25, len(t)
    expr_all = np.vstack([eG, eP, eM])      # (100, T)

    aG = np.array([fit_cosinor(eG[i], t, w) for i in range(N_G)])
    aP = np.array([fit_cosinor(eP[i], t, w) for i in range(N_P)])
    aM = np.array([fit_cosinor(eM[i], t, w) for i in range(N_M)])

    clock_genes = ["Nr1d1", "Dbp", "Arntl", "Per2"]
    clock_amps  = [27.8, 20.5, 11.9, 6.2]

    # ══════════════════════════════════════════════════════════════════════════
    # Fig 5a — Standalone heatmap
    # ══════════════════════════════════════════════════════════════════════════
    fig_h = plt.figure(figsize=(9, 6.5))
    ax_h  = fig_h.add_axes([0.10, 0.11, 0.72, 0.76])  # leaves right margin for labels

    ez = (expr_all - expr_all.mean(axis=1, keepdims=True)) / (
          expr_all.std(axis=1, keepdims=True) + 1e-8)
    vz = np.percentile(np.abs(ez), 95)

    im = ax_h.imshow(ez, aspect="auto", cmap="RdBu_r",
                     vmin=-vz, vmax=vz, interpolation="nearest")

    for b in [N_G, N_G + N_P]:
        ax_h.axhline(b - 0.5, color="white", lw=1.8, alpha=0.9)

    # Layer labels — placed at right edge in axes fraction coords
    total = N_G + N_P + N_M
    for mid, lbl, col in [
        (N_G / 2 - 0.5,               "Genomics (G)", CIRC),
        (N_G + N_P / 2 - 0.5,         "Proteome (P)", PROT),
        (N_G + N_P + N_M / 2 - 0.5,   "Metabolome (M)", META),
    ]:
        yf = 1.0 - (mid + 0.5) / total  # top=0 for imshow
        ax_h.text(1.20, yf, lbl, va="center", ha="left", fontsize=9,
                  color=col, fontweight="bold",
                  transform=ax_h.transAxes)

    tick_h   = [0, 8, 16, 24, 32, 40, 48]
    tick_idx = [int(np.argmin(np.abs(t - h))) for h in tick_h]
    ax_h.set_xticks(tick_idx)
    ax_h.set_xticklabels([str(h) for h in tick_h])
    for c in [1, 2]:
        ci = int(np.argmin(np.abs(t - c * 24)))
        ax_h.axvline(ci - 0.5, color="white", lw=1.0, ls="--", alpha=0.5)

    ax_h.set_xlabel("Time (h)", fontsize=9)
    ax_h.set_ylabel("Molecular pool index", fontsize=9)
    ax_h.set_title(
        "Row-normalised abundance across 48 h (z-score)\n"
        "Mouse liver tri-omic · Zhang 2014 / Robles 2014 / ST002079",
        fontsize=10, pad=8)

    cax = fig_h.add_axes([0.84, 0.18, 0.025, 0.55])
    cb  = fig_h.colorbar(im, cax=cax)
    cb.set_label("z-score", fontsize=8)
    cb.ax.tick_params(labelsize=7)

    out_h = os.path.join(FIG, "fig5a_heatmap.png")
    fig_h.savefig(out_h, dpi=300, bbox_inches="tight")
    plt.close(fig_h)
    print(f"[fig5a] Saved → {out_h}")

    # ══════════════════════════════════════════════════════════════════════════
    # Fig 5b — 2-panel: cosinor amplitude | clock-gene fold amplitude
    # ══════════════════════════════════════════════════════════════════════════
    fig_b, (ax_amp, ax_clk) = plt.subplots(1, 2, figsize=(10, 4.5))
    fig_b.subplots_adjust(left=0.09, right=0.97, top=0.87, bottom=0.14, wspace=0.40)

    # Left — violin + strip
    layer_amps   = [aG, aP, aM]
    layer_names  = ["Genomics\n(n=40)", "Proteome\n(n=35)", "Metabolome\n(n=25)"]
    layer_colors = [CIRC, PROT, META]

    vp = ax_amp.violinplot(layer_amps, positions=[1, 2, 3],
                           showmeans=True, showextrema=True, widths=0.50)
    for pc, col in zip(vp["bodies"], layer_colors):
        pc.set_facecolor(col); pc.set_alpha(0.68)
    for key in ("cmeans", "cmins", "cmaxes", "cbars"):
        if key in vp:
            vp[key].set_color("0.3"); vp[key].set_linewidth(1.0)

    rng = np.random.default_rng(99)
    for i, (amps, col) in enumerate(zip(layer_amps, layer_colors)):
        x = rng.uniform(i + 0.88, i + 1.12, size=len(amps))
        ax_amp.scatter(x, amps, s=16, color=col, alpha=0.65,
                       edgecolors="k", linewidths=0.3, zorder=4)

    gate = 0.2
    ax_amp.axhline(gate, color="0.4", lw=1.2, ls="--")
    # Threshold label — far right, below data
    ax_amp.text(3.45, gate + 0.05, f"gate threshold\n(amp={gate})",
                fontsize=7, color="0.4", va="bottom", ha="right")

    # Rhythmic percentage — above each violin, outside data.
    #
    # IMPORTANT: the fraction reported here must come from the production
    # rhythmicity gate (data.rhythmicity_gate.detect_all_layers), the same
    # function train_surrogate.py uses, so the figure agrees with the model
    # and the manuscript text. Counting `amplitude > gate` at the 24 h
    # period alone is NOT the gate: it ignores the SNR criterion and the
    # redox band, and gives 18/40/24% against the gate's 30/20/32%.
    from cvomics.data.rhythmicity_gate import detect_all_layers
    _gate = detect_all_layers(omics)
    _layers = ("genomics", "proteome", "metabolome")
    ymax = max(max(aG), max(aP), max(aM))
    for i, (layer, col) in enumerate(zip(_layers, layer_colors)):
        _lab = np.asarray(_gate[layer]["clock_label"])
        pct = 100.0 * float((_lab != "none").mean())
        ax_amp.text(i + 1, ymax * 1.04,
                    f"{pct:.0f}% rhythmic",
                    ha="center", va="bottom", fontsize=7,
                    color=col, fontweight="bold")

    ax_amp.set_xticks([1, 2, 3])
    ax_amp.set_xticklabels(layer_names, fontsize=8)
    ax_amp.set_ylabel("Cosinor amplitude (z-score units)", fontsize=9)
    ax_amp.set_title("24 h cosinor amplitude per omic layer", fontsize=10)
    ax_amp.set_ylim(-0.3, ymax * 1.15)
    ax_amp.grid(True, axis="y", alpha=0.18, lw=0.5)
    panel_letter(ax_amp, "a")

    # Right — clock-gene bar
    bars = ax_clk.barh(clock_genes, clock_amps, color=CIRC, alpha=0.82,
                       edgecolor="k", linewidth=0.7, height=0.55)
    ax_clk.axvline(2.0, color="0.45", lw=1.0, ls="--", alpha=0.75)
    # Threshold annotation below x-axis
    ax_clk.text(2.1, -0.85, "2× threshold", fontsize=7, color="0.45",
                va="top", ha="left")
    for bar, val in zip(bars, clock_amps):
        ax_clk.text(val + 0.3, bar.get_y() + bar.get_height() / 2,
                    f"{val:.1f}×", va="center", fontsize=8,
                    fontweight="bold", color=CIRC)
    ax_clk.set_xlim(0, max(clock_amps) * 1.20)
    ax_clk.set_xlabel("Fold amplitude (max / min)", fontsize=9)
    ax_clk.set_title("Canonical clock-gene signal quality\n(Zhang 2014 transcriptome)", fontsize=10)
    ax_clk.grid(True, axis="x", alpha=0.18, lw=0.5)
    panel_letter(ax_clk, "b")

    fig_b.suptitle(
        "Rhythmicity in the tri-omic dataset · 100 pools (G=40, P=35, M=25) · 48 h",
        fontsize=10, fontweight="bold", y=1.01)

    out_b = os.path.join(FIG, "fig5b_amplitude.png")
    fig_b.savefig(out_b, dpi=300, bbox_inches="tight")
    plt.close(fig_b)
    print(f"[fig5b] Saved → {out_b}")


if __name__ == "__main__":
    main()
