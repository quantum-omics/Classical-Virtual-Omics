"""
fig6_rhythmicity_gate.py  — Split into two figures (max 2 panels each)

  fig6a_periodogram.png  — 2-panel: Lomb-Scargle spectral example | gate assignment bar chart
  fig6b_acrophase.png    — 2-panel: acrophase scatter | amplitude-vs-SNR gate decision

Usage:
    cd codes && PYTHONPATH=. python experiments/codes/fig6_rhythmicity_gate.py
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

CIRC = "#c0392b";  REDOX = "#2471a3";  META = "#1e8449"
GREY = "#7f8c8d"

CIRC_LO, CIRC_HI = 22.0, 26.5
REDOX_LO, REDOX_HI = 18.0, 22.0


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
    ax.text(-0.13, 1.06, letter, transform=ax.transAxes,
            fontsize=13, fontweight="bold", va="top", ha="left")


def lomb_scargle_manual(t, y, periods):
    """Simplified LS periodogram via sinusoid projection."""
    powers = []
    y_n = y - y.mean()
    var = y_n.var() + 1e-12
    for P in periods:
        w = 2 * np.pi / P
        cos_t = np.cos(w * t); sin_t = np.sin(w * t)
        a = np.dot(cos_t, y_n) / np.dot(cos_t, cos_t)
        b = np.dot(sin_t, y_n) / np.dot(sin_t, sin_t)
        power = (a**2 * np.dot(cos_t, cos_t) + b**2 * np.dot(sin_t, sin_t)) / (2 * var)
        powers.append(power)
    powers = np.array(powers)
    return powers / (powers.max() + 1e-12)


def fit_cosinor(q, t, omega):
    A = np.column_stack([np.cos(omega * t), np.sin(omega * t), np.ones_like(t)])
    c, _, _, _ = np.linalg.lstsq(A, q, rcond=None)
    amp = np.sqrt(c[0]**2 + c[1]**2)
    phase = np.arctan2(c[1], c[0])
    resid = q - (A @ c)
    snr = amp / (resid.std() + 1e-8)
    return amp, phase, snr


def main():
    apply_style()
    print("[fig6] Loading data...")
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
    w_circ  = omics["omega_clock"]
    w_redox = 2 * np.pi / 20.0

    N_G, N_P, N_M = 40, 35, 25
    periods = np.linspace(6, 56, 400)

    AMP_GATE = 0.2
    SNR_GATE = 0.5

    # Gate each pool.
    #
    # IMPORTANT: the clock ASSIGNMENT must come from the production gate
    # (data.rhythmicity_gate.detect_all_layers) -- the same function
    # train_surrogate.py uses -- so that this figure reports the same
    # assignment as the trained model and the manuscript text. An earlier
    # version of this script reimplemented the gate with local AMP_GATE /
    # SNR_GATE thresholds, which produced a different split (29 rhythmic
    # instead of 27) and contradicted the released checkpoint.
    from cvomics.data.rhythmicity_gate import detect_all_layers
    gate = detect_all_layers(omics)

    def gate_pool(expr, N, layer):
        lab = np.asarray(gate[layer]["clock_label"])
        res = []
        for i in range(N):
            ac, pc, sc = fit_cosinor(expr[i], t, w_circ)
            ar, pr, sr = fit_cosinor(expr[i], t, w_redox)
            if lab[i] == "circadian":
                res.append(("circ", ac, pc % (2*np.pi), sc))
            elif lab[i] == "redox":
                res.append(("redox", ar, pr % (2*np.pi), sr))
            else:
                res.append(("none", max(ac, ar), max(pc, pr) % (2*np.pi), max(sc, sr)))
        return res

    gG = gate_pool(eG, N_G, "genomics")
    gP = gate_pool(eP, N_P, "proteome")
    gM = gate_pool(eM, N_M, "metabolome")

    def count(g, label): return sum(1 for x in g if x[0] == label)

    circ_G, redox_G, none_G = count(gG,"circ"), count(gG,"redox"), count(gG,"none")
    circ_P, redox_P, none_P = count(gP,"circ"), count(gP,"redox"), count(gP,"none")
    circ_M, redox_M, none_M = count(gM,"circ"), count(gM,"redox"), count(gM,"none")

    # Representative rhythmic pool (take first circ in genomics)
    idx_rhyth = next(i for i, x in enumerate(gG) if x[0] == "circ")
    idx_non   = next(i for i, x in enumerate(gG) if x[0] == "none")
    pwr_r = lomb_scargle_manual(t, eG[idx_rhyth], periods)
    pwr_n = lomb_scargle_manual(t, eG[idx_non],   periods)

    # Acrophase (h within 24h) for rhythmic pools
    def acrophases(g, w):
        ph = [x[2] for x in g if x[0] in ("circ", "redox")]
        # convert phase angle to hours in [0, 24)
        return [((-p / w) % (2*np.pi/w)) for p in ph]

    T_circ  = 2*np.pi / w_circ
    T_redox = 2*np.pi / w_redox
    acG = [((-x[2] / w_circ) % T_circ) for x in gG if x[0] in ("circ","redox")]
    acP = [((-x[2] / w_circ) % T_circ) for x in gP if x[0] in ("circ","redox")]
    acM = [((-x[2] / w_circ) % T_circ) for x in gM if x[0] in ("circ","redox")]

    # Amplitude and SNR for scatter
    def scatter_data(g, which="all"):
        amps, snrs, cats = [], [], []
        for x in g:
            amps.append(x[1]); snrs.append(x[3]); cats.append(x[0])
        return np.array(amps), np.array(snrs), cats

    aG_all, sG_all, cG_all = scatter_data(gG)
    aP_all, sP_all, cP_all = scatter_data(gP)
    aM_all, sM_all, cM_all = scatter_data(gM)

    # ══════════════════════════════════════════════════════════════════════════
    # Fig 6a — 2-panel: Lomb-Scargle | Gate assignment bar
    # ══════════════════════════════════════════════════════════════════════════
    fig_a, (ax_ls, ax_bar) = plt.subplots(1, 2, figsize=(10, 4.2))
    fig_a.subplots_adjust(left=0.09, right=0.97, top=0.86, bottom=0.15, wspace=0.42)

    # Left — Lomb-Scargle
    ax_ls.plot(periods, pwr_r, color=CIRC, lw=1.8, label="Clock gene (rhythmic)")
    ax_ls.plot(periods, pwr_n, color=GREY, lw=1.2, ls="--", label="Non-rhythmic gene")
    ax_ls.axvspan(CIRC_LO, CIRC_HI,  alpha=0.12, color=CIRC,  label=f"Circadian band ({CIRC_LO}–{CIRC_HI} h)")
    ax_ls.axvspan(REDOX_LO, REDOX_HI, alpha=0.12, color=REDOX, label=f"Redox band ({REDOX_LO}–{REDOX_HI} h)")

    ax_ls.set_xlabel("Period (h)", fontsize=9)
    ax_ls.set_ylabel("Normalised LS power", fontsize=9)
    ax_ls.set_title("Lomb–Scargle periodogram\nrepresentative pools", fontsize=10)
    ax_ls.set_xlim(6, 56)
    ax_ls.set_ylim(-0.02, 1.12)
    # Legend — placed BELOW plot to avoid overlap
    ax_ls.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18),
                 ncol=2, fontsize=7, frameon=True,
                 fancybox=True, framealpha=0.9, edgecolor="0.7")
    panel_letter(ax_ls, "a")

    # Right — Gate bar chart
    x_pos = np.arange(3)
    width = 0.28
    layers = ["Genomics\n(n=40)", "Proteome\n(n=35)", "Metabolome\n(n=25)"]
    c_counts  = [circ_G, circ_P, circ_M]
    r_counts  = [redox_G, redox_P, redox_M]
    n_counts  = [none_G, none_P, none_M]

    b1 = ax_bar.bar(x_pos - width, c_counts, width, color=CIRC, alpha=0.82,
                    edgecolor="k", lw=0.6, label="Circadian")
    b2 = ax_bar.bar(x_pos,         r_counts, width, color=REDOX, alpha=0.82,
                    edgecolor="k", lw=0.6, label="Redox")
    b3 = ax_bar.bar(x_pos + width, n_counts, width, color=GREY, alpha=0.55,
                    edgecolor="k", lw=0.6, label="Non-rhythmic")

    for bars in [b1, b2, b3]:
        for bar in bars:
            h = bar.get_height()
            if h > 0:
                ax_bar.text(bar.get_x() + bar.get_width() / 2, h + 0.3,
                            str(int(h)), ha="center", va="bottom", fontsize=7)

    ax_bar.set_xticks(x_pos)
    ax_bar.set_xticklabels(layers, fontsize=8)
    ax_bar.set_ylabel("Number of molecular pools", fontsize=9)
    ax_bar.set_title("Gate assignment per omic layer\nand clock band", fontsize=10)
    ax_bar.grid(True, axis="y", alpha=0.18, lw=0.5)
    # Legend — below plot
    ax_bar.legend(loc="upper center", bbox_to_anchor=(0.5, -0.18),
                  ncol=3, fontsize=7, frameon=True,
                  fancybox=True, framealpha=0.9, edgecolor="0.7")
    panel_letter(ax_bar, "b")

    fig_a.suptitle("Per-clock rhythmicity gate: spectral detection and pool assignment",
                   fontsize=10, fontweight="bold", y=1.01)
    out_a = os.path.join(FIG, "fig6a_periodogram.png")
    fig_a.savefig(out_a, dpi=300, bbox_inches="tight")
    plt.close(fig_a)
    print(f"[fig6a] Saved → {out_a}")

    # ══════════════════════════════════════════════════════════════════════════
    # Fig 6b — 2-panel: Acrophase scatter | Amplitude-vs-SNR gate decision
    # ══════════════════════════════════════════════════════════════════════════
    fig_b, (ax_ac, ax_sn) = plt.subplots(1, 2, figsize=(10, 4.5))
    fig_b.subplots_adjust(left=0.09, right=0.97, top=0.86, bottom=0.18, wspace=0.40)

    # Left — Acrophase scatter per layer
    jitter = np.random.default_rng(7)
    for xi, (acs, col, lbl) in enumerate(
            [(acG, CIRC, "Genomics"), (acP, REDOX, "Proteome"), (acM, META, "Metabolome")]):
        if len(acs) > 0:
            xj = jitter.uniform(xi + 0.8, xi + 1.2, len(acs))
            ax_ac.scatter(xj, acs, s=30, color=col, alpha=0.78,
                          edgecolors="k", lw=0.4, zorder=3)
            ax_ac.axhline(np.mean(acs), xmin=xi/3.6, xmax=(xi+1)/3.6 * 0.95,
                          color=col, lw=2.0, ls="-", zorder=4)
            # Mean label — placed outside the scatter, right side
            ax_ac.text(xi + 1.22, np.mean(acs),
                       f"  mean={np.mean(acs):.1f} h",
                       va="center", fontsize=7, color=col)

    # Reference clock times
    for h, lbl in [(0, "CT0 (trough)"), (6, "CT6"), (12, "CT12 (peak)")]:
        ax_ac.axhline(h, color="0.75", lw=0.7, ls=":", zorder=1)
        ax_ac.text(3.5, h, lbl, va="center", fontsize=6.5, color="0.55")

    ax_ac.set_xticks([1, 2, 3])
    ax_ac.set_xticklabels(["Genomics\n(rhythmic)", "Proteome\n(rhythmic)", "Metabolome\n(rhythmic)"],
                           fontsize=8)
    ax_ac.set_ylabel("Acrophase (h within 24 h period)", fontsize=9)
    ax_ac.set_title("Acrophase distribution\nfor rhythmically gated pools", fontsize=10)
    ax_ac.set_xlim(0.4, 3.8)
    ax_ac.set_ylim(-2, 26)
    ax_ac.grid(True, axis="y", alpha=0.15, lw=0.5)
    panel_letter(ax_ac, "a")

    # Right — Amplitude vs SNR gate scatter (all 100 pools)
    cat_map = {"circ": (CIRC, "Genomics rhythmic"), "redox": (REDOX, "Proteome/Meta rhythmic"),
               "none": (GREY, "Non-rhythmic")}
    for pool_data in [(aG_all, sG_all, cG_all, "Genomics"),
                      (aP_all, sP_all, cP_all, "Proteome"),
                      (aM_all, sM_all, cM_all, "Metabolome")]:
        amps, snrs, cats, lname = pool_data
        for cat in ["none", "circ", "redox"]:
            mask = [c == cat for c in cats]
            col = CIRC if cat == "circ" else (REDOX if cat == "redox" else GREY)
            ms  = 28 if cat != "none" else 18
            al  = 0.75 if cat != "none" else 0.30
            ax_sn.scatter(amps[mask], snrs[mask], s=ms, color=col,
                          alpha=al, edgecolors="k" if cat != "none" else "none",
                          lw=0.3, zorder=3 if cat != "none" else 1)

    ax_sn.axhline(SNR_GATE, color="0.4", lw=1.2, ls="--")
    ax_sn.axvline(AMP_GATE, color="0.4", lw=1.2, ls="--")
    # Gate threshold text — placed outside data region
    ax_sn.text(AMP_GATE + 0.02, ax_sn.get_ylim()[1] * 0.97 if ax_sn.get_ylim()[1] > 1 else 2.0,
               f"amp>{AMP_GATE}", fontsize=7, color="0.4", va="top")
    ax_sn.text(ax_sn.get_xlim()[1] * 0.97 if ax_sn.get_xlim()[1] > 1 else 10.0,
               SNR_GATE + 0.05,
               f"SNR>{SNR_GATE}", fontsize=7, color="0.4", ha="right", va="bottom")

    # Custom legend with patches — placed outside axes (below)
    import matplotlib.patches as mpatches
    legend_elems = [
        mpatches.Patch(color=CIRC,  label="Rhythmic (circadian)", alpha=0.75),
        mpatches.Patch(color=REDOX, label="Rhythmic (redox)",     alpha=0.75),
        mpatches.Patch(color=GREY,  label="Non-rhythmic",          alpha=0.45),
    ]
    ax_sn.legend(handles=legend_elems,
                 loc="upper center", bbox_to_anchor=(0.5, -0.18),
                 ncol=3, fontsize=7, frameon=True,
                 fancybox=True, framealpha=0.9, edgecolor="0.7")

    ax_sn.set_xlabel("Cosinor amplitude (z-score units)", fontsize=9)
    ax_sn.set_ylabel("Signal-to-noise ratio (amp / residual std)", fontsize=9)
    ax_sn.set_title("Gate decision boundary\namplitude vs. SNR (all 100 pools)", fontsize=10)
    ax_sn.grid(True, alpha=0.15, lw=0.5)
    panel_letter(ax_sn, "b")

    fig_b.suptitle("Rhythmicity gate: acrophase and amplitude–SNR gate decision",
                   fontsize=10, fontweight="bold", y=1.01)
    out_b = os.path.join(FIG, "fig6b_acrophase.png")
    fig_b.savefig(out_b, dpi=300, bbox_inches="tight")
    plt.close(fig_b)
    print(f"[fig6b] Saved → {out_b}")


if __name__ == "__main__":
    main()
