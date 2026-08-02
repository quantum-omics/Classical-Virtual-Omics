"""
fig8_connectome_analysis.py  — Split into two figures (max 2 panels each)

  fig8a_J_heatmap.png  — standalone: learned coupling matrix heatmap
  fig8b_R_rates.png    — 2-panel: per-node coupling strength | dissipation rates

Usage:
    cd codes && PYTHONPATH=. python experiments/codes/fig8_connectome_analysis.py
"""
import os
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

_THIS = os.path.dirname(os.path.abspath(__file__))
_SUITE = os.path.dirname(_THIS)                 # experiments/foundation
_EXP = _SUITE                                   # checkpoints/ live beside results/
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


def upper_tri_to_matrix(v, n):
    """Fill upper-triangular entries into a skew-symmetric n×n matrix."""
    M = np.zeros((n, n))
    idx = np.triu_indices(n, k=1)
    if len(v) == len(idx[0]):
        M[idx] = v
        M = M - M.T   # skew-symmetrise
    return M


def main():
    apply_style()
    print("[fig8] Loading model and data...")
    import torch
    import torch.nn.functional as F

    ckpt_path = os.path.join(_EXP, "checkpoints", "model_seed0.pt")
    if not os.path.exists(ckpt_path):
        print(f"  ERROR: {ckpt_path} not found"); sys.exit(1)

    try:
        from cvomics.data.data_adapter import load_real_omics
        from cvomics.models.phnn import Generic_pHNN
    except ImportError as e:
        print(f"  ERROR: {e}"); sys.exit(1)

    omics = load_real_omics(total_hours=48.0, seed=0)
    state = torch.load(ckpt_path, map_location="cpu", weights_only=False)
    model = Generic_pHNN(
        N_total    = state["N_total"],
        N_rhythmic = state["N_rhythmic"],
        hidden_dim = state["hidden_dim"],
        n_ports    = state["n_ports"],
    )
    model.load_state_dict(state["model_state_dict"])
    model.eval()
    print(f"  Loaded: N_total={state['N_total']}, state_dim={state['state_dim']}")

    N_G, N_P, N_M = model.n_G, model.n_P, model.n_M
    N = N_G + N_P + N_M
    sd = state["state_dim"]

    # Mean-state input
    eG = omics["expression"]["genomics"]
    eP = omics["expression"]["proteome"]
    eM = omics["expression"]["metabolome"]
    expr_mean = np.concatenate([eG.mean(axis=1), eP.mean(axis=1), eM.mean(axis=1)])
    # Pad to state_dim
    x_np  = np.zeros(sd, dtype=np.float32)
    x_np[:N] = expr_mean
    x_in  = torch.from_numpy(x_np).unsqueeze(0)   # (1, sd)

    with torch.no_grad():
        enc  = model.dynamic_j.encoder(x_in)       # (1, hidden)
        jGG_v = model.dynamic_j.j_GG(enc).squeeze(0).numpy()
        jPP_v = model.dynamic_j.j_PP(enc).squeeze(0).numpy()
        jMM_v = model.dynamic_j.j_MM(enc).squeeze(0).numpy()
        r_raw  = model.r_net.net(x_in).squeeze(0)
        Rd = F.softplus(r_raw).numpy()[:N]

    # Reconstruct block-diagonal J (N×N)
    J = np.zeros((N, N))
    J[:N_G, :N_G]              = upper_tri_to_matrix(jGG_v, N_G)
    J[N_G:N_G+N_P, N_G:N_G+N_P] = upper_tri_to_matrix(jPP_v, N_P)
    J[N_G+N_P:, N_G+N_P:]     = upper_tri_to_matrix(jMM_v, N_M)

    J_abs = np.abs(J)
    coupling_G = J_abs[:N_G, :].sum(axis=1)
    coupling_P = J_abs[N_G:N_G+N_P, :].sum(axis=1)
    coupling_M = J_abs[N_G+N_P:, :].sum(axis=1)
    Rd_G = Rd[:N_G]; Rd_P = Rd[N_G:N_G+N_P]; Rd_M = Rd[N_G+N_P:]

    pub_prot = 0.015   # h^-1  published protein degradation
    pub_mrna = 0.10    # h^-1  published mRNA degradation

    # ══════════════════════════════════════════════════════════════════════════
    # Fig 8a — Standalone heatmap of |J|
    # ══════════════════════════════════════════════════════════════════════════
    fig_h = plt.figure(figsize=(7.5, 7.0))
    ax_h  = fig_h.add_axes([0.12, 0.10, 0.72, 0.76])

    vmax = np.percentile(J_abs[J_abs > 0], 99) if J_abs.max() > 0 else 1.0
    im   = ax_h.imshow(J_abs, aspect="auto", cmap="Blues",
                       vmin=0, vmax=vmax, interpolation="nearest")

    for b in [N_G, N_G + N_P]:
        ax_h.axhline(b - 0.5, color="white", lw=1.8)
        ax_h.axvline(b - 0.5, color="white", lw=1.8)

    centres = [N_G / 2, N_G + N_P / 2, N_G + N_P + N_M / 2]
    labels  = ["G (clock genes)", "P (proteins)", "M (metabolites)"]
    ax_h.set_xticks(centres);  ax_h.set_xticklabels(labels, fontsize=9)
    ax_h.set_yticks(centres);  ax_h.set_yticklabels(labels, fontsize=9)
    ax_h.set_xlabel("Target pool", fontsize=9)
    ax_h.set_ylabel("Source pool", fontsize=9)
    ax_h.set_title(
        "Learned skew-symmetric coupling matrix  |J|\n"
        "100 × 100 abundance block · representative seed",
        fontsize=10, pad=8)

    cax = fig_h.add_axes([0.86, 0.18, 0.03, 0.55])
    cb  = fig_h.colorbar(im, cax=cax)
    cb.set_label("|J| coupling strength", fontsize=8)
    cb.ax.tick_params(labelsize=7)

    out_h = os.path.join(FIG, "fig8a_J_heatmap.png")
    fig_h.savefig(out_h, dpi=300, bbox_inches="tight")
    plt.close(fig_h)
    print(f"[fig8a] Saved → {out_h}")

    # ══════════════════════════════════════════════════════════════════════════
    # Fig 8b — 2-panel: coupling violin | dissipation rates
    # ══════════════════════════════════════════════════════════════════════════
    fig_b, (ax_v, ax_r) = plt.subplots(1, 2, figsize=(10, 4.5))
    fig_b.subplots_adjust(left=0.09, right=0.97, top=0.87, bottom=0.20, wspace=0.42)

    # Left — coupling strength violin
    coup_data   = [coupling_G, coupling_P, coupling_M]
    coup_names  = ["Genomics\n(G, n=40)", "Proteome\n(P, n=35)", "Metabolome\n(M, n=25)"]
    coup_colors = [CIRC, PROT, META]

    vp = ax_v.violinplot(coup_data, positions=[1, 2, 3],
                         showmeans=True, showextrema=True, widths=0.50)
    for pc, col in zip(vp["bodies"], coup_colors):
        pc.set_facecolor(col); pc.set_alpha(0.68)
    for key in ("cmeans", "cmins", "cmaxes", "cbars"):
        if key in vp:
            vp[key].set_color("0.3"); vp[key].set_linewidth(1.0)

    rng = np.random.default_rng(21)
    for i, (c, col) in enumerate(zip(coup_data, coup_colors)):
        x = rng.uniform(i + 0.88, i + 1.12, size=len(c))
        ax_v.scatter(x, c, s=14, color=col, alpha=0.60,
                     edgecolors="k", lw=0.3, zorder=4)
        # Mean label above, outside data
        ax_v.text(i + 1, max(c) * 1.05,
                  f"mean={c.mean():.2f}", ha="center", va="bottom",
                  fontsize=7, color=col, fontweight="bold")

    ax_v.set_xticks([1, 2, 3])
    ax_v.set_xticklabels(coup_names, fontsize=8)
    ax_v.set_ylabel("Out-coupling strength  $\\sum_j |J_{ij}|$", fontsize=9)
    ax_v.set_title("Per-node coupling strength\nby omic layer", fontsize=10)
    ax_v.grid(True, axis="y", alpha=0.18, lw=0.5)
    panel_letter(ax_v, "a")

    # Right — dissipation rates (bar, node-resolved)
    xs   = np.arange(N)
    cols = [CIRC]*N_G + [PROT]*N_P + [META]*N_M
    ax_r.bar(xs, Rd, color=cols, alpha=0.80, edgecolor="none", width=1.0)

    ax_r.axhline(pub_prot, color="0.3", lw=1.5, ls="--")
    ax_r.axhline(pub_mrna, color="0.5", lw=1.2, ls=":")
    # Reference labels — placed at right edge, outside data bars
    ax_r.text(N + 0.5, pub_prot, f"published protein\n$k_{{\\rm deg}}$={pub_prot} h$^{{-1}}$",
              va="center", ha="left", fontsize=6.5, color="0.3")
    ax_r.text(N + 0.5, pub_mrna, f"published mRNA\n$k_{{\\rm deg}}$={pub_mrna} h$^{{-1}}$",
              va="center", ha="left", fontsize=6.5, color="0.5")

    for x0, x1, col, lbl in [(0, N_G, CIRC, "G"), (N_G, N_G+N_P, PROT, "P"),
                               (N_G+N_P, N, META, "M")]:
        ax_r.axvspan(x0, x1, alpha=0.06, color=col)
        ax_r.text((x0+x1)/2, Rd.max()*1.04, lbl,
                  ha="center", va="bottom", fontsize=9, color=col, fontweight="bold")

    ax_r.set_xlabel("Node index  (G → P → M)", fontsize=9)
    ax_r.set_ylabel("Learned dissipation rate $r_j$  (h$^{-1}$)", fontsize=9)
    ax_r.set_title("Per-node dissipation rates\nvs. published biological turnover", fontsize=10)
    ax_r.set_xlim(-1, N + 12)
    ax_r.set_ylim(0, Rd.max() * 1.12)
    ax_r.grid(True, axis="y", alpha=0.18, lw=0.5)
    panel_letter(ax_r, "b")

    fig_b.suptitle(
        "Learned port-Hamiltonian regulatory network  (real mouse-liver tri-omic data, seed 0)",
        fontsize=10, fontweight="bold", y=1.01)
    out_b = os.path.join(FIG, "fig8b_R_rates.png")
    fig_b.savefig(out_b, dpi=300, bbox_inches="tight")
    plt.close(fig_b)
    print(f"[fig8b] Saved → {out_b}")


if __name__ == "__main__":
    main()
