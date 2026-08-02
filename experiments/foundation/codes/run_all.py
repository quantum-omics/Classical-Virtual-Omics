#!/usr/bin/env python3
"""
run_all.py — regenerate the foundation manuscript's figures.

    python run_all.py            render every figure from cached results
    python run_all.py --check    verify data cache and checkpoints, run nothing

SPDX-License-Identifier: Apache-2.0
Copyright 2024-2026 Quantum Omics Foundation

Unlike the theory, atlas and diseases suites, this one reads REAL
measurements — the mouse-liver tri-omic circadian dataset described in
experiments/_shared/data/PROVENANCE.md — and the figures that depend on a
trained model need a checkpoint.

Training is not part of this driver: it takes roughly 20 minutes per seed on a
laptop CPU and is deliberately an explicit act. Run

    bash run_real.sh              # 3 seeds x 300 epochs

to produce experiments/foundation/checkpoints/model_seed{0,1,2}.pt and the
figure-data bundle, then run this to render.
"""
from __future__ import annotations

import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
SUITE = os.path.dirname(HERE)

#: (script, description, needs_checkpoint)
ORDER = [
    ("fig5_data_overview.py", "measured tri-omic overview", False),
    ("fig6_rhythmicity_gate.py", "cosinor rhythmicity gate and phasors", False),
    ("fig9_cascade_mechanism.py", "transcript to protein cascade mechanism", False),
    ("fig8_connectome_analysis.py", "learned connectome J and dissipation R", True),
    ("fig10_compartment_energy.py", "compartmental energy decomposition", True),
    ("make_figures.py", "manuscript figures 1-4 from the training bundle", True),
]


def check() -> int:
    """Report on the data cache and the checkpoints without running anything."""
    from cvomics.io.cache import cache_dir, check_cache

    missing = check_cache()
    print(f"data cache: {cache_dir()}")
    if missing:
        print(f"  MISSING {len(missing)} file(s):")
        for m in missing:
            print(f"    - {m}")
        print("  rebuild with: python scripts/fetch_data.py")
    else:
        print("  complete")

    ckpt_dir = os.path.join(SUITE, "checkpoints")
    ckpts = sorted(f for f in os.listdir(ckpt_dir)) if os.path.isdir(ckpt_dir) else []
    print(f"checkpoints: {ckpt_dir}")
    for c in ckpts:
        print(f"  {c}")
    if not ckpts:
        print("  none — run: bash run_real.sh")

    bundle = os.path.join(SUITE, "results", "figure_data.npz")
    print(f"figure bundle: {'present' if os.path.exists(bundle) else 'MISSING'}")
    return 0 if not missing else 2


def main() -> int:
    if "--check" in sys.argv:
        return check()

    failures = []
    t_all = time.time()
    for script, desc, needs_ckpt in ORDER:
        print(f"\n{'=' * 72}\n{script}  --  {desc}\n{'=' * 72}")
        t0 = time.time()
        r = subprocess.run([sys.executable, script], cwd=HERE)
        print(f"[{script}: exit {r.returncode} in {time.time() - t0:.1f}s]")
        if r.returncode != 0:
            failures.append((script, needs_ckpt))

    print(f"\n{'=' * 72}\ntotal {time.time() - t_all:.1f}s")
    if failures:
        print("FAILED:", ", ".join(s for s, _ in failures))
        if any(need for _, need in failures):
            print("Figures that need a trained model failed. If the checkpoint is")
            print("absent or was trained at a different state dimension, retrain:")
            print("    bash run_real.sh")
        return 1
    print("all scripts completed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
