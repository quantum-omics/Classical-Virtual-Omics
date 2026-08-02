#!/usr/bin/env bash
# run_real.sh — reproduce the foundation manuscript's real-data results.
#
# SPDX-License-Identifier: Apache-2.0
# Copyright 2024-2026 Quantum Omics Foundation
#
#   bash run_real.sh              3 seeds x 300 epochs (~20 min/seed, Mac CPU)
#   bash run_real.sh --seed 0     one seed
#
# Reads the shared measurement cache (experiments/_shared/data/raw) via
# cvomics.io; override the location with CVOMICS_DATA_DIR.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SUITE="$(cd "$HERE/.." && pwd)"
ROOT="$(cd "$SUITE/../.." && pwd)"

SEEDS=(0 1 2)
if [[ "${1:-}" == "--seed" && -n "${2:-}" ]]; then SEEDS=("$2"); fi

echo "=== foundation real-data run ==="
echo "seeds: ${SEEDS[*]} | epochs: 300"

cd "$ROOT"
python -c "
from cvomics.io.cache import cache_dir, check_cache
m = check_cache()
print('data cache:', cache_dir())
if m:
    print('MISSING:', *m, sep='\\n  ')
    print('rebuild with: python scripts/fetch_data.py')
    raise SystemExit(2)
print('cache complete')
"

for SEED in "${SEEDS[@]}"; do
  echo ""
  echo "--- training seed $SEED ---"
  python -m cvomics.training.train_surrogate \
    --source real --epochs 300 --seed "$SEED" --total_hours 48
done

echo ""
echo "--- rendering figures ---"
python "$HERE/make_figures.py"

echo ""
echo "checkpoints : $SUITE/checkpoints/model_seed{0,1,2}.pt"
echo "figures     : $SUITE/figures/"
echo "results     : $SUITE/results/"
