#!/usr/bin/env bash
# ==========================================================================
# Classical Virtual Omics — per-suite reproduction.
#
#   bash reproduce.sh              run every suite
#   bash reproduce.sh --check      verify environment + data cache only
#   bash reproduce.sh theory       run one suite
#   bash reproduce.sh theory atlas run a subset
#
# SPDX-License-Identifier: Apache-2.0
# Copyright 2024-2026 Quantum Omics Foundation
#
# Reusable science is imported from the installed `cvomics` package; the
# suites read measurements from ONE cache, experiments/_shared/data/raw,
# reached through cvomics.io.
#
# theory, atlas and diseases are driven by the twin's own generator: they need
# no data, download nothing, and each runs in about a minute. foundation reads
# real measurements and needs the cache (and, for model-dependent figures, a
# trained checkpoint).
# ==========================================================================
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="${PYTHON:-$HERE/.venv/bin/python}"
[[ -x "$PY" ]] || PY="$(command -v python3)"
EXP="$HERE/experiments"

echo "== Classical Virtual Omics =="
"$PY" -c "import cvomics, sys; print('cvomics', cvomics.__version__, '| python', sys.version.split()[0])"

# --- shared measurement cache ---
"$PY" - <<'PYCHECK'
from cvomics.io.cache import cache_dir, check_cache
missing = check_cache()
print(f"data cache: {cache_dir()}")
if missing:
    print(f"  {len(missing)} file(s) missing — the foundation suite cannot run:")
    for m in missing:
        print(f"    - {m}")
    print("  rebuild with: python scripts/fetch_data.py")
else:
    print("  complete")
PYCHECK

if [[ "${1:-}" == "--check" ]]; then
  echo "check OK"
  exit 0
fi

SUITES=("$@")
[[ ${#SUITES[@]} -eq 0 ]] && SUITES=(theory atlas diseases foundation)

FAILED=()
for s in "${SUITES[@]}"; do
  d="$EXP/$s/codes"
  if [[ ! -d "$d" ]]; then
    echo "unknown suite: $s" >&2
    FAILED+=("$s")
    continue
  fi
  echo ""
  echo "########## suite: $s ##########"
  if ( cd "$d" && "$PY" run_all.py ); then :; else FAILED+=("$s"); fi
done

echo ""
if [[ ${#FAILED[@]} -gt 0 ]]; then
  echo "== FAILED: ${FAILED[*]} =="
  exit 1
fi
echo "== reproduce complete; outputs in experiments/<suite>/results and manuscripts/<suite>/figs =="
