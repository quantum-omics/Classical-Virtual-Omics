# Contributing

This repository is a **platform**: one shared package plus per-manuscript
experiment suites. The single most important rule is *do not duplicate code or
data*. This guide says where each kind of contribution belongs.

That rule is not abstract here. The first version of this codebase carried three
byte-identical copies of the theory package, four copies of the figure library,
and its raw data inside one manuscript's folder. They drifted, and a fix had to
be made three times or it was made once and silently disagreed with the other
two.

## Getting started

```bash
git clone <repo> Classical-Virtual-Omics && cd Classical-Virtual-Omics
python -m venv .venv && .venv/bin/pip install -e ".[dev]"
.venv/bin/pytest
```

## The decision rule: package or experiment

Before writing code, ask **"could a second manuscript ever reuse this?"**

| If it is… | it goes in… | example |
|---|---|---|
| Reusable by any manuscript | `cvomics.core` | the twin, the edit algebra, viability, geometry, synthetic dataset builders |
| Specific to one domain's science, reused across that domain | `cvomics.<domain>` (`atlas`, `diseases`, `models`) | the module library, a disease generator, the pHNN stack |
| Experiment plumbing shared across suites | `experiments/_shared/common.py` | output paths, seeding, the run-provenance header |
| One-off analysis, figure or number for a single manuscript | `experiments/<suite>/codes/` | a script that *imports* the above and writes a results JSON |

**Never paste a reusable function into an experiment script.** If you are
copying, stop and promote it. If two suites implement the same idea, reconcile
them into one function in the package.

Reusable *science* never lives in `experiments/_shared/`. That module is glue —
paths, seeds, provenance stamps. If a function there would be interesting to
someone who is not running an experiment, it belongs in the package.

## Data: stored once, referenced by accession

- Raw measurements live in **one** cache, `experiments/_shared/data/raw/`,
  reached through `cvomics.io` and never by a hard-coded path. It is
  gitignored and rebuilt by `python scripts/fetch_data.py`.
- Derived per-suite outputs go in that suite's `results/`.
- **Never commit a raw dataset or a model checkpoint.** If a second suite needs
  a dataset, it is by definition shared.

Adding a data source means adding it to `REQUIRED_FILES` in
`cvomics/io/cache.py`, a loader in `cvomics/io/omics.py`, an entry in
`scripts/fetch_data.py`, and a provenance block in
`experiments/_shared/data/PROVENANCE.md` — accession, citation, processing
steps, and any sampling limitation that constrains what can be concluded.

## Adding a manuscript

1. Create the folders:
   ```bash
   mkdir -p experiments/<name>/{codes,results,figs}
   mkdir -p manuscripts/<name>/{figs,codes}
   ```
2. Import shared science from the package and plumbing from the helper:
   ```python
   from cvomics.core import make_generic_cell, viability_report
   from experiments._shared import common
   ```
3. Write `codes/run_all.py` listing the scripts in order, ending with
   `check_numbers.py`.
4. Write `codes/check_numbers.py` as a `GuardConfig` — the guard algorithm is
   shared, so a suite supplies only its section markers and whitelist.
5. Add a `repro-<name>` target to the `Makefile` and a case in `reproduce.sh`.

## Every number traces to a results file

A manuscript's numerics section claims its numbers come from
`results/*.json`. The number guard enforces it: each literal must round-trip to
a stored value at the precision written.

When the guard reports an unmatched literal, the fix is almost never to widen
the whitelist. In practice it is one of:

- **The value is computed but never stored.** Write it to the JSON.
- **The text quotes a derived form** — a percentage of a stored fraction, or a
  magnitude of a signed value. Store the derived form too; do not make the
  reader perform the conversion mentally.
- **The number genuinely drifted.** Update the manuscript.

The whitelist is for values that are not measurements at all: structural counts,
class labels, model dimensions. Keep it short and explicit. An over-broad
whitelist silently disables the guard, which is worse than not having one.

## Style

- `black` and `ruff` at line length 100; `pytest` for tests.
- Docstrings say what a function is *for* and name the trap it avoids, not just
  what its arguments are.
- Comments explain why, not what. A comment restating the code is noise; a
  comment recording why a threshold is 0.06 rather than 0.6 is worth keeping.
- Register of a methods section: one idea per sentence, no editorialising
  adjectives, no emoji.

### The tone rule

The twin is a model *of the measurements*. Write "a twin fitted to these data",
never "the cell is a port-Hamiltonian system". Reviewers accept the first and
reject the second, and the code should not teach the wrong habit.

Where a docstring reports passivity, it must not imply passivity is sufficient
for viability. See the note in `cvomics/models/__init__.py`.

## Pull requests

- Open an issue before substantial work.
- Keep the diff to one concern.
- Run `pytest` and the affected suite's `run_all.py` before submitting; a green
  guard is part of a green build.
- Sign off each commit (DCO):
  ```bash
  git commit -s -m "feat: your change"
  ```
