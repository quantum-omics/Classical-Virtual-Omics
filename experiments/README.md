# experiments/ — one suite per manuscript

Each suite is a thin layer over the installed `cvomics` package: it runs
the science, writes its numbers to `results/`, regenerates its figures into
`figs/`, and checks the manuscript against those numbers.

| suite | subject | data | driver |
|---|---|---|---|
| `foundation` | the twin, fitted and scored | real tri-omic | `codes/run_all.py` |
| `theory` | geometry and topology of deformations | synthetic | `codes/run_all.py` |
| `atlas` | generic twin to specialised cell type | synthetic | `codes/run_all.py` |
| `diseases` | disorders as deformations, therapy as inversion | synthetic | `codes/run_all.py` |
| `generative-omics` | the stochastic twin and its released bundle | synthetic | see its README |

Run one with `make repro-<suite>`, or all with `make reproduce`.

## Shared, not copied

`_shared/` holds what every suite needs and nothing that any single suite owns:

- `_shared/data/raw/` — the ONE measurement cache, reached through
  `cvomics.io`, never by a hard-coded path. Gitignored; rebuilt by
  `scripts/fetch_data.py`. Provenance in `_shared/data/PROVENANCE.md`.
- `_shared/common.py` — experiment plumbing: output paths, seeding, and the
  provenance header stamped into every results file.

Reusable *science* does not live in `_shared/`. It lives in the package. If a
function there would interest someone who is not running an experiment, it
belongs in `cvomics`.

## Suite layout

    <suite>/
    ├── codes/      experiment scripts, run_all.py, check_numbers.py
    ├── results/    the numbers the manuscript quotes (tracked)
    ├── data/       generated synthetic tables (where applicable)
    └── figs/       the figures the manuscript includes

Figures that are *drawn* rather than measured — graphical abstracts, mechanism
schematics — belong to the manuscript, not the experiment, and live in
`manuscripts/<name>/codes/`.

## Adding a suite

See `CONTRIBUTING.md`. In short: create the folders, import from the package,
write `run_all.py` ending in `check_numbers.py`, and add a `repro-<name>` target
to the `Makefile` and a case to `reproduce.sh`.
