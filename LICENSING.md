# Licensing

Recorded so the reasoning does not have to be reconstructed later.

## Current state

The `cvomics` package and the experiment suites are licensed
**Apache-2.0**, copyright **Quantum Omics Foundation** — see [`LICENSE`](LICENSE)
and [`NOTICE`](NOTICE).

Three things are *not* covered by that licence, and each is marked where it
lives:

| Material | Licence | Where |
|---|---|---|
| Package and experiment code | Apache-2.0 | this repository, except below |
| Manuscript sources and figures | not licensed for redistribution here | `manuscripts/` |
| Datasets | each source's own terms | not distributed; see `experiments/_shared/data/PROVENANCE.md` |

## Why Apache-2.0

The prior generation of this code was CC BY-NC
4.0 with a patent-and-trademark reservation, copyright Mindverse Computing LLC.
That was changed for the released package because:

- **CC BY-NC is not an open-source licence.** Creative Commons advise against
  using their licences for software, and "non-commercial" has no settled legal
  meaning — an ambiguity that transfers directly onto anyone trying to use the
  work.
- **Journal policy.** Several target venues require an OSI-approved licence for
  code accompanying a paper. A non-commercial restriction fails that test and
  would surface at submission rather than now.
- **Consistency with the sibling repository.** BioPhasor is Apache-2.0 under the
  same stewardship. Once the port-Hamiltonian modules are removed from BioPhasor
  and this repository carries that family alone, code will move between the two;
  a licence mismatch would make that move a legal question rather than a `git mv`.

Apache-2.0 over MIT, for reasons specific to this work:

1. **Patents (§ 3).** The grant covers only patents reading on *released* code,
   so future inventions not embodied in what is published are unaffected. What
   it forecloses is publishing code and later asserting a patent against its
   users. MIT is silent on patents; that silence is conspicuous here because the
   lineage traces to an LLC whose previous licence opened with a patent
   reservation.
2. **Trademarks (§ 6).** Explicitly withheld, so project and Foundation marks
   stay protected while the code stays open — the concern the old licence
   expressed, handled by a standard clause.
3. **Contributions (§ 5).** Inbound-equals-outbound, so a DCO sign-off suffices
   and no CLA machinery is needed.

**Known cost:** Apache-2.0 cannot be combined into GPLv2-*only* projects
(GPLv3 is fine). Accepted deliberately.

## The relicensing itself

Relicensing is only valid if the copyright holder agrees to it. The prior
material is Mindverse Computing LLC's; the released package is published by the
Quantum Omics Foundation under Apache-2.0 on that basis, and `NOTICE` records
the provenance. **Confirm this is documented before the first public push** — it
is the one item here that cannot be fixed after the fact.

## Dependency licence compatibility

All runtime dependencies are BSD-3-family or equivalent: numpy, scipy, pandas
(BSD-3), matplotlib (PSF-based), torch (BSD-3), scikit-learn (BSD-3). None
imposes a copyleft obligation on this package.

## Data

No dataset is redistributed in this repository. The measurement cache is
rebuilt from primary sources by `scripts/fetch_data.py`. Each carries its own
terms, recorded with its accession in
`experiments/_shared/data/PROVENANCE.md` — note that the Robles proteome
supplement is CC-BY, which permits redistribution with attribution, while GEO
and Metabolomics Workbench submissions should be cited and fetched rather than
mirrored.

## Before a public release

- [ ] Written confirmation of the relicensing from the prior copyright holder.
- [ ] Decide whether `manuscripts/` ships in the public repository at all, or
      whether the public tree carries only code plus figure-regeneration scripts.
- [ ] Tag a release and mint a Zenodo DOI; add it to `CITATION.cff`.
- [ ] Confirm no checkpoint or data file is tracked by git (`make check`).
