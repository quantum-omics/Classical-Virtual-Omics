# Data provenance — mouse-liver circadian multi-omics

> **Location.** This is the one raw-data cache for the whole repository; every
> experiment suite reads it through `cvomics.io`, and no suite keeps a
> private copy. The path is resolved by `cvomics.io.cache.cache_dir()`,
> which honours `CVOMICS_DATA_DIR` (or the older `HNN_REAL_DATA_DIR`) and
> otherwise uses `experiments/_shared/data/raw`.
>
> **Not tracked by git.** Rebuild with `python scripts/fetch_data.py`, or
> restore the derived layers from `real_omics_bundle.tar.gz`. Check what is
> present with `make check`.
>
> **Scope.** These are the measurements behind the `foundation` manuscript. The
> `theory`, `atlas` and `diseases` suites use no measured data at all — their
> generator is the twin itself, so ground truth is known exactly.

---

## Original assembly notes

Assembled tri-omic dataset for the hnn-omics port-Hamiltonian model. All layers are
**real, publicly available, mouse-liver circadian time-series**. Layers come from
different cohorts/platforms and are aligned on **circadian phase (ZT/CT)**, not
same-animal sampling — this cross-cohort integration is an explicit modeling caveat.

> Citation verification (via GEO / EuropePMC / Metabolomics Workbench):
> Zhang 2014 = PMID 25349387, PNAS 111:16219-16224 (verified); Robles 2014 =
> PMID 24391516, PLoS Genet 10(1):e1004047 (verified); GSE54650 = GEO uid
> 200054650 (verified); ST002079 title verified live.

## Transcriptome layer  (genomics)
- **Source:** Zhang et al. 2014, "A circadian gene expression atlas in mammals",
  PNAS 111:16219-16224 (PMID 25349387). GEO **GSE54650** (Affymetrix Mouse Gene
  1.0 ST, GPL6246).
- **Liver samples:** `Liv_CT18` … `Liv_CT64`, 24 timepoints, 2 h sampling, 48 h span
  (2 circadian cycles), constant darkness (CT).
- **Processing:** series matrix → liver columns → probe→symbol via GPL6246 annotation →
  gene-level collapse (max-variance probe per gene) → 22,105 genes.
- Files: `transcriptome/GSE54650_series_matrix.txt.gz` (raw),
  `transcriptome/liver_transcriptome_genelevel.npz` (derived).
- Clock-gene QC: Nr1d1 28x, Dbp 21x, Arntl 12x, Per2 6x amplitude — canonical.

## Proteome layer  (proteome)
- **Source:** Robles, Cox & Mann 2014, "In-vivo quantitative proteomics …",
  PLoS Genetics 10(1):e1004047 (PMID 24391516, DOI 10.1371/journal.pgen.1004047,
  CC-BY). SILAC mouse-liver proteome.
- **Samples:** CT0 … CT45, 16 timepoints, 3 h sampling, 48 h span; 3 replicates/CT.
- **Processing:** Supplementary S006 (full 3,132-protein matrix, normalized SILAC
  ratios) → replicate-averaged per CT → 3,072 proteins × 16 tp.
- Files: `proteome/pgen.1004047.s006.xlsx` (raw), `proteome/liver_proteome.npz`.
- **Bonus — measured cascade target:** Supplementary S009 (Table S4) gives the
  author-measured **mRNA phase, protein phase, and transcript→protein time lag (h)**
  for 151 genes → `proteome/measured_cascade_lag.npz`. This is a MODEL-INDEPENDENT
  validation target for the model's predicted cross-omic cascade (median lag ~6 h).

## Metabolome layer  (metabolome)
- **Source:** Metabolomics Workbench **ST002079** (Baylor), mouse-liver time-resolved
  lipidome/metabolome, LC-MS (RP positive AN003391 + negative AN003392 ion modes).
- **Samples:** WT + KO, ZT0/4/8/12/16/20 (6 timepoints, 24 h), 4 replicates each.
  **WT circadian series used** for the metabolome layer.
- **Processing:** both ion-mode datatables → WT samples → replicate-averaged per ZT →
  drop all-zero/all-NaN features → 3,552 metabolite/lipid features × 6 tp.
- Files: `metabolome/ST002079_AN00339{1,2}_datatable.txt` (raw),
  `metabolome/liver_metabolome.npz` (derived).

## Retrieval routes (network)
- GEO series matrix + platform annotation: `ftp.ncbi.nlm.nih.gov` (allowlisted).
- PLOS supplements: Europe PMC supplementaryFiles API `www.ebi.ac.uk` (allowlisted;
  PMC direct binary blocked by proof-of-work challenge, PLOS CDN 403).
- Metabolome: Metabolomics Workbench REST `www.metabolomicsworkbench.org` (granted).

## Cross-omic alignment for the cascade test
- Layers matched by **gene/protein symbol** (transcript i ↔ protein i) for the
  circadian transcript→protein cascade.
- Common circadian-phase grid: all layers carry a ZT/CT phase; a 24 h harmonic
  (cosinor) fit provides acrophase per pool for phase alignment.

## Redox-arm limitation (our own analysis)

Cosinor analysis of the Robles SILAC proteome found the curated
peroxiredoxin/glutathione redox enzymes (Prdx1–6, Gpx, Gsr, Gclc/m, Txn, etc.)
to be largely NON-rhythmic at the protein-abundance level (only ~2 of 8 curated
enzymes present pass cosinor p < 0.05). This is consistent with the redox
oscillator being post-translational / transcription-independent rather than
driven by protein-abundance cycling. Consequence: the redox P→M cascade arm has
too few rhythmic source pools to score on this dataset, and the redox
compartment is filled with rhythmic curated enzymes first, then rhythmic
fillers — a documented compromise, flagged as a manuscript limitation.

## Metabolome sampling limitation

ST002079 provides 6 timepoints over a single 24 h cycle (ZT0/4/8/12/16/20, 4 h
spacing). This cannot resolve a 24 h period against nearby periods; the
rhythmicity gate biases reconstructed metabolite periods toward the 20 h band
edge, producing a spurious "redox clock" that is a sampling artifact, not
biology. A denser metabolome timecourse (≥8 points over ≥48 h) would be required
to test the internal redox cascade.
