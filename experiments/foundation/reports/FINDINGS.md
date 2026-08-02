# Major Findings — hnn-omics (real-data first draft)

*A port-Hamiltonian "generic cell": learning multi-omic circadian dynamics as a
metriplectic system.*
Record of the principal results of the first real-data draft. All numbers below
are from **publicly available mouse-liver circadian time-series** — no synthetic
data. Three layers, cross-cohort, aligned on circadian phase (see
`codes/data/real/PROVENANCE.md`).

---

## 0. Data: a real tri-omic mouse-liver circadian atlas

Three public datasets were assembled into one 100-node liver "cell", matched by
gene/protein symbol and aligned on circadian phase (CT/ZT), not same-animal —
an explicit cross-cohort caveat.

| Layer | Source | Accession | Sampling |
|---|---|---|---|
| transcriptome | Zhang et al. 2014, PNAS 111:16219 | GEO **GSE54650** | CT18–64, 2 h (48 h, 2 cycles) |
| proteome | Robles, Cox & Mann 2014, PLoS Genet 10:e1004047 | PMID 24391516 (SILAC) | CT0–45, 3 h (48 h) |
| metabolome | Metabolomics Workbench **ST002079** | Baylor 12 h-clock study | ZT0–20, 4 h (24 h, 1 cycle) |

Clock-gene QC on the transcriptome confirms strong circadian structure
(Nr1d1 27.8×, Dbp 20.5×, Arntl 11.9× fold amplitude). Raw layers span
incomparable scales (array intensity, log2 SILAC ratios, LC-MS intensity) and
are placed on a common O(1–10) abundance scale by a **monotone per-layer
transform** (log2 for intensity layers, then a robust affine), which preserves
each node's phase and relative amplitude.

## 1. A metriplectic port-Hamiltonian model can be fit to real multi-omic dynamics

The cellular state — abundance `q` plus gated circadian phasors — was fit as a
port-Hamiltonian system with a sparse biological connectome `J(x)`, a dissipation
operator, moiety-conservation constraints on the metabolome, and a Zeitgeber
port. The fit converges stably and reproducibly across three random seeds:

- **1,616,349** trainable parameters, 100 nodes (40 genomics + 35 proteome + 25 metabolome).
- Moiety conservation (adenylate, redox, cofactor) held to machine precision (max deviation < 1e-15).
- Trajectory reconstruction is stable: held-out RMSE **0.324 ± 0.0005** across seeds.
- Local first draft: 3 seeds × 300 epochs, ~20 min total on an 8-core Mac, no GPU
  (~14 min for seed 0 with one-time import/font-cache overhead, then ~3 min/seed).

## 2. The data carries model-independent validation targets

The strongest falsifiable target is **not** learned by the model: the
transcript→protein **phase cascade**. From published half-lives (Schwanhäusser
2011, PMID 21593866), the layer protein degradation rate k_deg ≈ 0.015/h predicts
a transcript→protein lag `arctan(ω/k_deg) ≈ 5.8 h`. Robles Table S4 reports the
**author-measured** lag directly (139 matched genes, median ≈ 5.7 h). Neither the
prediction nor the measurement is fit to our model — this is a genuine, external
check of the physics.

## 3. The central result: an honest, mixed validation verdict

Scoring the fitted model (3 seeds, real held-out data) against the validation
ladder gives a **partial pass** — the same honest posture as the BCI sibling:

| Rung | Test | Result (mean ± SD, n=3) | Verdict |
|---|---|---|---|
| Passivity | max(Ḣ)\|_{u=0} ≤ 0 | **−1.8e-3 ± 0.8e-3**, 0% violating | **PASS** (dissipative) |
| Edge recovery | connectome AUROC vs null | **0.941 ± 0.012** (z = 5.6 ± 1.2) | **PASS** (above chance) |
| Held-out forecast | trajectory generalizes | RMSE **0.324 ± 0.0002**, energy r **0.79 ± 0.09** | **PASS** (generalizes) |
| Cascade (aggregate) | predicted vs measured lag | **5.69 ± 0.03 h** vs **4.90 h**, RMSE 2.40 h | **PASS** (physics right, aggregate) |
| Cascade (per-gene) | rank correlation | Pearson r **−0.06 ± 0.06** (n.s., p > 0.37) | **FAIL** (no per-gene skill) |
| Internal dual cascade | circadian + redox arms | too few rhythmic pairs | **INCONCLUSIVE** |

## 4. Why the cascade is a mixed result (the honest caveats)

- **Aggregate physics is correct.** The mean predicted transcript→protein lag
  (5.69 h, from published half-lives) matches the mean author-measured lag
  (4.90 h) to within ~0.8 h. The order of magnitude and central tendency of the
  cascade are right for a caveat-free reason: real mammalian half-lives, not a
  tuned parameter.
- **Per-gene correlation is absent.** k_deg here is a *layer-level prior*
  distribution, not a per-gene measurement, so the model has no information to
  rank individual genes' lags — the per-gene Pearson r is not significant. This
  is a limitation to state plainly, not to paper over. Per-gene skill would
  require per-gene measured half-lives.
- **The internal dual cascade is not scoreable on this data.** The metabolome
  (ST002079) has only 6 timepoints over a single 24 h cycle at 4 h spacing. This
  cannot resolve a 24 h period: in our analysis the gate assigns the
  cosinor-reconstructed (24 h-by-construction) metabolite pools to the 20 h band,
  producing a spurious "redox clock" that is a **sampling artifact**, not
  biology. With too few genuinely-resolved rhythmic pairs, neither
  the circadian G→P nor the redox P→M internal arm can be scored. A denser
  metabolome timecourse (≥ 8 pts over ≥ 48 h) would be needed.
- **Redox proteins are largely non-rhythmic at the abundance level.** The curated
  peroxiredoxin/glutathione enzymes oscillate weakly in the SILAC proteome
  (only ~2/8 pass cosinor p < 0.05), consistent with the redox oscillator being
  post-translational / transcription-independent. The redox compartment therefore
  mixes rhythmic curated enzymes with rhythmic fillers — a documented compromise.
- **Cross-cohort alignment.** The three layers come from different animals in
  different labs, aligned only on circadian phase. Same-animal tri-omics would
  strengthen every cross-layer claim.

## 5. Verdict

A physics-structured (metriplectic port-Hamiltonian) model **can** be fit to real
multi-omic circadian liver data, is **passive**, **recovers biological network
edges above chance**, and **generalizes to held-out time**. Its central
falsifiable claim — the transcript→protein phase cascade — is **correct in
aggregate** (predicted vs measured lag agree to < 1 h) but has **no per-gene
skill**, and the second (redox) cascade arm is **not testable** on currently
available metabolome sampling. This is a credible, publishable *mixed* result of
the same character as the BCI sibling: the model earns the structural claims, and
the cascade result is honestly bounded by what the public data can support.

*Status: first real-data draft complete on local Mac (3 seeds × 300 epochs).
Figures regenerated and manuscript rewritten to this mixed verdict (18-page PDF).
Extensive GPU runs (more seeds, tighter CIs, hyperparameter robustness) on the L4
VM remain pending GCP re-authentication — the org reauth policy blocks the
sandbox from refreshing the OAuth token non-interactively; a service-account key
(`.gcloud-config/sa-key.json`) is the recommended one-time unblock. GPU numbers
will replace these local ones when auth is restored; the results are structured
so that swap is a drop-in.*
