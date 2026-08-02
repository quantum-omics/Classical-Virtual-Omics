# GCP Scale-Up Plan — HNN-Omics Extended Runs

## Goal

Replace the current **local Mac 3-seed × 300-epoch** validation ladder with an
**extended multi-seed, hyperparameter-robust** run on a GCP L4 GPU VM, producing
tighter confidence intervals and enabling the hyperparameter sensitivity section
of the paper.

Results will land in `experiments/real/` with the same file layout as the local
draft — a drop-in replacement for `results_real_summary.json` and the four
publication figures.

---

## Current Blocker

**GCP org re-authentication fails non-interactively.**

```
Error: Reauthentication failed. cannot prompt during non-interactive execution
```

The CHUB org policy requires periodic re-authentication. The OAuth token in
`.gcloud-config/credentials.db` cannot be refreshed from the sandbox environment
without interactive browser access.

### Fix (one-time, manual)

Use a **service-account key** to bypass the interactive-reauth requirement:

```bash
# On your local machine (not inside the sandbox):
# 1. Create or download a service-account JSON key for the project
gcloud iam service-accounts keys create ~/.gcloud-config/sa-key.json \
  --iam-account=<SA_EMAIL> --project=<PROJECT_ID>

# 2. Activate it (reauth-exempt)
gcloud auth activate-service-account --key-file=~/.gcloud-config/sa-key.json

# 3. Verify
gcloud compute instances list --project=<PROJECT_ID>
```

See `codes/gcp/connect2cloud.md` for the full GCP infra setup (VM creation,
data bundle upload, package install).

---

## Extended Run Plan

Once auth is restored:

### Step 1 — Stage data and code on the VM

```bash
# From local machine
gcloud compute scp codes/data/real/real_omics_bundle.tar.gz \
  <VM_NAME>:~/hnn-omics/codes/data/real/ --project=<PROJECT_ID> --zone=<ZONE>

gcloud compute ssh <VM_NAME> --project=<PROJECT_ID> --zone=<ZONE> -- \
  "cd ~/hnn-omics/codes/data/real && tar xzf real_omics_bundle.tar.gz"
```

### Step 2 — Run extended seeds (target: 10 seeds × 1000 epochs)

```bash
# On the VM (L4 GPU, ~3 min/seed at 300 epochs → ~10 min/seed at 1000 epochs)
cd ~/hnn-omics/codes
for SEED in $(seq 0 9); do
  PYTHONPATH=. python train_surrogate.py \
    --source real --epochs 1000 --seed $SEED --total_hours 48
done
```

Output goes to `experiments/real/` automatically.

### Step 3 — Hyperparameter sweep (optional second pass)

| Parameter | Values to sweep |
|---|---|
| `hidden_dim` | 64, 128, 256 |
| `epochs` | 300, 500, 1000 |
| `lr` (Adam) | 1e-3, 5e-4, 1e-4 |
| `lambda_coh` (PLV weight) | 0.001, 0.01, 0.05 |

### Step 4 — Collect results and sync to manuscript

```bash
# Pull results back
gcloud compute scp \
  "<VM_NAME>:~/hnn-omics/codes/experiments/real/*" \
  codes/experiments/real/ --recurse \
  --project=<PROJECT_ID> --zone=<ZONE>

# Re-render figures with the extended-run figure_data.npz
cd codes
PYTHONPATH=. python make_figures.py --source real

# Sync to manuscript
cp experiments/real/plots/fig{1,2,3,4}_*.png ../manuscript/figures/
```

---

## What the Extended Runs Will Deliver

| Metric | Local draft (n=3) | Target (n=10) |
|---|---|---|
| RMSE CI width | ±0.0002 | ±0.00005 (est.) |
| AUROC CI width | ±0.012 | ±0.006 (est.) |
| Cascade lag CI | ±0.03 h | ±0.01 h (est.) |
| Hyperparameter robustness | not tested | full 2D sweep |

Numbers from extended runs are a **drop-in replacement** — `results_real_summary.json`
format is unchanged; the manuscript table auto-updates.

---

## Reference

- GCP infra setup: `codes/gcp/connect2cloud.md`
- Real data provenance: `codes/data/real/PROVENANCE.md`
- Scientific roadmap (Phases F–J): `feasibility-and-plan/plan.md`
