# KSI2 FROZEN CRITERIA: where in the KiDS sample does the 0.5-1.1 Mpc gap live?

Committed alone, before any script or number of this lane. A follow-up named in KSI1's RESULT (origin c3bccb9fee),
under the coordinating session's request relaying the owner's "i need you to push my theory forward please", and the
owner's standing rule of 11-02: launch search lanes without asking. No download, no deposit.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED, nothing else. Cold dark energy is a
gravitating field component, never a particle. G11a's frozen word (FAILS on both footings) is left as it is. This lane
reports beside it. Adopts nothing.

**POST HOC and not blind.** KSI1 found, as post hoc information, that its 27,588 DESI-matched lenses show no
0.5-1.1 Mpc gap on their own model:
- G1M -0.03 +- 0.07 dex, against +0.185 for the whole W10 sample;
- the matched lenses sit in KiDS-N, at r < 19.5, and mostly at lower z.

That observation is why this lane exists. No split below has been computed.

## 1. Inputs and method (KSI1's, unchanged)

- **Lenses:** the 181,477 W10 lenses of `lr_lenses.npz`.
- **Shear sums:** KSY1's staged per-lens sums in B21's 15 R bins (`ksy1_perlens_R.npz`, with its patches).
- **For each half H of a split:**
  - **Data:** D_H = B21 x ESD_rec,H / ESD_rec,W10.
  - **Covariance:** C_B21 (x) s s^T, where s = sigma_jk(ESD_rec,H) / sigma_jk(ESD_rec,W10). The jackknife is
    leave-one-patch-out over the 50 patches.
  - **Model:** ISO1's `build()` with H's mask and H's own neighbour recount. The recount uses ISO1's counting code,
    called through KSI1's wrapper.
  - **Corner:** CENTRAL, R6cX, no correlated term.
  - **Grade:** KRR1's grade and pass rule, re-implemented to take a covariance (KSI1's `grade_cov`).

## 2. The splits (each cuts W10 into two halves, decided before any number)

| split | half 1 | half 2 |
|---|---|---|
| SKY | KiDS-N (dec > -15 deg; the patches 0-24 of the agentK rule) | KiDS-S |
| BRIGHT | r < 19.5 (SLS1's `sls1_lensprops.npz` rmag, the lens catalogue's r) | 19.5 <= r < 20 |
| ZED | lens photo-z < 0.25 | photo-z >= 0.25 |

## 3. Statistic and words (per footing, per split)

- **The statistic:** Delta_split = log A_G1M(half 1) - log A_G1M(half 2). Its sigma comes from the delete-one-patch
  jackknife of the two halves' data ratios, with the models and covariances held fixed. If a G1M amplitude is <= 0,
  the linear difference is used, as in KSI1's D3.
- **The words:**

| word | when |
|---|---|
| THE GAP LIVES IN <half> | one half's G1M PASSES (abs(A - 1) <= 2 sigma), the other FAILS, and abs(Delta) > 2 sigma |
| THE GAP DIFFERS BETWEEN THE HALVES | both FAIL (or both PASS) and abs(Delta) > 2 sigma |
| THE GAP IS THE SAME IN BOTH HALVES | abs(Delta) <= 2 sigma |

- **Reported beside each word:** each half's full G11a grade (every group, chi^2, p), its lens count, and its G3M.

**Lane summary (per footing):**
- Each split whose word is LIVES IN or DIFFERS is named.
- If KSI1's matched set fits the pattern, that is said; it does if the KiDS-N, bright and low-z halves are the ones
  without the gap.
- Nothing here says which physical or measurement cause carries a difference. Footprint, brightness and redshift are
  correlated with each other and with photo-z quality, and a split identifies only where the gap sits.

## 4. Twins and checks (each must pass, or every word is NO VERDICT)

1. **KA-W10:** the W10 set reproduces ISO1's CENTRAL chi^2 exactly (199.1117588282 / 195.8266541520).
2. **KA-recount:** the wrapper on W10 reproduces `iso1_nb_iso.npz` key by key.
3. **Null split:** a random half of W10 (numpy seed 20261204) against the other half, both graded with W10's model.
   Delta must be within 3 sigma of 0.
4. **Sizes:** every half holds at least 20,000 lenses, or that split's word is NO POWER.

**KSY1's staging:** K1 and K3 must read PASS. Its K2 tolerance clause is read as KSI1 recorded it (KSI1 DEPARTURES D1;
exact clause 7e-13). That reading is stated here before any number, not added after.

## 5. Conduct

- **Compute:** nice 17, at most two processes, BLAS threads 1.
- **Logs:** redacted of local paths.
- **Read-only inputs:** KSY1, KSI1, ISO1, KRR1.
- **Second look:** an independent Opus subagent reviews the script against this file before the result is written.
- **Reporting:** the word goes to the coordinating session.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
