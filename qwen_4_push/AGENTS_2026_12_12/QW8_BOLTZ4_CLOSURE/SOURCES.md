# QW8_BOLTZ4_CLOSURE SOURCES — every record file read, with its commit pin

Read-only sources (pin = `git log --oneline -1 -- <path>` at the time of reading; sibling lanes
commit concurrently, so a pin is the last commit that touched the file, not HEAD).

| path | pin | what was taken from it |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | 393f0a9049 | the house rules: criteria first alone, pathspec commits, footings never pooled, the termination line, deliverables, the words |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | 6dfecff195 | the wave's termination line and the frozen-criteria-first rule for every lane |
| `qwen_4_push/neon_suggestions/12_MISSING_SIX_PILLARS.md` | f6b9c00084 | pillar 27 (`QW8_FULL_COSMO_PK_LENSING_BAO`): the beyond-TT row set, the kill criterion (">3 sigma in EE phase, C_l^phiphi lensing amplitude, or P(k) BAO peak ratio") |
| `qwen_4_push/AGENTS_2026_12_12/QW6_BOLTZ3_RECONCILE/FROZEN_CRITERIA.md` | 655f5dc9c2 | the four frozen TT lines and their exact statistics, the settings, the anchor set, the predecessor's recorded values (C1 666.5, L3 0.775, K3 3.812e-3, K-ISW 0.717) |
| `.../QW6_BOLTZ3_RECONCILE/REPORT.md` | 388f4cbb46 | the PARTIAL table (C1 40.4271, L3 corr 0.7534, K3 5.582e-03, K-ISW corr 0.7604, ratio 0.841), the four located residuals (switch seeding, high-l aliasing, (0-i) algebra, "acoustic amplitude") |
| `.../QW6_BOLTZ3_RECONCILE/qw6_b3_checks.py` | 388f4cbb46 | the `D_l` construction (`D * 1e12`, lines 244/249 — the unit defect this lane's control C-U measures) and the K3 instrument (`k3_constraint`), reused verbatim in `qw8_lines.py` |
| `.../QW6_BOLTZ3_RECONCILE/qw6_b3_{correction,proj,engine}.py` | 388f4cbb46 | the R1/R2 repair, the projection and the solver; imported read-only, and copied verbatim into this lane so it is self-contained |
| `.../QW6_BOLTZ3_RECONCILE/qw5_tc_{recomb,rhs_core,scheme,solve_core}.py` | 388f4cbb46 | the predecessor engine (recombination, hierarchy, tight-coupling scheme, solver); verbatim copies in this lane, physics unchanged |
| `.../QW6_BOLTZ3_RECONCILE/qw6_b3_prod.json` | 388f4cbb46 | the committed production TT, used by control C-U (the unit identity) |
| `.../QW6_BOLTZ3_RECONCILE/camb_ref.out` | 388f4cbb46 | the predecessor's CAMB 1.6.6 printout, cross-checked against this lane's own `qw8_cambref.py` (identical to the printed digits) |
| `.../QW5_BOLTZ2/REPORT.md` | 42e33a1632 | the second lane's history (z_rec 1089.34 closed, the C_l floor open at the tight-coupling switch) |
| `.../QW6_EARLY_UNIVERSE/REPORT.md` | 114bc952f9 | the D(z)/f sigma8 table and the committed L180 growth ratios `1.00973 (canonical) / 1.01359 (alt)` used as control C-G's target |
| `.../QW6_EARLY_UNIVERSE/qw6_eu_growth.py` | 114bc952f9 | the record's prescription (B): `G_eff/G = nu(x)`, `nu = 1/(1-exp(-sqrt(x)))`, `x = cH(z)/a0(z)` (lines 16, 185-190) |
| `fable_independent_2026/L180_hubble_kernel_growth_prediction.py` | 33d7cda6f7 | `nu` (line 14) and the `cH0/a0 = (1/kappa) sqrt(8 pi/(3 Omega_Lambda))` identity (lines 2-4) |
| `fable_independent_2026/L93_linear_growth_sigma8.py` | 1b9f3f7d38 | the analytic growing-mode integral `D(a) = (5 Omega_m/2) E(a) int da'/(a' E')^3` (used as a cross-check of this lane's growth ODE) |
| `closure_2026_11_13/NUF1_neutrino_floor_geometry/nuf1_run.py` | 84c613b81a | **the DESI DR2 BAO distance vector** (lines 30-36, "arXiv:2503.14738 Table tab:alphas"): 5 anisotropic bins + BGS D_V/r_d + Lya, with the `r_MH` correlations; quoted verbatim in `qw8_bao.py` |
| `closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json` | 215ea5a09c | the record's B2 fit (h, omega_b, omega_c, ln(1e10 A_s), n_s, tau) — the only cosmological parameter set used |
| `qwen_4_push/AGENTS_2026_12_12/QW5_QCD_DE_JOIN/REPORT.md` | e2cdbab8de | checked for an in-repo DESI DR2 distance vector and an r_d: **none carried** (its three DESI DR2 rows are z ~ 0 Milky-Way mass rows, not BAO distances) |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | (HEAD) | the queue statement that pillar 27 "depends on the unlanded QW7_BOLTZ4_CLOSURE" — the lane landed here instead |

Searched and **not found** in the record (so no anchor was used for them):

- a stopped `QW7_BOLTZ4_CLOSURE` folder with its own frozen bars: `find . -iname "*BOLTZ4*"`
  returns prose references only (`FINAL_CLOSURE_2026_12_12.md` line 380, `WAVE5_STATUS.md` line 123,
  `LANDING_PAPER_2026_12_13.md` line 66, three `neon_suggestions` files); no folder, no criteria.
- Planck PR4 / ACT-DR6 / SPT-3G TE/EE band powers or `C_l^phiphi` band powers: no table transcribed
  anywhere in `qwen_4_push/**`, `closure_2026_12_1*/**` (the only Planck-era CMB numbers on disk are
  the predecessor's CAMB printout and the B2 fit itself).
- an `S8` measurement with a source quoted (`KiDS`, `DES-Y3`, `Planck`): none. The whole `S8`
  grading is therefore against the record's own GR value and the L180 kernel, printed as absolute
  numbers (FROZEN_CRITERIA section 6).

Local software: CAMB 1.6.6 (python module, local build, no network), numpy 1.26.4, scipy 1.14.1,
python 3.13.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
