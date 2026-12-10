# DRV1 result: SPINE PARTIAL. kappa, X and L* are POSTULATE-FITTED

**The verdict:**
- Form B's formula chain now rests on one machine-checked spine. It runs from 16 named postulates and 4 data inputs
  to every quantitative formula the scorecard uses.
- Of the spine's 33 steps, Lean proves 28, with 91 theorems over Mathlib's reals. One step is a postulate, one is a
  fitted postulate, and three are not formalized.
- The law itself is derived, not assumed: from the action's F, in spherical symmetry, nu(y) = 1/2 + sqrt(1/4 + 1/y).
- The spine is **PARTIAL**. Eight gaps keep it from complete (`SPINE.md` section 2):
  - two formal steps Mathlib cannot yet state: the Euler-Lagrange variation and the Bianchi tensor step;
  - four that the record does numerically: the non-spherical (disc) field equation, PPN gamma and beta at
    post-Newtonian order, the CMB perturbations, and the khronon / light-cone health;
  - two that are not derivable on the record: rule 6 (R_3, the joint) and the screen's covariant key.
- Every constant stays **POSTULATE-FITTED**: kappa = 1/2, X = 5.41, L*. DRV1 derives none of them and tried no new
  route.

Criteria: `FROZEN_CRITERIA.md`, committed alone first (origin ad4a23c102). Departures D1-D8 are in `DEPARTURES.md`.
Carl's decision (2026-12-10) opened the lane. Information only: adopts nothing, changes no gate word. kappa = 1/2 and
5.41 FITTED. Footings never pooled. Cold dark energy is a gravitating field component.

## 1. The counts

| | number |
|---|---|
| spine steps (rows of `SPINE.md` section 1) | 33 |
| PROVED | 28. Four of them carry a named NOT FORMALIZED part: S9 (the Bianchi step), S10c (discs), S12b (the screen's key), S16 (R_3) |
| POSTULATE | 1 (S2b, the Euler-Lagrange equation P2) |
| POSTULATE-FITTED | 1 (S17, L*) |
| NOT FORMALIZED | 3 (S12d PPN gamma and beta at post-Newtonian order; S13d CMB perturbations; S14b khronon / light-cone health) |
| Lean theorems written | 91, in 8 modules plus the root, plus 34 postulate fields |
| `#print axioms` | 127 of 127 lines show only `propext`, `Classical.choice`, `Quot.sound` (2 `sizeOf_spec` lines show none) |
| `sorry` / `native_decide` / float `#eval` / physics `axiom` | 0 / 0 / 0 / 0 |

Which postulates the proved steps rest on (the full table is in `SPINE.md`):

| postulate | proved steps that use it |
|---|---|
| P1 action F | S2a, S3-S7, S10, S11a, S12a, S14a |
| P2 Euler-Lagrange, P3 matter, P4 regularity | S2c, S4 (law), and through S4: S5-S7, S10, S11a, S12a |
| P5 tie, P7 footing | S7 (zero point), S8 |
| **P6 kappa (FITTED)** | **only** S8b, S8c, S8d (the values a0 = c H0/5.789 and sqrt(Omega_L) times it, and c^2 sqrt(Lambda/32 pi)). The law, BTFR, phantom, lensing, Solar-System and FRW theorems hold for any kappa. The MUTATE twin confirms this. |
| P8 Lambda | S9 |
| P9 charge, P10 Friedmann | S13a, S13c |
| **P11 X (FITTED)** | S13c (Omega_m = (1 + X) Omega_b), S15 (baryon fraction 100/641) |
| P12 no slip, lensing | S11a, G3, G5 |
| P13 aether formulas | S12c (alpha1, alpha2, c_T) |
| **P14 L* (FITTED)** | S12b, S17 (G1, G2, G6, G15) |
| P15 rule 5, P16 rule 6 | S15; S16 (v* algebra only) |

## 2. What is now proved that the record had as a premise

- **The law.** ChainCert started from a declared kernel (and, in `ChainCert.Action`, from a general AQUAL mu).
  - DRV1 starts from form B's own F(s) = s - 2 sqrt s + 2 log(1 + sqrt s).
  - It proves F'(x^2) = x/(1 + x) and that x mu(x) is strictly increasing, continuous and onto.
  - It proves the spherical Gauss step and the inversion to g = nu(g_N/a0) g_N, i.e. g^2/(a0 + g) = g_N (rule 4).
  - So **nu is derived from the action in spherical symmetry**; the action's F is postulated.
- **The limits.** 1 <= nu(y) <= 1 + 1/y. nu(y) sqrt y = sqrt y/2 + sqrt(y/4 + 1) -> 1. The BTFR (r g)^2 -> G M a0
  holds on either footing.
- **The scale.** Units fix the tie's exponents. With kappa = 1/2:
  - alt: a0 = c H0 / (2 sqrt(8 pi/3)), with 5.7888 < 2 sqrt(8 pi/3) < 5.7889, proved from Mathlib's pi bounds;
  - canonical: the same times sqrt(Omega_L);
  - Lambda form: a0 = c^2 sqrt(Lambda/32 pi).
  - The two footings' ratio is sqrt(Omega_L) for every kappa > 0. kappa is a0/(c sqrt(G rho)) and nothing fixes it.
- **The phantom.**
  - Mass: (nu - 1) M = M (sqrt(1/4 + 1/y) - 1/2) >= 0.
  - Density, in spherical symmetry: rho_ph = rho ((y nu)' - 1) + a0 y (nu - (y nu)') / (2 pi G r). It is **never
    negative where rho >= 0**, because (y nu)' > 1 and nu > (y nu)' (new on the record).
- **Lensing.** With no slip, the lensing acceleration is the law's g and the lensing mass is M + M_ph. A conformal
  factor cancels from Phi + Psi at linear order, and a conformal rescaling keeps the null cone exactly (MUT2 erratum
  E1).
- **Solar System and aether.** The law exceeds Newton by at most a0 (relative a0/g_N). The screen is exactly Newton
  inside L*. Under the clock's map: alpha1 = -4 c14, alpha2 = 0 iff c2 (1 - 2 c14) = c14, and c13 = 0 so c_T = c.
- **Background.** A conserved current dilutes as a^-3. With the share, H^2/H0^2 = (1 + X) Omega_b a^-3 + Omega_L.
  Counted once gives a baryon fraction of 1/(1 + X) = 100/641.
- **Health of the static law:**
  - F' > 0: no ghost;
  - (x mu)' = x(2 + x)/(1 + x)^2 > 0: elliptic;
  - (y nu)' > 1: QUMOND well-posed.
- **Consistency.** A point mass whose g is the law satisfies the Euler-Lagrange premise, Gauss and regularity
  exactly. De Sitter satisfies the background premises. So the postulate set is not vacuous.

## 3. Hygiene

- `lake build DRV1` passes. Clean rebuild 37.6 s, peak RSS 2.50 GB (`drv1_build.out`).
- Axiom audit: `drv1_axioms.out`, generated from the environment by `DRV1_Axioms.lean`.
- **MUTATE** (`drv1_mutate.py` -> `drv1_mutate.out`, Lean outputs `drv1_mutate_{K0,K,X}_lean.out`):
  - **kappa = 1/3** fails exactly `a0_alt_value`, `a0_canonical_value`, `a0_lambda_value` and the witness
    `consistent`. The other 14 top theorems still check.
  - **X = 6** fails exactly `hot_baryon_fraction` and `consistent`.
  - The **K0 control** (nothing changed) fails none.
  - All three sets equal the predictions written before the run.
- **Regression** (`drv1_regress.py` -> `drv1_regress.out`): ALL PASS at relative tolerance 1e-12.
  - The law as written in QX8, PD1, LAW2, ASG1, LCU1 and RTG10 matches nu and its closed forms on y in
    [1e-8, 1e8], on both footings.
  - PD1's phantom mass matches on y in [1e-8, 1e3]. Above that, PD1's float cancellation costs up to 4.8e-9; this is
    information, D3.
  - a0kit's footings and Z match to <= 4.4e-16.
  - PD1's committed footings imply H0 = 67.40 km/s/Mpc and Omega_L = 0.6847.

## 4. The existing Lean certificates, classified

`drv1_cert_inventory.py` -> `.tsv`, `.out`. It is a syntactic classifier; its rules are in the script. It covers 363
`.lean` files in `fable_independent_2026/lean_2026`:

| class | files |
|---|---|
| REAL-PROOF (general statements only) | 132 |
| MIXED (general plus closed numeric statements) | 118 |
| MUTATE twins | 91 |
| NO-THEOREMS | 14 |
| NUMERIC-ONLY (spot checks) | 4 |
| UNSOUND-FLAG (`sorry` in 4 probe or skeleton files) | 4 |

- Theorem statements: 2,895 general and 617 closed (numeric spot checks).
- `native_decide`: 0. `#eval`: 0. Physics `axiom` declarations: 0.
- Every file DRV1 re-proves is REAL-PROOF or MIXED, and its general theorems are real proofs:
  - REAL-PROOF: ChainCert Gauss and Chain; L279, L280, QX17B.
  - MIXED: ChainCert Action, Certificates and Footing; L297.
- The closed statements in MIXED files are numeric spot checks (for example L297's 1e-10 <= 1e-9). DRV1 uses none
  of them as a physics step.

## 5. Per constant

| constant | word | basis |
|---|---|---|
| kappa = 1/2 | **POSTULATE-FITTED** | `Scale.kappa_of_a0` shows the chain leaves kappa free. MUTATE K shows only the three value theorems depend on it. No route on record (HFX1, ATT1, CHQ1, TSK1, the horizon routes, the walled SM bridge) derives it, and DRV1 tried none, so no null was needed. |
| X = 5.41 | **POSTULATE-FITTED** | It enters through P10/P15 only. It is fitted to the CMB. |
| L* (about 25 pc; 0.06 pc for MUT1's member) | **POSTULATE-FITTED** | It enters through P14 only. HFX1: numerology-level, not forced. |

## 6. Files

- Lean: `fable_independent_2026/lean_2026/DRV1.lean`, `DRV1/{Law,Field,Scale,Phantom,Lensing,Solar,Cosmo,Spine}.lean`,
  `DRV1_Axioms.lean`.
- `lakefile.toml`: one added `[[lean_lib]] name = "DRV1"` block. No other line changed; `defaultTargets` unchanged.
- Lane: `FROZEN_CRITERIA.md`, `SPINE.md`, `POSTULATES.md`, `DEPARTURES.md`, `RESULT.md`, `drv1_build.out`,
  `drv1_axioms.out`, `drv1_mutate.py`/`.out` (+ three Lean outputs), `drv1_regress.py`/`.out`,
  `drv1_cert_inventory.py`/`.tsv`/`.out`.
