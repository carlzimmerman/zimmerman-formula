# FROZEN_CRITERIA — QW8_BAND_KAQUAL

Lane `QW8_BAND_KAQUAL`, qwen_4_push wave 2026-12-12. Frozen **before** any script, number, `.out` or
results JSON exists in this folder. Committed **alone**. Nothing here is revised after a number is seen;
a revision would be a new dated file. **Adopts nothing; changes no gate word.**

## 1 · The frozen question

`QW8_KERNEL_ATTR` §8 step 1 named the missing provenance exactly: *"A K-AQUAL band — the pipeline-grade
full nonlinear solve (Amendment-10 PART D/E grade) rerun with `mu = x/(1+x)`, so that the record's own law's
asymptote and its band are the same object. Until it exists, the K-AQUAL asymptote (`1.177377 / 1.212800`)
has no like-for-like band."* This lane builds that object.

> **(Q1)** Re-derive Arm A's G2 wide-binary band — committed as `[1.1614, 1.1814]` canonical /
> `[1.1917, 1.2267]` alt — in the **record's own kernel K-AQUAL** (`mu = x/(1+x)`,
> `nu = (1+sqrt(1+4/y))/2`), from the **same PRX1 §3 provenance**: the same anchor (observed external field
> `g_ext = 1.9 a0_can`, \(x_e = g_ext/a0\)), the same pair-sample statistics (the pipeline's own frozen
> population/selection/error model at the frozen seeds), and the same estimator (8-bin medians, anchored
> kappa, profile chi2 on the frozen grid), with **only the kernel functions replaced**.
> **(Q2)** Build the same object with the **unchanged** Amendment-10 kernel K-ROUTEA as a harness control;
> it must reproduce the four registered anchors.
> **(Q3)** Grade the K-AQUAL derived-weight deep asymptote `gamma_v = 1.177377080` canonical /
> `1.212800198` alt against the K-AQUAL band, per footing, never pooled; word **BAND-IN / BAND-OUT / OPEN**.

## 2 · Frozen inputs (read-only; file and commit pin)

| input | canonical | alt | source |
|---|---|---|---|
| `a0` [m s^-2] | `9.36e-11` | `1.13e-10` | `wide_binary_pipeline.py` L90-91 (`2a18b570e8`), the banked rounded footings **the band was built on** |
| `g_ext` [m s^-2] | `1.7784e-10` | same | `GEXT_PHYS = 1.9*A0_CAN`, `wide_binary_pipeline.py` L92 |
| `x_e = g_ext/a0` | `1.900000000` | `1.573805310` | division, this lane |
| registered band | `[1.1614, 1.1814]` | `[1.1917, 1.2267]` | `wide_binary_pipeline.py` L109-114; Amendment 10 (`PREREGISTRATION_DR4.md`, `a553a4a663`); PRX1 §3 (`c80879dc2c`) |
| frozen asymptote to grade | `1.177377080` | `1.212800198` | `QW8_EFE_ASYMPTOTE_results.json` `kernel_fork.*.aqual`; `QW8_KERNEL_ATTR` §1 |
| band construction | `aqual_efe_full_solve_2026.py` (`cfadb658c0`), PART A-E | | the Amendment-10 file |
| estimator | `wide_binary_pipeline.py` `bin_medians` / `model_medians` / `fit_gamma`, `GRID = 0.90..1.50` step `0.0025` (241 pts), `EDGES = [-1.5,-1.1,-0.8,-0.5,-0.2,0.1,0.5,1.0,2.2]`, `VTCAP = 6.0`, `MINBIN = 80`, `ANCHOR = log10 y_proj >= 0.5` | | imported read-only |
| pair-sample statistics | `make_population` / `make_population_oriented`: `M1 ~ U(0.45,1.25)`, `q ~ U(0.30,1.00)`, `M2 = clip(q M1, 0.15)`, `d ~ (U(25^3,250^3))^{1/3}` pc, `a_sma` from `p = -0.6` over `[2*0.5, 30*2.0]` kAU, `e = sqrt(U(0,1))`, 60 Newton steps, isotropic axes, Gaia DR4 error scaling (`PM 0.372`, `plx 0.718`), cuts `2 < s_obs < 30 kAU`, `d < 250 pc`, `max(G1,G2) < 17`, `M_obs > 0.2`, `M_obs = Mt(1+0.05 z)` | | `wide_binary_pipeline.py` L218-279; `aqual_efe_full_solve_2026.py` L579-639 |
| N / seeds | `N_PRE = 140000`, keep `30000`, master `400000`; base seeds `4242` canonical / `4243` alt; battery `4242, 1111, 2222, 3333, 5555, 7777` (+1 alt) | | `aqual_efe_full_solve_2026.py` L687-742 |
| composition grades | `totalmass` = band FLOOR, `corrected` = band TOP (benchmark factor `f_tm(y)` from PART C2 quadrature), `perstar` = DIAGNOSTIC only | | `aqual_efe_full_solve_2026.py` L649-674 |

The measured DR4 pair catalogue **is** in the repo: `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pairs_dr4.csv`
(7,416 pairs; `n_pairs 7416`; sha256 `ee5e2920…`). It is used in §7 C10 as the pair-sample-statistics
control; **the band itself is a forecast object and does not consume the measured pairs**.

## 3 · The kernel, and exactly what is replaced

**K-AQUAL** (the record's own kernel: form B `g^2/(a0+g) = g_N`, `QX4.aqual.mu_fn`, `A25`
CLOSED-DERIVED):

    mu(x) = x/(1+x),  nu(y) = (1 + sqrt(1 + 4/y))/2,  dnu/dy = 2/(y^2 sqrt(1+4/y)),  L0 = 1/(1+x)

closure inversion `x = y nu(y)` ⇒ `y = x^2/(1+x)`, inverted on a `40001`-point log table as the
Amendment-10 file does for its own kernel.

**K-ROUTEA** (the band's own kernel, for the control): `nu(y) = 1/(1-e^{-sqrt y})`, `mu(u) = 1-e^{-u}`,
`x = u^2/mu`, `u = sqrt(y)`; exactly the Amendment-10 code paths.

**Replaced** in `derive --kernel kaqual`, and nothing else: `nu`, `dnu_dy`, `y_of_x`, `mu_of_x`, and the
resulting `Y_EXT` (the PDE's external field, from the same observed `x_e`). **Held fixed**: population
draws, seeds, N, cuts, error model, bin edges, `VTCAP`, `MINBIN`, anchoring, grid, `fit_gamma`, `model_medians`,
the composition definitions, the C2 benchmark procedure, and the `gamma_of_y` EFE-shape scale `yE`
(the pipeline's own `y_extN`, which is the a0-line inversion `1.464688` — a **third** kernel inside the
same machinery, `QW8_KERNEL_ATTR` DEPARTURES D4; held fixed deliberately so the comparison isolates one
ingredient, and its effect is measured in §7 C11).

**Never pooled.** Both footings computed and printed separately; no average over footings; no kernel
average.

## 4 · The band (frozen definition)

Per footing, at the Amendment-10 **base seeds** (`4242` canonical, `4243` alt):

    L = gamma_hat(debiased, composition = totalmass)      (the registered FLOOR construction)
    U = gamma_hat(debiased, composition = corrected)      (the registered TOP construction)
    K-AQUAL band = [min(L,U), max(L,U)]  iff  U > L  (else NOT FORMED -> §6)

`debiased` = the Amendment-10 debiasing: the fit of the same data against the registered isotropic
`gamma(y)` injection (`C1` control) is subtracted, exactly as `one_seed` does. The 6-seed battery
(`SEEDS`) is run and its centres / rms printed **beside** the band (robustness), never in place of the
base-seed endpoints.

## 5 · Grading rule and the words

- Membership decided on the printed point values, `1e-6`: **inside** iff `lo <= gamma_v <= hi` on that footing.
- Signed distance to each edge printed; distance in units of the endpoint's own fit error printed beside.
- The frozen asymptote is the task's `1.177377080` / `1.212800198` (computed at the wave footings
  `9.3603248e-11` / `1.1312035e-10`). The K-AQUAL asymptote recomputed at the **pipeline's** banked
  `a0` is printed beside it; if the two give **different membership**, the word is **OPEN (knife-edge)**
  and both are printed.

| condition | word |
|---|---|
| canonical asymptote inside its K-AQUAL band **and** alt asymptote inside its K-AQUAL band | **BAND-IN** |
| canonical asymptote outside its K-AQUAL band **and** alt asymptote outside its K-AQUAL band | **BAND-OUT** |
| one in, one out; or NOT FORMED; or the first kill (§9) fires | **OPEN** |

The word carries the K-AQUAL band numbers on both footings. No word is written for the record.

## 6 · Construction failure rules

1. If `U <= L` on a footing (the corrected/total-mass ordering flips), the band is **NOT FORMED** on that
   footing and the word is OPEN.
2. If a base-seed fit lands on the grid edge (Amendment-10 E0 guard: `0.904 < gamma_hat < 1.496`), the
   number is **NOT EVALUABLE** and the word is OPEN.
3. If a bin has `MINBIN` failures reducing the usable bins below the Amendment-10 fallback (fewer than 1
   anchor or fewer than 2 deep bins), the fit is **NOT EVALUABLE** and the word is OPEN.
4. A number is reportable only if every control in §7 passes and no twin in §8 passes.

## 7 · Controls (each must pass; a failed control voids the number it guards)

| id | control | bar |
|---|---|---|
| C1 | kernel identity: `x = y nu_L(y)` ⇒ `mu = x/(1+x)` symbolically, and `nu_L` = `(1+sqrt(1+4/y))/2`; inversion round-trip; `dnu/dy` vs central finite difference | sympy residual `0`; round-trip `<= 1e-12`; FD rel `<= 1e-6` |
| C2 | isolated-MOND limit of the K-AQUAL solver (`g_ext -> 0`): `B(y,theta) = nu(y)` at all theta | `max abs(B/nu - 1) <= 5e-3` (Amendment-10 V2 bar) |
| C3 | saturation vs the analytic linear-response tensor, **K-AQUAL solver**, both footings: `B_par = nu_e`, `B_perp = nu_e/sqrt(1+L0)` | axes `<= 1e-3` (par) / `1e-2` (perp); max angular error `<= 0.02` (Amendment-10 V3 bars) |
| C4 | half-resolution re-solve: saturated sphere-average boost | moves `<= 0.5 %` (Amendment-10 V4 bar) |
| C5 | **harness fidelity (the first kill)**: same script, `--kernel routea`, base seeds, reproduces the four registered anchors | `abs(d) <= 1e-4` each (Amendment-10 E3 pin tolerance) |
| C6 | estimator null: the C1-control isotropic injection at the registered target returns the target | `abs(bias) <= 0.02` each footing (the recorded bias is printed) |
| C7 | pair-sample identity: for the same seed the population arrays (`g_true, s_obs, d_obs, M1, M2, r3d, Mt`) are **bit-identical** between the two kernels (the statistics are not changed) | `array_equal` on every listed array |
| C8 | benchmark factor sanity: `F_TM(y)` rows from PART C2, both kernels | `1.2 < F_TM[0] < 2.2` and all `F_TM > 1` (Amendment-10 C2c bars) |
| C9 | interior-argmin guard on every fitted `gamma_hat` reported | within `(0.904, 1.496)` |
| C10 | pair-sample statistics on the **measured** DR4 catalogue (`pairs_dr4.csv`, 7,416 pairs): `vtilde` from `ingest_csv` + frozen estimator, Route A model; reproduces the record's `1.1375` / `1.1575` | `abs(d) <= 0.010` each footing (the record's own `sigma_fit` grade); **information on the K-AQUAL model beside it, not gating** |
| C11 | provenance-defect size: the K-AQUAL band recomputed with `gamma_of_y`'s `yE` set to K-AQUAL's own inversion (`1.244828`) instead of the pipeline's a0-line `1.464688` | printed as a secondary reading; **not** a word candidate; never gating |

## 8 · Twins (each must FAIL on content; the run exits 1 for that twin)

| id | twin assertion | why it must fail |
|---|---|---|
| T1 | "the K-AQUAL band and the K-ROUTEA band are the same object" | the kernels differ; endpoints differ by `> 1e-4` |
| T2 | "the K-AQUAL and K-ROUTEA closure inversions coincide" (`y_extN` equal) | `1.244828` vs `1.289693` canonical |
| T3 | "the per-star composition is a registered band endpoint, i.e. the floor equals the per-star value" | the record grades per-star DIAGNOSTIC only; the values differ |
| T4 | "the band is unchanged when the C2 benchmark factor is taken from the other kernel" | a kernel-mixed construction moves the endpoints |
| T5 (MUTATE) | "the band's edges may be swapped / the ordering check is vacuous" | the construction check must reject an inverted band |

## 9 · First kill

`C5` runs **before** the K-AQUAL number is accepted. If the Route-A harness fails to reproduce
`1.1614 / 1.1814 / 1.1917 / 1.2267` within `1e-4`, the harness is not a faithful reproduction of
Amendment 10, the K-AQUAL band is **NOT EVALUABLE**, and the word is **OPEN** with the ODE (the
offending anchor) printed. This is the first kill and it is the only one that can void the lane.

## 10 · Failure rules

1. No fabricated number; a missing number is written MISSING with the reason.
2. Every printed number carries its source file and the hypothesis set it depends on.
3. A twin that passes means the criteria were wrong: say so in `DEPARTURES.md`; do not use the word.
4. No absolute repo path in any committed output.
5. Nothing outside this folder is written; record files and sibling lanes are read-only.
6. `_scratch/` stays untracked and is not committed.
7. **Disclosure, not blindness:** before freezing this file, timing probes (Amendment-10 solver
   resolution, one Picard solve `~21.5 s`; one `model_medians` `2.3 s`; one fit `0.6 s`) were run in a
   scratch directory **outside** the repository. No band number and no K-AQUAL endpoint was computed
   before this freeze; the asymptote `1.177377 / 1.212800` was already in the record
   (`QW8_EFE_ASYMPTOTE`, `QW8_KERNEL_ATTR`) and is quoted, not derived, here.
8. A live `index.lock` is never deleted; commits use a private `GIT_INDEX_FILE` with
   `write-tree`/`commit-tree`/`update-ref`, pathspec adds only.

## 11 · Words

Lane word: **BAND-IN** / **BAND-OUT** / **OPEN**, with the K-AQUAL band numbers on both footings.
Supporting words exactly: PROVED (scope) / PROVED MODULO <named step> / OPEN (step) / REFUTED /
NOT EVALUATED / STATEMENT FALSE.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
