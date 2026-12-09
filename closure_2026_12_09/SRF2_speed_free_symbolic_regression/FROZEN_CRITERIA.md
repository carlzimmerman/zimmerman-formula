# SRF2 frozen criteria: is there a speed-free, like-for-like correction to form B's law that lifts the 105 HUDs to the G10c line and keeps SPARC's G10a?

Lane id SRF2. SRF1 is taken (`closure_2026_11_12/SRF1_settled_radius_flux_window`, the November flux-window lane), so
this lane takes the next free number (checked 2026-12-09: `ls closure_2026_12_09`, `git log --oneline --all | grep
SRF2` returns nothing). Opened on Carl's request for symbolic regression with combinations, mutations and a tolerance
ladder, aimed at a mechanism that passes every gate. It is the search SR_LAW's erratum E4 and VFR1's section 5 name as
never run.

Written and committed alone, **before any number from this lane was computed.** Information only. Adopts nothing,
changes no gate word: **G10c stays FAILS / FAILS** whatever this lane finds; a survivor is a description of data that
Carl may choose to take up, not a theory. kappa = 1/2 and 5.41 FITTED. a0 = c H0 / 5.79 on each footing
(canonical 9.3603e-11, alt 1.1312e-10 m/s^2), footings never pooled: every search, null and grade runs on one footing
at a time. No network. No raw data committed.

## 0. Inputs (all committed, read-only)

- **HUD rows (105):** `srdata.load_table()` (SR_LAW), which reads `hiw1_table.csv` (D canonical / alt, nu) and
  `keydata.load_huds()` (raw columns: M_star, M_gas, r_h, mug0, distance). Baseline medians must be -0.647 / -0.686.
- **SPARC rows:** the same loader's 153 rows (D, nu, y, subsets all / i60 / faint / gasrich / gasrich_faint, record
  bands `srdata.band`), and PD1's 175-galaxy fit captured exactly as VFR1 does it (`vfr1.py`'s capture of
  `closure_2026_11_09/PD1_phantom_is_dust/pd1.py`), baseline rms 0.05627 / 0.05583.
- **Graders:** SR_LAW's `sr_law_eval` (AUC, bands, constant count), VFR1's `a6_fixed` (erratum E2 fixed) and VFR1's
  `pd1_grade` logic (per-galaxy Upsilon refit). The A4 quadrature shortcut is never used.

## 1. Features: speed-free and like-for-like

Hard rule 1: no feature carries the measured rotation speed or W50 (no lv, lj, nothing from V_obs or g_obs). Hard rule
2: every feature is built by **one recipe applied to both samples**, keyed at the same multiple of each galaxy's own
radius scale (its half-light radius r_h: Leisman's r_h for the HUDs, SPARC's R_eff).

| feature | recipe (identical for HUD and SPARC) |
|---|---|
| lmb | log10(M_b / 1e8 Msun), M_b = M_star + 1.33 M_HI (each catalogue's own stellar mass: 0.77 L_r HUD, 0.5 L_[3.6] SPARC, as the record) |
| lms | log10(M_star / 1e8 Msun) |
| fg | M_gas / M_b |
| lrh | log10(r_h / kpc) |
| lsig | log10(M_b / (2 pi r_h^2) / 1e7 Msun kpc^-2) |
| lsigs | log10(M_star / (2 pi r_h^2) / 1e7 Msun kpc^-2) |
| lgk | log10(G M_b / (3 r_h)^2 / 1e-10 m s^-2): point mass at 3 r_h for BOTH samples (for the HUDs this is their own lgb) |
| lq | log10(r_h / R_HI,W), R_HI,W from the Wang et al. (2016) HI size-mass relation, log D_HI = 0.506 log M_HI - 3.293, applied to both samples' M_HI (so it is built the same way; SPARC's measured RHI is not used) |

Not used, and why: SPARC's `lgb` and `lr` at the outer tabulated radii (built differently from the HUDs' point mass at
3 r_h: erratum E3); measured RHI (no HUD counterpart); environment / external field (the record has no like-for-like
host field for the 105 field HUDs and the SPARC galaxies; form B has no external-field term); anything from V or W50.

The identity `lgk + 2 lrh - lmb = const` now holds for both samples (one recipe), so it carries no sample label. Every
search uses a subset of these 8.

## 2. Leak test (run first, before any fit; printed in full)

- **L1** cross-validated (5-fold, fixed seed) logistic-regression AUC of HUD vs SPARC on all 8 features, and the
  single-feature AUCs.
- **L2 construction-identity scan:** for every subset of 2 or 3 features, the least-squares linear combination with the
  smallest standard deviation in each sample separately. A **construction identity** is a combination with SD < 0.01
  dex in one sample and >= 5 times that in the other (the E3 pattern). For every identity found, the combination's
  AUC is printed; one feature of it is dropped (the one with the larger single-feature AUC) and L2 is rerun until
  none is left. The search runs only on the cleaned set.
- A high AUC from physics (HUDs are genuinely more diffuse and gas-rich) is **not** a leak and stays; A1 below in fact
  asks the correction to separate the samples. Only construction identities are removed.
- **LEAK-LIMITED** (lane word, overriding the two below) if L2 cannot be cleaned without leaving fewer than 3
  features, or if any survivor's F correlates at |r| >= 0.9 on the HUDs with an identity combination that L2 had to
  remove.

## 3. Where the correction enters (three entries; each is a mutation of the law)

Per point with Newtonian field g_N, law boost nu(y) = 1/2 + sqrt(1/4 + 1/y), y = g_N / a0, the corrected boost
nu' replaces nu, and the residual moves by `D' = D + log10(nu) - log10(nu')`. F is a per-galaxy number from the
expression. **Every entry only weakens the phantom (1 <= nu' <= nu)**, so it cannot raise any field where form B's
local rows (G1, G3, G4, G5, G9) pass; F is clipped to [-3, 0].

- **E1 log-shift (additive to log g, phantom-limited):** nu' = clip(nu 10^F, 1, nu). This is SR_LAW's suppression.
- **E2 inside y (a0 shift):** nu' = nu(y 10^-F), i.e. a0' = a0 10^F.
- **E3 interpolation deformation (deep regime only):** nu' = 1 + (nu - 1)(1 + 1/y)^F. At y >> 1 it is nu; at y << 1
  the deep-regime slope changes by F. A constant F (complexity 1) is the pure law mutation and is in the search.

On SPARC's PD1 points, nu and y are taken per point from the captured fit exactly as VFR1's "local multiplier" mode
does: nu = (G_B + Ph) / G_B (G_B the captured bare Newtonian field, Ph the captured phantom), y = 1 / (nu (nu - 1))
(the law's own inversion); the corrected field is N + S Ph with S = (nu' - 1) / (nu - 1), and the per-galaxy Upsilon
is refit after the correction ("per-point" mode). For E1 this is VFR1's local multiplier exactly. For E1 the
"global S" mode of VFR1 is printed beside. On the 105 HUDs and the 153 SPARC rows, the row's own nu and y are used.

## 4. Grade of one expression on one footing (frozen tolerances)

- **A1** held-out AUC >= 0.80 that the HUDs are moved up more than SPARC's faint quartile (on the realised shift
  D' - D, test half of the fixed split);
- **A2** median shift separation (HUD minus faint quartile) >= 0.50 dex;
- **A3** faint-quartile median after correction inside its record band; **A3b** all / i60 / faint / gasrich medians
  inside their bands;
- **A4** faithful PD1 G10a: rms <= 0.0660 **and** median fitted Upsilon in [0.5, 0.8];
- **A5** <= 4 fitted constants;
- **A6** erratum-E2-fixed widths: every used feature's 10-90 % transition >= 0.20 dex;
- **A7** HUD median after correction >= -0.10 (the G10c line).

**SURVIVES** iff all of A1-A7 pass. The split is SR_LAW's `mask_r1.npy` (fit on the train half, A1 on the test half);
the A7 and A4 numbers are on all rows.

**Tolerance ladder (diagnostic only, never a pass):** for each graded expression, the distance to every line at the
frozen tolerance and with the tolerance multiplied by k = 1.5, 2, 3. Tolerances: A7 margin 0.10 dex -> line -0.10 k;
A4 rms line 0.066 k and Upsilon band 0.65 +- 0.15 k; A1 0.5 + 0.30 / k; A2 0.50 / k; A3 / A3b bands widened about
their centres by k; A6 0.20 / k; A5 4 k (rounded down). A k > 1 count is printed as "would pass at k", never as PASS.

## 5. Search (combinations and mutations)

- **GP (own expression trees, numpy):** subtree mutation, point mutation, constant jitter, hoist, crossover,
  tournament selection. Operator sets O1 {+, -, *, /}, O2 = O1 + {exp, log|.|, square}, O3 = O1 + {tanh, min, max}.
  Complexity caps 5, 10, 15, 20, 25. Seeds 3. Entries E1, E2, E3. Footings 2. Fitness (a fast surrogate on the 105 +
  153 rows, used only to steer): HUD shortfall below -0.10, plus SPARC row rms increase, plus faint / all band misses,
  plus a complexity charge. Every distinct expression on each run's final per-complexity front is then graded in full
  (section 4).
- **PySR** (as SR_LAW used it): regression of the needed shift (HUD rows: their D, SPARC rows: 0) on the cleaned
  features, operator sets O1 and O2-like, maxsize 12 and 25, 2 seeds, each footing; the whole printed front graded in
  full for E1 (F = -predicted shift, clipped).
- **Members tried** = every distinct expression evaluated by the surrogate, plus every PySR front expression; printed
  per footing.

## 6. Look-elsewhere nulls

- **N1 label shuffle:** the 280 feature vectors (105 HUD + 175 SPARC) are permuted among galaxies, so features no longer
  belong to their sample; D, nu and the PD1 points stay.
- **N2 feature shuffle:** each feature column is permuted independently over the 280 galaxies.
- Each null: 6 replicates per footing, each a reduced GP grid (E1, E2, E3 x caps 10 and 20 x O2 x one seed), graded in
  full. Surplus = survivors in the real search on the same reduced grid minus the mean null survivors; the full-search
  survivors are printed beside with members tried.

## 7. Controls (a failed control means NO VERDICT on that footing)

- **K0 reproduction:** with F = 0: HUD medians -0.647 / -0.686 (to 1e-3), PD1 rms 0.05627 / 0.05583 (to 3e-5).
  SR_LAW's 13 expressions on their own (speed-carrying) features, graded with this lane's E1 per-point grader, give
  VFR1's local-multiplier PD1 rms to 1e-9.
- **K1 planted term:** real features, synthetic residuals `D_plant = P(x) + e` (e Gaussian, sd 0.05, fixed seed) with
  `P = -0.6 / (1 + exp((lsig - c) / 0.25))` and c the midpoint of the two samples' lsig medians. The GP (E1, O2, cap
  15, one seed) must return an expression with r(F, P) >= 0.9 on all rows and the planted HUD median recovered to
  within 0.05 dex.
- **K2 shuffle bites:** the same plant searched under N2 must not be recovered (r(F, P) < 0.5).
- **MUTATE** (`--mutate`): the whole chain built with a0 x 10. K0 must fail and the run must print NO VERDICT.

## 8. Words

Per footing, from the full search with all controls passing:
- **SPEED-FREE SURVIVOR:** at least one expression SURVIVES (section 4) under some entry. Every survivor is then
  graded on every other gate a formula can reach without new data (G10b QX11 tilt, G10d QX18 ellipticals, and a
  statement for G1 / G3 / G6 that the entry only weakens the phantom), printed beside, and the null surplus printed.
- **NO SPEED-FREE SURVIVOR:** none survives on that footing.
- **LEAK-LIMITED:** section 2.

The lane word is the pair (canonical / alt). A survivor on one footing only is reported as such; footings never
pooled.

## 9. By-hand guess, written before any number

**NO SPEED-FREE SURVIVOR / NO SPEED-FREE SURVIVOR.** The HUDs overlap SPARC's faint, gas-rich galaxies in every
speed-free feature except perhaps surface density, so any F that lifts the 105 by about 0.55 dex also moves faint
SPARC galaxies and breaks A3 or A4. Best HUD median with A3 and A4 held: about -0.3. E3 (deep regime) does no better,
because SPARC's faint outer points also sit at y < 1. The nulls give about as many near-misses as the real search.

## 10. Lean

A Lean file certifying the tally arithmetic (members tried, survivors per footing, null means, surplus) with a false
twin that must fail, if `lean` is on the machine.

Departures, if any, go in `DEPARTURES.md` with whether any grade number had been seen.
