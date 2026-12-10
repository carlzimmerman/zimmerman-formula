# XKP1 FROZEN CRITERIA: the share-kappa tie (committed alone, before any XKP1 script, Lean module, run or number)

Carl's decision (2026-12-10): investigate the share-kappa near-miss. Information only: adopts nothing, changes no gate
word. kappa = 1/2 and 5.41 FITTED (5.41 read as a free initial condition, Carl's decision 2026-12-10, G0b NO-GO).
Footings never pooled. Cold dark energy is a gravitating field component, never a particle. No network.

## 0. The hypothesis and its two readings

**H: X = Omega_d / Omega_b = (4/3) / kappa^2, equivalently X = (c H / a0)^2 / (2 pi).**

The equivalence holds whenever a0 = kappa c sqrt(G rho) and H^2 = 8 pi G rho / 3 use the SAME rho. So H has two readings,
both graded, never pooled:

- **H-crit (the literal formula, H = H0):** kappa is measured against rho_crit. Alt footing (rho = rho_crit): kappa_crit = 1/2,
  X = 16/3. Canonical footing (rho = rho_DE = Omega_L rho_crit): kappa_crit = (1/2) sqrt(Omega_L), X = (16/3) / Omega_L.
- **H-own (H = the footing's own rate, H_rho = sqrt(8 pi G rho / 3)):** X = (4/3)/kappa^2 with the footing's declared
  kappa = 1/2 on both footings, X = 16/3; on canonical the formula then reads (c H_L / a0)^2 / (2 pi), H_L = H0 sqrt(Omega_L).

By-hand guess: H-crit alt 5.333; H-crit canonical about 5.333 / 0.685 = 7.8 (36 % above Planck); H-own 5.333 both.
If H holds only under H-crit on alt, the report says so plainly: H would pick the footing.

## 1. Inputs (fixed now)

- Record footings: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m s^-2 (F1A `FOOT`). Record H0 = 67.4, Omega_L = 0.685
  (G0B_HORIZON's dictionary) for the identities; the CMB fits carry their own background.
- **Planck X (literature, primary comparison):** Planck 2018 TT,TE,EE+lowE+lensing, omega_c = 0.1200 +- 0.0012,
  omega_b = 0.02237 +- 0.00015 -> X = 5.364. Its 1 sigma is taken as **+-0.05** (the brief's figure, about 0.9 %; the
  omega_b-omega_c correlation is not in the record, so the error is the brief's, flagged as an input, not recomputed).
- **The record's own CMB share (secondary, never pooled with the above):** CSA1 B6P, H0 free, X = 5.2137 +- 0.058; tied fits
  B5c 5.4096, B5a 5.4112; F1A's CMB reading 5.4070.
- H0 for step 2: Planck 67.4 +- 0.5 and SH0ES 73.04 +- 1.04, separately, never averaged.

## 2. Step 1: footing dependence

Compute H's X on both footings under both readings (sympy exact where possible, numbers at record inputs). Report each
against Planck's 5.364 +- 0.05 in sigma. **Word per footing and reading: HOLDS (within 2 sigma) / FAILS.** No pooling.

## 3. Step 2: the independent test (galaxy a0)

Estimator (convention-free, deep limit): a0_BTFR = V_f^4 / (G M_b), M_b = Upsilon_[3.6] L_[3.6] + 1.33 M_HI, from SPARC
(`real_research/data/SPARC_Lelli2016c.mrt`). Sample: Q <= 2, V_flat > 0, inclination >= 30 deg. Fit: the mean of
log10(V_f^4 / G M_b) with a fitted intrinsic scatter (maximum likelihood, per-galaxy errors from e_Vflat, distance and
inclination errors as SPARC gives them).
- Statistical error: from the fit.
- Systematic budget, each a separate line: Upsilon_[3.6] = 0.5 +- 0.1 dex-equivalent (run 0.4 and 0.6; bulge 0.7 scaled
  the same); distance scale +- 5 % global (a0 ~ V^4/M ~ 1/D); gas factor 1.33 vs 1.4; the deep-limit bias (V_f^4/(G M_b)
  equals a0 only in the deep regime; check by restricting to the lowest-acceleration half, g_bar at the last point < a0).
- X_pred = (c H0 / a0)^2 / (2 pi), for Planck and SH0ES H0 separately; sigma(X_pred)/X_pred = sqrt((2 s_a0)^2 + (2 s_H0)^2).
- **Word: CONSISTENT iff |X_pred - 5.364| <= 2 sigma_tot (sigma_tot = quadrature of X_pred's error and 0.05),
  INCONSISTENT otherwise.** Reported per H0, plus against CSA1's 5.2137 +- 0.058 beside.
- Also state the a0 precision that would make the test sharp: sigma(a0)/a0 such that 2 sigma(a0)/a0 equals Planck's 0.9 %.
- Note fixed now: the H-crit reading compares a galaxy a0 against rho_crit, so step 2 tests H-crit; under H-own the
  canonical footing uses H_L and step 2's X_pred is divided by Omega_L before comparison (reported beside).

By-hand guess: a0_BTFR about 1.2e-10 (+-0.02 stat, +-0.25 sys); X_pred(Planck H0) about 4.7, X_pred(SH0ES) about 5.6;
error about 40 % from Upsilon and distance -> CONSISTENT on both, and not sharp: a sharp test needs a0 to about 0.5 %.

## 4. Step 3: a mechanism in the action (equations written here, before their numbers)

**M0 (structural, the action):** DRV1's P9-P11: the charge sector's normalisation is an initial condition (the flat direction
sigma -> lambda sigma, rho -> lambda^2 rho; G0B_FIRST A2/A3; G0BH `quantization_insufficient`), while kappa is a coupling of
the a0 tie (P5-P7). Claim to test: on the solution space of P1-P16 the map X -> lambda^2 X with kappa fixed sends solutions to
solutions, so **no relation X = f(kappa) is implied by the action**. Certified in Lean as a general lemma: if a property
of (kappa, X) is invariant under X -> s X for all s > 0, it cannot single out one X per kappa.
Prediction: M0 holds (no mechanism inside the action).

Boundary or horizon candidates outside the action (each a definite equation; none uses 5.41 or 5.364):
- **M1 (phantom at the horizon, square-root):** X = sqrt(a0 / g_Nb(R_H)), g_Nb(R_H) = (4 pi / 3) G rho_b R_H = Omega_b c H0 / 2.
  By-hand: about 2.6 (alt). Not of H's form (carries Omega_b).
- **M2 (phantom at the horizon, linear):** X = a0 / g_Nb(R_H) = 2 a0 / (Omega_b c H0). By-hand: about 7 (alt).
- **M3 (area ratio):** X = A(c^2 / a0) / A(c / H0) = (c H0 / a0)^2. By-hand: 33.5 (alt); needs an extra 1/(2 pi) with no named
  source to reach H.
- **M4 (temperature ratio with Gibbons-Hawking and Unruh):** X = (T_GH / T_U(a0))^2 / (2 pi) = (c H / a0)^2 / (2 pi): identical
  to H; the 1/(2 pi) is then what M4 must supply. Graded as a mechanism only if a step of the action or of a named boundary
  term outputs the 1/(2 pi) (the 2 pi's of T_GH and T_U cancel in the ratio, so prediction: it does not).
- **M5 (LEAN2's kappa path, `8fd713d658` frozen):** a0 = g(R_H) / sqrt(8 pi/3), g(R_H) = (4 pi / 3) G rho R_H = c H / 2. Then
  (c H / a0)^2 / (2 pi) = (8 pi / 3) (c H / g(R_H))^2 / (2 pi) = (4/3) * 4 = 16/3. So under M5, H reads X = (4/3)(c H / g_H)^2:
  "X equals (4/3) times the squared ratio of the horizon rate to the sphere's surface gravity". Graded as a mechanism only if
  something in the action or a named boundary term ties the charge per baryon to g(R_H); prediction: nothing does.

**Word rule:** H DERIVED only if a candidate above is (a) a consequence of the action or of a named boundary term, (b)
contains no fitted input, (c) gives Planck's X within 2 sigma, and (d) beats the step-4 null at p <= 0.01 counted with the
candidates above as the trials. Otherwise: H CONSISTENT BUT NUMEROLOGY-LEVEL if steps 1-2 hold on at least one footing
and reading; H INCONSISTENT if X_pred fails step 2 under both H0s, or H fails Planck on every footing and reading.

## 5. Step 4: look-elsewhere, redone

Grammar G1 (H's own class): X = (p/q) kappa^a pi^b, p, q in 1..12 coprime, a in -4..4, b in -3..3, kappa = 1/2.
Complexity c = (1 for p) + (1 if q != 1) + (2 if a != 0, 1 if |a| = 1 i.e. the atom alone) + (same for pi).
H = (4/3) kappa^-2 has c = 4. Count distinct values (dedupe 1e-12 relative) at c <= 4 and c <= 6; count hits inside
Planck's 1 sigma [5.314, 5.414] and inside 2 sigma.
Grammar G2: G0B_HORIZON's frozen grammar (8 atoms, 7 unary, 4 binary), re-targeted to Planck's 1 sigma window.

p-values (fixed now):
- p_window = P(at least one value of the grammar at c <= C lies within d_H of a random target), target log-uniform on
  [2, 15], d_H = H's own distance from 5.364 in sigma (about 0.6 sigma); 2000 targets, seed 20261210.
- p_H = the same at C = 4 (H's complexity). This is the look-elsewhere-corrected chance probability of a match at least as
  close as H's, at least as simple.
- Since kappa = 1/2 is rational, kappa^a folds into p/q: G1 at kappa = 1/2 is the rationals times pi^b. Reported plainly:
  numerically, H is the rational 16/3.
By-hand guess: many rationals fill a 0.1-wide window near 5.36 at c <= 4 (16/3, 43/8, 59/11, 27/5 ...); p_H about 0.5 or
more. **A mechanism from step 4, written before its number, is the only route to beat the null.**

## 6. Step 5: the scorecard with one fewer fit

Set X = 16/3 (H-own, both footings) and, beside, X = (16/3)/Omega_L (H-crit, canonical; solved self-consistently with the tied
background). Grade with the record's graders, read-only, outputs in this folder only:
- **G14 (CMB):** CSA1's likelihood (`csa1_cmb.py` functions, F1A likelihood imported unchanged), tied fits with X FIXED
  (free: omega_b, lnA, n_s, tau), per footing, without and with CSA1's tau prior; and an H0-free fit with X fixed. Delta chi2 is
  against the same footing's X-free fit (B5c / B5a; B5cT / B5aT; B6P). **This lane's line (information only): G14 under the tie
  PASSES iff Delta chi2 <= 4 against the same fit with X free (one constraint, 2 sigma); else FAILS.**
- **S15:** baryon fraction 1/(1+X): 100/641 -> 3/19; report the change.
- **G13a:** RTG13's cell grader (ZN4 chain). First report which X the grader actually carries (its NAT_RRAT); then re-run the
  easiest cell family with the share replaced by 16/3 if the chain admits a clean override; otherwise a stated linear bound
  from d log(1 + X). Word changes only if a cell crosses Z <= 2.
- **G11a:** FBR1 audit grader. Bound from d log(1 + X) against the +0.139 / +0.142 dex shortfall (6 sigma) unless a clean
  override exists. Word changes only if the shortfall falls inside the grader's pass line.
- Output: **card with the tie: SAME / CHANGES (list)**, per footing and reading.

## 7. Controls

- **K0:** reproduce G0B_HORIZON's identities Z^2/(2 pi) = 4/3, (2Z)^2/(2 pi) = 16/3, (c H/a0)^2/(2 pi) = (4/3)/kappa^2, and its
  look-elsewhere p = 0.065 (c = 4) by re-running its committed script from a scratch copy (its own folder untouched).
  K0 passes iff the identities are exact and p reproduces to 0.01.
- **K1 (planted world):** synthetic SPARC (the real M_b, inclinations and errors) with V_f drawn from the deep BTFR at
  a0_true = c H0 / sqrt(2 pi X_true), X_true = 5.364, the real intrinsic scatter. Step 2's estimator must return X_pred within
  2 sigma of 5.364 in at least 95 of 100 realisations.
- **MUTATE (kappa = 1/3):** H gives X = 12. Every step re-run at kappa = 1/3 must flip: step 1 FAILS on both footings,
  the Lean false twin (`(4/3)/(1/3)^2 = 16/3`) fails to build (exit 1), step 2 INCONSISTENT.
- **Lean:** new library `[[lean_lib]] name = "XKP1"` appended alone to `fable_independent_2026/lean_2026/lakefile.toml`
  (re-read first; DRV1 and ELV1 edit it), committed alone. Theorems: H's algebra, the footing map
  (kappa_crit = kappa sqrt(Omega_L), X_crit = X_own / Omega_L), the M5 reading, the M0 flat-direction lemma, 16/3 = 1/(1/1) form
  (the rational fold). `lake build XKP1 -j 2` exit 0, `#print axioms` on every theorem, 0 sorry, one false twin exits 1.

## 8. Machine

Peak RSS < 4 GB; disk watchdog pauses below 15 GB free; no git gc; no network; explicit-path commits; replay push.
