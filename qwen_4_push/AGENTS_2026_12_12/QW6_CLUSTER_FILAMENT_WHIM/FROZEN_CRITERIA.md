# QW6_CLUSTER_FILAMENT_WHIM FROZEN CRITERIA — G13a's three non-spherical / open-budget escapes, the row, the four keys, the words

Lane `qwen_4_push/AGENTS_2026_12_12/QW6_CLUSTER_FILAMENT_WHIM`, wave 2026-12-12. Committed ALONE, before any
script, number, JSON, twin or capture exists in this folder.
**Information only: adopts nothing, changes no gate word.** kappa = 1/2, 5.41 and L* FITTED. Footings never
pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2, judged separately at every step.

## 0. The row (frozen, exactly as QW5_CLUSTER_U_DYN froze it)

G13a is ZN4's cluster outer-shear line, read in four cells (f* 0.034 / 0.0615 x h 0.672 / 0.686).
**G-OUT-M3 passes at an f\* iff |Z| <= 2 in both h cells at that f\***; the row FAILS iff |Z| > 2 on all four
cells (GTL1 `LEDGER.md` line 80; OTA1 criteria line 27; ZN4 README). Primary cell set f* 0.034; secondary
f* 0.0615. Footings graded side by side, never pooled.

Record base (A3 `fxg13a3.json`; ZN4 `zn4_results.json`; reproduced by QW5_CLUSTER_U_DYN `bd27f3caa5` ->
`2589cd6c97`): G-OUT-M3 **+4.408 / +4.074** canonical, **+4.407 / +4.070** alt at f* 0.034; +4.130 / +3.809 and
+4.129 / +3.805 at f* 0.0615. The row FAILS in the record. This lane adopts nothing and writes no gate word.

**The measured requirement (frozen, computed from the base cells before any escape is run).** For each cell,
with meas, pred and s the grader's own tercile values, an escape passes that cell iff its predicted outer
amplitude pred_e satisfies

    |meas - pred_e| <= 2 s     <=>     pred_e >= meas - 2 s  and  pred_e <= meas + 2 s,

so the required boost ratio is **B_req = (meas - 2 s) / pred** (a boost is what all three escapes supply; an
escape whose pred_e lands above meas + 2 s fails on the other side and is reported as an overshoot).

## 1. Escape (a) — prolate triaxiality + line-of-sight filament polarization

**Construction (frozen; one shape parameter, one orientation, no free multiplier).** The cluster's 3D mass
distribution is a prolate spheroid whose ellipsoidal shells carry exactly the model's spherical mass: with
q = c/a >= 1 the major/minor axis ratio, the point (x, y, z) maps to the spherical radius

    s(x,y,z) = sqrt( (x^2 + y^2)/a^2 + z^2/c^2 ),   a = b = q^{-1/3},  c = q^{2/3}   (a^2 c = 1),

and the density is rho_ell(x,y,z) = rho_sph(s). This map preserves the enclosed mass shell by shell
(M_ell(s) = M_sph(s)) and the volume, so the isotropic orientation average is the spherical model exactly. The
line of sight n = (sin i, 0, cos i) makes angle i with the major axis (mu = cos i); the projected density is

    Sigma(R; q, mu) = int rho_sph( sqrt( ((R + u sin i)^2)/a^2 + (u cos i)^2/c^2 ) ) du,

integrated on the model's own radial grid with rho_sph(r) = (dM_b/dr + dC_rec/dr) / (4 pi r^2) — baryons plus
the record's own cold layout, both read from the chain, no external profile. The projected shear boost is

    B(R; q, mu) = Sigma(R; q, mu) / Sigma(R; q=1, mu),

**not a free multiplier**: it is an integral of the record's own density along the real line of sight. The
band value **B_band** is the Sigma-weighted mean of B(R) over the graded band (outer: 1.42-3.0 Mpc; inner:
evaluated at 0.30 Mpc as the representative radius of the inner key, reported beside it).

**Parameters (fixed by the record, not fitted).** q from the record's own triaxiality prior for CDM halos:
minor/major c/a = 0.6-0.7 (hunt_2026/h62_phantom_ellipticity.py line 465), q = 0.7-0.9 in k05's convention
(hunt_2026/k05_anisotropy_halving.py line 127) — i.e. q = c/a = 1/0.7 = 1.43 as the central prior and
q = 1/0.6 = 1.667 as the most elongated prior admitted. Orientation: filament polarization is the *selection*
that puts the major axis along the line of sight, so the escape's best case is mu = 1 (perfect alignment);
mu = cos 30 deg and the isotropic average are reported beside it. **No alignment parameter is invented**: the
test asks whether even perfect alignment, at the most elongated prior, reaches B_req.

**Controls (must compile).** A1: q = 1 gives B(R) = 1 at every R (the spherical limit; this is also twin T-a).
A2: the isotropic orientation average of B(R) equals 1 to 1e-3 (the mass-preserving map's exact consequence).
A3: B(R) is computed from the record's own density; a 5% uniform rescaling of that density leaves B unchanged
to 1e-9 (scale-free by construction).

**Grading.** The three outer M keys (G-OUT-Mall, G-OUT-M1..M3) receive pred -> pred x B_band; G-IN-Mall
receives pred -> pred x B(0.30 Mpc); the 11 KT keys and X-COP are **unchanged**, because a line-of-sight
projection changes the projected lensing mass, not the 3D mass that sets the temperature or the hydrostatic
comparison at R500 (this scoping is stated, not assumed silently: it is what makes (a) the escape that does
"not inflate X-COP at R500"). A key holds iff |Z| <= 2 in both h cells (X-COP: |mean| <= 0.05, rms <= 0.10).

**Kill line (frozen).** Escape (a) **FAILS** iff B_max = B_band(q = 1/0.6, mu = 1) < B_req in any of the four
cells (canonical or alt), i.e. iff the most elongated, perfectly aligned prolate halo the record's own prior
admits cannot supply the required boost. It is **PARTIAL** iff B_max >= B_req in all cells but the required
orientation fraction or the M keys break; **ESCAPE** iff the row and all four keys hold with q inside
[1.43, 1.667] and a realizable orientation.

## 2. Escape (b) — outer-cluster WHIM + ICL missing-baryon budget beyond R500

**Construction (frozen; anchored to the record's own census).** The baryon census inside r_ta is incomplete:
the record's own census audit puts the cluster baryon fraction at f_b,500 = 0.11-0.146 against the cosmic
0.156, i.e. **f_miss = 0.14 of the true baryons are missing from the census**, and the same audit states the
missing baryons are *redistributed by feedback to 1.5-2.5 R200c* (Opus48 `route_a_baryon_census.py`
lines 187-203, Popesso+2024 / Siegel+2025 / IllustrisTNG / Three Hundred). For a cluster with R200c ~ 0.9-1.2
Mpc that shell is 1.4-3.0 Mpc — **exactly the G-OUT-M3 band**. The escape inserts them there:

    M_b,true(r) = M_census(r) + M_whim(r),   M_whim(r_ta) = f_miss/(1 - f_miss) * M_census(r_ta),
    rho_whim ∝ r^-2 on [1.5, 2.5] R200c, zero outside (the record's own stated redistribution),
    M_cold(r_ta) = X * M_b,true(r_ta),   X = 5.41 (kappa = 1/2, 5.41 FITTED),

i.e. the cold share tracks the **true** baryon mass with the cosmic share, and the augmentation is a profile,
not a multiplier. R200c is the driver's own `zn1_m200_fs` value. ICL is reported separately: the record's
census carries ICL at the BCG (a fraction of the stellar mass inside R500); its outer-band contribution is
computed and reported, not used to inflate the budget twice.

**Departure stated in advance.** This escape changes the counted-once budget at r_ta — that is what
"open-budget" means; it is reported as a DEPARTURE and it is not the record's C_rec.

**Kill line (frozen).** Escape (b) **FAILS** iff, at f_miss = 0.14 with the record's own shell, the row stays
|Z| > 2 in any cell or any of the four keys breaks; **PARTIAL (which key)** iff the row passes and a named key
fails; **ESCAPE** iff the row passes in all four cells on both footings and all four keys hold. The margin is
reported as f_miss^req = the smallest f_miss that passes the row, so the reader can judge it against the
census's own 14%.

## 3. Escape (c) — N1 low-density outskirt mu_eff(rho_c)

**Construction (frozen; N1's law, one constant anchored outside the row).** N1's amplitude-weighted stiffness
is mu_eff^2(rho_c) ∝ rho_c (neon lane 2's own statement of N1: "canonical amplitude-weighted stiffness
mu_eff^2(rho_c) ∝ rho_c"). The held state of the record's own equations (FDP1 A1 item 4, v = 0, a_c = 0) is

    rho(r) = rho_0 - (m/K)(Phi(r) - Phi_0),  K = 4 pi G,  m = mu_eff^2(rho(r)),

which with mu_eff^2 = lambda' rho closes to

    rho(r) = rho_0 / ( 1 + lambda (Phi(r) - Phi(r_ta)) ),   lambda = lambda'/(4 pi G),

with Phi the baryon potential of the cluster's own census (the most spread-out reading; no cold self-gravity,
as in QW5_CLUSTER_U_DYN's held-state test). **lambda is fixed once, outside the row**: by QW5_CLUSTER_U_DYN's
own result that the held clusters want mu ~ 0.8/Mpc (its D5 / `u_dyn_held.py` median mu_fit = 0.8/Mpc), the
requirement is mu_eff(rho) = 0.8/Mpc at the median cluster's outskirt density rho(0.9 r_ta). That fixes lambda;
every cluster then uses the same lambda, and its profile is normalised to C_rec at r_ta (counted once).

**The physical content being tested.** mu_eff ∝ sqrt(rho) makes the local held scale 1/mu_eff ∝ rho^{-1/2}:
compact where the density is high, extended where it is low. The escape's claim is that this outskirt
fluffiness raises the *enclosed* mass at 1.42-3 Mpc, which is what the G-OUT-M3 amplitude reads (the U-shape
run proved the row reads the enclosed mass: U has zero density in the annulus and still moves Z by 3.9).

**Kill line (frozen).** Escape (c) **FAILS** iff the profile's predicted outer amplitude at f_miss-free
budget leaves |Z| > 2 in any cell (including the case where the flatter profile makes the row *worse*, which is
reported with its number); **PARTIAL (which key)** iff the row passes and a named key fails; **ESCAPE** iff the
row passes in all four cells on both footings and all four keys hold.

## 4. The four binding keys (frozen thresholds, both footings)

| key | threshold (frozen) | reads |
|---|---|---|
| X-COP | \|mean\| <= 0.05 and rms <= 0.10 | hydrostatic comparison at the X-COP rows (inside R500) |
| G-MID-b | \|Z\| <= 2 both h cells at f* 0.034 | the mid-band KT slope |
| G-OUT-all | \|Z\| <= 2 both h cells at f* 0.034 | the all-cluster outer KT amplitude |
| G-MID-T1 | \|Z\| <= 2 both h cells at f* 0.034 | the weakly-bound mid-band tercile |

Base record numbers (reproduced by the control): G-MID-b +1.070/+1.239 can, +1.074/+1.244 alt; G-OUT-all
+0.825/+0.808 and +0.824/+0.808; X-COP +0.0129/0.0750 (both footings); G-MID-T1 +0.388/+0.594. A key HOLDS on a
footing iff it passes at f* 0.034 in both h cells; the key word is FOUR KEYS HOLD or FOUR KEYS BROKEN [list].

## 5. The joint grade and the words (frozen)

Each escape is graded **jointly** on the row and the four keys, per footing, both footings reported:

- **ESCAPE** — the row passes (|Z| <= 2 in both h cells at f* 0.034, and reported at f* 0.0615) **and** all four
  keys hold, on that footing, with the numbers printed; a realizable parameter inside the record's prior.
- **PARTIAL (key)** — the row passes but a named key fails on that footing; the failing key and its number are
  the word.
- **FAIL (cells)** — the row does not pass; the four cell numbers are the word.

**Lane word** (one per sub-question, the best of the three):
- **ESCAPE (a/b/c)** iff any escape meets the ESCAPE line on both footings;
- **PARTIAL (key)** iff some escape passes the row but no escape holds all four keys;
- **NO-GO** iff all three escapes fail the row, with the numbers.

## 6. Twins (each must FAIL on content) and controls (each must COMPILE)

- **T-a — the spherical limit.** q = 1 (B = 1 everywhere) submitted as escape (a): the checker must reject it
  because the row reverts to the base (+4.41/+4.07) — the escape's own control is the failure of its
  spherical limit.
- **T-b — drop the WHIM.** f_miss = 0 submitted as escape (b): the checker must reject it because the row
  reverts to the base and the budget augmentation is zero.
- **T-c — constant mu.** mu_eff = 198/Mpc (the record's MKV1 benchmark) submitted as escape (c): the checker
  must reject it because the held amount is 5.8e4 C_rec (QW5's own number) and the normalisation fails.
- **C1 — the CLUSTER_U_DYN alpha-frontier at alpha = 0 (the compile control).** The base run must reproduce
  G-OUT-M3 **+4.408134 / +4.073681** canonical and **+4.407 / +4.070** alt, all four keys hold, X-COP
  +0.0129/0.0750. C2 — the alpha = 1 endpoint reproduces U: **+0.551 / +0.328** can, **-0.299 / -0.447** alt.
  Together these are the QW5_CLUSTER_U_DYN frontier's two endpoints; both must be reproduced before any word.
- **C3 — geometry controls** (escape (a)): q = 1 identity, isotropic average = 1 to 1e-3, density-scale
  invariance to 1e-9.
- **C4 — the checker** recomputes every word and every key-table entry from the results JSON: 0 mismatches.

## 7. By-hand guess written before any number of this lane (disclosure only; used in no word)

**NO-GO, with (b) the only escape that gets close.** Escape (a): the volume-preserving prolate map gives
B ~ q^{1/3} for an isothermal outer profile, so B_max(c/a = 0.6, perfect alignment) ~ 1.19 < B_req ~ 1.25-1.27;
the required axis ratio is ~2.06 (c/a = 0.485), which the record's own WL-vs-hydro audit already names as
"manufacturing". Escape (b): the 14% missing baryons inside 1.4-3.0 Mpc, carried also by the cold share, may
reach the needed 1.27 at the outer band but is likely to overshoot G-OUT-all or break G-MID-b; expect
PARTIAL. Escape (c): the shallow outskirt makes the *enclosed* mass at 1.42-3 Mpc smaller, so the row is
expected to get worse. If any of this is wrong, the REPORT says so.

## 8. Files and termination

Deliverables: this file, `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`, scripts + captured `.out`/`.json`,
`QW6_CLUSTER_FILAMENT_WHIM_results.json`, `twins/` (mutants that must fail) and `twins/controls/` (must
compile). Scratch in `_scratch/`, not committed. No absolute repo paths in committed outputs. No network.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
