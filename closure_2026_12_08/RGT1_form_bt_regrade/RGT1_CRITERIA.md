# RGT1 frozen criteria: re-grade of every gate row that Carl's decision 2026-12-08d touches, for form B-T

2026-12-08. Written and committed alone, before any script of this lane or any number it computes. Not blind: the
writer has read TSS1 addendum 1 (f220e87d77), SGS1 (+A1, ba2b457fa8), TWA1 A1 (22a96bc8dc), PAL1 (3dfe052207), P4R1,
D10 (3ac0573063) and CLOSURE_SHEET (93242c00e9), including their printed numbers. kappa = 1/2, 5.41, n and T* are
FITTED. Canonical a0 9.3603e-11 and alt a0 1.1312e-10 m s^-2 are never pooled. Changes no gate word by itself; the words
below are graded under Carl's decision 2026-12-08d (cb013b794d), which asked for this re-grade. Adopts nothing beyond it.

## 1. The completion graded: form B-T

Form B as adopted (CLOSURE_SHEET section 1) with the L* = 25 pc screen replaced by S = 1/(1 + (T/T*)^n), n = 0.7,
T* = 10^(-25.375) = 4.2170e-26 s^-2 (TSS1's grid point, written 4.22e-26 in the decision), one value on both footings.
T is TSS1's key: T = 2GM/r^3 + T_host (T_host 9.078628914060305e-30 s^-2) for a point mass; for an extended body
T = sqrt(2/3 H:H) + T_host with H the Newtonian tidal tensor (equal to 2GM/r^3 outside a point mass).
The static carrier is generalised QUMOND, E = |g|^2 + S(T) W_Q(g_N), W_Q(g) = a0^2 Int_0^{g/a0} 2y(nu(y) - 1) dy.

**The carrier's own key-variation term.** Varying E with respect to the Newtonian potential gives, besides TSS1's
template (S times QUMOND's source vector), the double-divergence term of TWA1 (d3, A1):
  lap Phi_x = div[S (nu - 1) grad Phi_N] - (1/2) d_i d_j [S'(T) W_Q (dT/dH_ij)],  dT/dH_ij = (2/3) H_ij / sqrt(2/3 H:H).
TSS1's template omits the second term. For this lane it is part of form B-T (the decision names this carrier), so the
graded word of every row the static carrier touches is read with it ("carrier"); the template alone is printed beside.
- Quadrupole at the Sun (G1): T_zz = d_z^2 Phi_x at the Sun, template part (1/4pi) Int S (nu - 1) grad Phi_N . grad k,
  k = (3cos^2 th - 1)/r^3, and S' part TWA1 A1's integral at n 0.7; both in the one convention T_zz = d_z^2 Phi_x, signs
  kept. Q2 = 1.5 |T_zz,template + T_zz,S'|.
- Radial (l = 0) field around a mass (G2 pairs, G3 planets): the angle-averaged extra inward acceleration gains
  dC/dr + 3C/r, C = S'(T) <W_Q(|g|)>/3 (angle average at fixed r, g = the mass's pull plus the external Newtonian field).
  TSS1's bins and pooled gamma read gamma_avg (the l = 0 field only), so this is exact for what they read:
  gamma_carrier = 1 + S (gamma_PQ - 1) + (dC/dr + 3C/r)/g_N.
- Derivation check: the sign and normalisation of the S' part must reproduce TWA1 A1's stored n = 1 term at canonical
  4.22e-26 (0.781 x Park) to 1 %, and the l = 0 formula must match a finite-difference Gauss-law integral of the same
  source to 1e-3 on a test profile.

## 2. Inventory (rows whose grade used L* or the old screen)

From the deciding lanes' files (grep L* / Lstar / screen in the files of each row's origin commit) and the sheet:
- **Touched, graded here:** G1 (AX1 at L* 24 pc), G2 (CQ2 / C6, L*), G3 (V3W, screened), G6 (D10's L* floor; PAL1),
  G10a (SPARC's grader; RTG10 with the 25 pc screen negligible, re-read with SGS1's grader), G16 (field at the disc).
- **Need an action for the screen: NOT GRADED FOR THIS COMPLETION:** G0a, G4, G5, G8, G9 (AX1 / V3W / H2N3 / H2N5 are
  graded on form B's action; no action exists for the tidal screen; TWA1: all five candidates G8c UNBOUNDED, C5 ghost).
- **Untouched, carried with a stated reason:** G0b (rule 6's charge from the clock flow: no screen in it); G7 (no
  particle); G10b, G10c, G10d, G11a-c, G12, G13a-d, G14 (fields at kpc-Mpc or cosmological: T <= ~1e-28 s^-2, so
  1 - S <= (T/T*)^0.7 <= 1.5 % and the S' term is of the same order; each deciding margin is printed against that
  bound in RESULT, and a row whose margin is smaller than the bound reads NOT GRADED FOR THIS COMPLETION instead of its
  word); G15 (a registered label on the data alone; the label rows do not read the completion's prediction).
- Parent rule as the sheet: a parent FAILS if any sub-row FAILS; else NOT GRADED FOR THIS COMPLETION if any sub-row is;
  else NOT DECIDED if any; else PASSES.

## 3. Row lines and words (each row's own line and word scale)

Words: PASSES / FAILS / CANNOT BE DECIDED WITH DATA IN HAND / NOT DECIDED (by decision) / NOT GRADED FOR THIS
COMPLETION; NOT EVALUABLE if a row's control (section 4) fails.

- **G1 Cassini.** The sheet's line: Q2 <= 5.2e-27 s^-2 (Park). Graded on the carrier's signed total at the setting.
  Hees (9.0e-27) printed beside. Word per footing.
- **G2 wide binaries.** All of: DR4's seven bins at p >= 0.05 (chi2 <= 14.067, 7 dof, ARA6's bins as TSS1), and the
  pooled gamma in Arm A's band on TWR1's 4 populations AND the 16 populations (canonical [1.1614, 1.1814], alt
  [1.1917, 1.2267]). Graded on the carrier (template + l = 0 S' term per pair, pair mass Mt at r_3D, external field
  GPRI 1.9e-10 inverted by the law, as TSS1's SPQ). Template printed beside.
- **G3 PPN and planets.** (a) Planets: TWR1's PLAN lines (Earth 8.6e-15, Mars 1.40e-15, Saturn 6.9e-15 m s^-2), the
  carrier's |gamma_avg - 1| g_N at each orbit <= line. (b) PPN, Newtonian-limit reading only: |extra potential /
  Newtonian potential| at Mercury and 1 AU <= 2.3e-5 (gamma) and 8e-5 (beta). G3 PASSES iff (a) and (b). Beside: the
  metric gamma and beta proper need an action (none built); (b) is a necessary condition, not a metric grade.
- **G6 outer globular clusters.** The G6 line is D10 / PAL1's: the completion's static prediction for Pal 4 (PAL1's
  primary, R-S setup, both footings) must not read NEWTON PREFERRED, i.e. Delta chi2 vs Newton < +3.84 on PAL1's scale
  (FORM B CONSISTENT / NEWTON PREFERRED / FORM B PREFERRED / NEITHER, PAL1 criteria section 5). Pal 14 keeps PAL1's NOT
  EVALUABLE (TIDES) (independent of the screen); NGC 2419 is the control and enters no word.
  Method: inside Pal 4 the key is far below T* (by hand T <= ~1e-28, so S >= ~0.98), so form B-T there is PAL1's
  "L* = 0 (AQUAL), bare law with the external field" column (Delta +15.09 / +17.08, sigma 2.131 / 2.222 km/s at
  Ups 1.6). The lane computes, on a Plummer Pal 4 (M up to 2 x 29,800 Msun, r_h 23 pc, generous: more mass screens
  more), the largest fractional reduction delta of the extra field from (1 - S) and the S' term, takes
  Delta_BT >= Delta_AQUAL - 3 x s_chord x dsigma, s_chord the slope of Delta between PAL1's L* 20 and L* 0 rows and
  dsigma = sigma_AQUAL x delta / 2, and reads the word from that bound. P4R1's justified corner (NOT ROBUST: Delta
  -0.92 / -0.62 there) is printed beside as FRAGILE; it does not set the word (as for form B, whose G6 read D10's central
  floor).
- **G10a SPARC.** SGS1's grader (PD1 P2, rms line 0.0660 dex, T_A, Upsilon held, no refit) at (0.7, 4.2170e-26) on both
  footings; T_P, T_x3, T_x10 printed beside; a by-hand bound on the S' term (max n u/(1+u) over SPARC points, u =
  (T/T*)^n) printed beside; if that bound times 3 exceeds the margin (0.0660 - rms)/rms the row reads NOT GRADED.
- **G16 MW vertical field.** Carl's decision 12-07n set NOT DECIDED for the row's data and field reading. The lane
  bounds the change of the extra field at the disc rows (R 4-12 kpc, |z| <= 1.5 kpc; T <= 3e-29 s^-2 generous):
  if the bound is <= 5 % of the extra field, the deciding numbers move <= 5 % and the row carries NOT DECIDED (by
  Carl's decision 12-07n), exact-field FAILS beside; else NOT GRADED FOR THIS COMPLETION pending Carl.
- **G0a, G4, G5, G8, G9:** NOT GRADED FOR THIS COMPLETION. **G0 parent:** FAILS (G0b FAILS, untouched).
- GQS1's cold-sheet instability (647990e3f1; A1 b1f23d1bd3: unstable at sigma_NT 0.1-0.2 km/s, stable from 0.5) is
  printed beside every row the static carrier touches (G1, G2, G3, G6, G10a, G16).

## 4. Controls

- **C-TSS1 (reproduction):** TSS1's own code (exec'd from its file, grid cut to this one point, outputs renamed into
  this lane) reproduces TSS1 add1's stored numbers here: bins chi2 8.19 / 9.12 (to 1e-6 of the stored float), Q2/Hees,
  Q2/Park, worst planet, gamma4 1.1625 / 1.2181, gamma16 1.1628 / 1.1983 (to 1e-9 of the stored floats). Fail ->
  every carrier row NOT EVALUABLE. TSS1's own K checks (K1 Cassini, KL, KH, K0-K2 bins, K0-K2 g2, KR) must pass.
- **C-A (template quadrupole):** the lane's direct template integral reproduces TSS1's stored |Q2| at the setting to
  2 % on each footing (otherwise its sign is not trusted and G1 reads NOT EVALUABLE); range check (r_s/300-300 r_s vs
  1/1000-1000) to 1e-3.
- **C-S' (TWA1):** section 1's derivation check (0.781 x Park to 1 %; l = 0 Gauss check 1e-3).
- **Planted Newton read:** with S = 0 and the S' term off, the bins give chi2 27.67 and the pooled gamma 0.9925 /
  1.013125 (TWR1's all-screened rows), to TSS1's lines; with S' off the carrier code equals the template exactly.
- **MUTATE:** the S' term's sign flipped; G1's total and G2's carrier numbers must move by more than their tolerances
  (if they do not, the lane cannot see the sign and says so). Output to separate files.
- **Lean:** `RGT1.lean` re-derives every graded word and the tally from integer-rounded numbers by `decide` (exit 0);
  `RGT1_MUTATE.lean` claims a wrong word and must exit != 0.
- Jobs: one thread, nice 15, preemptible (TSS1's SIGTERM checkpoints).

## 5. By-hand expectation (written before any number)

- G1: template 0.657 / 0.745 x Park; S' term at n 0.7 about 0.8 x Park (TWA1: 0.78 at n 1, 0.81 at n 1/2). Total
  about 1.45 x Park if aligned (FAILS Park, about 0.84 x Hees) or about 0.15 x Park if opposed (PASSES). Guess: the two
  parts are opposed (S' < 0 weights the shell the other way), G1 PASSES, but low confidence.
- G2: the S' l = 0 term near the screen edge (12 kAU) is a few tens of % of the template's extra field; canonical
  gamma4 sits 0.0011 above the band's floor, so any net reduction fails the band. Guess: G2 FAILS on canonical under the
  carrier, alt uncertain; template PASSES both.
- G3: PASSES (S' term at 1 AU ~1e-31 m s^-2; extra potential ~1e-13 of Newton).
- G6: FAILS on both footings (Pal 4 NEWTON PREFERRED, Delta about +15 / +17), FRAGILE (P4R1's corner).
- G10a: PASSES (SGS1: SPARC does not bind; rms about 0.056 vs 0.066).
- G16: NOT DECIDED (by Carl's decision 12-07n), field change <= 1 %.
- Tally guess (each footing): PASSES G1, G3, G7, G12, G14 (+G2 if it holds) / FAILS G0, G2?, G6, G10, G11, G13 / NOT
  DECIDED G15, G16 / NOT GRADED FOR THIS COMPLETION G4, G5, G8, G9.

kappa = 1/2 and 5.41 FITTED; n and T* FITTED. Changes no gate word by itself. Adopts nothing.
