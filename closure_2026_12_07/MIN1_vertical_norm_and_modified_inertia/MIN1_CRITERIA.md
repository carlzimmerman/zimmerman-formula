# MIN1: the vertical-field norm (BM95) as the cause of the exact-field SPARC deficit, and modified inertia's circular-orbit law (criteria, frozen before any number)

Owner, 2026-12-07 UTC: "Yes, open it", on the outside model's (Neon's) two claims:
1. About 95 % of the in-plane gap between the exact AQUAL / QUMOND field and the algebraic law is not the curl term but
   the Newtonian vertical field at the plane, g_Nz(R, 0+) ~ 2 pi G Sigma(R), entering |g_N| inside nu. Brada & Milgrom
   1995 (BM95): for a Kuzmin disc both field theories give exactly g_BM = nu(sqrt(g_NR^2 + g_Nz(0+)^2) / a0) g_NR.
2. Modified inertia (MI; Milgrom 1994, Ann. Phys. 229, 384): for circular orbits in a stationary axisymmetric potential
   any MI theory gives exactly V^2/R = nu(g_NR/a0) g_NR (the algebraic law on the in-plane Newtonian field), so it
   escapes that penalty and lands on the algebraic law, which passes SPARC's G10b tilt.

kappa = 1/2 FITTED; not theory closed. Footings (canonical a0 9.3603e-11, alt 1.1312e-10) never pooled. Adopts nothing:
words change only by a dated owner decision.

Not blind. Known before this file: QX8's T (exact / algebraic, at U 0.50: median -0.0115 canonical, SB-class minima),
QX11's tilts (algebraic +0.020 / -0.020; exact +0.170 / +0.090, bootstrap sd 0.127 / 0.097), QX11's algebraic S
(0.0541 @ U 0.52 canonical; 0.0537 @ U 0.44 alt), QMD1 (+0.180), THK1 (+0.220), and QX8's KA3 (Kuzmin vs BM95 max
rel 0.0047). No T_BM has been computed on SPARC.

Scope change from the lane brief, recorded here: part (B) is a CONTROL, not a graded row (the session that opened the
lane narrowed it on the outside model's advice: MI's circular-orbit grade on SPARC is the algebraic-law grade
relabelled). Its numbers are reproduced, not quoted, and printed beside part (A); no new gate word comes from (B).

## Part A: the vertical-norm decomposition on QX8's machinery
Read-only: `closure_2026_11_06/QX8_sparc_exact_field/qx8.py` (loader, components, grid, solver, parts) and
`closure_2026_11_06/QX4_udg/aqual.py`. Grader: SPD1's `grade_set` (imported read-only as QMD1 / THK1 do).

For every SPARC galaxy (175), at QX8's grid (160x48), thickness (stars exp(-|z|/z_d)/(2 z_d), z_d = 0.196 R_d^0.633;
gas sech^2 annuli, z_g = 0.15 kpc), components and NNLS gas weights, at QX8's five nodes U = 0.30, 0.42, 0.60, 0.85, 1.20:

    g_NR(R, U)   = (v2_gas + U v2_disk + 1.4 U v2_bul) / R   (QX8's own deposited in-plane Newtonian field, the
                                                              denominator of QX8's T)
    T_BM(R, U)   = log10( nu( sqrt(g_NR^2 + g_Nz^2) / a0 ) / nu( g_NR / a0 ) )
    (T_BM = 0 wherever g_NR <= 0 or QX8's node T is exactly 0, as QX8 sets T there.)

Since g_BM = nu(|g_N|/a0) g_NR and g_alg = nu(g_NR/a0) g_NR, T_BM = log10(g_BM / g_alg) <= 0, and it sits exactly where
QX8's T = log10(g_exact / g_alg) lives.

How g_Nz(0+) is defined for a finite-thickness disc (frozen; both are rows):
- **Row S (main, Neon's and BM95's thin-sheet quantity):** g_Nz = 2 pi G (Sigma_gas(R) + U Sigma_disk(R)), the disc
  surface densities of QX8's own deposited components: Sigma_disk = QX8's Sig(R) (SBd x 1e6 Msun/kpc^2 at U = 1, with
  its exponential extension); Sigma_gas(R) = sum_k w_k [a_k <= R < b_k] / (pi (b_k^2 - a_k^2)), the NNLS annulus weights
  w_k (recovered from QX8's own M_gas by least squares on QX8's annulus basis; control KQ4). The bulge is excluded (no
  surface sheet; its field is zero at z = 0).
- **Row Z (finite height):** g_Nz = |dPhi_N/dz| at height z = z_d (QX8's stellar scale height for that galaxy), from the
  Newtonian potential that QX8's solver gives for the same total deposited mass (gas + U disc + 1.4 U bulge), gradients
  bilinearly interpolated on the (ln r, theta) cell centres.

Graded quantities, per row, per footing:
1. **Share.** s = median of T_BM / T over points with T < -0.01, at U = 0.50 (interpolated in ln U from the nodes,
   exactly as QX8's T statistics), OK mask as QX8's at U = 0.50. Reported overall and by QX8's surface-brightness classes
   SBdisk(R_1) [0, 50), [50, 200), [200, 1000), [1000, inf) L/pc^2. Also printed: the median remainder T - T_BM.
   Words on the overall s: VERTICAL NORM EXPLAINS MOST if 0.80 <= s <= 1.25; EXPLAINS PART if 0.30 <= s < 0.80;
   EXPLAINS LITTLE if s < 0.30; OVERSHOOTS if s > 1.25. Neon's "about 95 %" is CONSISTENT if 0.85 <= s <= 1.05.
2. **Tilt.** The G10b grade on g_BM: SPD1's grade_set with T_BM in place of T (catalogue algebraic law + T_BM, U refit,
   good = Q <= 2 and Inc >= 30, t = median U(Vflat < 100) - median U(Vflat > 150), bootstrap 4000, seed 20261106).
   Words: g_BM REPRODUCES THE EXACT TILT if |t_BM - t_exact| <= 0.030 (one fifth of the canonical exact-minus-algebraic
   gap 0.150; well inside the bootstrap sd ~0.10-0.13, stated so the word is not over-read), else DOES NOT REPRODUCE.
   Also printed: G10b on g_BM (|t| <= 0.15) and G10a on g_BM (rms <= 0.0660 and median U in [0.50, 0.80]).

## Part B: modified inertia (a control and a written cost list, no graded word)
- Theorem stated with its source and conditions: Milgrom 1994 (Ann. Phys. 229, 384), for any MI theory in which the
  equation of motion is a Galilei-invariant, time-nonlocal functional of the whole trajectory: on a circular orbit of a
  stationary, axisymmetric potential, mu(V^2/(R a0)) V^2/R = g_NR(R) exactly, i.e. V^2/R = nu(g_NR/a0) g_NR.
  Conditions: isolated system, stationary axisymmetric potential, exactly circular orbit (in-plane g_N radial only).
- KB1 (the MI circular-orbit grade = the algebraic law): grade_set with T = 0 reproduces QX11's algebraic tilt and S
  (|d| <= 1e-9) on both footings. Printed beside part A as "MI (circular orbits) = algebraic law", with its G10a and G10b
  readings stated as QX11's numbers reproduced, not as new words.
- KB2 (information): which g_NR is graded. The graded one is SPARC's catalogue V_bar (V_gas, V_disk, V_bul: SPARC's own
  in-plane Newtonian curves). Printed: the median and 90th percentile of |log10(g_NR,dep / g_NR,cat)| at U = 0.50, and
  the grade with T_dep = log10(nu(g_dep/a0) g_dep / (nu(g_cat/a0) g_cat)) at the nodes (MI on QX8's deposited field).
- Costs of MI, written, not graded unless a number is already in the record: non-circular orbits; vertical dynamics;
  wide binaries and the external field; the record's relativistic specification (RTS1; form B is a field theory);
  nonlocality in time; lensing. Before claiming that a record row uses a field-theory feature MI would lose, the record
  is grepped (STANDING.md, GTL1 LEDGER, RTS1, RETRACTIONS.md) and the line is cited.

## Controls (before any word)
- KM1 BM95 Kuzmin: QX8's solver on QX8's KA3 Kuzmin set-up (M 1e9, a 2 kpc, Gaussian h 0.02 a, grid 160x48, canonical)
  reproduces g_BM at R = 1, 2, 4, 8, 16 kpc within max rel 0.02 in V (QX8's line), AND the radial-only algebraic law misses
  by more than 0.02 somewhere (else the control cannot tell them apart). Also: row S's code path on the Kuzmin Sigma gives
  2 pi G Sigma = g_z(0+) analytic within 1e-10 rel.
- KM2 (information) Miyamoto-Nagai b/a = 0.05 (a 2 kpc): exact solver vs algebraic, vs g_BM with row S (Sigma by
  numerical z-integration) and with row Z (g_z at z = b), max rel each.
- KQ1: the rebuilt components reproduce QX8's parts: exact_T at QX8's grid on galaxies 0, 60, 120, both footings, max
  |dT| <= 1e-6.
- KQ2: grade_set on QX8's parts reproduces QX11's exact tilt and S (|d| <= 1e-9), both footings.
- KQ3 = KB1.
- KQ4: gas weight recovery max |M_gas - sum_k w_k M_k| / max M_gas <= 1e-8 on every galaxy; disc Sig deposit equals QX8's
  M_disk within 1e-12 rel on every galaxy.
- KL: grid ladder 240x72 vs 160x48 on QX8's 12-galaxy subset (every 15th), canonical: max |dT_BM| <= 0.005 for each row.
A failed control -> GRADER FAILED for the words it guards (KM1, KQ1, KQ4, KL guard part A; KQ2 guards the tilt word;
KB1 guards part B's reproduced numbers).

## Mutation (min1_MUTATE.*)
g_obs x 1.5 at 0 < Vflat < 100: the g_BM row S grade must FAIL G10b on both footings (the tilt word has power), and a
planted T_BM := 0.5 T must read share 0.50 +- 0.01 (the share statistic reads what it is given).

## By-hand expectations
In the gas-rich slow discs 2 pi G Sigma is comparable with g_NR inside a few scale lengths, so row S should carry a large
part of the deficit; a finite-thickness disc softens the vertical field at the plane, so the thin-sheet row should
overshoot. Guess: row S share 1.0-1.5 (OVERSHOOTS or MOST), row Z 0.5-0.9 (PART or MOST); row S tilt +0.15 to +0.25,
roughly reproducing +0.170 canonical. Low confidence. MI = algebraic: +0.020 / -0.020 (known); alt algebraic U 0.44 sits
below G10a's U window, so MI's G10a reads FAILS on alt (known from QX11, restated not graded).

## Lean
`decide` on printed numbers (share, tilts, KM1, KL) against their lines; a MUTATE file that must fail.

## Not covered
QUMOND not re-run (QMD1 tracks AQUAL); thicker discs (THK1) not re-run with T_BM; no MI theory is built, solved or graded
beyond circular orbits; lensing and wide-binary MI costs are cited from the record, not recomputed.

## RESULT (appended after the run; the text above is unchanged)
Controls KM1 (Kuzmin: exact vs g_BM 0.0047, radial-only 0.1456), KQ1 (0), KQ2, KB1, KQ4 (2.3e-14 / 0) pass, and the
mutation bites (+0.65 to +0.70; planted share 0.5000). KL fails for row S (0.2131) and passes for row Z (0.0031).
FROZEN WORDS: part A GRADER FAILED. Via D1 (POST RESULT, DEPARTURES.md), row Z is trusted. It reads VERTICAL NORM
EXPLAINS MOST (share 0.847 canonical / 0.843 alt; Neon's ~95 % NOT CONSISTENT by a hair). g_BM DOES NOT REPRODUCE the
exact tilt on canonical (+0.270 vs +0.170) and REPRODUCES AT THE LINE on alt (+0.120 vs +0.090, a tie on the 0.01 grid;
float word DOES NOT). Row S (not trusted): share 1.37, tilt +0.340 / +0.240.
MI circular orbits = algebraic law, reproduced: +0.020 / -0.020 (G10b passes both); G10a alt U 0.44 FAILS (restated).
MI's costs are cited from the record (lensing 21 sigma; G5, G11c, the screening rows, G8). See README.md.
Lean exit 0 / MUTATE exit 1. Adopts nothing.
