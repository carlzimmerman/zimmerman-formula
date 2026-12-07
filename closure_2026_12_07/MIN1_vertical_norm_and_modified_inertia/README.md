# MIN1: the vertical-field norm carries most of the exact-field deficit, but it does not give the exact tilt; modified inertia = the algebraic law on circular orbits, at a cost the record already counts

Kappa = 1/2 FITTED; not theory closed. Footings never pooled. Adopts nothing. Criteria `MIN1_CRITERIA.md` (f02ab9ea88,
origin c3ad7ebe5e, committed alone first); departure D1 (POST RESULT) in `DEPARTURES.md` (8a8da4e2a4, committed alone
before use). Opened on the owner's "Yes, open it" (2026-12-07), testing the outside model's (Neon's) two claims.
Neon's claims: (1) most of the gap between the exact AQUAL field and the algebraic law in SPARC discs is the Newtonian
vertical field at the plane entering |g_N| (Brada & Milgrom 1995, BM95: g_BM = nu(sqrt(g_NR^2 + g_Nz^2)/a0) g_NR);
(2) modified inertia (MI) escapes that term on circular orbits and lands on the algebraic law.

## Plainly
- **Frozen words: part A GRADER FAILED.** The frozen ladder control guards all of part A. It failed for the thin-sheet
  row S (2 pi G Sigma_disc): 0.2131 against 0.005. QX8's gas annuli reproduce V_gas but not the gas surface density
  annulus by annulus, which jumps by factors up to 1e13 between grids.
- **Via D1 (post result: the ladder guards each row; tilt gaps compared on the 0.01 grid).** Row Z (the Newtonian
  vertical field at z = z_d, ladder 0.0031) is trusted:
  - Share of QX8's deficit carried by the vertical norm: median T_BM / T = **0.847 canonical, 0.843 alt**
    (IQR 0.63-1.11). Word: **VERTICAL NORM EXPLAINS MOST.** Neon's "about 95 %" reads **NOT CONSISTENT**, by a hair
    (line 0.85). By surface brightness, from faintest to brightest: 1.15, 0.94, 0.66, 0.70. The faintest discs are over-explained.
  - Tilt: g_BM **DOES NOT REPRODUCE** the exact tilt on canonical: **+0.270 against +0.170**, overshooting by 0.100 against
    a 0.030 line. On alt it **REPRODUCES AT THE LINE**: +0.120 against +0.090, a gap of exactly 0.030. That is a tie on the
    grid, not robust, and the unrounded float word is DOES NOT REPRODUCE. G10b on g_BM FAILS canonical and PASSES alt.
    G10a on g_BM passes both (0.0546 @ 0.58; 0.0536 @ 0.53).
- Row S (information only, not trusted): share 1.37 / 1.37 (OVERSHOOTS), tilt +0.340 / +0.240.
- **Modified inertia (not graded; see below).** Milgrom 1994 (Ann. Phys. 229, 384): in any MI theory, a circular
  orbit in a stationary axisymmetric potential obeys V^2/R = nu(g_NR/a0) g_NR exactly. The conditions are an isolated
  system, a stationary axisymmetric potential and an exactly circular orbit. On SPARC that is the algebraic law on the
  catalogue V_bar, reproduced, not quoted (KB1, exact to 1e-9):
  - tilt **+0.020 canonical / -0.020 alt**, G10b passes both;
  - S 0.0541 @ U 0.52 canonical (G10a passes) and 0.0537 @ U 0.44 alt, which is below G10a's U window, so **G10a reads
    FAILS on alt** (known from QX11, restated).
- My guesses: row S overshoot, right. Row Z share 0.5-0.9, right at the top end. Tilt +0.15 to +0.25 "roughly
  reproducing" +0.170, wrong: the single-height vertical norm makes the canonical tilt worse than the exact field.

## Reading
Neon's mechanism is the main ingredient by magnitude. Wherever the exact field falls below the algebraic law, about 85 %
of the shortfall (median) is what you get by putting the plane's Newtonian vertical field into |g_N|. The remainder, T - T_BM, is
-0.006, so row Z slightly overshoots on average. It is not an exact decomposition: no single height reproduces the exact
field point by point. The Miyamoto-Nagai check (KM2, b/a 0.05) brackets the exact solution between the thin-sheet row
(overshoots by up to 30 % of T) and the z = b row (undershoots by 15-50 %). On SPARC the z_d row's error lands
differentially on the slow, gas-rich galaxies, so its tilt is +0.270, not +0.170. So "the SPARC fail is the vertical
norm" holds in size and direction, but this lane does not reduce the exact tilt to a BM95 formula.

On (2): MI's circular-orbit theorem does give the algebraic law, and the algebraic law passes G10b on both footings. On
SPARC rotation curves alone, then, the G10b fail is a property of the field-theory completion, not of the law. MI also
fails G10a on alt, as the algebraic law does.

## Modified inertia (not graded; withdrawn as a graded row on the owner's instruction, 2026-12-07, recorded in the criteria before any number)
Milgrom 1994's theorem makes MI's circular-orbit prediction in a stationary axisymmetric potential exactly the algebraic
law on g_NR. So MI's SPARC grade is QX11's algebraic grade, reproduced here as control KB1: +0.020 / -0.020.
Its costs, lensing first:
- **Lensing is baryon-only.** Pure MI changes how matter responds, not the field, so light sees only the baryons'
  potential. Record rows that would fail, found by grep:
  - G5 ("light and matter see one potential ... M_lens / M_dyn = 1 to 6.5e-5", GTL1 LEDGER:42): MI gives M_lens = M_bar.
  - G11c ("lensing = dynamics", A = 1.129 +- 0.206 canonical, 1.035 +- 0.187 alt, PASSES; LEDGER:74-75): MI would put A
    at M_bar / M_dyn, far below 1 in the MOND regime.
  - The KiDS-1000 isolated-lens RAR (Brouwer 2021), as the record's own MI lensing solve graded it
    (prep_2026/mi_lensing_final/SOLVE.md:168-172, SYNTHESIS.md:35-37): Delta chi^2 (MI - lensing = dynamics) +722
    canonical / +754 alt on the reliable rail, ~27 sigma formal. At g_bar = 1.3e-13 MI predicts 8.0e-14 against a
    measured 6.0e-12, 1.9 dex short and the wrong slope. These are the lines behind "lensing excludes pure MI at 21σ"
    (RETRACTIONS.md:92) and STANDING.md:399.
  - G11a (KiDS 0.5-3 Mpc profile, already FAILS: +0.142, +6.2 sigma; -0.316, -8.6 sigma; LEDGER:70) would fail far
    harder on baryons alone.
- **No covariant completion consistent with form B is known.** The record's own MI actions (v1-v11 no-goes; "the
  prefactor is the Frenet torsion", RETRACTIONS.md) and its lensing-completion swing end in a "SHARPENED-NO-GO (as
  modified inertia)". The only lensing completion there is completed as modified gravity, with a0 free
  (prep_2026/mi_lensing_completion/SYNTHESIS.md:20). No published relativistic MI construction that recovers MOND
  lensing is known to me. Form B's other field-theory rows would also need replacing: the screening rows G1/G3/G9 and
  G2/G15, and G8 on the action.
- **Non-circular orbits.** The theorem covers exactly circular orbits only. Eccentric orbits, bars, vertical oscillation
  (the RKZ row) and pressure-supported systems (G10c, G13) need time-nonlocal orbit functionals with no general form.

## Controls
- KM1 BM95 Kuzmin, on QX8's solver and set-up: the exact field matches g_BM to 0.0047 (line 0.02), and the radial-only
  algebraic law misses by 0.1456, so the control tells them apart. 2 pi G Sigma = g_z(0+) to 2e-16.
- KM2 Miyamoto-Nagai b/a 0.05 (information), V_exact/V_model - 1 at R 1-16 kpc: algebraic -0.125 to -0.002; row S
  +0.043 to -0.000; row Z -0.020 to -0.001.
- KQ1: rebuilt components + exact_T reproduce QX8's parts exactly (0) on galaxies 0, 60, 120, both footings.
- KQ2: the exact tilt and S of QX11 are reproduced exactly.
- KB1 = KQ3: MI (the algebraic law) reproduces QX11's law tilt and S exactly.
- KQ4: gas weights recovered to 2.3e-14; disc Sigma reproduces QX8's M_disk exactly.
- KL ladder (12 galaxies): row S 0.2131, FAIL; row Z 0.0031, PASS.
- KB2 (information), which g_NR is graded: the catalogue one. QX8's deposited g_NR differs from it by a median of 0.0065 dex
  (90th percentile 0.068). MI on the deposited field gives tilt +0.020 / -0.040. Its rms is dominated by one UGC02953 point,
  where the deposited g_NR nears zero (5.5 dex).
- Mutation (g_obs x 1.5 at Vflat < 100): row S +0.650 / +0.690 and row Z +0.660 / +0.700, so it bites. The planted
  T_BM = 0.5 T reads 0.5000 exactly.
- Lean: MIN1.lean exit 0; MIN1_MUTATE.lean ("row Z reproduces the canonical tilt within 0.030") exit 1.

## Not covered
QUMOND not re-run; THK1's thicker discs not re-run with T_BM; no MI theory is built or solved beyond circular orbits;
lensing and wide-binary costs are cited from the record, not recomputed. A row Z at other heights (z_g, 2 z_d) was not
run; it would be a new lane, not a re-pick here.

Files: min1.py, min1.out/.json, min1_MUTATE.out/.json, run_solve.txt, parts/ (Newtonian pieces per galaxy),
DEPARTURES.md, Lean files and outputs.
