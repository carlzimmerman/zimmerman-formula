# ESM1: Neon's elliptic smoothing fixes the tilt and breaks the inner curves of bright discs

Kappa = 1/2 and 5.41 FITTED; not theory closed. Footings never pooled. A test lane on an outside model's proposal;
adopts nothing. Criteria `ESM1_CRITERIA.md` (local 510dd39f32, origin e7fc77c6e9, committed alone first) with the
record check `RECORD_CHECK.md`; departure D1 (`DEPARTURES.md`, local e8c64595a2, origin e506c5aefa, PRE-RESULT,
committed alone before any SPARC solve).

## Plainly
Neon proposed smoothing the Newtonian acceleration over a length l before it enters nu,
a_bar = (1 - l^2 lap)^-1 g_N, with lap Phi = div[nu(|a_bar|/a0) grad Phi_N] (QUMOND, only nu's argument changed).
The point was to cancel the vertical g_Nz near the midplane, which MIN1 traced most of the thin-disc deficit to.

- **The mechanism works as claimed for the tilt.** Canonical G10b goes from +0.180 (l = 0, QMD1) to +0.140, +0.070,
  -0.040, -0.090, -0.200 at l = 0.2, 0.4, 0.7, 1.0, 1.5 kpc. At l = 0.2-1.0 it passes the 0.15 line.
- **Neon's own kill test kills it at every l.** In the inner parts (R < 1.5 l) of the brightest third of SPARC discs
  the smoothed field predicts faster curves than l = 0 by K = +0.045 to +0.101 dex in V (11-26 %), against a frozen
  line of +0.020. Already at l = 0.2 kpc, where the tilt has barely moved, K is +0.045 (canonical) / +0.046 (alt),
  more than twice the line. The data side agrees: at those points the l = 0 field already runs +0.050 dex above the
  observed curve, and smoothing makes it +0.095.
- **G10a goes too at long l.** Smoothing adds boost, so the fitted stellar mass falls: U 0.58 -> 0.40 canonical,
  0.52 -> 0.36 alt; G10a fails from l = 1.0 canonical and from l = 0.4 alt.
- **The window closes from both ends.** No l is clean (G10b + G10a + surviving the kill row) on either footing.

## Frozen words, per l and footing

| l (kpc) | footing | kill row K (line +0.020) | G10b tilt | G10a rms @ U | ladder (0.005) | word |
|---|---|---|---|---|---|---|
| 0 (= QMD1) | canonical | - | +0.180 FAILS | 0.0562 @ 0.58 passes | 0.0038 | control |
| 0.2 | canonical | **+0.0445** (23 pts, 13 gal) | +0.140 passes | 0.0563 @ 0.57 passes | 0.0046 | **KILLED AT THE INNER CURVES / G10b PASSES, NOT RESOLVED / G10a PASSES (via D1)** |
| 0.4 | canonical | +0.0603 | +0.070 | 0.0569 @ 0.55 | **0.0051** | GRADER FAILED (ladder) |
| 0.7 | canonical | +0.0763 | -0.040 | 0.0588 @ 0.51 | 0.0058 | GRADER FAILED (ladder) |
| 1.0 | canonical | +0.0895 | -0.090 | 0.0617 @ 0.46 | 0.0060 | GRADER FAILED (ladder) |
| 1.5 | canonical | +0.1007 | -0.200 | 0.0676 @ 0.40 | 0.0059 | GRADER FAILED (ladder) |
| 0 (= QMD1) | alt | - | +0.090 passes | 0.0560 @ 0.52 passes | 0.0039 | control |
| 0.2 | alt | **+0.0461** (23 pts, 13 gal) | +0.060 passes | 0.0562 @ 0.51 passes | 0.0047 | **KILLED AT THE INNER CURVES / G10b PASSES, NOT RESOLVED / G10a PASSES (via D1)** |
| 0.4 | alt | +0.0632 | -0.010 | 0.0569 @ 0.48 | 0.0051 | GRADER FAILED (ladder) |
| 0.7 | alt | +0.0796 | -0.080 | 0.0592 @ 0.44 | 0.0058 | GRADER FAILED (ladder) |
| 1.0 | alt | +0.0936 | -0.170 | 0.0624 @ 0.40 | 0.0060 | GRADER FAILED (ladder) |
| 1.5 | alt | +0.1053 | -0.150 | 0.0689 @ 0.36 | 0.0060 | GRADER FAILED (ladder) |

Summary words (frozen rule): **canonical ESM KILLED; alt ESM BREAKS ALT.** Both rest on the l = 0.2 row, the only
one with a word; at l >= 0.4 the ladder control (KE5) misses its 0.005 dex line by 0.0001-0.0010, so those rows
carry no word, as frozen.

**Read beside the frozen words (not a word):** the ladder miss is at most 0.0060 dex in T, which is 0.0030 dex in V.
The kill row at l >= 0.4 is at least +0.060, three times the line, so no grid error of that size can move it under
+0.020; and K rises monotonically with l. The rows without a word point the same way as the one with a word.

Information:
- Galaxy-equal K: +0.039 to +0.102; the worst galaxy +0.061 (l 0.2) to +0.191 (l 1.5).
- Bulge galaxies at the same radii move less (+0.008 to +0.040): the over-prediction is in bright discs, not bulges.
- Form P (KT14 / f29: the phantom sourced by the smoothed field) does the opposite: no kill (K -0.004 to -0.018) but
  the tilt gets worse (+0.18 -> +0.53 canonical, +0.09 -> +0.43 alt). Neither form gets both.
- Sheet check of the mechanism (Kuzmin disc, R 2 kpc, z = h 0.04 kpc): |a_bar_z| / |g_Nz| = 0.22, 0.10, 0.05, 0.03,
  0.016 for l = 0.2 ... 1.5, close to the vertical-sheet 1 - exp(-z/l). The cancellation is real and complete by
  l ~ 0.4.

## Why it fails (my reading)
The same operator that cancels g_Nz near the plane also cores g_R inside R ~ l. The two are tied by isotropy: a
length long enough to beat z_d (0.1-0.4 kpc) cores the inner 0.3-2 kpc of the curve, where bright discs have most of
their measured points. Over-prediction there is not small because nu's argument drops by a large factor where g_R
itself goes to zero at the centre. A z-only smoothing would avoid the core but is not an isotropic elliptic operator
(it needs a preferred direction, the disc normal), which is a different proposal.

My by-hand guess (K +0.005 at l 0.2-0.4, killed only at l >= 1.0; a clean window at l 0.4-0.7) was **wrong** on the
kill row: it is 9 times larger at l = 0.2 than I guessed. The tilt part of the guess (falls toward the algebraic
+0.020 by l 0.4-0.7) was right.

## Solar System and wide binaries (argued, not graded)
With l >= 0.2 kpc a star's own field is smoothed away: for a point mass the Helmholtz-smoothed field inside l is
about G M / (2 l^2), 1.7e-18 m/s^2 for the Sun at l = 0.2 kpc. So around any star nu's argument is the Galaxy's
smoothed field, nearly uniform over the Solar System and over a wide binary; f30's Helmholtz floor (0.8 pc) and form
B's L* = 25 pc are both far below l. Two consequences, stated, not computed:
- Without a screen, every local system (the Sun's planets, a wide binary, a laboratory) feels its own gravity
  multiplied by the same nu(|a_bar_Gal|/a0) (about 1.4 at the Sun). A uniform factor is indistinguishable locally from
  a different G, so the Solar System sees no anomalous quadrupole (as KT16 found for a universal 2 kpc filter), but
  the G measured on Earth would be nu_Sun G_bare, and every galaxy prediction made with laboratory G would be off by
  that factor. That would have to be reconciled before any galaxy number here could be read as physics.
- With form B's screen (Newton inside L*), the Solar System and wide binaries (all below 25 pc) are screened before
  the smoothing matters; nothing changes there.
Moot for this lane: the field fails SPARC first.

## Lensing
Phi = Psi is taken by construction (no relativistic completion, as QMD1); the smoothing changes Phi and the same Phi
would lens. Nothing about lensing is tested.

## Controls (esm1_checks.out, esm1.out, esm1_MUTATE.out)
KE1 l = 0 reproduces QMD1's parts, max |dT| 5.9e-9 / 4.0e-9. KE2 via D1: 240x72 6.36e-4, smoother's added error on
160x48 1.75e-3 (as frozen on 160x48: 2.27e-3, FAILS, the estimator's floor). KE3 Kuzmin 0.0053. KE4 far field
4.4e-4. KE5 ladder: passes at l = 0 and 0.2 (0.0038-0.0047), fails at l >= 0.4 (0.0051-0.0060). KE6 grader
reproduces QMD1 exactly. MUTATE: M1 (nu's argument / 4 at l 0.7) K +0.20 KILLED, bites; M2 (g_obs x1.5 at
Vflat < 100) t +0.67 / +0.61, bites; exit 1. Lean: ESM1.lean exit 0; ESM1_MUTATE.lean exit 1.

## Not covered
One kernel (Helmholtz), one primary form; catalogue distances; G10c / G10d not re-run; no z-only or anisotropic
smoothing; the local-G issue above is argued, not computed. About 5 minutes on 2 workers (another heavy lane was
running).

Files: esm1.py, esm1_checks.out/.json, esm1.out/.json, esm1_MUTATE.out/.json, esm1_ke2_diag.py/.out/.json,
run_solve.txt, parts/ (175 galaxies, both footings, all l, forms N and P, the mutation and the 12-galaxy ladder),
Lean files.
