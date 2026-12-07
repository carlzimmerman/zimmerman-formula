# QMD1: SPARC G10a / G10b on QUMOND's exact field (criteria, frozen before any number)

Owner, 2026-12-07 UTC: "Open QUMOND lane", after SPD1 showed the canonical G10b tilt fail belongs to the exact AQUAL
field (the algebraic law passes the tilt in every SPD1 row) and the lead session proposed QUMOND (Milgrom 2010, PRD
82 043523) as an untested field equation with the same spherical limit. Kappa = 1/2 FITTED; not theory closed.
Footings never pooled. Adopts nothing: no gate word or record form changes without the owner's dated decision.

Not blind: I know QX8 (AQUAL S 0.0560 @ U 0.58 / 0.0558 @ 0.52), QX11 (AQUAL tilt +0.170 canonical FAIL, +0.090 alt
PASS; law +0.020 / -0.020) and SPD1. No QUMOND number on any galaxy or test body has been computed.

## The field equation
QUMOND with the standing law's nu (STANDING.md; nu(y) = 1/2 + sqrt(1/4 + 1/y), the exact inverse of AQUAL's
mu(x) = x/(1+x) used by QX8, so both have the same spherical limit):
  lap Phi_N = 4 pi G rho;   lap Phi = div[ nu(|grad Phi_N| / a0) grad Phi_N ].
Discretised on QX8's grid and finite-volume operator (`closure_2026_11_06/QX4_udg/aqual.py`, imported read-only):
the second right-hand side is the same face-flux operator assembled with nu in place of mu on each face, applied to
Phi_N. Same boundary (Phi = 0 at r_max = 300 R_last), same grid 160x48, same disc / bulge / gas components and
U nodes as QX8 (`components`, `exact_T` structure); new parts in this lane's parts/.
T_Q = log10( g_QUMOND / (nu(g_N) g_N) ) at the data radii, interpolated in ln U exactly as QX8.

## Gates (QX8 / QX11 graders, unchanged)
- G10a: pooled exact-field rms <= 0.0660 AND median U in [0.50, 0.80].
- G10b: t = median U(good, Vflat < 100) - median U(good, Vflat > 150), good = Q <= 2 and Inc >= 30; |t| <= 0.15;
  bootstrap 4000, seed 20261106.
Catalogue distances (as GTL1 grades G10a / G10b). Both footings.
Words per footing: G10a ON QUMOND PASSES / FAILS; G10b ON QUMOND PASSES / FAILS; and beside each, AQUAL's word, with
SAME / DIFFERENT. Plus RESOLVED if the bootstrap sd < 0.075, else NOT RESOLVED.
Information: T_Q against T_AQUAL by surface-brightness bin (QX8's bins), median U by Vflat bin (QX11's bins).

## Controls (must pass before any word is read)
- KQ1 Newton limit: nu = 1 reproduces the Newton solve, max relative |dPhi| <= 1e-10.
- KQ2 spherical: Plummer (QX8's KA2 set-up): QUMOND midplane radial g vs nu(g_N) g_N, max rel <= 1e-3.
- KQ3 Kuzmin disc (QX8's KA3 set-up): QUMOND v_c vs sqrt(nu(|g_N|) g_R R), max rel <= 0.02. (For a Kuzmin disc
  nu(|g_N|) g_N is curl-free off the plane, so QUMOND equals the algebraic field, as AQUAL does: Brada & Milgrom 1995.)
- KQ4 grid ladder: 240x72 vs 160x48 on QX8's 12-galaxy subset (indices 0, 15, 30, ...), max |dT_Q| <= 0.005 dex.
- KQ5 grader: with QX8's AQUAL parts this lane's grader reproduces QX8's S and QX11's t exactly (|d| <= 1e-9).
A failed control -> GRADER FAILED for the words it guards (KQ1-KQ3: all; KQ4: all; KQ5: all).

## Mutation (separate outputs qmd1_MUTATE.*)
M1: QUMOND with nu = 1 (Newton) must FAIL G10a on both footings. M2: g_obs x 1.5 at 0 < Vflat < 100 must FAIL G10b
on both footings. If either does not bite, the corresponding words are not used.

## By-hand expectations (before any number)
Both fields deviate from the algebraic law only through the curl of nu g_N in flattened systems; the literature I
recall says QUMOND and AQUAL disc rotation curves agree to a few per cent. Guess: T_Q has AQUAL's sign (negative in
low-surface-brightness discs) and about half its size; canonical tilt about +0.10, G10b ON QUMOND PASSES; G10a passes
both footings. Low confidence.

## Lean
`decide` on rational instances of the printed rms / U / |t| against their lines, plus a MUTATE file that must fail.

## Not covered (stated)
No relativistic completion of QUMOND (its lensing and PPN are not graded here); footing-consistent distances (SPD1's
H2) not re-run; the other G10 sub-rows (G10c HUDs, G10d ellipticals) are spherical or point statistics where QUMOND =
the law, so they carry.

## RESULT (appended after the run; the text above is unchanged)
KQ1-KQ5 PASS (Newton 1.7e-13; Plummer 6.2e-4; Kuzmin 0.0053; ladder 0.0038 / 0.0039; grader exact). Mutations bite.
Canonical: G10a ON QUMOND PASSES (0.0562 @ U 0.58); G10b ON QUMOND FAILS, NOT RESOLVED (+0.180, sd 0.121); both SAME as
AQUAL (+0.170). Alt: G10a PASSES (0.0560 @ 0.52); G10b PASSES, NOT RESOLVED (+0.090, sd 0.088); SAME as AQUAL.
QUMOND's thin-disc deficit is 7-11 % smaller than AQUAL's in every surface-brightness bin. By-hand expectation (half
AQUAL's size, tilt ~+0.10, G10b passes) WRONG. See README.md.
