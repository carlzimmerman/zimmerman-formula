# SPD1: G10a / G10b on SPARC with distances that do not lean on H0 (criteria, frozen before any number)

Owner, 2026-12-07 UTC: "yes open the SPARC primary distances lane", after the LCDM-assumption audit (rows 1 and 2:
a0 is Planck-footed while 97 of 175 SPARC distances are Hubble-flow at H0 = 73; RETRACTIONS.md:448-451). Kappa = 1/2
FITTED; not theory closed. Footings never pooled. Adopts nothing: G10a / G10b keep their GTL1 words unless the owner
adopts a change by a dated decision.

Not blind: I know the full-sample readings (QX8 S 0.0560 @ U 0.58 / 0.0558 @ 0.52; QX11 exact tilt +0.170 canonical
FAIL, +0.090 alt PASS; law tilt +0.020 / -0.020). I have counted the distance-method flags by speed bin before writing
this (fD 1: 28 slow / 31 fast; fD 2 TRGB: 22 / 6; fD 3 Cepheid: 0 / 3; fD 4 UMa: 4 / 12; fD 5 SN: 0 / 2; before the
Q <= 2, Inc >= 30 cut). No grade on any subset or rescale has been computed.

## Grader (unchanged, imported read-only)
QX8's loader, fitter (`fit_one`, `pooled`), U grid 0.30-1.20 and solved parts; QX11's tilt statistic
t = median U(good, 0 < Vflat < 100) - median U(good, Vflat > 150), good = Q <= 2 and Inc >= 30, line |t| <= 0.15,
bootstrap 4000 (seed 20261106). G10a: pooled exact-field rms <= 0.0660 (GTL1 line) and median U in [0.50, 0.80].
Exact field = law + QX8's interpolated T. Footings: canonical 9.3603e-11, alt 1.1312e-10.

## H1 RAW: subsets by distance method (no new solve)
- P  = fD in {2, 3, 5} (TRGB, Cepheid, supernova: no H0 in the distance).
- PU = fD in {2, 3, 4, 5} (adds the Ursa Major cluster distance, a TF / Cepheid-ladder distance, no H0).
- HF = fD = 1 (complement; information).
For each subset and footing: S (rms, median U) and exact tilt t with bootstrap sd and n_lo / n_hi.
Words per subset and footing: TILT PASSES / TILT FAILS (|t| vs 0.15), TILT NOT EVALUABLE if n_lo < 8 or n_hi < 8;
RESOLVED if the bootstrap sd < 0.075 (half the line), else NOT RESOLVED (the word stands but is printed with it).
G10a-on-subset PASSES / FAILS by the same line.
These subset words are information about where the full-sample fail lives; they do not replace G10b's word
(the gate is a full-sample statistic).

## H2 DECISION ROW: Planck-consistent Hubble-flow distances (new exact solves)
The footings take H0 = 67.4 (Planck). SPARC fD = 1 distances assume H0 = 73 (SPARC table note). Put them on the
footing's own H0, as CFG493's rule I5 already does: D -> f D, f = 73 / 67.4, for fD = 1 only; ladder distances
unchanged. Per rescaled galaxy: R x f, Rdisk x f, V_gas, V_disk, V_bul x sqrt(f); V_obs, eV, SB (L/pc^2), Inc
unchanged. New exact solves for the 97 rescaled galaxies on both footings (QX8's solve_task logic, same grid
160x48, same nodes), written to this lane's own parts/ (QX8's parts untouched).
Full-sample G10a and G10b recomputed with the rescaled galaxies. Words per footing:
- G10b ON FOOTING-CONSISTENT DISTANCES PASSES / FAILS (|t| <= 0.15 on all 175, the frozen line, no error on it).
- G10a ON FOOTING-CONSISTENT DISTANCES PASSES / FAILS.
- FLIPS (if the word differs from GTL1's) / HOLDS.
Law-mode (algebraic) tilt and S on the same rescaled sample printed beside, information.

## H3 INFORMATION: a footing-free a0
Exact-field G10a / G10b at a0 = 9.64e-11 (FTG1 RESULT: CFG493 + KDR4 combined, canonical scan, log -10.0159 +- 0.0592)
on the H2 distances (rescaled fD = 1; this a0's own routes put Hubble-flow distances at 67.4). 175 new solves.
Not a gate word: CFG493's P1 route uses 12 SPARC gas-dominated galaxies (partly circular; stated). Printed as
"at the measured a0: t = ..., S = ...".

## Controls (must pass before any word is read)
- K1: subset machinery with subset = all reproduces QX11's exact t (+0.170 / +0.090, |d| <= 1e-9) and QX8's S.
- K2: solve determinism: this lane's solver with f = 1 on three galaxies (indices 0, 60, 120) reproduces QX8's parts
  T to max |dT| <= 1e-6 dex on both footings.
- K3: rescale bookkeeping: for every rescaled galaxy, log10 g_obs shifts by exactly -log10 f and g_bar at fixed U is
  unchanged (|d| <= 1e-12 relative), from the loader output.
- K4: QX8's K5 ladder check (240x72 vs 160x48, max |dT| <= 0.005) on three rescaled galaxies (indices among fD = 1:
  first, middle, last), canonical.
A failed control -> GRADER FAILED, no word from that hypothesis.

## Mutation (separate outputs spd1_MUTATE.*)
g_obs x 1.5 at 0 < Vflat < 100 (QX11's plant) on the H2 sample and on P: the tilt must FAIL on both footings in H2,
and on P wherever P is evaluable. If it does not, the corresponding words are not used.

## By-hand expectations (before any number)
- g_bar at fixed U is distance-free; g_obs = V^2 / R falls by log10 f = 0.0347 dex for rescaled galaxies, so their
  refit U falls. Gas-rich slow discs need a larger U drop for the same shift, so I expect the slow-bin median to fall
  more and t to fall: guess canonical t about +0.12, G10b FLIPS to PASSES. Low confidence.
- P subset: the slow bin is TRGB dwarfs, the low-surface-brightness discs where the exact field moves U most; guess
  t on P above the full-sample value and NOT RESOLVED (n_hi small).

## Lean
`decide` on rational instances of each printed |t| against 3/20, and of the FLIPS / HOLDS word; a MUTATE file that
must fail.

## Not covered (stated)
No new distance catalogue is fetched (CF4 / EDD); Tully-Fisher distances would reuse the rotation speeds (circular)
and are not used. The a0 footing itself stays Planck-built in H1 and H2. Inclinations, the U window and the bulge
1.4 x U are unchanged (audit row 8, not this lane).

## RESULT (appended after the run; the text above is unchanged)
K1-K3 PASS; K4 FAILS (0.0060 vs 0.005), so the frozen H2 word is GRADER FAILED. Mutation bites everywhere.
H1 (catalogue distances, no H0): canonical P +0.160 / PU +0.235 TILT FAILS, NOT RESOLVED; alt P +0.090 / PU +0.140
TILT PASSES, NOT RESOLVED. H2 readings (footing-consistent D): canonical +0.180 FAILS, alt +0.110 PASSES (both HOLD).
D1 (post result, ladder for all 97 rescaled): canonical +0.200 FAILS, alt +0.110 PASSES, GRID-STABLE (canonical |dt|
0.020, at its line). H3 at a0 9.64e-11: +0.170 FAILS (information). By-hand expectation (t falls, G10b flips) WRONG.
See README.md.
