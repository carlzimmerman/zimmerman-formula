# SYN20 frozen criteria: the galaxy law acting once per PEAK of the smoothed matter

2026-12-22. Written and committed alone, before any program of this lane reads a measured number.
Information only. Adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Canonical (a0 = 9.3603e-11) and alt
(1.1312e-10 m/s^2) are graded apart, never pooled.

## Why

Form B's rules read a galaxy as one round object and know no outside pull. No action so far contains that. SYN18's filter and the plain window law
(BLW) drop the Galaxy's own pull at the Sun and fail there. PKW (another session) weights each window by how lump-like its matter is and keeps the
sum over all places. This lane takes the last step: **count objects.** The tool comes from outside physics (scale-space theory of images, Morse
theory, the peak statistics of random fields): blur the matter to every size; one lone body is one peak at every size; two bodies are two peaks
until the blur joins them; a flat layer has none.

## The law

rho_s = matter smoothed by a Gaussian of variance s along each axis. For each s, sum over the maxima p of rho_s:

    U_extra = - Int_{s >= L^2} ds Sum_p F(rho_s(p), s) D_p,   F = G rho^2 s^(3/2) E(u),  u = G rho sqrt(s)/a0,
    D_p = det( -s Hess rho_s / rho_s ) at the peak.

D = 1 for a lone body, 0 where a peak merges with a saddle (so nothing jumps when two bodies join), and third order in the ripples of an almost
even medium. E is solved, not chosen: one point mass must give g^2/(a0 + g) = g_N at every distance. **Chosen by hand:** the first power of D
(the smallest whole power for which small ripples feel no first-order force) and the Gaussian. Power 0 (every peak counts fully) is run beside it
and does not vote. The potential is the full variation: the peak's density, its curvatures, and the shift of the peak.

## Seen before this freeze (no measured number read)

- E exists, is positive, runs from u^(-1/2) to 1/u; one mass gives the law to 1e-5.
- Ideal exponential discs (height 0.15 lengths), log10 of the speed over the round relation, central pull y0 = 0.03 to 10: power 1 between -0.031
  and +0.006 from 0.25 to 10 lengths; power 0 between -0.035 and +0.15.
- From the record: the round relation scores rms 0.0543 / 0.0537 on G10a and beats the action's own field on SHO39's discs. k03 (September)
  found that clouds in the Milky Way do not show the isolated law: slope -0.418 +- 0.034 where its mock with the isolated law gives -0.623 and Newton
  -0.400. That was never held against "no outside pull" (SYN17 did not name it). P9 below does.

## Rows

**P1 One mass.** Extra pull right to 0.2 per cent, g_N/a0 1e-4 to 1e4; E > 0.

**P2 No outside pull.** Two balls (scale r = 1), the body's g_N/a0 0.01 and 1, host 0.1, 1, 10 times stronger there, D = 10, 30, 100: the change
of the body's direction-averaged extra pull with the host's own field taken off. PASS if it falls at least as D^(-1.5) from 10 to 100 and is at most 1
per cent at 100 (SYN18's R2b, now frozen before the numbers). An exactly even pull does nothing, by construction.

**P3 Two bodies.** Force at low pulls within 2 per cent of (2/3) sqrt(G a0) [(M+m)^1.5 - M^1.5 - m^1.5]/D for m/M 1, 0.1, 0.01.

**P4 Rotation curves, G10a.** PD1's grader as in SYN18: rms <= 0.06605 / 0.06583, massive <= 0.04751 / 0.04260, both means within 0.05. UGC02953
with its gas rings repaired (its stored gas is wrong by about 5e7); also printed without it.
**P4b (no vote).** SHO39's likelihood on its clean and full sets against the round relation and the action's own field.

**P5 The Sun.** Pull toward the plane 1.1 kpc up on RKZ2's four rows, 66.4 +- 2.2. PASS if the nearest row is within 3 errors. The number of rows within
3 errors is printed beside the word.

**P6 Star clusters.** Least L (95 per cent, D10's likelihood, prior P1) with this law's round solution; PASS if at most 90 pc. **P7 Dwarfs** at that
L: no class word worse than in SYN17's table. **P8 Planets** at that L: stretch at the Sun at most 5.2e-27 s^-2, Sun to Saturn at most 6.9e-15 m/s^2.

**P9 Clouds in our own disc.** Miville-Deschenes and others 2017, on disk since September (k03). A cloud inside the disc is a peak of its own, so this
law gives it its own extra pull, cut at L. For each cloud the predicted boost B_i of its virial pull is computed from its mass, its radius, the
least L of P6 and the smooth matter around it. Estimator and mocks as in k03: slope of log alpha_vir on log g_int, with mocks that contain a share f of
B_i - 1. f is read off the mocks. Subsets, all fixed now: (a) k03's own; (b) only 90 < l < 270 degrees (no near/far ambiguity, little blending);
(c) k03's with radius above 2 L; (d) b and c together. Error of f: the statistical one, with the half-range of f over a, b, c added in quadrature.
**CLOUDS AGAINST IT** if f = 1 is more than 3 of these errors away and f = 0 is not; **CLOUDS FOR IT** if f = 0 is more than 3 away and f = 1 is not;
else **CANNOT TELL**. Fewer than 100 clouds in a subset: that subset is left out. Pressure raises alpha at low surface density, in the same
direction as the law, so it can hide a failure of f = 0 but not of f = 1.

**P10 Small ripples.** On a random field with ripple size e, the extra energy must go as e^3 (slope 3.0 +- 0.15 over e = 0.01 to 0.1).

**Not in this lane:** collapse of gas at high redshift, health in time, moving bodies, galaxy lensing (with ordinary matter alone it will fail, as the
law alone does), clusters of galaxies, the many small peaks inside a real disc beyond P9.

## Words, each footing by itself

- **CONTAINS THE RULE (AT REST):** P1 to P8 and P10 pass and P9 is not AGAINST.
- **FAILS AT (names):** otherwise. FRAGILE if a pass is within 10 per cent of its line.
- A favourable word does not count until a blind repeat of P1, P2, P4's disc numbers and P5 agrees within 3 per cent.

Controls that must bite: MUTATE = E's deep constant times 2/3 must fail P1 and P3; the law read at one point must fail P2.

Expected before any number: P4 passes 0.85; P5 0.7; P6 0.75; P9 AGAINST 0.35, CANNOT TELL 0.5; CONTAINS THE RULE 0.35.
