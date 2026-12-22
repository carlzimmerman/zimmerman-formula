# NWT18 CANDIDATES (committed alone, before any script or number of this lane)

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings (canonical a0 9.3603e-11, alt
1.1312e-10 m/s^2) never pooled. Criteria: `../FROZEN_CRITERIA_NWT18_21.md`, row NWT18. The law: g^2/(a0+g) = g_N; far out g = sqrt(a0 g_N).

## 1. Record check (done first)

| question | already answered? | where |
|---|---|---|
| published theory (Oppenheim and Russo, arXiv:2402.19459): is the extra pull the law's? | YES, no: a constant pull, lensing slope 0 against 0.537 +- 0.026 | `real_research/cq_gravity_2026/README.md` (L313, check A5) |
| can its noise, averaged at second order, make a halo? | YES, no: the noise does not know where the matter is, so the extra density is uniform | same file (L314, S1 to S4) |
| its coefficient for a0 | YES, kappa 1.30 to 1.45 | L313 A1; `STANDING.md` line 353 |
| lensing of noise-made mass | YES, partly | L313 part B |
| noise inside an inertia rule | YES, conditional; the law comes from a postulated mean SIZE; a leftover pull of 0.424 a0 fails the planets | `closure_2026_12_21/NXI1_noise_excess_inertia/RESULT.md` |
| can noise give M^(1/2) in general; laboratory limits against the strength needed | NO | this lane |

So for the published theory the word is ALREADY DONE. The lane goes on only with the last row.

## 2. What is tested

**Class A, noise that does not depend on the matter.** Any response function, any Gaussian (or smoothly spread) additive noise of fixed
strength s > 0. Claim to prove: the averaged response is a smooth, direction-respecting function of g_N, so g goes as g_N^1 or g_N^3, ...
or, if the smooth relation is the inverse one (g_N as a function of g), as g_N^1, g_N^(1/3), ... Never g_N^(1/2). Test: KiDS slope (L248).
Second number: if the law is put in first and noise only blurs it, how much noise does the KiDS slope still allow?

**Class B, noise whose variance follows the matter**, variance proportional to M^p with p a whole number (diffusion analytic in the mass
density), smooth response. Claim: centred noise contributes only through even orders, so the pull goes as whole powers of M. The rms goes
as M^(1/2) at p = 1, but an rms has no direction. Test: mass scaling.

**Rescue (one only), class C.** Drop smoothness: a response of constant size a pointing along the total field, with noise of variance
s^2 = a0 g_N. By hand, before this file: the mean pull is then a C g_N/s with C = (2/3) sqrt(2/pi), equal to sqrt(a0 g_N) at a = a0/C.
So M^(1/2) IS possible, at the price of a and the variance rule both put in by hand. Tests in order: distance from the law on
SPARC's range (line: 0.110 dex, NXI1's), planets (NXI1's S5 limits), then stop.

**Laboratory numbers (information, not graded unless reached).** Strength needed by the published theory's own second-order equation
(its eq. 22) against the noise its eq. 26 gives at the published bounds. A bound needs a noise spectrum; without one: NOT EVALUABLE.

## 3. Words and breakers

- Class A or B: FAILS AT (mass scaling) if the claims are proved; the KiDS slope must also reject 1 and 1/3 at more than 5 sigma.
- Class C: SURVIVES only if it passes shape, planets, a field equation and lensing. FAILS AT the first missed. No field equation: at best NOT EVALUABLE.
- Controls: numeric mean against the closed form; the same code on a non-smooth response WITHOUT noise must return slope 1/2.
- MUTATE: the noise strength is set to zero in class A (the smoothness is gone), which must change the word and exit 1.
- Known in advance: the hand result for class C above, and the record's planet failure for constant leftover pulls. Not blind.
- Expected: class A and B FAIL 0.95; class C FAILS AT planets 0.9.
