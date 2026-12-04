# DR4ERR1 result: are the DR4 errors understated, and does that carry the far sample's rise?

**POST HOC, not blind. Information only. No weight for any registered label in either direction.** The registered DR4
wide-binary labels stay UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED. Footings never pooled (R0 carries no a0,
so each word below holds identically on both footings). Rule 6 and P9 stay ADOPTED. Nothing is adopted. Nothing here says
data confirm, support, rule out or close anything. DR4ZX1's and DR4NZ1's numbers were known before the criteria.
Criteria `FROZEN_CRITERIA.md`, committed alone first (334f54b2b3). Departures D-ERR1-01 to 03. No network.

## The words

- **V: NO WORD.** Twin TEb passed 7 of 10 (mark 8). The rule alone gives **ERROR CALIBRATION DOES NOT CARRY IT.**
- **U + V: NO WORD** (same twin). The rule alone gives **ERROR CALIBRATION DOES NOT CARRY IT.**

TEa 9/10 plus the aggregate passed, TEc 10/10 passed, and the second path passed (D-ERR1-02 says what that check does and does
not cover). TEb's misses are two f values at 2.05 and 2.5 sigma and one R0 at 2.2 sigma. The mean f over the 10 TEb seeds is
0.9994 (D-ERR1-03). The word was not rerun.

**In plain words.** The DR4 errors are understated. From the pairs' own parallax differences, after correcting for the cut
that pair selection applies to them, they are low by about 20 % in both samples. That is not enough to matter here. With the
proper-motion errors scaled up by the measured amount, V's remainder R0 falls from +0.0422 to +0.0393, a drop of 7 %. To
bring V's R0 down to U's, the errors would have to be about 3.0 times the stated values. The pairs allow at most 1.22 for V
as a whole, and at most 1.43 in V's dirtiest Q fifth. Plain error understatement therefore does not account for why the
remainder sits in the 250-500 pc shell.

## Q1: f from the parallax difference of the two stars (truncated-Gaussian ML; truncation |z| < T_i)

Pair selection cuts z at T_i, which is 3, or 6 below 4 arcsec, or the |d1 - d2| < min(4 sd, 8 pc) bound when that is tighter.
In U, T_i < 3 for 4.3 % of pairs. In V it is below 3 for 60.9 % and below 2 for 37.2 %, median 2.49. So V's uncorrected
robust width (0.969) reads low, and the correction matters most there. K0: no catalogue pair violates its T_i.

| split | U f | V f |
|---|---|---|
| all pairs | **1.198 +- 0.007** | **1.202 +- 0.009** |
| core + tail (all) | core 1.060, tail 12 % at 3.48, f_eff 1.569 | core 0.991, tail 27 % at 2.10, f_eff 1.380 |
| fainter G quintile 1 (bright) .. 5 (faint) | 1.232, 1.212, 1.183, 1.192, 1.169 | 1.252, 1.174, 1.182, 1.191, 1.146 |
| theta quintile 1 (closest) .. 5 | 1.434, 1.176, 1.134, 1.089, 1.088 | 1.500, 1.271, 1.131, 1.088, 1.060 |
| **DR4ZX1 Q quintile 1 (cleanest)** .. 5 | **1.051**, 1.124, 1.153, 1.238, 1.462 | **1.071**, 1.089, 1.200, 1.287, 1.425 |
| cleanest Q, core + tail | core 0.992, f_eff 1.057 | core 0.905, f_eff 1.092 |
| pool close 0.3-2 / wide 2-30 kAU | 1.261 / 1.087 | 1.367 / 1.092 |
| per-star f(G) (M3; star-G quintiles) | 1.215, 1.250, 1.212, 1.167, 1.188 (+- 0.012-0.026) | 1.233, 1.264, 1.163, 1.188, 1.155 (+- 0.018-0.023) |

Per-split errors are 0.009-0.027. U + V (information): 1.199 +- 0.005. The understatement does not grow toward faint stars.
It grows strongly at small angular separation and with the Q score (the dirtiest fifth reaches 1.43-1.46). The cleanest
fifth sits at 1.05-1.07. In the wide pool, which carries the rise, f is 1.09 in both samples. That is close to DR4NZ1's 1.073
on the registered 2-30 kAU sample. The close pool's larger f follows from its small angular separations.

## Q2: how large is the noise?

Stated PM-error variance as a fraction of sum vt^2 (vt < 6), per bin from 0.3 kAU to 30 kAU (`err1_results.out` has every
bin, the median sigma_vt / median vt, and the values at f(G)):
- U: 0.08 % at 0.3-0.5 kAU, 0.25 % at 2-3, 1.12 % at 10-15, 1.38 % at 15-20, 1.82 % at 20-30.
- V: 0.28 % at 0.3-0.5 kAU, 0.64 % at 2-3, 2.65 % at 10-15, 3.58 % at 15-20, 5.19 % at 20-30.
- The median noise in vt units runs from 0.010 to 0.067 (U) and from 0.032 to 0.122 (V), against a median vt of 0.54-0.62.
At f(G) every fraction grows by about 1.4 times. **What the mocks assume (from the code):** each star's stated 3x3 covariance
(parallax, pmra, pmdec and the three correlations) is drawn pair by pair, added to a conditioned thermal Kepler orbit plus the
perspective terms, and the selection cuts are re-applied with the stated errors (DR4SX1 `mock_x` / `conditioned_sky`). The
reference already subtracts the stated noise. Because the noise is a percent-level share of the velocity variance, a 20 %
understatement moves r_b by a few thousandths at most.

## Q3: reference rebuilt with PM errors x f (64 paired skies; R0 = DR4ZX1's strata R0 with c_U 0.265, c_V 0.124)

| variant | U level / rise / R0 | V level / rise / R0 | U + V R0 |
|---|---|---|---|
| f = 1 (K1: reproduces DR4ZX1 to 1e-9) | +0.0425 / +0.0144 / +0.0016 +- 0.0110 | +0.0844 / +0.0501 / **+0.0422 +- 0.0114** | +0.0231 +- 0.0085 |
| **f(G) measured** | +0.0420 / +0.0134 / +0.0009 | +0.0825 / +0.0477 / **+0.0393 +- 0.0113** | +0.0212 +- 0.0084 |
| f(G) + 1 sigma | +0.0420 / +0.0134 / +0.0009 | +0.0822 / +0.0474 / +0.0390 | +0.0210 |
| f = 1.2 | +0.0420 / +0.0134 / +0.0009 | +0.0821 / +0.0472 / +0.0389 | +0.0210 |
| f = 1.5 | +0.0410 / +0.0118 / -0.0005 | +0.0778 / +0.0425 / +0.0341 | +0.0179 |
| f = 2.0 | +0.0387 / +0.0083 / -0.0033 | +0.0694 / +0.0329 / +0.0246 | +0.0115 |
| f(G) on parallax + PM (information) | +0.0418 / +0.0132 / +0.0007 | +0.0824 / +0.0472 / +0.0386 | +0.0207 |

Errors: level +- 0.005, rise +- 0.010-0.011, R0 +- 0.011 per sample. Unstratified R - cL tracks the strata R0, for example
V: +0.0396 -> +0.0374 at f(G). Against f = 1, V's R0 falls by 6.8 % at f(G) and 7.6 % at the +1 sigma end, short of the
third the rule needs. U + V falls by 8-9 %.

## Q4: the f V would need

V's R0 against uniform PM f: 1.0 +0.042, 1.25 +0.038, 1.5 +0.034, 2.0 +0.025, 2.5 +0.014, 3.0 +0.001, 3.5 -0.012, 4.0
-0.026, 6.0 -0.080. **f_need = 2.99** for V's R0 to equal U's R0 at U's f(G) (+0.0009). It is 3.03 for R0_V = 0 and 2.96 for
U's R0 at f = 1. **Not allowed by Q1:** V's all-pair f + 2 sigma is 1.22. The largest per-star f_k + 2 sigma is 1.31, the
core + tail f_eff 1.38, and the dirtiest Q quintile 1.425 +- 0.027. All are less than half of what V would need.

## The parallax-to-proper-motion assumption

The assumption is that the understatement measured in parallax applies to the proper motions. The lane uses it and does not
test it. **A1, the direct check (PM z in the close pool after removing orbital motion), is NOT FEASIBLE.** The median circular
orbital PM scale is 103 (U) and 44 (V) times the stated per-component sigma(Delta mu). A 1 % error in the orbit distribution
would swamp any factor in the noise. **A2 (information):** f does not move with the PM-to-parallax error ratio (terciles U
1.212 / 1.193 / 1.189, V 1.211 / 1.191 / 1.203). This shows only that f does not track that ratio. It is not a test of the
assumption. For scale, f_need ~ 3 is 2.5 times any f measured here. The PM understatement would have to be far larger than
the parallax understatement from the same solution.

## Twins and checks

| twin / check | result | pass |
|---|---|---|
| K0 truncation | 0 violations in U and V | PASS |
| K1 f = 1 reproduces DR4ZX1 (per-sample R0, U + V R0, L, R) | equal to 1e-9 | PASS |
| K2 lane f = 1 skies = stored H0 skies (float32, U and V) | exact | PASS |
| K3 lane uniform PM 1.3 = stored H0_f1.3 skies | exact | PASS |
| TEa planted f = 1.3 (all components) | f 1.280-1.311 (mean 1.301); R0 against the rebuilt reference within 2 sigma in 9/10; aggregate mean R0 against f = 1 +0.0058 (SE 0.0029) vs planted E +0.0062 | PASS |
| TEb f = 1 | 7/10 (f 1.0146 and 0.9885 just outside 2 sigma; one R0 -0.0184 at 2.2 sigma); mean f 0.9994 | **FAIL** |
| TEc mutant (deflated reference) | R0 larger in 10/10 (by about +0.002); real data +0.0422 -> +0.0443 | PASS |
| second path (truncated moments, own loading) | U 1.1978, V 1.2016 = main path | PASS (see D-ERR1-02) |

TEa shows something about scale. A planted f of 1.3 makes a rise in V's R0 of only about +0.006, so a 20 % understatement
cannot make a +0.04 remainder. The Hessian errors on f are about a third too small on mocks (D-ERR1-03). On real data the
quoted error is the larger of Hessian and bootstrap.

## What this cannot settle (both readings, same weight)

- **Contamination reading.** f measured from parallax differences includes the photocentre jitter of hidden companions as
  well as plain error understatement. f rises steeply with Q and at small angular separation, which is where companions and
  blends sit. The cleanest Q fifth has f = 1.05 / 1.07 (core + tail f_core 0.99 / 0.91). So most of the 20 % may be
  companion or blending jitter rather than catalogue error, and either way it is far too small to carry V's remainder. A
  distance-dependent contamination that is not random astrometric noise (unresolved companions' orbital motion, which grows
  in relative size with distance through the selection) is not modelled here. It stays open.
- **Boost reading.** After the measured noise is removed, V's remainder (+0.039 +- 0.011) stays about where it was, and U's
  stays at zero. A separation-dependent boost of gravity would not depend on the distance shell, so the U-V difference
  (now 2.4 sigma) is as hard to explain on this reading as it was before.
- The lane cannot tell plain error understatement from companion jitter, and it does not model companions' motion (DR4TR1's
  c, PROVISIONAL, is used unchanged).

## Files

`FROZEN_CRITERIA.md` (334f54b2b3); `err1_run.py`, `err1_results.out/.json`, `err1_check.py`, `err1_check.out/.json`,
`DEPARTURES.md`, this file. Inputs (read-only, not in git): `_external_data/dr4zx1_inputs/`; no copies were made. Compute:
main run 208 s, second path a few seconds, one process at nice 17.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. No registered label changes.
