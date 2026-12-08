# HSK1 RESULT: a screen keyed on a field's value (HSK-A)

**Words (R1, the graded self-consistent reading), per footing:**

| footing | literal word (criteria section 4) | substantive word (D2, D4, D5) |
|---|---|---|
| canonical a0 9.3603e-11 | NOT EVALUABLE | **HEALTHY, ROWS FAIL** |
| alt a0 1.1312e-10 | NOT EVALUABLE | **HEALTHY, ROWS FAIL** |

The literal word is NOT EVALUABLE for two reasons:
- Two controls missed their lines: KS's grid halving (1.06 % against 1 %) and KR in the bins mode (3.27 GB against
  3.0 GB).
- 53 / 47 of 300 R1 points did not converge, above the 10 % clause.

With the controls handled as DEPARTURES D4 and D5, and D2's bracket used for the unconverged points, the word is
HEALTHY, ROWS FAIL on both footings:
- Healthy points exist: 106 of 247 converged canonical, 109 of 253 alt.
- No point passes every row.
- Cassini (c) and DR4's bins (f) fail at every healthy point on both footings. Pooled gamma (g) also fails on
  canonical.

Beside it, R0 (the matter-only key, information only) is also HEALTHY, ROWS FAIL on both footings (69 / 62 of 300
points healthy). No R0 point passes every row. The R0 points that come nearest pass Cassini and the bins, but they
screen UGC 4483 (e2 S down to 1e-3) and they are unhealthy.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Information only. Changes no gate word. Adopts nothing.

Criteria frozen at origin ac5584fb30, committed alone before any number.

## Why it fails: the screen cannot reach past about 18 AU

The value key is healthy: its top-order symbol is diag(S·A, 1) (A > 0 for the law). Health costs it its reach. sigma's
equation is a screened Poisson equation sourced by the baryons. Screening needs the key to stay high, but the
back-reaction S'(u) W_Q/(2 sigma*) drains it. Multiplying that equation by r^4 u' and integrating gives a budget for
every static solution with u decreasing outward:

    ∫ r^4 W_Q(g_N) dS <= alpha (G M)^2,     so    1 - S(r) <= alpha (G M)^2 / (r^4 W_Q(g_N(r)))

alpha = g_s^2 is the coupling, and the Solar System caps it:

| 1/m | alpha_max | binding line |
|---|---|---|
| 3 kAU | 4.217e-6 | Mars (non-absorbable Yukawa part) |
| 10, 20, 50 kAU | 1e-5 | PPN gamma (Bertotti 2003) |

For g_N >> a0 the screen edge is r ≈ r_M sqrt(alpha/2): about 17.8 AU canonical and 16.2 AU alt at alpha = 1e-5, and
11.5 / 10.5 AU at 1/m = 3 kAU. That holds for every sigma*, n and 1/m. The solver agrees with the lemma to under 1 %
from alpha = 1e-7 to 1e-1 (canonical, 1/m 10 kAU, n 2, R 5623 AU):

| alpha | layer (solver) | lemma |
|---|---|---|
| 1e-7 | 1.774 AU | 1.78 AU |
| 1e-6 | 5.417 AU | 5.63 AU |
| 1e-5 | 17.78 AU | 17.8 AU |

So the screen can switch the law off at Saturn (S at Saturn down to 1e-8 and below at large sigma*), but never at the
kAU scales where Cassini's quadrupole and DR4's bins live. The screen's reach is set by Solar System lines on the
coupling, not by any free choice.

Caveat (D2 amended): 318 of 500 converged solutions are not monotone, mostly a ripple at the environment's floor. Four
exceed the corrected bound, with layers to 24.7 AU. All four are unhealthy and still give Q2 = 3.50 x Hees. No
converged solution reaches 25 AU.

## Rows (R1)

| row | canonical | alt |
|---|---|---|
| (a) health | 106 healthy of 247 converged; the rest have a resolvable fast band in -1 < w_eff < 0 | 109 of 253 |
| (b) sigma's fifth force | passes at alpha_max except where R1's back-reaction force adds past a line (small R, some points) | same |
| (c) Cassini Q2 | 3.50 x Hees at every converged point; bracket [3.43, 3.50] elsewhere: FAIL | 3.81; [3.43, 3.81]: FAIL |
| (d) planets' monopole | fails at small R (the law left on inside 10 AU); passes once Saturn is screened | same |
| (e) SPARC floor (UGC 4483) | S = 1 (e1); e2 S reaches 0 at large R | same |
| (f) DR4 7 bins, chi2 (Newton 27.67, with offset 5.14) | bracket [34.63, 48.83]: p < 0.05 at both ends, FAIL | [62.24, 84.54]: FAIL |
| (g) pooled gamma (band canonical 1.1614-1.1814; alt 1.1917-1.2267) | bracket [1.1338, 1.1469]: FAIL | [1.1900, 1.2069]: 1.2069 in band, passes |
| (h) environment (the disc's sigma at the Sun; Pal 4) | S(u_env) down to 0.17 and Pal 4's S to 0 at large R; passes at small R | same |

The best healthy point is 1/m 10 kAU, n 6, R 100 AU:
- canonical: layer 17.5 AU, chi2 48.83 (p 1.3e-5), Q2 3.50, Saturn's planet row 0.40, failing c, f and g;
- alt: layer 15.9 AU, chi2 84.54, Q2 3.81, failing c and f.

R0 (information): best chi2 is 4.13 canonical and 5.66 alt (1/m 50 kAU, n 1, R 10000 AU). Pooled gamma at R0's nine
candidates is 1.1750-1.2212 canonical and 1.2325-1.2556 alt. Every R0 point that passes Cassini and the bins screens
UGC 4483 and is unhealthy.

## Controls

| control | result |
|---|---|
| KW (W_Q closed form vs quadrature) | 5.6e-13: PASS |
| a1 (value key's symbol positive) | PASS |
| K2 (TWA1's C5 tide key negative on GMA1's cone sin^2 theta = 2/3; s''(1/4) = -9.2169) | max -4.1e-39 < 0: PASS |
| MUTATE (second-derivative key) | -0.111: turns negative, PASS |
| K0 Cassini / bins / g2 (sigma* -> infinity gives the bare law) | 3.3e-16; 48.83 / 84.54; 1.146875 / 1.206875: PASS |
| K1 (hard edge gives TSS1's step Q2) | 0: PASS |
| KL | 8.8e-16: PASS |
| KS alpha 1e8 (R1 = R0) | 7.7e-8: PASS |
| KS residual | 1.0e-9: PASS |
| KS grid | 1.06 %: FAIL; D4 shows 0.16 % at N 8000 vs 16000 |
| KR | sym, bvp, sun, g2 PASS; bins 3.27 GB FAIL (D5: the inherited population is 2.49 GB) |
| Lean | `HSK1.lean` exit 0; `HSK1_MUTATE.lean` (canonical word flipped) exit 1 |

## Information asked for by the coordinating session

**Is HSK-A outside Neon's F(y, I2, I3) no-go class?** Yes:
- S depends on sigma, and sigma is sourced by the baryon density, not by D^2 chi.
- The back-reaction source S'(u) W_Q(|D chi|)/(2 sigma*) contains only chi's first derivative. So the key is never a
  function of chi's tide, and chi's equation gets no S' x d^2 chi term. TWA1's double-divergence shell term is absent
  (sym check `chi_eq_no_double_divergence`).
- That is why it is healthy, and also why it fails: with no derivative key the screen has no stiffness beyond what
  g_s buys, and the Solar System caps g_s.

**The unscreened law against DR4's outer four bins (7-30 kAU), inverse-variance mean:**

| | value | vs DR4 |
|---|---|---|
| DR4 | +0.0665 ± 0.0209 | |
| bare law, canonical | +0.1659 | +4.75 sigma |
| bare law, alt | +0.1989 | +6.32 sigma |

This is the TWS1 harness on the ARA6 population, not Neon's EFE asymptote (+13.2 / +15.3 %), so the two are not the
same number.

**An effective n ≈ 0.5 point (TSS1's data-preferred profile):** not computed, to keep the lane lean.
- sigma falls as e^{-mr}/r, while the tide falls as 1/r^3. A tide-key n of 0.5 therefore maps to a sigma-key n of
  about 1.5, which is off the frozen grid.
- The answer would not change: R1's screen collapses to about 18 AU whatever n is.
- R0 at n 1 and 2 (nearest) already shows the profile shape. It reaches chi2 4-10 at R 10000 AU, but only by
  screening UGC 4483 and with an unhealthy band.

**The anti-sign sigma (by hand, information):** if the coupling's sign is flipped, the back-reaction reinforces the key
instead of draining it, so screens sustain themselves out to galaxy scale. That would screen SPARC's outer discs (not graded).

## How HSK-A differs from earlier candidates

- FA2's C2 and famE key on matter or curvature directly.
- HSK-A keys on an instantaneous auxiliary field on the khronon foliation, with its own mass and coupling. See
  criteria section 6.

## Limits

- The geometry is spherical and static, around one star. Per-star bubbles in a binary are treated with TSS1's
  harness, as in TWR1/TSS1.
- The grid is N 4000 (D4).
- 100 of 600 R1 points did not converge, mostly n = 1 (the smoothing in D1); they are graded on D2's bracket.
- The budget bound assumes u decreasing outward (D2 amended).
- Pooled gamma for R0 is read at candidate points only (D3).

## Files

| file | what |
|---|---|
| `HSK1_CRITERIA.md` | frozen criteria (origin ac5584fb30) |
| `DEPARTURES.md` | D1-D5 and the literal and substantive words |
| `hsk1_core.py` | W_Q, profile, grid, PTC solver, layer, budget bound |
| `hsk1.py` | modes sym / bvp / sun / bins / g2 / grade |
| `hsk1_d4_grid.py`, `hsk1_d4_grid.out/.json` | D4 grid check |
| `hsk1_{sym,bvp,sun,bins,g2,grade}.out/.json` | outputs (the run_*.log files are git-ignored) |
| `hsk1_make_lean.py`, `HSK1.lean`, `HSK1_MUTATE.lean`, `HSK1_lean.out`, `HSK1_MUTATE_lean.out` | certificate |

`parts/*.npz` (R1 profiles) are not committed; `hsk1.py bvp` regenerates them (about 27 min, one thread).

Run order: `OMP_NUM_THREADS=1 nice -n 15 python3 -I -W ignore -B hsk1.py {sym,bvp,sun,bins,g2,grade}`, then
`python3 -I -B hsk1_make_lean.py; lean HSK1.lean; lean HSK1_MUTATE.lean`.
