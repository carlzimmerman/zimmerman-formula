# P5T1 result: form B does not make Pal 5's two escape points measurably lopsided (stage 1 of the Pal 5 lane)

Criteria `FROZEN_CRITERIA.md` (origin 7a2c010ce6), committed alone before any script. Script and departures D1-D7
(after an independent Opus review) committed before the first full run (local 2a25a50138). Run on the owner's "Yes,
start Pal 5". kappa = 1/2 and 5.41 FITTED. Footings graded separately, never pooled. Rule 6 and P9 stay ADOPTED.
Adopts nothing. REST reading only: under CQ2's MOVE reading form B is Newton for Pal 5 and the difference is zero by
construction. **No Pal 5 tail data were read.** No line says the data confirm, support or rule out a theory.

## Words

- **Frozen run: NOT EVALUABLE.** Gate K6 (added by D7) failed, 1.61e-3 x_e against 1e-4. Every other gate passed: K1,
  K2, K3, K4, K5, K7, and all solves converged.
- **Under Amendment A1 (POST HOC, written after the numbers were read): NO-GO on both footings.**
  - What K6's failure was: it sat only on the theta faces, was flat in r and was largest at theta = pi/2. It equals
    (pi/16)^2 / 24 = 1.61e-3, the truncation of a central angular difference on 16 cells, so the gate's tolerance was
    wrong for that grid; nothing is wrong with the background.
  - The r faces pass at 2.5e-5 x_e, the value the reviewer found independently.
  - A1 reruns K6 unchanged in form at Nt = 256 (`p5t1_a1.py` / `.out`): 2.6e-5 x_e, PASS.
  - A1 re-applies the frozen word rule to the frozen run's dA; it computes no new dA.

| | canonical | alt |
|---|---|---|
| dA = A_B - A_N (eps 0.1) at the L* floor | +0.0015 (21.68 pc) | +0.0017 (22.85 pc) |
| largest \|dA\| over L* 22-90 pc | 0.0019 (30-40 pc) | 0.0020 (30 pc) |
| lines | GO 0.10 at the floor, MARGINAL 0.035 | same |
| word under A1 | NO-GO | NO-GO |

The largest form-B excess over Newton in the escape proxy is about 0.002, **about 18 times below the 1-sigma line
(0.035)** and 50 times below GO. Its sign: form B makes the leading (inner, L1) tail very slightly richer than
Newton does. Every variant stays below 0.004:
- mass x 0.7 / x 1.3: dA 0.0016 / 0.0012 (canonical);
- Galaxy E_lo / E_hi: 0.0014 / 0.0012;
- eps 0.05: largest 0.0040 (alt, 30 pc).

## What form B does to Pal 5 here, and why it is not lopsided

- **The even part is large.** At the L* floor, form B deepens Pal 5's well 1.67-1.69 x relative to Newton, and the
  saddles move out from 3.07 a (63 pc) to 4.0 a (82 pc) on both footings. At L* = 90 pc this falls to 1.11 x.
- **The odd part is not.**
  - Front-back asymmetry of the saddle depths: Newton's Delta_N is +6.4e-4. This is the Galaxy's own third-order tidal
    term; K5 matches it to the analytic estimate, and the flat-V_c Galaxy (V4) gives 6.1e-4. Form B's Delta_B is
    0.8-1.0e-3.
  - The extra 3-4e-4 is what a cluster field of about 1 % of the Galaxy's field can make nonlinearly at the tidal
    radius. Pal 5 sits at x_e = 0.41-0.93 (not deep MOND), and its own pull there is a tidal-size fraction of g_MW.
  - So the law's nonlinearity has almost nothing to act on.
- **The self-force** (D1, found by the review) is real: the cluster's centre-of-mass acceleration differs from g_MW by
  F = -1.4e-5 a0 at the canonical floor, and by about 1.6e-7 in a uniform field (K3). Left in the frame, it would have
  moved dA by about 0.015, larger than the whole signal. It is removed, as D1 states.
- **The even part cannot test form B by itself.** A deeper well and a wider tidal radius mostly change the escape rate
  and the tail width. Newton absorbs those into Pal 5's mass, which is fitted with Newtonian N-body models and is
  uncertain by +-0.24e4 in Baumgardt's own table.

## What this means for the Pal 5 lane

By the saddle mechanism, form B's Pal 5 tails are forecast to be as symmetric as Newton's, to about 0.002 in the tail
number asymmetry. A few hundred DR4 members per tail cannot see that. Under the frozen rule, the form-B N-body (stage
2) is **not built on this basis**.

What the proxy leaves out, stated:
- Coriolis deflection, the eccentric orbit, disc shocks, the bar and subhalos are all absent.
- Near pericentre (about 8 kpc) the Galaxy's field is stronger, which pushes Pal 5 further toward Newton. The orbit
  should not raise the odd part.
- Any observed Pal 5 asymmetry is therefore something form B and Newton would both have to explain the same way (bar,
  subhalos, orbit). It would not split them.

DRX1's row 10 ("unscreened ... MOND-like asymmetric escape expected") is answered: unscreened, yes, but the external
field at 17 kpc keeps Pal 5 in the quasi-Newtonian regime with a boosted constant. That gives an even change, not
lopsided escape.

## Files

- `FROZEN_CRITERIA.md`, `DEPARTURES.md` (D1-D7).
- `p5t1.py`, with `p5t1.out` / `.json` (the frozen run) and `p5t1.time` (3.0 s, peak 0.19 GB).
- `p5t1_a1.py` / `.out` (Amendment A1, post hoc).
