# OVL1, second equation: a threshold under the law. Frozen criteria

2026-12-22. Committed alone, before any script or number of the second equation. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled. Cold dark energy is a field component, never a particle.

## 1. Why, and what changes

The first equation (FROZEN_CRITERIA.md, results in commit 3466d84df3) is strained by real discs, and its range term needs two hand-chosen numbers (xi, n; only n = 8 holds) to keep structure from growing too fast. Both come from one fault: at very small pulls the law opens even where
ordinary matter is no more concentrated than in the universe as a whole.

**One term is added:** U = Fc(|y|) + F(|y| + |u|) + s a0 |u|. For parallel pulls the rule becomes

    g = max( law(b - s a0), b + c ),   law = 0 for a negative argument.

**s is not chosen.** It is the smallest number for which matter in the cosmic mix (ordinary share f = 1/6.41, from the FITTED 5.41) keeps Newton's law at every pull. By hand: s = (1 - sqrt(1 - f))^2 = 0.00661. A cleaner way to say it: ordinary matter feels the law only where it has gathered beyond its cosmic share.

**The range term loses its old job.** It now only absorbs the mean density: n = 2 (range = a fixed fraction of the Hubble radius) and xi = 1000. Any xi from 30 to 30000 must do; if not, that is reported as a hand-chosen number.

## 2. Known before this freeze

All results of the first equation. By hand: outside r_M / sqrt(s) = 12.3 r_M (47 kpc for 1e10 Msun, canonical) every galaxy is locked, so each disc has a locked shell round it; the largest c/p of the median disc's halo rises by about a fifth; growth is standard by construction wherever the lock holds in the web;
in the lapse equation the new term adds at worst -(4/3) s^(3/2) a0^2, about 3e-5 of the mean density. NWT31 and its review (read). The record holds single thresholds tried as the whole law (SYN7: fails) and none beside a two-part energy. No number of the second equation has been computed.

## 3. Tests (same lines and same scripts as the first equation; only U and the range term change)

- **A.** (sympy, Lean with false twins) A1 the rule with its threshold, one and only one solution for b > 0, c >= 0. A2 s is the least threshold that keeps the cosmic mix on Newton's law at every pull, closed form. A3 strictly convex in all directions, at most one static solution. A4 the sign in the lapse equation, bound as above.
- **B.** T1, T2 no extra mode, both zones, n = 2. T3 H within 0.5 per cent, z 0 to 1100, xi 30 to 30000. T4 total matter at k 0.05 and 0.2 within 2 per cent at z 2 and today, gas at k 3, z 3 within 5; beside it boxes at z 10 and 30 with ordinary matter lagging as after recombination, and the share of space where the law is open.
  T5, T8, T9 lines as before, at xi = 1000, with 30 and 30000 beside it. T6, T7 HAND, as before.
- **C.** The six rows with nothing tuned, same lines. Beside them, for both equations: the same halos without the law (standard response), and law plus halo simply added.
- **D.** D1 to D4, same lines. D5 in the harder version only, same word rule (SURVIVES / STRAINED / RULED OUT; kindest case, 2 and 4 errors), each disc placed by its largest c/p(b) as before.
- **E. Aimed at the threshold itself.** E1: SPARC points where ordinary matter's Newton pull is below 0.03 a0 (stellar mass-to-light ratio as the disc grader picks it for each galaxy): mean of lg(measured / predicted), one number per galaxy, error from the spread between galaxies. HOLDS if the mean is within
  0.05 dex or within 2 errors of zero. The first equation, the law alone and the halos alone are printed beside it. E2, information: Li et al.'s isolated lenses (line 30.58) for the same four, halo cut at R200 and with a soft edge. Pal 4 and Pal 3 again, information.

## 4. Words, per footing

1. Theory: HEALTHY EXCEPT HAND (T6, T7) / FAILS AT (test) / NOT EVALUABLE (step). 2. Rows: PASSES ALL SIX / FAILS ONLY G11a / FAILS (list). 3. Attacks D1 to D4 and E1: HOLDS / BREAKS (list). 4. Discs: the D5 word.

**BETTER THAN THE FIRST EQUATION** only if word 1 is HEALTHY EXCEPT HAND, no row that the first equation passes fails, word 3 HOLDS and the disc word is SURVIVES. The sentence "the galaxy problem has a field theory" keeps its old rule (word 2 at least FAILS ONLY G11a, independent review).

No scan of s: 0.5 and 2 times s may be printed as sensitivity, never as the result. **Controls:** s = 0 with the old range term returns the first equation's numbers; the solvers' known answers as before. **MUTATE:** s made ten times larger must break G10a or E1; exit 1.

Expected, written now: word 1 HEALTHY EXCEPT HAND 0.8; word 2 FAILS (G11a, groups R2500) 0.75, with G10a added 0.15; E1 holds 0.5; discs SURVIVES on both footings 0.65; BETTER 0.4. A complete theory 0: G11a, the Solar System screen and the fast-body step stay open.

Termination line: OVL1 second equation; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
