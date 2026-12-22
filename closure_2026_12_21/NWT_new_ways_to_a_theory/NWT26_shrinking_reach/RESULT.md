# NWT26 RESULT: FAILS AT discs (test 4), canonical and alt, by a very small margin

No pair (xi, n) on the frozen grid meets tests 1 to 4 together. **The word hangs on one stored number that looks about twice too large.** Lambda's own
growth is taken as 1.4 per cent, as the frozen file orders. That number comes from a run without radiation. My own recomputation gives about 0.7.
With 0.7 the frozen powers n = 6, 8, 10 (alt 8, 10) would meet all six tests, and the word would be ESCAPES THE CLASH. That needs an independent
review before either reading is used.

2026-12-21. UNREVIEWED. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED; footings canonical / alt, never pooled.
xi and n are two chosen numbers. Even an escape would not be a theory that passes: DCS1 graded this reading with ordinary cold halos, and it fails G11a
and G13a on both footings and G10a on alt.

## In plain words

An earlier lane wrote a theory in which gravity's extra pull listens to ordinary matter only. It had a conflict: a pull that reaches far enough to
explain the bending of light around lonely galaxies also makes the universe too clumpy. Here the reach shrinks as we look back in time: long
today, short long ago. That nearly removes the conflict. Early gas is fine and light bending is fine. What is left is a squeeze. If the reach shrinks
slowly, today's clumping comes out about 2.04 per cent too high where 2 is allowed. If it shrinks fast enough to fix that, the pull is already
missing inside small galaxies ten billion years ago. The squeeze is so tight that it depends on a side effect of another part of the theory, and
that side effect was probably overestimated.

## The scan (exact edges in xi; 410 grid pairs in `pass_table.tsv`)

xi must lie below "lenses" and "discs" and above "growth" and "gas".

| n | lenses: xi at most | growth: at least | gas: at least | discs: at most | killed by |
|---|---|---|---|---|---|
| 4 | 1.95e4 / 1.77e4 | 9.6e4 / 9.7e4 | 4.9e5 / 5.0e5 | 7.0e7 / 6.1e7 | growth |
| 6 | 1.59e4 / 1.44e4 | 3.7e4 / 3.8e4 | 1.4e4 / 1.5e4 | 4.9e6 / 4.3e6 | growth |
| 8 | 1.29e4 / 1.17e4 | 1.9e4 / 2.0e4 | 520 / 560 | 3.5e5 / 3.0e5 | growth |
| 10 | 1.05e4 / 9.5e3 | 1.14e4 / 1.17e4 | 21 / 23 | 2.4e4 / 2.1e4 | growth, barely |
| 12 | 8.5e3 / 7.8e3 | 7.2e3 / 7.5e3 | 1 / 1 | 1.7e3 / 1.5e3 | **discs** |

- The grid itself: 120 / 122 pairs fail first at lenses, 85 / 83 at growth, none passes. The narrow window at n = 12 lies between grid points and was
  found from the edges.
- **Nearest pair by the frozen rule:** n = 12, xi = 8.5e3 / 7.8e3. Growth is 1.9 / 2.0 per cent of 2, gas under 0.1 per cent. It dies at discs: at z = 2.5 the extra
  pull at 10 kpc around 1e10 Msun is 0.69 / 0.68 of full, line 0.90.
- **Nearest pair to passing everything:** n = 10 at its lens edge: 2.04 / 2.11 per cent growth against 2, all else met.
- Any power between 4 and 12, also non-even: the smallest total is 2.01 / 2.07 per cent, at n = 10.5. So with the stored 1.4 no power passes.

## How sharp is the word?

| lambda's own growth | powers that meet tests 1 to 4 | on the frozen grid |
|---|---|---|
| 1.4 per cent, stored (sets the word) | none | none |
| 0.74 per cent, recomputed with radiation | 6.0 to 11.5 / 6.5 to 11.5 | 6, 8, 10 / 8, 10 |

SHO30 starts matter clumping at a = 1.6e-8 in a universe without radiation. That setup, done independently here, gives 1.37 / 1.44 per cent (z = 2 / today)
at lambda 9.2e-4 and 2 per cent at 1.3e-3, SHO30's figures. Real matter hardly clumps while radiation dominates; with radiation the share is 0.66 / 0.74
per cent. My version is simple (waves well inside the horizon, nothing refitted). The same number sits in SHO30's limit on lambda and in NWT9's and
NWT9R's budgets, so they would loosen too.

## Tests 5 and 6

- **Background:** eta exp(eta) = Omega_c/(3 xi E^(n-2)) has a solution for every xi > 0 (Lean). Its effect is about 1e-3 per cent at the lens edges.
- **Health, uniform background:** varying K in the new term gives n(n-1)/2, 2n, 1 for its three coefficients. The form is positive exactly when
  lambda > n(n+1)/2 e eta^2, e = xi E^(n-2) (Lean, sharp). That asks xi > 186 to 667 for n = 4 to 12, far below the edges. In 30 cases per pair nothing grew faster
  than clumping (0.998).
- **Warning, stronger than for n = 2: deep wells.** At the n = 10 edge the same quantity is 0.023 / 0.027 in a cluster at z = 1 and 0.008 / 0.010 in a
  galaxy at z = 2.5, against lambda 9.2e-4. Positivity is lost there for waves longer than the law's reach. In the galaxy's case the reach (0.02 Mpc) is about the size of
  the system, so the flat estimate cannot decide. **This is uncomputed and could end the member even if growth lets it through.** At n = 8 the galaxy value
  is on the line (0.0010 / 0.0012) and the cluster value ten times over it.

## Attacks

On n = 8 and 10: web field three times weaker or stronger moves the law's growth by at most 0.11 / 0.13 points; the start of the run by less than 0.1. With
xi at the lens edge, 1e10 and 1e12 Msun galaxies get 0.68 and 1.47 Mpc. If a reach of 0.5 Mpc were enough (Li's sample), n = 6, 8, 10 pass tests 1 to 4
even with the stored 1.4; that cannot set the word.
**Why the power cannot do it alone:** once the reach is fixed at the lenses, the range term is no stronger than that at any later time, for every n
(Lean `late_times`). The growth since z = 0.2 is therefore always there.

## Not done

Waves inside wells; an expanding-background wave analysis; a proper two-fluid run with radiation and lambda together; planets and preferred frame (carried in
NWT9, not redone for n > 2); a flux simulation of the forest; galaxy, group and cluster data.

## Checks

`nwt26.py` exit 0. Controls: n = 2 returns 10.9 / 12.2 per cent and 1.51 / 1.57; xi = 1e16 returns standard growth to 7e-11; integrator 1e-9. MUTATE (no
extra pull in the growth equation): word becomes ESCAPES THE CLASH, exit 1. `NWT26.lean` exit 0, no sorry, standard axioms; the twin's three altered statements fail, exit 1,
and are proved false in `NWT26.lean`. Expected before any number: FAILS AT growth today 0.6; discs 0.15. Copied: see CANDIDATES.md.
