# ISO1 AMENDMENT A1: is G11a's FAILS robust to the neighbour counts' redshift window?

- Committed ALONE, before any script or number of this amendment.
- The owner, typed in the ISO1 lead session's chat on 2026-12-03, answered "okay do that" to "run that check next".
  The check was named as: the recount used a +-230 Mpc redshift window, while the isolation rule clears only +-10 Mpc.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## The change

- **Counts.** The same counting code (`iso1_nb.py`, around the same 181,477 isolated lenses, real minus background
  from partner lenses at |dchi| > 500 Mpc) also bins the excess counts at |dchi| < W for W = 10, 50 and 100 Mpc, beside
  the existing 230 and 460.
- **Regrade.** G11a is regraded as in ISO1 for each W: FBR1 A2's counted-once fix, KRR1's corners, layout variant c.
  Only the neighbour-count window changes.

## Checks

- **Reproduction.** The W = 230 and 460 counts reproduce `iso1_nb_iso.npz` exactly. The W = 230 regrade reproduces
  `iso1_g11a.json`'s CENTRAL chi^2 exactly. The known answer against `sls1_nb.npz` is kept.

## Words

- **The graded set is W = 50, 100, 230 and 460 Mpc.**
- **W = 10 is reported, not graded.** It is below KiDS-bright's photo-z scatter in comoving distance, so it drops true
  companions.
- **FAILS, ROBUST TO THE WINDOW** if every graded W reads FAILS on both footings.
- **NOT DECIDED, WINDOW-DEPENDENT** if any graded W reads PASSES or NOT DECIDED (KRR1's logic) on a footing.

## Compute

nice 17, at most 4 processes.
