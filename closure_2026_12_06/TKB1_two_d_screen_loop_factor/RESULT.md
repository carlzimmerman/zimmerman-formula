# TKB1 RESULT: NONE: KAPPA STAYS FITTED

> kappa = 1/2 is FITTED and stays FITTED. 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark
> energy is a gravitating field component, never a particle. This lane adopts nothing and changes no gate word.

Owner, verbatim (2026-12-06), asked "Do you want Track B run as one small lane anyway?": "Yes, run Track B".

Question: is there a two-dimensional screen construction, principle stated first, that yields X = a0^2 / (c^4 Lambda)
with one net power of 1/pi and a computed coefficient? kappa = 1/2 needs X = 1/(32 pi) = (1/(4 pi)) (1/8).

Order on record: FROZEN_CRITERIA.md alone (426d7128b4); O1 (05d610b08e); B1 (6cae539899); B2 (9af18e53d1); B3
(36a45c0482); B4 (ddaa9a45a9); this file. Not blind: expected outcomes sketched by hand before freezing (stated in the
criteria). No departures from the frozen statements. Two script faults (B3 sympy series branch term, B4 unevaluated
integral) fixed before grading, recorded in LEDGER.md. Every mutation twin bit (exit 1).

| item | status |
|---|---|
| O1 the 2-D 1/(4 pi) cancels on the horizon sphere | SURVIVES WITH AMENDMENT: weight 0 on sphere, hemisphere, any disc (exact spectrum checked); weight -1 only for a pi-free (polygonal) area of side c^2/a0 in the Weyl term; exact square/torus thresholds weight -2 |
| B1 mode count on a screen of side c^2/a0 | KILLED: TRADE (N = 8, or 8/3 for H/c, plus the shape), MENU (15 in-range N), NUMEROLOGY (Weyl term is not a count: exact counts 6 / 13 / 9 over plateaus), PARITY (threshold reading, weight -2; lands on decoys 1/sqrt(pi), 0.4607), LEDGER DUPLICATE (GB family, K408; K165; K376) |
| B2 Casimir energy of a 2-D field on the screen | KILLED: HBAR (classical partner, a0 31 decades off), PARITY (same field at R: X = 1/3, decoy 2.894), TRADE and MENU (3+1 plate partner: weight -1 rows give kappa 8.94 to 25.3), LEDGER DUPLICATE (K335) |
| B3 screen stiffness / induced coefficients | KILLED: TRADE (the 1/8 is the n = 9 convergent diagram; divergent coefficients are cutoff logs, scheme-dependent; ratio rule needs l4/l2 = 1/4), PARITY (Gauss-Bonnet: chi/12 on a closed screen), HBAR, LEDGER DUPLICATE (K356, K083, K818, K843) |
| B4 2-D conformal data (Unruh screen, horizon, anomaly, Cardy) | KILLED: PARITY (horizon partner weight 0, decoy 2.894; 4-D bath weight +1; anomaly -c_c/3), HBAR (classical partner 31.5 decades off; Cardy), TRADE (c_c, c_H, g, length), LEDGER DUPLICATE (K078, K495, K460, K498) |

**Lane word: NONE: KAPPA STAYS FITTED.**

The single most informative finding: the 2-D measure's 1/(4 pi) never reaches X on its own. On any round screen the
screen's own pi cancels it (sphere, hemisphere, disc; on a closed screen this is Gauss-Bonnet). It survives only when
something else is chosen to be pi-free: a polygonal area L0^2 (B1, and then only asymptotically), a plate area R^2 with
gap L0 (B2), a matching length 1/sqrt(Lambda) (B3), or a Rindler screen whose partner must itself keep the pi (B4,
where no partner does without hbar). Where weight -1 appears, the coefficient beside 1/(4 pi) is a free count (N = 8),
a diagram index (n = 9), a log ratio (1/4), or a geometry row (kappa 8.94 to 25.3); none is fixed by an equation. The
nearest structural point, u2 = c_c hbar a^2 / (24 pi c^3), has the right single 1/pi but carries hbar and c_c.

## What Track B would need

1. **Where the single 1/pi must come from:** a 2-D quantity evaluated on a screen whose area or length is pi-free in
   units of c^2/a0 (not the round horizon, whose 4 pi cancels the loop's 1/(4 pi) exactly), with that pi-free shape
   forced by an equation rather than chosen.
2. **What must fix the coefficient:** a finite, regulator-free 2-D quantity whose rational prefactor is 1/8 by an
   equation, not a mode number, diagram index, field count, central charge or log ratio; nothing tested here supplies one.
3. **What must cancel hbar:** a partner that is itself a 2-D quantum quantity with a different pi-weight (a same-weight
   partner cancels the pi with the hbar, as Q1 and P2 did); every classical partner here leaves hbar and misses a0 by
   about 31 decades.

Lightest re-runs (each a few seconds, about 60-66 MB resident, from `scripts/`): `python3 verify_o1_sphere.py`,
`python3 verify_b1_mode_count.py`, `python3 verify_b4_cft.py` (add `--mutate` for the twins; exit 1 expected).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
