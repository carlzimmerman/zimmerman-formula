# QW7_TWOFLUID_BOGOLIUBOV — REPORT

Criteria: `FROZEN_CRITERIA.md`, committed alone before any script or number (pushed pin `e8df6a37ae`;
the same content was first recorded locally as `193658b5ff` and cherry-picked for the push).
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.

## Word: **FAIL** (both footings)

Action B's Landau two-fluid split, with one v_c in [250, 380] km/s, cannot pass the six regimes. The
FAIL is structural (§4): in four regimes (R1, R2, R3, R5) the datum lies outside the band that ANY
f in [0, 1] can reach, so no v_c can help. The training gate's passing set P is empty.

| regime | canonical | alt | at v_c* = 250 | structural (§4)? |
|---|---|---|---|---|
| R1 G13a clusters | FAIL | FAIL | G-OUT-M3 +8.885/+8.309 (base +4.408/+4.074); X-COP +0.308/0.339; MID-b, OUT-all > 2 | yes: the U-shape needs 1.0 of the charge inside r_s, the band is [0.215, 0.485] / [0.195, 0.460] |
| R2 G11a KiDS groups | FAIL | FAIL | worst z 7.90/7.79 (G1M), chi2 208.3/203.1; deficient 56/64 and 64/64 unchanged | yes: G1M logA band [+0.18, +0.86], G3M [+0.27, +0.77], datum 0 outside |
| R3 SLACS | FAIL | FAIL | median f_S 0.1932/0.2148 (line 0.28); f_C 0.539/0.551 (line 0.58) | yes: best end is pure Form B, 0.1993/0.2237 |
| R4 SPARC | **PASS** | **PASS** | 0.064049 / 0.062800 (line 0.0660) | — |
| R5 Milky Way | FAIL | FAIL | K_z 86.75/90.18 vs 66.4 +- 2.2; V_c inside LFL1 bands at all six radii | yes: the SIS term alone adds 16.5/18.2 Msun/pc^2, the datum leaves 2.2-6.6 |
| R6 BBN + Ly-alpha | FAIL | FAIL | Delta N_eff = 0 exactly (PASS); f_qp,cosmic(z=3) = 2.04e-2 > 1e-2 (FAIL) | no: passes above v_c ~ 323 km/s |

**Why, in one line.** At fixed total budget the isothermal trace M ∝ r moves dark mass OUTWARD relative to
the Form B charge; clusters, groups and SLACS all need MORE mass in their centres, and the Milky Way
needs LESS vertical force at R0. The split pushes every failing regime the wrong way.

## The M7 warning was false

The criteria assumed f_norm = 1 for every cluster, group and SLACS lens. Under the frozen v_vir (own
circular speed at own R_out) it is not: KiDS cluster-harness bodies 47-1121 km/s (74 below 250);
W1 group bins 42-87 km/s (f 0.005-0.043); SLACS at 3.5 x_ta 60-170 km/s (median f 0.121). The word
does not depend on it: the §4 bands fail at every f.

## Protocol notes

- **v_c*.** P is empty; T(v_c) = 6.159441 at all 131 values (set by X-COP, which has f = 1 throughout),
  so argmin T is a 131-way tie. The tie is broken to the smallest value, 250 km/s, matching the frozen
  "min" rule of the non-empty case. Every regime also printed its sensitivity across the window; none
  of R1, R2, R3, R5 passes anywhere in it. R6 alone would prefer v_c >= ~323; R4 passes at every v_c.
- **R1 grading.** Graded as the four frozen keys plus the G-OUT-M3 row (twin T2's clause names it). The
  four keys alone also fail at every v_c.
- **No single v_c serves all six**, not even by sensitivity: no v_c passes R1, R2, R3 or R5.

## Twins (each must FAIL on content) and controls

| item | result |
|---|---|
| T1 v_c -> 0 (f = 1 everywhere) | FAILS R4: 0.096040 / 0.102030 > 0.0660 |
| T2 v_c -> infinity (pure Form B) | FAILS R1: +4.408 / +4.074 (= base) |
| T3 exponent 3/2 -> 1 | changes R4 canonical PASS -> FAIL (0.066492); alt 0.065993 |
| C1 cluster base | PASS: +4.4081338 / +4.0736807, X-COP +0.012893 / 0.074992 |
| C2 f = 0 identity | PASS: max |dZ| = 0, 15 keys, both footings, both h |
| C3 G11a base | PASS: chi2 199.11175882823207 / 195.82665415200586 bit for bit; m = 1.0 rows within 5e-5 |
| C4 SPARC f = 0 | PASS: 0.0540875 / 0.0537179 (committed 0.0540879 / 0.0537180, inside 1e-6) |
| C5 MW f = 0 | PASS: K_z 92.39435 / 96.97703; M1 68.677 / 69.627 |
| C6 BBN finite mu | PASS: Omega_stiff,0 = 6.852053366514e-14 (rel 6e-15); mu -> oo limit 0 by sympy |

## First-principles finding (printed, not gated; DEPARTURES_PARENT D-P5)

For a Bogoliubov condensate, Landau's critical velocity equals the sound speed (v_c = min eps(p)/p = c_s).
So v_c >= 250 km/s forces c_s >= 250 km/s, which puts a z = 3 Jeans cutoff at 8.78 h/Mpc (5.78 at
380 km/s), and the ideal-BEC T_c at the matching mass is 2.6e-16 K, not the 2.3e6 K the matching
convention assigns. In Action B, v_c is a free velocity scale and does not come out of the condensate.
The frozen R6 clause (i) was graded on its own c_s = 0 reading; this tension is reported beside it.

## Files

`R1/` (clusters), `R2/` (KiDS groups), `R35/` (SLACS, Milky Way), `R4/` (SPARC), `R6/` (BBN, Ly-alpha),
each with scripts, `.out` captures, results JSON and its own DEPARTURES; `DEPARTURES_PARENT.md`;
`QW7_TWOFLUID_BOGOLIUBOV_results.json`. `_scratch/` folders are not committed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
