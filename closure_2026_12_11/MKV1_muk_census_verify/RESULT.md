# MKV1 RESULT — independent check of MUK_CENSUS's "1.72 autopsy"

Criteria: `FROZEN_CRITERIA.md` (5add95bddb, committed alone). Script: `mkv1_si.py` (run with
`python3 -I`), output `mkv1_si.out` / `mkv1_si.json`; every control PASSES, exit 0, peak RSS 13.7 MB.
Carl's decision (2026-12-11). Information only: adopts nothing, changes no gate word, regrades
nothing. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. No network.

## Overall word: **PARTLY CONFIRMED**

**Confirmed:** where the 1.72 came from (C1), the exact 50/29 (C2), that SPINE3's window is not a fit
(C3), the Helmholtz (Jeans) sign (C7), the owners of the 0.4/Mpc and 1e9/Mpc scales (C8), and the
crossover arithmetic (C10, but its inputs are not from the record). **Only partly confirmed:** the
claim that H is 1e3 too large (C4) and the "true mass" (C6, arithmetic only). **Refuted:** that the
0.4/Mpc carries the same slip (C5). **Not decidable from the record:** A5 (C9).

| | sub-claim | word |
|---|---|---|
| C1 | `mu_K/H = 1.72` is MUT2's chameleon `0.4/Mpc` over `H = 0.232/Mpc` | **CONFIRMED** |
| C2 | `0.4/0.232 = 50/29 = 1.7241`, which rounds to 1.72 | **CONFIRMED** (and 50/29 lies OUTSIDE SPINE3's own window, see C3) |
| C3 | SPINE3's `1.71956-1.72043` is not an independent fit | **CONFIRMED** |
| C4 | `H = 0.232/Mpc` is about 1e3 too large | **PARTLY CONFIRMED**: the size (1032x H0/c) is right. The mechanism cannot be traced: no file computes 0.232, and the proposed slip applied to the record's H gives 0.2248, not 0.232 |
| C5 | MUT2's `0.4/Mpc` is 1e3 too large from the same slip | **REFUTED** |
| C6 | the clock's true mass is `1.72 H0/c = 3.8669e-4/Mpc` (2586 Mpc) | **PARTLY CONFIRMED**: only the arithmetic. The identification has no source, because 1.72 exists only as the C1 quotient |
| C7 | `mu_K` is a Jeans (Helmholtz) wavenumber, not a Yukawa mass | **CONFIRMED** (sign from the record) |
| C8 | 0.4/Mpc is the chameleon (2.5 Mpc); 1e9/Mpc is the P9 screen stiffness (206 AU) | **CONFIRMED** |
| C9 | "A5's 'cannot be small' is FALSE at the clock's mass" | **NOT DECIDABLE FROM THE RECORD** |
| C10 | crossovers 199.8/Mpc and 1.26/Mpc | **PARTLY CONFIRMED**: the arithmetic holds; the inputs are MUK_CENSUS's own, not the record's |

## C1: origin (file:line)

- The earliest use, found with `git log --reverse -S "1.72 H"` and `-S "0.232/Mpc"`, is OWN_THEORY
  (df6c9a1cdd, 2026-12-10 06:57). `deepseek_push/OWN_THEORY_2026_12_10.md:31` reads
  `| the mu_K scale | mu_K = 0.4/Mpc = 1.72 H | MUT2 vs H = 0.232/Mpc |`, and :87 and :103 use it.
- SPINE3 inherits it. `deepseek_push/AGENTS_2026_12_10/SPINE3/FROZEN_CRITERIA_SPINE3.md:23` lists
  as inputs "MUT2's `mu_K = 0.4/Mpc` against `H = 0.232/Mpc`". `SPINE3/DEPARTURES.md:49-50` says
  "The `1.72` itself is MUT2's `mu_K = 0.4/Mpc` against `H = 0.232/Mpc` (a record input, quoted)".
  `SPINE3/spine3a_math.py:185` reads `"value": 1.72, "source": "SPINE2/SPINECLOSE record (quoted, not a fit)"`.
- Downstream: `CHAIN_CLOSE/CHAIN_CLOSE.md:52,65` (P6, a DATUM), `CHAIN1/CHAIN_LEDGER.md:310`,
  `ONESHOT/oneshot_v4.py:70` and DeepSeek's `DBI1/dbi1_term.py:252` (these last two already use
  `1.72 H0/c`).
- Outside `deepseek_push/`, no lane in `closure_*`, `campaign_fresh_gravity` or
  `fable_independent_2026` uses `mu_K = 1.72 H`, `0.232/Mpc` or `3.8669e-4`. One match is a
  coincidence: `CFG382 cfg382_MUTATE.out:5` has "cl 1.72 H_L", a cluster Gamma that has nothing to
  do with mu_K. The only mention in Claude's own record is CTS1 `DEEPSEEK_CLUES.md:42`, which says
  the slip claim was "not checked in this lane".
- MUT2's 0.4: `MUT2/member_chameleon_best.json:26` `"m": 0.4` under `"sector": "chameleon"`;
  `MUT2/REPORT.md:37` `mu = m = 0.40 /Mpc` in `V(chi)`, the potential of a separate scalar chi.
  It is not the clock's `mu_K^2 (Q-1)^2`.
- `0.232/Mpc` has **no computing source** anywhere in the repo. OWN_THEORY attributes it to "MUT2
  vs H", but no MUT2 file contains 0.232 (grep over `MUT2/`).

## C2 and C3: the rational and the window

`Fraction("0.4")/Fraction("0.232") == Fraction(50, 29)`, which is 1.7241379 and rounds to 1.72.
SPINE3's window comes from its own frozen text (`FROZEN_CRITERIA_SPINE3.md:85-86`, "the frozen
0.05 % window (`|ratio/5.41 - 1| <= 5/10000`)"). The repaired form, `DEPARTURES.md:19-23`, is
`1.72 sqrt(1 -/+ 0.0005) = [1.7195699, 1.7204299]`, reproduced here to 1e-7. That is a tolerance
on 5.41 put around the rounded 1.72; no data enter it. One new point: **the exact quotient 50/29 lies
outside that window.** It gives `N_h/N_b = 5.41 x (1.72414/1.72)^2 = 5.436`, so the window certifies
the rounded number, not the quotient it came from.

## C4: H in SI (computed from definitions, not by rerunning the source's chain)

H (km/s/Mpc) x 1e3 m/km / Mpc_m gives s^-1. Dividing by c (m/s) gives 1/m, and multiplying by
Mpc_m gives 1/Mpc.

| H | H/c [1/Mpc] | H/c [1/m] | 0.232/(H/c) |
|---|---|---|---|
| alt H0 = 67.4 (`BFG1/bfg1_g10c.py:26`) | 2.248222e-4 | 7.285991e-27 | **1031.93** |
| canonical H_Lambda = 67.4 sqrt(0.6847) = 55.7712 | 1.860327e-4 | 6.028910e-27 | **1247.09** |

- So 0.232 is about 1e3 times H0/c. **Where the slip sits:** a number of order 0.23 can only be H/c in
  units of 1e-3/Mpc (per Gpc), or H/c computed with c entered as 299.79 instead of 299792. Either way
  the factor of 1e3 is between km/s and 1e3 km/s, as MUK_CENSUS says.
- **But the proposed slip does not reproduce 0.232 from any record H.** The slip at 67.4 gives
  0.2248 (3.1 % low). 0.232 needs H0 = 69.55 km/s/Mpc, which no lane uses. No file computes 0.232,
  so the slip cannot be located at a line. Hence PARTLY CONFIRMED.

## C5: the 0.4/Mpc is not a slip

- MUT2 applies `m` directly as a per-Mpc Yukawa mass on radii in Mpc:
  `MUT2/mut2_charge.py:175` (`ker = (1 + mperMpc * rg) * exp(-mperMpc * rg)`, with `rg = xg * rM`
  from `rM_Mpc`) and :213 (the same on `m13.RG`).
- 0.4 is the lowest point of a fit grid: `MUT2/mut2_charge_ga.py:32`
  `for m in (0.4, 0.7, 1.0, 1.5, 2.0, 3.0)`. It was chosen by cluster lensing at 0.5-3 Mpc
  (`REPORT.md` mechanism paragraph: G13a outer Z +4.41 -> +0.52).
- No H, c or km enters its chain. A 2.5 Mpc range is what the fit needs, so the number is right for
  the field it belongs to.
- The defect is therefore one of **identification, not units**: a chameleon mass was divided by an
  unsourced H/c and the quotient was relabelled `mu_K/H`. "Both numbers 1e3 too large from the same
  slip" is false for the numerator. The ratio 0.4/(1.72 H0/c) = 1034 is a coincidence of size
  (2.5 Mpc against 2.6 Gpc), not one slip shared by both numbers.

## C6: the "true mass"

The arithmetic holds: `1.72 x 2.248222e-4 = 3.866942e-4/Mpc = 1.253191e-26/m`, `1/mu = 2586.02 Mpc`
(canonical 3.199763e-4/Mpc, 3125.23 Mpc). But 1.72 exists in the record only as the C1 quotient of
another field's mass and an unsourced number. Keeping the coefficient while replacing H by H0/c
gives a number with **no origin in the record**: no fit, no derivation and no datum gives
`mu_K = 1.72 H0/c`. MUK_CENSUS's own `autopsy.out` (d) calls the coefficient "FITTED, inherited
from SPINE3's P6", and P6 is exactly the quotient it has voided.

## C7: the sign

The record's static limit of action (A) is `div[mu grad u] + mu_K^2 u = 4 pi G rho`
(`DRV1/FROZEN_CRITERIA_A13.md:10`). The constant-mu case is "the Helmholtz problem
-mu Lap u - mu_K^2 u = 4 pi G rho ... well posed iff mu_K^2 < mu lambda_1" (:29-30). The operator is
indefinite, and `mu_K` acts as a Jeans-type wavenumber, not a Yukawa (screening) mass. This holds
for every mu_K, not only 1.72 H0/c.

## C8: the two other scales

- 0.4/Mpc gives 1/m = 2.5 Mpc, owned by MUT2's chameleon (C1, C5).
- 1e9/Mpc gives 1/mu = 206.2648 AU, pi/mu = 648.00 AU and pi sqrt(3)/mu = 1122.4 AU. Its owner is P9:
  `closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md:60`
  ("mu_K = 1e9 per Mpc  the dust stiffness, P9") and :71 (Carl's decision of 2026-12-03).

## C9: A5

- The record's A5 statement (`closure_2026_12_10/FPC1_first_principles_chain/FPC1_A5.lean:261`, L4)
  is evaluated only at named record values:
  - `L4_P9_ratio` (:321) at P9: 4.477591e12, reproduced here.
  - `L4_BBN_ratio` (:328) at the BBN floor: 3.538734e8.
  - `L4_KiDS_ratio` (:336) at the KiDS-host ceiling 0.063/Mpc, where the record itself finds the
    term SMALL (1.777156e-8).
- So A5 never claimed the term is large at every mu_K, and its own control already shows it small
  below 1/Mpc.
- At 1.72 H0/c, with A5's own inputs (v 220 km/s, rho_b 0.1 Msun/pc^3), the ratio is 6.695e-13.
  With MUK_CENSUS's inputs it is 11.43 / 7.03 orders small, reproduced.
- Because 1.72 H0/c is not a record value (C6), "FALSE at the clock's mass" is a statement about a
  number the record does not hold. The arithmetic is right; the verdict on A5 is not decidable from
  the record and does not contradict A5 as written.

## C10: crossovers

`mu_x = sqrt(8 pi G rho_b / DeltaPhi)` gives 199.8220/Mpc (galaxy, DeltaPhi 4e10 m^2/s^2,
rho_b 1e-21 kg/m^3) and 1.2638/Mpc (cluster, 1e12, 1e-24). Both match MUK_CENSUS to 1e-5. The four
inputs are MUK_CENSUS's own round numbers (`MUK_CENSUS/a5_compare.py`, ENVS), not record values.
The near-match of 199.8 with MK1's 198/Mpc depends on those choices.

## Consequences (reported, not graded): which mu_K each result used

| result | mu_K used | where | touched by C1? |
|---|---|---|---|
| ~1,100 AU wall (DRV1 A13, L_max = pi sqrt(3 mu_min)/mu_K) | **P9, 1e9/Mpc** gives 1122 AU (reproduced, 1122.4) | `DRV1/FROZEN_CRITERIA_A13.md:39-40` (record values P9, 8.89e6, 0.063); `drv1_a13_window.out:1`; `RESULT.md:76`; `SPINE.md:435`; removed at mu_K = 0 by DCS1 (`DCS1/RESULT.md:15`) | **NOT TOUCHED** |
| HCK1 Mars bound | **ceiling mu_K,max(P18) = 1.417e5/Mpc** found by scan; constant branch at the **BBN floor 8.89e6/Mpc**; CTS1 branch at **1.00 / 0.765/Mpc** | `HCK1_held_clock_p18/RESULT.md:17-19, 67-68` | **NOT TOUCHED** |
| CTS1 branch | **late window [0.912, 1.00]/Mpc canonical, [0.759, 0.765] alt**, a clock-time stiffness falling from >= 17/Mpc at z 2 | `CTS1_clock_time_stiffness_regrade/VERDICT.md:14, 55` | **NOT TOUCHED** |
| BBN floor | **mu_K >= 8.890e6 / 8.889e6 /Mpc** (KD1, quadratic K) | `closure_2026_12_01/KYN1_acceleration_keyed_stiffness/RESULT.md:66`; RPS1 `RESULT.md:25,52` | **NOT TOUCHED** |
| forest (FRS1) | **k* = 30/Mpc** (matter-level threshold) | `FRS1_forest_row_split_law/NUM_RESULT.md:12` | **NOT TOUCHED** |
| Jeans / coldness | **mu_K >= 198/Mpc** (MK1, cold by z 3400) | `closure_2026_11_10/CLS1_cluster_state_in_action/RESULT.md:10` | **NOT TOUCHED** |
| KiDS-host ceiling | **mu_K <= 0.063/Mpc** (RPS1) | `RPS1/RESULT.md:25`; `FPC1_A5.lean:304` | **NOT TOUCHED** |
| P6 / share-as-horizon-charge, SPINE3 `lambda_*`, CHAIN_CLOSE P6, CHAIN1 row | **mu_K/H = 1.72** (the quotient) | `SPINE3/RESULT.md:44,61`; `CHAIN_CLOSE.md:52,65`; `CHAIN1/CHAIN_LEDGER.md:310` (all DeepSeek) | **TOUCHED** (the datum has no physical source; CHAIN_CLOSE already STRUCK P6) |
| DeepSeek lanes using 1.72 H0/c (ONESHOT v4, DeepSeek DBI1, MUK_CENSUS A5) | **1.72 H0/c** | `ONESHOT/oneshot_v4.py:70`; `DBI1/dbi1_term.py:252` | **TOUCHED** (C6: the input has no record source) |

Every mu_K-dependent result in Claude's own record (`closure_*`) uses a stiffness value that was
bounded or adopted on its own: P9, the BBN floor, 198, 30, 1.00/0.765, 0.063, or the 1.417e5
ceiling. **None uses 1.72 H or 0.232.** The 1.72 and its consequences live only in the DeepSeek
chain (OWN_THEORY -> SPINE3 -> CHAIN_CLOSE P6). The record's mu_K values themselves span 0.063 to
1e9/Mpc, and every one of them is 160 to 2.6e12 times above 1.72 H0/c (`mkv1_si.out`, consequence
scales).

## Controls

- K1 units: 1 Mpc/AU and c/(100 km/s/Mpc) PASS.
- K2: a planted c-slip gives a factor of exactly 1000.0; a planted /m-for-/Mpc read gives
  3.0857e22. Both are flagged.
- K3: the 50/29 assert PASSES.
- C4's refutation band [100, 10000] is not entered (1031.9).
