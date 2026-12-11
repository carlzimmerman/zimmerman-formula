**FDP1 verdict: BUDGET UNPAYABLE on both footings, and TRANSFER FORBIDDEN by action (A) in the proved class.**
- **The bill cannot be paid at z 0.** Model U's regions would need more cold than the whole field holds: E = 0.481 /
  0.595 against A = 0.343. FXG11's feasible cell (0.217 / 0.305) mixed a z 0.3 node with a z 0 mass function.
- **G11a fails with or without the depletion** (129.34 / 97.36, line 73.68; G1M +5.6 / +3.9 sigma).
- **The rows that see only the field pass.** CMB lensing passes G-H5c and G-H5a, G-H6 passes, and the late window is
  kept.
- **Action (A) cannot move the charge in the needed direction.** Under linear response the cold is pushed outward
  relative to the baryons, so a region's charge factor is f <= 1. U needs 1.6 to 2.6.

# FDP1 RESULT: can the universe pay Model U's bill? (2026-12-10)

Carl's decision (2026-12-10): push every lane; frozen data tests decide; the answer is what is certified in Lean.
- **Criteria:** `FROZEN_CRITERIA.md` (d8fe4b59a8), committed alone first.
- **Code:** `fdp1.py` (b74fb17773) and `fdp1_g11a.py` (cc1bf79e7f, fixes 1b4670ad37 and 584b085be2).
- **Departures:** D1-D6 in `DEPARTURES.md`.
- **Outputs:** `fdp1.json` / `.out` (`run_main.txt`), `fdp1_MUTATE.*`, `fdp1_g11a.json` / `.out` (`run_g11a.txt`).
- **Lean:** `FDP1.lean`, `FDP1_MUTATE.lean`, `build_fdp1.sh`; outputs `FDP1_lean.out` and `FDP1_MUTATE_lean.out`.

**Information only: adopts nothing, changes no gate word.** kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.
Cold dark energy is a gravitating field component. No network. Record harnesses were exec'd read-only, and no other
lane's file was written (git status of FXG11, CTS1 and CFG556 is clean).

## (1) The budget, re-derived

**K0.** FXG11 A2's own cell is reproduced exactly (rel 0): E 0.2175 / 0.3047, A 0.3432, D 0.634 / 0.888. That cell
uses:
- CFG556's halo model: Tinker08 at z 0, with M_ta the mass inside the radius where the mean is 11.81 times the cosmic
  mean;
- the record's accounting, region = (1 + 1/5.41) X M_b;
- f = Mph(x_ta)/X with x_ta ~ M_b^(-1/6), anchored at the KiDS bin-1 node (z 0.3);
- M_min = bin 1's region.

**Audit.**
- **Region volume.** Regions above M_min fill 5.6 % of the volume. At the grid minimum F_ta = 1.04 > 1, because
  turnaround regions overlap; the primary cell is below that.
- **f is not above 1 everywhere.** It runs from 0.42 to 2.31 (canonical). Regions above M_b 2.5e12 / 4.5e12 Msun have
  f < 1, so U lowers their charge against the share X (FXG13 A2's cluster chain compares U with a baryon-scaled record cold instead, and there U raises it). Those regions
  supply -0.030 / -0.017 of E.
- **The cell mixes epochs.** It puts a z 0.3 x_ta on a z 0 mass function.

**Redshift, on the consistent rule.** At fixed mass the comoving r_ta is fixed, so x_ta = r_ta / r_M grows as a (Lean
`xta_scaling`).

| z | 0 | 0.3 | 0.5 | 0.75 | 1 | 1.5 | 2 | 3 | 4 |
|---|---|---|---|---|---|---|---|---|---|
| E canonical | **+0.481** | +0.234 | +0.138 | +0.061 | +0.015 | -0.026 | -0.033 | -0.018 | -0.006 |
| E alt | **+0.595** | +0.313 | +0.201 | +0.109 | +0.052 | -0.005 | -0.021 | -0.015 | -0.005 |
| A (outside) | 0.343 | 0.438 | 0.501 | 0.577 | 0.646 | 0.764 | 0.851 | 0.951 | 0.987 |
| D canonical / alt | **1.40 / 1.73** | 0.53 / 0.72 | 0.27 / 0.40 | 0.11 / 0.19 | 0.02 / 0.08 | <0 | <0 | <0 | <0 |

- **When the bill comes due.** The excess appears late: z_x = 1.12 / 1.43, or 2.03 / 2.45 with Delta_ta 5.55. That is
  long after recombination, so G14's share there is untouched.
- **It is not payable today.** At z 0, E > A on both footings: the field would need negative cold charge (Lean
  `field_negative_iff`, `budget_z0`). The word is **INFEASIBLE AT z = 0**.
- **Before z_x the sign reverses.** U's regions hold less than X there, and the field is enriched. At the
  Lyman-alpha epoch, z 2-4, D = -0.038 / -0.019 / -0.006 canonical.

## (2) Does action (A) allow the transfer? TRANSFER FORBIDDEN (linear response); NOT DECIDED beyond it

**Hypotheses** (the record's proved 1+1 equations, DJN1 / CTS1):
- cold flow: d_x a_c = -K(rho_b + rho) + (W'' - K) P_x;
- baryons: d_x g_b = -K(rho_b + N), with N = rho + P_x;
- the lock: rho = -(m/K) S, for any m > 0, including m(theta);
- S_x = W'(P).

**Certified** (`FDP1.lean`, 25 theorems, standard axioms only, no unfinished proof):

| theorem | statement |
|---|---|
| `source_difference` | d_x(a_c - g_b) = K P_x + (W'' - K) P_x |
| `relative_accel` | with linear response (W' = K P) and a symmetric region, a_c - g_b = K P = S_x = -(K/m) rho_x |
| `relative_outward` | if the cold density falls outward at the edge, the cold is pushed outward relative to the baryons |
| `flux_bound` | with a comoving start, N >= 0 and a relative acceleration >= 0 at every step, the charge inside the baryons' Lagrangian edge never exceeds its start |
| `factor_le_one` | so f <= 1 |
| `free_fall_zero` | on the free branch, no relative flux |
| `held_frozen` | in held zones, no flux |
| `need_gt_one`, `u_unreachable` | U needs f = 1.61 to 2.55 > 1 in every bin |

**Reading.** In this class the charge can only fall behind the baryons. A region therefore cannot gather more than its
cosmic charge per baryon, and the record's f = 1 is the ceiling.

**Beyond linear response** (W'' != K), the extra term (W'' - K) P_x takes either sign (`beyond_linear_witness`). That
class is **NOT DECIDED**.

**Limits.** 1+1 weak field. A symmetric region (the integration constant is 0). Nothing past the first fold.

MUTATE twin: the lock's sign is flipped, and the twin fails (exit 1).

## (3) Rows that see the depleted field

**Layout.** U's extra goes inside r_ta (isothermal). The same mass comes from a uniform shell r_ta..R_d sized so the
shells take D of the field. There are two brackets:
- tight: D = 1;
- wide: 2 R_d.

**(3a) G11a, galaxy-galaxy lensing at 1 Mpc and beyond.** FXG11 A2's harness; the shell is applied to lenses and
neighbours alike, with D at z 0.3. The registered cell is KRR W1 (line 73.68).

| cell | canonical chi2 | canonical G1M | alt chi2 | alt G1M |
|---|---|---|---|---|
| U, no depletion (K0 = A2, exact) | 128.90 | +5.6 s | 96.25 | +4.0 s |
| **U + depletion, primary** | **129.34** | +5.6 s | **97.36** | +3.9 s |
| U + depletion, tight / wide | 130.95 / 128.82 | +5.5 / +5.6 s | 98.43 / 96.19 | +3.9 / +4.0 s |
| U + (a0) + depletion | 94.42 | +1.6 s | 81.24 (every group inside, chi2 above the line) | +1.1 s |
| raw D7 W1, U + depletion | 69.11, G3M -3.8 s | +0.0 s | 69.46, G3M -3.9 s | -0.0 s |

**G11a FAILS / FAILS.** G1M (the 1 Mpc group) is outside 2 sigma on both footings, and it already was without the
depletion. The depletion changes chi2 by +0.4 to +2.
- The shell starts at r_ta and only lowers the ESD beyond it.
- The KRR model is already low there, so the depletion makes it slightly worse.
- MUTATE (shell sign flipped) moves chi2 to 128.54 / 95.29: it bites.

**(3b) CMB lensing.** CTS1 A1's harness: GL1 `limber_n` with n = 4 and PR4 `best_amp_chi2`. The halo-model ratio
P_U/P_rec is put on the harness's linear P. Line 4.0; 3 sigma_A = 7.2 %.

| footing | primary | tight | wide |
|---|---|---|---|
| canonical | dchi2 0.38, amplitude +1.20 % (+0.50 s) | 0.08, +0.36 % | 0.57, +2.80 % (+1.16 s) |
| alt | dchi2 0.27, amplitude +0.70 % (+0.29 s) | 0.05, +0.17 % | 0.44, +1.67 % |

**G-H5c and G-H5a PASS / PASS** in every bracket.
- The power ratio falls below 1 at z >= 1: P_U/P_rec = 0.78 at k = 1 h/Mpc, z 1 (canonical). There U's regions hold
  less than X, and that is where the CMB lensing kernel peaks.
- MUTATE (no compensating shell) gives +8.0 %, +3.3 sigma_A. G-H5a fails, so the MUTATE bites; compensation matters.

**(3c) G-H6.** T^2(1 h/Mpc, z 0) = 1.386 / 1.571, and sigma8 rises by 1.0 % / 3.5 % (wide bracket 5.0 % / 10.0 %).
**PASSES / PASSES**, but the row is one-sided and has no upper line on record. These z 0 numbers are formal, since the
field is infeasible there (D3).

**(3d) Late window.** Both ends, with the depletion multiplied in, pass G-H5c, G-H5a and G-H6 on both footings:
**WINDOW KEPT / WINDOW KEPT**. K: without the depletion the ends reproduce `cts1_a1.json` exactly.

**(3e) NOT EVALUABLE** (no harness or data on disk):
- ISW: the depletion is compensated within R_d of a few Mpc (argued small).
- fsigma8 / RSD.
- KiDS cosmic-shear S8: the 1 % to 10 % sigma8 rise has nothing on disk to be graded against.
- Void lensing and void profiles.
- The Lyman-alpha forest: there U enriches the field slightly (D -0.04 to -0.01).

## Words

| | canonical | alt |
|---|---|---|
| budget timing | LATE (z_x 1.12) | LATE (z_x 1.43) |
| feasibility | INFEASIBLE AT z = 0 (D 1.40) | INFEASIBLE AT z = 0 (D 1.73) |
| G11a with the depletion | FAILS (fails without the depletion too) | FAILS (fails without the depletion too) |
| G-H5c / G-H5a / G-H6 | PASS / PASS / PASS | PASS / PASS / PASS |
| late window | KEPT | KEPT |
| **budget word** | **BUDGET UNPAYABLE (budget infeasible at z 0; G11a, which fails without the depletion too)** | **same** |
| **transfer word (one for both)** | **TRANSFER FORBIDDEN** (linear response, any m > 0); NOT DECIDED beyond it | |

All are checked in Lean `budget_unpayable` and `transfer_forbidden`.

**FXG13 A2 (landed during this lane, d2c77912ea).**
- On ZN4's cluster chain, U supplies G-OUT-M3 on both footings.
- But it breaks other keys: 9 of 15 kept canonical (base 12), 7 and 6 alt. X-COP FAILS.
- With FDP1 this makes three independent strikes against U: G11a, the budget at z 0, and transport under (A). Only the
  cluster outer key moves toward it.

## Controls

| control | result |
|---|---|
| K0 budget | rel 0 |
| Tinker at z 0 | exact |
| record profile total | 1e-5 |
| dU = 0 gives ratio 1 | 0 |
| compensation \|dI(1e-3)\| | 3.7e-6 |
| dust lensing reference | dchi2 3.7e-11 |
| window ends | exact |
| K0 G11a U / U + (a0) | rel 0, both footings |
| MUTATE no-shell | dI 0.31 / 0.41, bites |
| MUTATE shell sign | bites |
| Lean MUTATE | exit 1 |
| Lean | exit 0; 25 theorems on [propext, Classical.choice, Quot.sound] or none; zero errors |
| Machine | 21 s + 351 s; peak RSS 0.73 / 1.67 GB |

## Correction (A1, 2026-12-10)

FDP1 A1 (`A1/RESULT.md`) proves the exact Bernoulli identity a_c - g = S_x from S's definition. With the lock this gives
a_c - g = -(K/m) rho_x for **any W**: the term (W'' - K) P_x integrates into S_x, and no symmetry constant is needed.
So section (2)'s "beyond linear response NOT DECIDED" is superseded. TRANSFER FORBIDDEN holds for any W, with m uniform
in space at each instant. The other words are unchanged. The Lean statements above remain true as stated.
