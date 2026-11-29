# GLR1 RESULT: the held charge after a galaxy loses baryons (2026-11-21)

Scratch lane, untracked (commit freeze until Gaia DR4); nothing committed or pushed; nothing downloaded; no existing file
edited (DG1's grader is a modified copy here). Criteria `FROZEN_CRITERIA.md`, sha256
0b5cc1d5ead57197f29c80d5a7a90a1c1ecb729e795307738f876150d4bb3eff, frozen 2026-11-22T04:12:11Z (UTC) before any script or
number (`FROZEN_SHA256.txt`). The derivation sketch was done by hand before freezing (disclosed there). Four amendments
(`AMENDMENTS.md`): A1 before any number; A2-A4 POST HOC, written after probe runs of the shell code, before any table,
gate or Part B number. Cold dark energy is a gravitating field component, never a particle. Footings canonical
a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.

## 1. Words (canonical = alt on every line)

| reading | word |
|---|---|
| **Lane word as frozen** | **NO VERDICT**: known answers KA-S2, KA-T and KA-T2 fail (all three belong to the fast, impulsive edge) |
| Derived response (slow loss) | **DERIVED: PUFF (EXACT)**. The inner profile becomes the law for the kept baryons. Rests on KA-D, KA-S1 (under A4) and KA-S3, which pass |
| Derived response (fast loss) | PUFF IN THE MEAN, NOT SETTLED (frozen test 1.000 / 1.000). It is derivable only up to the first shell crossing (section 3) |
| DG1 gates, slow edge PF | FAILS: G1 FAIL HIGH (UFD, bright M31), G2 / G3 NOT EVALUABLE, G4a PASS, G4b FAIL, G5 FAIL |
| DG1 gates, fast edge PI | FAILS: G1 FAIL HIGH, G2 / G3 FAIL with power 0.82-0.89, G4a PASS, G4b FAIL, G5 FAIL |
| DG1-rule label over PF and PI (stands only behind the failed KAs) | **HISTORY DOES NOT CLOSE THEM** |
| Consequence | **NR's CLASS-LEVEL SUCCESS IS LOST** on both edges |
| MUTATE M1 (ratchet flipped) | BITES: no held equilibrium in the derivation; impulsive test NOT PUFF (0.860 / 0.566) |
| MUTATE M2 (M_in in place of M_kept) | BITES: PF becomes NR exactly; G1 shifts -0.63 / -0.33 / -0.29 dex; word STALL |
| Part B | SIGN RIGHT; SIZE runs from NO EFFECT to HURTS across the bracket; DEGENERATE WITH F_b |

Said plainly:
- Gas loss does not leave extra held charge behind. If the loss is slow, the charge re-stands on the law for the baryons
  that stayed. If it is fast, the charge is thrown out even further. Either way the hosted dwarfs' +0.3 to +0.6 dex
  excess is not explained by gas loss.
- DG1's no-response edge closed the class offsets only because it kept charge that ACT2's held state does not keep.

## 2. The derivation (`glr1_derive.out`; sympy residuals 0)

- **D1. There is a dynamical equation.** The Bernoulli definition h = -(phi_t + v^2/2 + Phi), v = grad phi, gives
  Euler: D_t v = -grad(h + Phi), with residual 0 in 3D. h is re-solved from N at every instant, but N moves at finite
  speed (ACT2's continuity).
- **D2. The push.** With mu_in -> 0, Gauss on div P = N gives K P_r = G Q(<r)/r^2. So the clock pushes outward with
  A = a0 s/(1 - s), where s = G Q(<r)/(r^2 a0). The push depends only on the held charge enclosed.
- **D3. The shell equation is conservative:**
  r'' = a0 s/(1 - s) - G (M_b(<r) + Q(<r))/r^2. The push is -dE_W/dr, with E_W = Int r^2 w(s) dr and
  w = -s - ln(1 - s) (ACT2 E3's functional).
- **D4. Static balance is the law, and it is unique.** s^2 + s y - y = 0 has one positive root, which is law S
  (rows 4.1 and 4.3, T2). For point-mass baryons, r_eq = r_M sqrt(X (1 + X)).
- **D5. Stable and ordered.** dF/dr = -2/(X^(5/2) sqrt(1 + X)) < 0, and dr_eq/dX > 0. With Plummer baryons the same
  holds for log m from -6 to 6.
- **D6. The key equation.** Lose baryons to f M_b and every shell moves out:

      r_eq' / r_eq = sqrt((X + f) / (f (1 + X)))

  The ratio tends to 1 for X << 1 and to 1/sqrt(f) for X >> 1. So the outer edge moves out by 1/sqrt(f), as the outside
  suggestion said. Inside, the profile is the law for the kept baryons, by D4's uniqueness.
- **D7. The ratchet.** mu_K(n) = mu_in for every n >= k, and D_t n >= 0. An element that re-crosses outward stays held.
  The ratchet never undoes the held state.
- **D8. Timescale.** For point-mass baryons, T_osc / t_circ = sqrt(X/2). At a dwarf's r_1/2 this is 0.7-7.8 circular
  periods (log y 0 to -4). Illustrative dwarfs: T_osc = 400 Myr (ultra-faint-like), 670 Myr (classical-like) and 455 Myr
  (Fornax-like), the same on both footings.
- **A3 (post hoc, reported).** Under instantaneous loss at fixed enclosed charge, a shell is unbound if
  f < f_crit(X) = sqrt(X (1 + X)) sqrt(X) atanh(1/sqrt(1 + X)) - X. f_crit runs from 0 (X -> 0) to 1/3 (X -> oo).
  P1's central L (5.7-77) puts deep-MOND dwarfs well below 1/3.

## 3. The shell runs (`glr1_shells.out`)

**Slow edge.** KA-S3 ramps the loss over 50 T_osc (f = 0.1). The charge inside R12 then equals the law for the kept
baryons to within -0.0019, -0.0041 and +0.0004. NR would be +1.98, +0.91 and +0.03. **PF is reproduced dynamically.**

**Fast edge.** The frozen impulsive test reads PUFF IN THE MEAN: the median radius moved out in 1.000 of cells, and the
charge inside R12 fell in 1.000. The charge inside R12 falls below even the slow edge. Qbar / Q_NR divided by Q_PF / Q_NR
in log is about 2 for log c0y <= 1, and larger above that.

The fast edge is not derivable to the end:
- Energy is conserved to 1e-7 to 1e-4 up to the first moment some shell's s reaches 1. That is ACT2's solvability edge
  (C4).
- s reaches 1 only after shells cross. A crossing is a caustic of the clock flow, where ACT2 fixes nothing.
- This happens in 154 of 272 loss cells. The first crossing comes at a median of 6.4 Tdyn.
- Before that first crossing, the charge inside R12 is already 0.24 of PF's (median; range 0.002-1.16).
- This is why KA-S2 fails (drift up to 2.5e2) and the table is not smooth (KA-T is off by up to 0.24 dex).
- KA-T2 fails because escaping shells make Qbar depend on the averaging window.
- At log c0y >= 4.5 the table is unreliable even at f = 1, where it reads -0.66. No dwarf draw lands there: none fell
  above the table, and 15,179 of 747,624 fell below it.

## 4. DG1's gates (`glr1_grade.out`)

The copy reproduces DG1's KA1-KA5 and DG1's per-system P_NR (0.0 difference over 57 rows per footing).

| gate | PF canonical / alt | PI canonical / alt |
|---|---|---|
| G1 MW ultra-faint | +0.584 [+0.380, +0.841] / +0.546: FAIL HIGH | +1.280 / +1.252: FAIL HIGH |
| G1 bright M31 | +0.367 [+0.115, +0.584] / +0.325: FAIL HIGH | +0.640 / +0.606: FAIL HIGH |
| G1 MW classical | +0.281 [-0.015, +0.573] / +0.241: PASS | +0.445 / +0.410: PASS |
| G2, G3m, G3r | NOT EVALUABLE: P = 0 for every gas-free graded row | S -0.18 / +0.05 / -0.14 (p 0.87 / 0.38 / 0.81): FAIL, power 0.82-0.89 |
| G4a LG field | -0.034 / -0.071: PASS | +0.012 / -0.023: PASS |
| G4b | +0.517 / +0.481: FAIL | +1.338 / +1.313: FAIL |
| G5 | L need infinite in every class: FAIL | same: FAIL |
| NR (DG1, reproduced) | G1 -0.045 / +0.037 / -0.010: PASS | |

- PF's G1 is RB2's "before history" exactly. History cannot move a gas-free dwarf on the slow edge.
- PI makes the dwarfs worse: their charge is lost, so the residual rises.
- L-sensitivity (reported): PF does not change. PI's ultra-faint median runs +0.87 to +1.78 across P1's L edges.

## 5. Part B (`glr1_partB.out`)

- **No retention law on the record.** The grep finds no f_kept(M_b) for galaxies; the record holds F_b constant. So
  f_kept ~ M_b^alpha with alpha in {0.25, 0.325, 0.40} is an OUTSIDE ASSUMPTION.
- **RRG1's slope.** b = 0.1352 / 0.1304 (canonical, k = 2 / 3) and 0.1348 / 0.1298 (alt).
- **The shift.** b' = b - alpha e, where e is how strongly the charge inside R_k follows X_s:
  - e1 (RTN1's own infall): 0 to 0.289. It gives NO EFFECT, or a b' of +0.06 to +0.014, which HELPS or FLATTENS at
    alpha 0.40.
  - e2 (RRG1's NFW layout): about 0.69-0.72. It gives b' = -0.04 / -0.10 / -0.15: it overshoots, so HELPS, HELPS, HURTS.
  - e3 = 1: -0.11 / -0.19 / -0.27. It HELPS, then HURTS.
- **Sign right.** A positive alpha gives low-mass galaxies more charge per kept baryon, so it raises s_k where it is short.
- **Size not fixed.** The alpha that flattens is 0.19 on e2, 0.13 on e3 and 0.45-0.47 on e1. It depends entirely on e.
- **Degenerate with F_b.** The fix enters only through X_s = 5.41 / f_kept. It is RRG1's assumed F_b made mass-dependent.
  The implied X_s at log M_b 8 is 224-498 M_b (f_kept 0.011-0.024). GAS1 / B.R16 already exclude F_b = 0.0909 as a fix.

## 6. Hand estimate (frozen section 8)

- **HIT:** derived PUFF; PF G2 / G3 NOT EVALUABLE, G4a PASS, G5 FAIL, PF FAILS; PI G1 ultra-faint FAIL HIGH, classical
  PASS, G2 FAIL, PI FAILS; lane DG1-label; consequence LOST; M1 and M2 bite; Part B.
- **MISS:** PF's G1 is FAIL HIGH in only 2 of 3 classes (MW classical's interval contains 0). PI's P is not 30-60 % of
  NR's: it is negative.
- Not foreseen: the fast edge leaves the solvable domain after the first shell crossing.

## 7. Limits

- Newtonian, spherical, mu_in -> 0. The held fluid has no angular momentum (potential flow). Stars are held at today's
  scale.
- The standing premise (the charge stood before the loss) is carried from DG1, not derived.
- The fast edge after the first crossing depends on ACT2's equal-weight multi-stream choice. It hits the s = 1 edge.
- The PI grading stands only behind the failed KAs. The slow-edge result does not depend on the shell table.

## 8. Re-run (from the lane folder; CPU, one thread, under 2 GB, about 8 minutes in all)

    nice -n 19 python3 -I -B glr1_derive.py
    nice -n 19 python3 -I -B glr1_derive.py MUTATE
    nice -n 19 python3 -I -B glr1_shells.py              # writes glr1_shells.npz, needed by the grader (~3.5 min)
    nice -n 19 python3 -I -B glr1_shells.py --mutate     # ~3.5 min
    nice -n 19 python3 -I -B glr1_grade.py               # needs glr1_shells.npz
    nice -n 19 python3 -I -B glr1_grade.py --mutate      # needs glr1_grade.json
    nice -n 19 python3 -I -B glr1_partB.py

Adopts nothing. Scorecard untouched. Nothing committed. kappa = 1/2 FITTED; not theory closed.
