# OCS1 FROZEN CRITERIA: outside-charge-class construction from the record's clues

2026-12-10. Committed alone, after `STEP0_FAMILIES.md` and `CLUES.md` and before any script or number. Carl's decisions
(2026-12-10): (1) look outside the conserved-charge class, (2) build the theory ourselves, (3) build it from the record's
clues. kappa = 1/2 and 5.41 FITTED. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m s^-2, never pooled. Cold dark
energy is a gravitating field component. **Information only. Adopts nothing. Changes no gate word.** No fetch; sympy and
stored numbers only.

**Not blind.** The author read FLH1, DEC1, QX29, G11R1, SOC1 and LAW2 before writing this. Prior: CLUES CONTRADICT 75 %,
ONE ACTION FORCED 10 %, NOT EVALUABLE 15 %.

## Q1. Frame classification (sympy, 1+1 weak field; footing-independent, because a0 enters only W)

The law term is -P a[U] - W(P). The acceleration of each frame is:

| frame | a[U] |
|---|---|
| F1 clock | a = d_x psi, with psi = Phi - xi_t - xi_x^2/2 |
| F2 the share's potential flow | a = d_x(Phi + phi_t + phi_x^2/2), with the share L = -sigma(phi_t + phi_x^2/2 + Phi) |
| F3 independent frame | velocity field v, a = Phi_x + v_t + v v_x |
| F4 fixed frame | a = Phi_x |

The share is the dust in F2's form in every frame. For each frame:

- **(i) CLASS.** Compute X = Phi_xx/K - rho_b, the Poisson source beyond the baryons. For every field that enters only
  through derivatives, compute the Noether charge N = dL/df_t - D_x dL/df_tx. The frame reads **IN CLASS** if
  X - (sum of N) - sigma_terms reduces to 0, or if the polarisation part -P_x sits inside a charge. Otherwise it reads
  **OUTSIDE**.
- **(ii) EMPTY.** The frame reads **EMPTY** if P's source is linear and homogeneous in P across the frame's own equations.
  That means P = 0 on FRW persists, judged by the frame field's Euler-Lagrange equation evaluated at P = 0. A frame with
  no own field (F4) instead reads **BIANCHI-BREAK**: a fixed frame breaks diffeomorphism invariance (DEC1 S3 cited, not
  recomputed).
- **(iii) HEALTH (static).** After eliminating P (a Legendre transform), the reduced F(g) must have F' > 0 and F'' > 0
  for g > 0. That makes the static problem elliptic.
- **c_T = c.** The tensor sector is GR's in every frame, and the polarisation has no curvature coupling. Graded PASSES
  by construction; no number.

## Q2. Rows, per footing (the construction = the best frame from Q1, with MUT2's S and chameleon)

| row | how graded | line |
|---|---|---|
| G0b-OUT | DERIVES BOTH if some frame is OUTSIDE and not EMPTY or BIANCHI-BREAK, and G10a below PASSES with the share present. DERIVES GALAXY ONLY if such a frame exists but G10a FAILS with the share present. FAILS if no frame is both OUTSIDE and non-empty. NOT EVALUABLE if Q1 cannot be computed | words |
| G10a (share present, free phantom) | FLH1 A1 gathered / demand, `flh1_posthoc_A1.json`. Most favourable reading = the minimum over the 12 cells of snapshot-ramp, snapshot-once, phase-mixed-ramp and phase-mixed-once. PASSES only if that minimum is <= the line **and** all 12 cells are <= the line in that reading | 0.345 (canonical) / 0.215 (alt), DEC1 N19 |
| Jeans escape | constant mu window = [max lower line, min cap] from `flh1_numbers.json` `lines`. EMPTY if the minimum cap is below the forest line 17.0 | — |
| G10c | carried: the static law is form B's; RAW10 HUD -0.507 / -0.545, AGC -0.727 / -0.765 (FRZ1 row) | FAILS unless >= -0.10 |
| G11a | bare law on the isolated lens 113.7 / 126.8; best additive layout 98.7 / 95.1 (G11R1) | chi2 <= 73.7 |
| G13a | MUT2 chameleon carried, Z +0.52 / +0.38 OUTER | Z <= 2 |
| G1 / G3 / G4 / G5 / G9 | carried from MUT2 (same S, same tensor sector) | carried words |
| G2 | MUT2's S carried | carried |
| G14 | <rho_pol> = 0 exactly (a total divergence over a periodic volume, checked in sympy); the share 5.41 FITTED to the CMB | PASSES by construction |
| G10b / G10d / G12 / G6 | inherit the gathered share. NOT GRADED if G10a FAILS | — |

Count of other gates touched: these rows against CLOSURE_SHEET (`closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md`).

## Q3. Contradiction rule

The lane word is **CLUES CONTRADICT** if Q1 gives no frame that is OUTSIDE and non-empty, **or** if G10a FAILS with the
share present while the Jeans window is EMPTY. The pair is named from the failing legs:

- **pair A:** C1 (no-go) x C3+C4 (counted once with a cold share). The record's numbers are the evidence.
- **pair B:** G10c x C7 (WEP). Carried words: LAW2 rule 0, SOC1 hold-out FAILS.
- **pair C:** G11a x C8. G11R1's best 98.7 / 95.1 is above 73.7.

Pairs B and C are carried words, printed beside; only pair A is computed here. The lane word is **ONE ACTION FORCED** if
G0b-OUT = DERIVES BOTH and no pair is triggered.

## LCDM beside (like for like, carried)

- G0b: no law (the halo comes from a particle; the share is FITTED).
- G10a: -0.05 against form B's -0.003 (LAW2).
- G10c: FAILS LOW; AGC 114905 not allowed (LAW2).
- G11a: chi2 8954 (LAW2 line 72).
- G13a: Z -1.09 / -1.30, FRAGILE.
- G14: PASSES.
- Health and Cassini: PASS.

## Controls

- **K0:** F1 must read IN CLASS, with X - N = 0 identically (reproduces ZBS2 / FLH1 KJ).
- **K-plant:**
  - (a) GR + share only (no law) must read "no phantom" (X = sigma).
  - (b) F3 plus a planted term lambda*v*s(x), with s(x) a fixed function: an explicit source that does not vanish at
    P = 0. It must read OUTSIDE and NOT EMPTY.
- **MUTATE:**
  - In K0, remove xi_t from psi (the law off the clock). The word must flip to OUTSIDE.
  - Separately, raise the G10a line to 2.0. The G10a word must flip to PASSES.
- **K-num:** the JSON values must match FLH1's RESULT text (2.80 / 21.46, 2.22 / 16.98, forest 17.02, BBN 8.89e6) to
  1e-2 relative.
- **Lean:** `OCS1.lean` (Q1 skeleton identities plus the inequalities of pair A and G11a) must exit 0. `OCS1_MUTATE.lean`
  (claims the Jeans window non-empty) must exit 1.

Outputs: `ocs1.py` -> `ocs1.out` / `ocs1.json`; `ocs1.py --mutate` -> `ocs1_MUTATE.out` / `ocs1_MUTATE.json`. Any change
after this commit goes in `DEPARTURES.md`.
