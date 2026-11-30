# NEON02 RESULT: is the switch price a wall for every convex dust term? (2026-11-29)

Written by Claude (Opus 5.5) to test an idea from the first reply of Gemini's model "Neon" (its path 1a). It is not
Neon's own work. Criteria `CRITERIA.md`, sha256 4d58d6ca52bb1b6e543f1355563c2c93c895b7f271102ed581b14182af305efe,
frozen 2026-11-29T22:24:58Z, before any number of this lane. Not blind. No amendment. Cold dark energy is a gravitating
field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.
kappa = 1/2 and 5.41 FITTED. Adopts nothing.

> **Read A1 first (POST HOC, `AMENDMENTS.md`, section 8 below).** The canonical "NOT A CLASS WALL" rests on a
> zero-point shift set per cell, which is a closed potential-depth key in disguise. With one shift for every system,
> covering the record's own deepest slow cell (log M_b 11.5), the zero-point switch is SHORT in every cell on both
> footings (1.9-27 x the budget). Covering systems up to v*, it is as expensive as softening. The theorem (Part 1)
> and the tolerance (Part 3) stand.

## 1. Words

| part | canonical | alt |
|---|---|---|
| **Lane** | **SOFTENING PRICE IS A THEOREM; NOT A CLASS WALL** | **SOFTENING PRICE IS A THEOREM; THE WALL WEAKENS AND STANDS** |
| Part 1, price of a softening switch, any convex dust term | HOLDS (0 violations in 30,000; Lean exit 0) | HOLDS |
| Part 2, the zero-point switch | ZERO-POINT SWITCH PAYABLE (1 of 8 cells; cost 0.93-2.42 x CKC1's budget) | ZERO-POINT SWITCH SHORT (0 of 8; 1.04-2.69 x) |
| Part 2, how far it undercuts CKC1's U1 cost | 4.6-70.5 x cheaper | 7.7-118.7 x cheaper |
| Part 3, landing tolerance | TOLERANCE SURVIVES THE CLASS (delta_H8 1.5-3.6 %, against CKC1's delta_T2 0.9-3.5 %) | TOLERANCE SURVIVES THE CLASS (0.8-1.9 %, against 0.7-2.7 %) |
| KA1 (sympy) / KA2 (CKC1's c_in) / KA3 (CKC1's C_law) | PASS / 3.0e-7 / 1.2e-4 | PASS / 2.5e-7 / 1.2e-4 |
| MT1 (half the shift) / MT2 (an "after" function above the "before" one) / Lean twin | BITES (check iii fails) / BITES (13,606 violations) / BITES (4 errors) | same |

Priors before numbers: Part 1 HOLDS 97 %, Part 2 PAYABLE in at least one cell 40 %, tolerance survives 80 %. The
footing split is on a knife edge. The one payable cell (canonical, log M_b 10.9, k 3) is at 0.93, and the closest alt
cell is at 1.04.

**Said plainly.** Neon is right about switches that soften. For every convex dust term, changing the stiffness at
fixed charge costs at least (K N / 2)(mu_after^-2 - mu_before^-2), now a Lean-checked bound for the whole class, not
only for the quadratic. But W1 does not force a softening.

A switch can move the dust's zero point instead: its offset at zero charge goes from Q = 1 to Q = 1 + h_s, and the
stiffness stays cold. With h_s equal to the depth of the potential inside R_k, a static clock anywhere in the standing
region sits below the new zero point and carries no dust charge. That is W1's galaxy side, met with one stiffness.

The price is exactly h_s c^2 per unit of unconverted charge, about 6 v_f^2. That is 5-120 times cheaper than U1, and
about equal to CKC1's deliberately generous infall budget. So the record's "the switch has a fixed price, 5.7-242 times
the infall" (JCL1 section 5, result 3) is a property of softening switches, not of the class. What does survive is the
conclusion it was used for: the charge must still be converted to held charge to within about 1-4 %. The leftover is
then bounded by H8 instead of by its pressure, and the two bounds nearly coincide.

## 2. Part 1: the theorem (`NEON02.lean`, `neon02.py`)

For K(., chi) convex on h >= 0 with K(0) = K'(0) = 0 and H(N) = sup_h [N h - K(h)]:

- `order_rev`: if K_after <= K_before pointwise, then H_after >= H_before (Legendre order reversal; pointwise curvature
  softening implies the premise).
- `price_bound`: if K_before >= k_b h^2/2 everywhere and K_after(N/k_a) <= k_a (N/k_a)^2/2, then
  H_after - H_before >= (N^2/2)(1/k_a - 1/k_b). With k = mu^2/K this is CKC1's U1 per unit charge.
- Numeric: 10,000 random convex pairs at three charges each, with zero violations of either statement. KA1 (sympy): for
  quadratics the bound is an equality and equals U1.

## 3. Part 2: the zero-point switch (`neon02.out`, CKC1's 16 cells)

K_after(h) = (mu^2/2K)(h - h_s)^2 for h > h_s and 0 below. Its properties:
- convex, with n >= 0 (H5);
- K''_after = K''_before above h_s, so Neon's premise fails;
- `zp_value` / `zp_upper`: its transform is N h_s + N^2/(2m), so the price at fixed charge is exactly N h_s;
- the minimal shift is h_s = [Phi(R_k) - Phi(0)] / c^2, the depth inside R_k (law's field, Plummer baryons, b = 0.3 r_M).

| cell | canonical P_zp / v_f^2 | KE_max | ratio | alt P_zp / v_f^2 | KE_max | ratio |
|---|---|---|---|---|---|---|
| 9.4, k 2 | 6.67 | 2.76 | 2.42 | 6.77 | 2.51 | 2.69 |
| 9.4, k 3 | 6.42 | 3.52 | 1.82 | 6.52 | 3.20 | 2.03 |
| 10.45, k 2 | 6.26 | 4.13 | 1.52 | 6.36 | 3.75 | 1.69 |
| 10.45, k 3 | 6.01 | 5.26 | 1.14 | 6.11 | 4.78 | 1.28 |
| 10.7, k 2 | 6.16 | 4.54 | 1.36 | 6.26 | 4.13 | 1.52 |
| 10.7, k 3 | 5.91 | 5.78 | 1.02 | 6.01 | 5.26 | 1.14 |
| 10.9, k 2 | 6.08 | 4.90 | 1.24 | 6.18 | 4.46 | 1.39 |
| 10.9, k 3 | 5.83 | 6.24 | **0.93** | 5.93 | 5.68 | 1.04 |

Brackets on the baryon core, reported and not graded:
- b = 0.1 r_M (deeper centre): P_zp is 12.6-13.5 v_f^2, payable in none.
- b = 1.0 r_M (shallower centre): P_zp is 3.0-4.0 v_f^2, payable in 6 of 8 on each footing.

The verdict is therefore fragile in a specific way. Whether the zero-point switch is affordable depends mainly on how
deep the baryons' own potential is at the centre. In every case it is an order of magnitude below U1.

Check (iii) is exact: with h_s = D(0), the static excess is 0 in every cell. MT1 (h_s = D(0)/2) makes the switch look
payable in 7 / 6 of 8 cells, but leaves a static excess at the centre. That twin shows why h_s must cover the whole
depth.

## 4. Part 3: the tolerance

A leftover after a zero-point switch is cold dust inside the standing region, not hot pressure. Read against H8
(extra mass at most 0.33 / 0.19 M_b on C_law(R_k)), it may be at most 1.5-3.6 % / 0.8-1.9 % of the charge. CKC1's
pressure (T2) line gave 0.9-3.5 % / 0.7-2.7 %. So the record's conclusion that conversion must be nearly complete
survives the class. Only the reason changes: from the price to the extra-mass line.

## 5. What this does and does not change

- It changes one of JCL1's four "whatever the term" results. Result 3, the fixed price, holds for softening switches
  only. Result 2, one length, is met by the zero-point switch with one stiffness, but only because it is a switch, and a
  switch needs a carrier. An unswitched F(Q) still meets the record's offset closure: the galaxy band starts at the
  cosmic offset.
- It does not change the carrier problem. CKC1's lemmas A4 (an entropy carrier counts shocks, not crossings), B1 and B2
  (a regular single-valued clock or label cannot read a crossing) and C1-C2 (hysteresis) do not use U1, and they still
  kill the classes CKC1 tried. The front at which Q jumps by h_s was not computed.
- It does not touch the edge's static momentum (MDF1, C1), delivery (the amount that has crossed k times), or stopping
  (OUT1). Walls 1 and 3 of NEON01's reading stand. Wall 2 is unaffected.
- The door it opens a little: a per-element counter with an escaping channel (DSW1's route, which CKC1 said must take
  6-240 times the infall energy unless conversion is simultaneous) now needs about 1-3 times the generous budget
  instead.

## 6. Limits

- Newtonian, spherical, CKC1's 16 cells (z 0), Plummer baryons; CKC1's KE_max is its own deliberately generous budget.
  A realistic budget is smaller, which moves the canonical word toward SHORT.
- H8 read as extra mass on C_law(R_k) is my reading, as in CKC1's POST HOC A2.
- The zero-point switch is a member of Neon's class K(h, chi). It is not built as an action with its carrier, and its
  health at the front (the jump in Q) is not checked.

## 8. Amendment A1 (POST HOC): one shift for every system

Gemini's Neon pointed out, in its second reply, that the zero-point shift is one constant of the dust function, so it
must keep the deepest slow system inert. A per-cell shift has to read the galaxy's depth, which is the closed depth
key. `neon02_A1_posthoc.py` regrades Part 2 with one global h_s:

| global h_s | canonical | alt |
|---|---|---|
| deepest of CKC1's cells | 0.97-12.4 x KE_max, 1 / 8 payable | 1.09-13.8 x, 0 / 8 |
| **the record's deepest slow cell, log M_b 11.5** | **1.87-23.7 x, 0 / 8: SHORT** | **2.09-26.5 x, 0 / 8: SHORT** |
| a system at v* | 13.3-169 x, 0 / 8, no cheaper than U1 | 19.8-251 x, 0 / 8, no cheaper than U1 |

So the honest reading is: the softening price is a theorem for every convex dust term, and the zero-point switch
weakens the wall only for a population of galaxies narrower than the record's. Across the slow branch it does not
weaken it at all. JCL1's fixed-price result survives the class once the switch has to be one function.

## 7. Files and compute

`CRITERIA.md`, `CRITERIA_SHA256.txt`, `neon02.py` (`neon02.out`, `.json`; twins `neon02_MT1.*`, `neon02_MT2.*`),
`NEON02.lean` (`compile.txt`, exit 0), `NEON02_MUTATE.lean` (`compile_MUTATE.txt`, 4 errors, exit 1), `time_main.txt`,
`run_commands.txt`. Inputs read only: CKC1 `ckc1.json`. Compute about 3 s per Python run (`time_main.txt`), one process, nice 19;
the two Lean files compiled one at a time (not timed). A re-run after removing two unused lines gave identical output.

Adopts nothing. kappa = 1/2 and 5.41 FITTED. Rule 5 and rule 6 are rules, not solutions of the action. Not theory
closed.
