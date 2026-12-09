# R6CONV — rule 6's charge from a caustic conversion member

2026-12-09. Lane R6CONV. **Adopts nothing. Changes no gate word. Information and candidate physics
only.** kappa = 1/2 and X = 5.41 are FITTED; footings canonical (a0 = 9.3603e-11 m/s^2) and alt
(1.1312e-10 m/s^2) are never pooled. No network. Nothing written outside
`deepseek_push/AGENTS_2026_12_09/R6CONV/`. Every number below is produced by
`r6conv_budget.py` (from `CSD1/csd1_grade.json`) or `r6conv_shells.py` (a faithful copy of FLD1's
shell integrator), or is copied from a committed file named beside it.

**Word: NO-GO.** The member is constructible; it cannot deliver the charge. The delivered fraction
is **3.4e-8 to 8.2e-6** on canonical and **3.4e-8 to 8.0e-6** on alt at z = 0 (median 1.5e-6 on
both), against the 1.0 rule 6 needs; the most favourable of all 36 cells (log M_b 11.5 at z 4.4, where
the demand is smallest) reaches 3.1e-4 / 2.9e-4, still 3.5 orders short. Two independent obstructions
are exact and named in section 6, and a third counting obstruction (the 5.41 budget) closes the
creation branch independently of the energy.

## 1. What rule 6 needs, and what the record already delivers

Rule 6 (`closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md`, [Q09]) puts the
law's own halo, unscaled, inside the third caustic R_3. The charge that halo needs at R_3 is
C_law(R_3); CSD1 computes it as the law's phantom mass
M_ph(R) = R^2 [g_law(G M_b R/(R^2+eps^2)^{3/2}) - G M_b R/(R^2+eps^2)^{3/2}] / G,
cached per cell as `Claw` in `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/csd1_grade.json`.
This lane recomputes it from FLD1's formula and matches CSD1 to **1.3e-4** on every cell
(`recompute_rel_err_max`), so the input is understood, not trusted blindly.

| what | value | source |
|---|---|---|
| charge needed inside R_3, C_law(R_3)/M_b, z = 0 | 7.23 to 28.45 (can) / 7.99 to 31.33 (alt) | CSD1 `Claw`, this lane's table |
| the clock's own flow, D_3 = Q_flow/C_law | 0.0095 to 0.0681 (can) / 0.0086 to 0.0616 (alt) | CSD1 RESULT §2a; FORM6 [Q14] "1 to 7 % (2 to 12 % seeded)" |
| exchange simulated end to end, retained fraction | 0.1654 median, 0.2430 max (can) / 0.1511, 0.2213 (alt) | TFD3 `direct_summary.json`, ramp 3.538 Gyr |
| phase-space capacity, orbits wholly inside R_3 | 0.248 to 0.335 (can) / 0.226 to 0.307 (alt) | TFD3 `selector/JACOBI.md`, all axes, all abs(Omega) <= 3 omega_T |
| patch supply | 59.5 M_b | CSD1 §2b (NOGO1 H6) |
| cold charge per baryon | 5.41 | rule 2/5, FITTED to the CMB (G14) |

So the gap the member must close is **93 to 98 % of C_law(R_3)** — 6.7 to 28 units of cold charge
per unit baryon at z = 0 — from an infall whose specific kinetic energy is (1/2)v^2 with
v = 50 to 410 km/s.

## 2. The member: name, fields, coupling, equation

Called the **caustic conversion term**. It is an operator, not a rule: it has a variation, an
equation of motion, and a measurable coefficient.

**Fields.** The metric g_uv; the clock field theta (a dimensionless phase; its level sets are the
slicing; X = d_u theta d^u theta < 0 and n_u = -d_u theta / sqrt(-X) is the clock's unit normal);
the polarization P on the slices; the cold charge current J^u = rho_c u^u with u^u = n^u in the
falling branch (rule 3); the baryons rho_b, u_b^u, with v^2 = -h_uv u_b^u u_b^v the baryon speed in
the clock frame and Theta_b = div u_b its expansion.

**Coupling.**

    S_conv = eps * Int d^4x sqrt(-g) (d_u theta) K^u ,
    K^u    = (1/2) rho_b (v^2/c^2) u_b^u * G(Theta_b) ,
    G(Th)  = exp(-Th^2 / Th_*^2) .

G is the caustic gate: Theta_b = 0 is where the crossing flow's Jacobian vanishes (the caustic), and
G -> 0 away from it. Th_* is a fixed expansion scale; the sharp-caustic limit is G -> delta(Theta_b).
eps is dimensionless.

**Equation of motion** (varying theta; J^u is theta's Noether current):

    grad_u J^u = eps * d_u K^u .

**Integrated over a crossing.** d_u K^u is the divergence of the baryon kinetic-energy flux, so

    Delta Q = eps * E_conv / c^2 ,

where E_conv is the kinetic energy the gate selects in the caustic layer. *This is the member
converting kinetic energy into cold charge*: the source is the kinetic-energy flux and the
coefficient is one number.

**Why this shape and not another.** Any member that converts kinetic energy into charge must have a
non-zero grad_u J^u, so it must break the shift symmetry theta -> theta + C that the present action
carries (`kappa_closure/README.md`: "the present action class has a shift symmetry J -> J + C, so no
equation relates a0 to Lambda"). This is the minimal such operator: one derivative of theta, one
kinetic-energy current, one gate. It contains no new field and no new length beyond Th_*.

## 3. The delivered fraction

Write DeltaM = (1 - D_3) C_law(R_3) for the charge still needed and M_pass for the charge that
crosses R_3 (M_pass <= 59.5 M_b, the patch's whole supply). Then

    f = DeltaQ / DeltaM = eps * E_conv / (DeltaM c^2) ,
    E_conv <= (1/2) M_pass v_3^2 ,   f <= (M_pass / DeltaM) * (1/2)(v_3/c)^2 .

The bound uses the crossing speed, which is bounded by the halo's potential depth. Both are computed
per cell: v_3 from the law's own potential, integrating a shell from R_ta to R_3, which is the same
acceleration FLD1's device integrates.

### Delivered fraction at z = 0, canonical

Phi_3/c^2 is (1/2)(v_infall/c)^2, the potential drop a shell makes from R_ta to R_3; the local
g(R_3) R_3/c^2 is 0.78 to 0.79 of it, so the choice of definition moves nothing.

| log M_b | R_3 kpc | C_law/M_b | D_3 | DeltaM/M_b | Phi_3/c^2 | v_infall km/s | f delivered | v needed/c | DeltaM/5.41 |
|---|---|---|---|---|---|---|---|---|---|
| 8 | 11.2 | 28.45 | 0.0171 | 27.96 | 1.60e-8 | 53.6 | 3.41e-8 | 0.969 | 5.17 |
| 9 | 24.4 | 19.48 | 0.0251 | 18.99 | 5.11e-8 | 95.8 | 1.60e-7 | 0.799 | 3.51 |
| 9.4 | 33.2 | 16.68 | 0.0293 | 16.19 | 8.10e-8 | 121 | 2.98e-7 | 0.738 | 2.99 |
| 10 | 52.7 | 13.17 | 0.0371 | 12.68 | 1.62e-7 | 171 | 7.61e-7 | 0.653 | 2.34 |
| 10.45 | 74.6 | 11.02 | 0.0444 | 10.53 | 2.73e-7 | 222 | 1.54e-6 | 0.595 | 1.95 |
| 10.7 | 90.4 | 9.97 | 0.0491 | 9.48 | 3.65e-7 | 256 | 2.29e-6 | 0.565 | 1.75 |
| 10.9 | 105.4 | 9.21 | 0.0531 | 8.72 | 4.60e-7 | 288 | 3.14e-6 | 0.541 | 1.61 |
| 11.2 | 132.8 | 8.16 | 0.0603 | 7.67 | 6.52e-7 | 342 | 5.06e-6 | 0.508 | 1.42 |
| 11.5 | 167.4 | 7.23 | 0.0681 | 6.74 | 9.23e-7 | 407 | 8.16e-6 | 0.476 | 1.25 |

### Alt

Same table shape, from `numbers.json`; the delivered fraction is **3.39e-8 to 8.03e-6** (median
1.53e-6), Phi_3/c^2 **1.76e-8 to 1.01e-6**, v_infall **56 to 427 km/s**, v needed/c **0.502 to
1.018**. Alt is 2 to 10 % higher than canonical everywhere and moves no conclusion.

The two footings agree because the fraction is a ratio of potentials, not a ratio of accelerations.

### The coefficient the member would need

To reach f = 1 the coupling must be eps = 1/f, i.e. **1.2e5 to 2.9e7** (canonical z = 0). But eps is
the fraction of the crossing kinetic energy the member takes, so eps <= 1 is the point at which the
shell has given everything it has. At eps > 1 the member's own equation asks for more energy than the
shell carries: the source term reverses the shell's motion at the caustic and the conversion
self-terminates at DeltaQ = E_conv/c^2. **The member's own dynamics caps the delivered fraction at
f.** That is the first obstruction (section 6.1), and it is not a tuning problem: the required eps is
1e5 to 3e7 times the physical maximum.

### Check against the device

`r6conv_shells.py` copies FLD1's `fld1_shells.py:run` (same equation, reflection, integrator, KD1
cosmology) and adds the first inward crossing of R_3(t) = f3(z) R_fold(t), f3 from XJ1 (0.535 today,
0.51 at z 2.2, 0.47 at z 4.4). It reproduces FLD1's stored endpoint radii (R_fold 20.99 vs 21.17 kpc,
0.9 %; R_ta 38.53 vs 40.45 kpc, 4.7 %, at N = 200 where FLD1 stored N = 2400) and, independently of
CSD1, the charge it puts inside R_3 at log M_b = 8: **0.506 M_b against CSD1's D_3 C_law = 0.487
M_b**, a 4 % agreement. The crossing speeds it measures are 10.6 km/s mean (median crossing z 5.3,
i.e. early, shallow crossings); the arrival speed today is the v_infall column, 54 to 407 km/s.
Both are ~10^-4 to 10^-3 c.

## 4. The 5.41 budget and G14

Independently of the energy, a charge-creating member has to be booked against rule 2 ("the clock
equation is a conserved current") and against X = 5.41 per baryon, which is FITTED to the CMB (G14,
likelihood 3732.7558 against LCDM 3732.7550).

The charge that would have to be created per unit baryon is DeltaM/M_b = **6.74 to 27.96** (canonical)
and **7.50 to 30.84** (alt) at z = 0. The whole primordial allowance is **5.41**. So the creation
alone is **1.25 to 5.17 times the entire cosmic budget** in every one of the 9 z = 0 cells on both
footings (9 of 9 above 5.41 in each).

Rule 5 fixes the un-converted regions at exactly 5.41 per baryon ("a hot system holds 5.41 times the
baryons that fell into it"), so the created charge is strictly additive: the cosmic ratio becomes
5.41 + f_b (DeltaM/M_b) for a baryon fraction f_b in converted halos. The primordial ratio would have
to be 5.41 - f_b (DeltaM/M_b); it is **negative for f_b > 0.19 to 0.80** canonical and **> 0.17 to
0.72** alt (the per-cell values are in `numbers.json`). There is no negative charge to take it from
(JCL1's door H5 is CLOSED, and the exterior is 5-28 % of the law at 100 kpc). For f_b below that
window the CMB fit at 5.41 has to move by 5 to 80 %, with no second parameter to absorb it.

**So G14 is not a distant constraint here; it is a counting constraint that the required creation
exceeds by itself.** This is the cleanest statement of the second obstruction: one galaxy's inner
halo would have to create more cold charge per baryon than the CMB allows in the whole universe.

The check is honest about where it does *not* bite: at z = 4.4 the demand is only **0.35 to 1.15**
per baryon (this lane's table), inside the 5.41 budget, so an early conversion is not blocked by the
counting argument. It is blocked by the energy instead (3.5 orders, section 6.1), and the charge it
creates at z = 4.4 would still have to grow to the z = 0 value of 6.7 to 28 per baryon — where the
budget does bite. The two obstructions are independent and they cover different cells.

## 5. What the member does to the rest of the form

The member is not free. It costs:

- **Health.** A linear theta coupling is a tadpole for the clock. The shift symmetry that today leaves
  a0 unrelated to Lambda (`kappa_closure/README.md`) is gone: that is what a kappa derivation would
  need, but it is also what lets the clock's constant run. G8 (H1-H3) is where that would land.
- **The screening sector.** The gate reads Theta_b, i.e. the baryon flow. It is a new key, and the
  record's screen-key census (JCL1 H10, CKC1, TDK1) is a list of keys that fail; this one is not
  better, only different.
- **The 5.41 fit.** Section 4.

## 6. The two obstructions, exactly

### 6.1 Rest mass costs c^2 per unit charge; the crossing has (1/2)v^2

The cold charge is w = 0 dust measured in gravitational mass (rule 3; CSD1's `Claw` is a mass;
rule 5's 5.41 is a mass ratio). Creating dQ of it costs dQ c^2 of energy by the equivalence principle,
whatever the microphysics. The only energy at the crossing is the shell's kinetic energy, at most
(1/2)M_pass v^2. Hence

    f <= (M_pass/DeltaM) * Phi_3/c^2 ,   Phi_3/c^2 = (1/2)(v_infall/c)^2 = 1.6e-8 to 9.2e-7 at z = 0
                                                          (1.6e-8 to 1.8e-6 over all 36 cells) .

The delivered fraction is 3.4e-8 to 8.2e-6; the requirement is 1. The shortfall is **5.1 to 7.5
orders of magnitude** at z = 0. Equivalently, the
crossing would have to be relativistic: v needed/c = **0.476 to 1.018**, i.e. **390 to 6122 times the
escape speed at R_3** and **350 to 5420 times the actual infall speed**. The potential depth required
at R_3 is |Phi|/c^2 = **0.113 to 0.470** (0.126 to 0.518 alt) — the depth of a compact object's
surface, not of a galaxy halo, and not of any object in the record's 36 cells (the deepest, the
11.5 cell at z 4.4, reaches 1.83e-6, and is still 3.5 orders short there).

### 6.2 Or the member conserves charge — then it is transport, and transport is capped

Rule 2 permits only grad_u J^u = 0. A charge-conserving member cannot create the missing 93 to 98 %;
it can only move charge across R_3. That is exactly what TFD3 simulated: **15.1 to 16.5 % retained**
(median), 22.1 to 24.3 % best realization, over 3.538 Gyr with every gravitational pair and a
polarization response. Its independent Jacobi/energy capacity for orbits wholly inside R_3, granting
every tracer any final orbit consistent with its invariant, is **24.8 to 33.5 % (canonical) / 22.6 to
30.7 % (alt)**. So even a perfect transport member is 3.0 to 4.4 times short, and the measured one is
6.0 to 6.6 times short.

TFD3's own conclusion is the same in its own words: completing the derivation "requires a post-crossing
evolution of the same cold field that predicts the exchange rate and energy recipient, maintains the
target radial profile and pressure, and picks out the third passage from the dynamics."

### 6.3 There is no third case

A member either creates charge (6.1) or moves it (6.2). JCL1 §9 lists four conditions a reopening term
must meet: "source the law without the conserved charge, hold two lengths, pay the switch, and carry
energy away." This member fails all four:

| JCL1 §9 condition | this member |
|---|---|
| source the law without the conserved charge | it sources the law only by **breaking** the conserved charge (its whole content is grad_u J^u != 0) |
| hold two lengths | it adds Th_* and the caustic gate; it does not separate the dust's Jeans scale from mu_K (JCL1 §5.2) |
| pay the switch | it pays c^2 per unit charge against a potential of 10^-8 to 10^-6 c^2 (6.1) |
| carry energy away | it needs energy to flow **in**, and JCL1 §5.4 already records that the action's polarization and screening sectors carry no energy flux |

So the member is a term outside form B's family in JCL1's sense, and it does not reopen the joint.

## 7. Verdict against the named lines

- **G0b** (carried by G0, "one covariant action"): word stays **FAILS / FAILS**. The row's single thing
  that would change it is "rule 6's charge derived from the action's own clock flow (now 1-7 % of
  it)" (`FRZ1_record_freeze/CLOSURE_SHEET.md`). The line the member must beat is **100 % of
  C_law(R_3)**, i.e. D_3 = 1 at z = 0, with 5.41 and the forest's 17.0 unchanged. It reaches 3.4e-8 to
  8.2e-6 by creation, and at most 0.335 by conservation. It does not beat the line.
- **G14**: no word change; the member cannot be booked against 5.41 at all in the creation branch
  (section 4). The row's PASS is by construction and this lane does not touch it.
- **G8**: not graded here; flagged as the row a shift-symmetry-breaking tadpole would land on.
- No other row moves. Nothing here is a pass, a label or a registration.

## 8. What is proven, what is assumed

**Computed by script on committed inputs.** C_law(R_3) per cell (reproducing CSD1's `Claw` to 1.3e-4);
g(R_3)R_3/c^2 and Phi_3/c^2; v_esc; v_infall; D_3; DeltaM/M_b; the delivered fraction and its
shortfall; the required eps; the 5.41 bookkeeping; the device's charge inside R_3 against CSD1's D_3
(4 %); FLD1 endpoint radii (0.9 % and 4.7 % at N = 200).

**Assumed, and flagged.**
1. The charge is gravitational mass with w = 0 (rules 3 and 5). If a future completion redefines the
   charge in units lighter than its gravitational mass, the c^2 price changes; nothing in the record
   does this, and G7's "no dark-matter particle" plus H5's closed negative-charge door leave no room.
2. M_pass <= 59.5 M_b, the patch supply. Using the device's actual crossing charge (0.8 M_b at log
   M_b = 8) makes f **smaller**, not larger; 59.5 is the generous choice. Counting the baryons' own
   kinetic energy would add 1/59.5 = 1.7 % of M_pass and moves nothing.
3. The potential at R_3 is the law's own (the standing clock). If the clock is falling there, the
   potential is shallower and f falls.
4. The member's gate is smooth (Gaussian). A delta-function gate changes the rate, not the energy
   accounting.
5. No Lean. The result is a numerical no-go with three exact statements (f <= (M_pass/DeltaM)
   Phi/c^2; DeltaM/M_b > 5.41; transport <= 0.335); none is formalised here, and no skeleton is left.

**Not done.** No relativistic completion of the member; no multistream solve behind the fold (CSD1's
caveat stands); no re-run of the forest at matter level; no CMB likelihood at a shifted Omega_c
(section 4 is a counting argument, not a chi-square). The device was run to completion only at
log M_b = 8 (the known-answer cell); the 10.45 and 11.5 cells were launched and stopped before
completion under the machine load, and no number from them is used — the analytic infall integral,
which integrates the same acceleration, covers all 36 cells.

## 9. What would change the answer

One number: **Phi_3/c^2 would have to be 0.11 to 0.47 instead of 1.6e-8 to 1.8e-6** — the caustic
would have to sit in a potential of order c^2. No halo, group or cluster in the record is within five
orders of that. The alternative is a charge quantum whose gravitational mass is far below its rest
energy, which contradicts rule 3 (w = 0 dust) and rule 5 (5.41 by mass). A third route — leaving the
charge alone and raising its gravitational coupling at R_3 — is a screen, not a conversion, and the
record's screen-key census (JCL1 H10, CKC1, TDK1; FORM6 §3) is a list of keys that fail. Absent one of
those, the caustic conversion member is a constructible no-go.

## 10. Files

`r6conv_budget.py` -> `r6conv_budget.json`, `r6conv_budget.out` (the cell tables);
`r6conv_shells.py` -> `r6conv_shells.json` / `shell_can_M8.json` (+ logs; the FLD1-integrator copy and
its R_3 crossing record); `make_numbers.py` -> `numbers.json`; this file.

Adopts nothing. kappa = 1/2 and 5.41 FITTED. G0b stays FAILS.
