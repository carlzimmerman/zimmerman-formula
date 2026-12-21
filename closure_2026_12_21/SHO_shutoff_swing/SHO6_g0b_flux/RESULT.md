**NO-SELECTION.** No added term tried (24, in 4 rounds) fixes the flux amplitude of gate G0b from the action's own data. One term fixes it (C1), but its extra premise is the gate's own target, D_3 = 1.

# SHO6: gate G0b, the flux amplitude through the turnaround boundary

2026-12-21. Information only. Adopts nothing, moves no gate word. kappa = 1/2 and the share 5.41 are FITTED. Footings
canonical / alt are never pooled. Criteria: `../FROZEN_CRITERIA.md`, `../ADDENDUM_A1.md`. Lean certifies that the
conclusions follow from the premises; it does not certify the premises.

## 1. Result in short

- **Conserving terms.** If the added term keeps the clock's shift symmetry, the charge is conserved and the amplitude is
  initial data. For every A > 0 there is an exact inflow of cold shells, each obeying its own gravity, that carries
  charge through R_3 at exactly the rate A. The set of allowed amplitudes is the whole half line.
- **Source terms.** A source adds its own yield and leaves the free inflow free. A free coefficient can meet any target
  with exactly one value, which is a fit. The coefficients that are not free (hbar with an integer; c^2/a0 with an
  integer; c^3/a0) miss by 10^58, 10^7 and 10^10.
- **Constraint terms.** Only a constraint, or a relaxation that forgets the initial data, removes the free inflow.
  - Tied to baryons by a constant ratio it gives D_3 = 0.603 / 0.546, and no constant fits: C_law(R_3)/M_b runs from
    28.4 / 31.3 at log M_b 8 to 7.2 / 8.0 at 11.5.
  - Tied to the law's own charge it gives D_3 = 1, because that is what the tie says.
- **Second clause (D_3 >= 1).** Not out of reach for every theory with the share 5.41. It is out of reach exactly when
  the region brought fewer than 1.6577 / 1.8299 times the baryons now counted. See section 5.

## 2. Every candidate (24 trials)

Need: C_law/M_b = 8.9683 / 9.8998 in all, or Q_req = 3.5583 / 4.4898 beyond the share. "Fixed by" says what sets the
amplitude. The health column lists what kills or costs the term; the frozen gates were not re-run for any candidate.

| id | term | fixed by | amplitude (M_b), canonical / alt | health | verdict |
|---|---|---|---|---|---|
| A1 | vacuum potential V(tau) | new constant V' | all the vacuum energy inside R_3 is 0.0042 / 0.0061: 854x / 739x short of Q_req | charge made locally | dead, size |
| A2 | div J = eps (div u) N | new constant eps | needs eps = 0.039 / 0.047 | the cold density then drifts by 2.28x / 2.68x since recombination | dead, background |
| A3 | surface term on the moving edge | the datum it holds; 0 without one | free | none | dead, free |
| A4 | anomaly, k hbar E_4 | integer k and a clock unit | below 1e-57 per k, even with a Planck-mass unit | none | dead, size |
| A5 | charge locked to baryons | the share (FITTED) | 5.41, D_3 = 0.603 / 0.546 | none | miss |
| A6 | Chern-Simons level | integer k | 9 / 10 are the nearest; differs by footing and by mass | none | dead, mass trend |
| A7 | polarisation current coupled to d tau | - | 0: that current is identically conserved | none | dead, zero |
| A8 | gauged clock | charge ratio; cosmic neutrality makes it 5.41 | as A5 | new long-range force on baryons | miss |
| B1 | vacuum energy inside the largest turnaround radius | geometry: M/2 exactly | 3.205 with M = 6.41 M_b: 0.901 / 0.714 of Q_req | needs all the vacuum there turned to matter; background lost | dead; near on canonical, not blind |
| B2 | source = a0-sector field energy | new constant Gamma | needs Gamma t = 2.3e6 / 2.4e6 | mass made locally | dead |
| B3 | eps (3 H_L - div u) N, eps = 1 | H_L and time | every static cold mass grows 10.6x / 17.4x in 13.8 Gyr | mass made locally | dead, conservation |
| B4 | transonic inflow, p = N^2/(2 c_K) | no sonic point in a point-mass field | under the law it would need mu_K = 16 per Mpc | the record's floor is 198 per Mpc | dead |
| B5 | A4 with unit c^2/a0 | integer k | 1.1e7 per k | tensor speed off by order one | dead |
| B6 | lock during the fall, baryons leave later | retained fraction F_b (data) | 5.41/F_b | none: it is the plain conserved charge | free (data) |
| B7 | charge tied to the law's charge everywhere | a0, M_b(t), R_3(t) | C_law M_b | no cosmic cold charge left | dead, background |
| **C1** | **B7 only for charge that has turned round, up to the supply** | **a0, M_b(t), R_3(t), given the tie** | **8.9683 / 9.8998, D_3 = 1 if the region supplied it** | **about 2.7e52 / 3.2e52 J to remove; the record's screening sector supplies about 3e-8 of what is needed** | **conditional and circular** |
| C2 | braiding G(Q) box tau | initial data | free | none found | dead, free |
| C3 | gradient flux, D | new constant D | needs about 1.6e25 m^2/s | none at that D | dead, fit |
| C4 | relaxation to the law's density | the law's density | C_law M_b | erases the cosmic cold charge | dead, background |
| C5 | B1 with the law's field at the edge | a0, rho_V, M_b^(-1/4) | 159 / 152: 17.8x / 15.3x too much | as B1 | dead, size |
| D1 | one common start for all shells | the energy profile E(M), initial data | free | none | dead, free |
| D2 | C1 with a friction outlet | the tie; new constant for the pace | as C1 | new light field | as C1 |
| D3 | D = c^3/a0 | a0 | 1.8e10 / 1.5e10 times too much | erases all cold structure | dead |
| D4 | relaxation to 5.41 x baryons | the share | as A5 | mass made locally | miss |

No candidate is a hit. The addendum's figure for 24 trials, 1 - (6/7)^24 = 0.975, refers to the kappa window and is
printed only for the count. B1 is within 10 % of Q_req on canonical and 29 % off on alt; it was estimated by hand before
registration, picks M = 6.41 M_b out of three possible masses, and is a constant where the need depends on mass. It is
not evidence.

## 3. The derivation

Premises: **P-EL** the clock equation integrated over the region, dQ/dt = S - F. **P-SH** the clock enters only through
its derivatives. **P-DUST** a cold shell with enclosed mass M obeys r'' = -G M/r^2. **P-LAW** g^2/(a0+g) = g_N.
**P-TIE** (added, not in the action) the charge inside R_3 equals the law's own charge.

1. Varying S_0 + S_add in tau gives div J = dL/dtau. Integrated over the region this is P-EL. *Not certified: the
   integration by parts is standard and is taken as the premise P-EL.*
2. P-SH gives S = 0. `shift_gives_no_source`.
3. Over the age, Q(t1) - Q(t0) = Int S - Int F. `charge_balance`.
4. **Conserving class.** Take r(M,t) = (9GM/2)^(1/3) [tc - (t - T)]^(2/3), tc = (2R^3/9GM)^(1/2).
   - It is at R when t = T (`shell_at_crossing`), inside R exactly for t > T (`shell_inside_iff`), and obeys P-DUST
     until it reaches the centre (`shell_hasDerivAt`, `shell_obeys_gravity`).
   - Set T(M) = t0 + (M - M0)/A. The charge that has entered R by time t is then exactly A (t - t0), for any A > 0
     (`every_amplitude_realised`).
   - So the allowed set is (0, infinity) (`amplitude_set`), and no rule selects a member (`no_selected_amplitude`).
   - The same holds for any other force on the shells, including the law's field and time-dependent ones, if a solution
     passes inward through R at each time (`any_force_any_amplitude`; `any_force_premises_hold` shows the premises can
     be met).
   - Requiring one common start does not help: any turnaround time is reached by exactly one shell energy
     (`turnaround_time_is_initial_data`).
5. **Source class.** `source_does_not_select`, `coefficient_is_a_fit`, `edge_returns_its_datum`, `no_sonic_point`,
   `vacuum_mass_is_half`.
6. **Constraint class.**
   - Relaxation ends at its target value whatever the start (`relaxation_forgets`).
   - The law's charge per baryon is C(y) = sqrt(1/4 + 1/y) - 1/2 with y = g_N(R_3)/a0 (`Claw_solves_law`). It falls
     strictly with y (`Claw_strictAnti`), so no constant ratio serves two systems (`no_constant_ratio`).
   - With P-TIE and conservation, inflow over the age = C_law(t1) - C_law(t0), and the inflow rate is dC_law/dt at each
     instant (`tie_fixes_flux`, `tie_fixes_rate`). No window and no new constant enter, so the free product A Delta of
     the earlier lanes is gone.
   - But P-TIE says Q = C_law, which is D_3 = 1 (`tie_is_the_target`). It is rule 6 written as a term.

**What the theorem does not say.** It covers cold spherical shells and the three classes above. It is not a proof about
every possible action. That a term must fall into one of the three classes (conserving, source, constraint) is an
argument here, not a theorem.

## 4. Best candidate: C1

- **Term.** A multiplier that holds the turned-round charge at the law's own value and stops where that charge runs out.
- **What fixes the amplitude.** a0, the baryon mass history M_b(t) and R_3(t). R_3(t) is a construction of the record,
  not a solution of the action.
- **Compared with the need.** 8.9683 / 9.8998 M_b, equal to the need by construction, provided the region supplied it.
- **Why it is not a derivation.** Its premise is the target. It also needs an energy outlet, and the record finds none
  ("the action has nowhere to send energy", JCL1 result 4). The record adds that the layout conserving charge at the
  junction fails the forest (BJ1, quoted in the rule 6 decision file).
- If someone grants the tie, the honest label is "rule 6 postulated as a constraint", which is where the gate stands.

## 5. Second clause

`second_clause_iff`: a region that brought baryon mass B with share 5.41 can hold C_law M_b inside R_3 if and only if
B >= (C_law/5.41) M_b.

| | canonical | alt |
|---|---|---|
| baryons brought / baryons counted, at least | 1.6577 | 1.8299 |
| retained fraction F_b, at most | 0.6032 | 0.5465 |
| closed region, F_b = 1 | cannot (`closed_region_cannot`) | cannot |
| the record's own region: 59.486 / 59.503 M_b of charge | 6.63x C_law (`record_region_can`) | 6.01x |

- So the clause is out of reach for every conserving theory only if all baryons that came in are still counted in M_b.
- With a real donor region it is a transport problem, not a budget problem. The record's supply rests on F_b = 0.0909,
  which the record itself calls an assumption (NOGO1, H6).
- The budget is necessary, not sufficient. The record's own flow delivers D_3 = 0.0857 / 0.0777.
- A layout with the same share does reach it: the record's reference layout has D_3 = 1.20 / 1.09 at log M_b 10.7, z 0
  (CSD1, S-ref). That is a layout, not a flow.

## 6. Errors found in the record

1. `QW5_ACTION_TERM` (F4, section 5 reading 1) and `QW11_G0B_ACTION_TERM` (section 7) say the frozen target is
   unreachable by "any conserving transport". That is true only for F_b = 1. The same table of `QW5_ACTION_TERM` lists a
   patch supply of 59.49 / 59.50 M_b, and `QW5_FORMATION_NORM` limits its own statement ("Not a no-go for the device
   seeded at 59.5 M_b"). The closing audit repeats the short form.
2. Q_req = C_law - 5.41 assumes the 5.41 M_b is already inside R_3. The record's flow has 0.77 M_b there, so the
   shortfall against that flow is 8.20 / 9.13 M_b, not 3.56 / 4.49.

Neither changes a gate word: the first clause of G0b still fails.

## 7. Assumed, not checked

- Record numbers, typed from: `QW5_G11A_WITNESS` (R_3 = 86.53 / 86.48 kpc, C_law, supply), `csd1_grade.json` (R_3 and
  C_law over mass), `QW5_ACTION_TERM`, `JCL1` (outlet), `NOGO1` (mu_K floor). The law reproduces C_law/M_b from R_3 to
  2e-4.
- Age 13.8 Gyr is used as an upper bound; no conclusion depends on it. Omega_b h^2 = 0.02237 is used in A2 only.
- The orders of magnitude for A4, B5 (tensor speed), B2, C1 (energy) and C3 are estimates, not solutions.
- Existence of an inward solution through R at each time, for forces other than plain gravity, is a stated premise.

## 8. Files

`CANDIDATES_R1.md` to `R4.md` (each written before its round was evaluated), `SHO6.lean` (28 theorems, exit 0, axioms
propext, Classical.choice, Quot.sound only), `SHO6_MUTATE.lean` (an error in each of the 28, exit 1), `sho6.py` with
`.out` (PASS, exit 0) and `_MUTATE.out` (FAIL, exit 1), `DEPARTURES.md`.
