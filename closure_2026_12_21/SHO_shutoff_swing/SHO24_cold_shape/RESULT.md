**NO-SELECTION.** At its adopted constants the action does not fix the vertical shape of the cold component. The one shape it does fix, for a clock that stands still, is the flattened one, not the round one.

# SHO24: gate G16, the shape of the cold component around a disc

2026-12-21. Information only: adopts nothing, moves no gate word. kappa = 1/2 and the share 5.41 are FITTED. Footings canonical /
alt, never pooled. **Not blind:** the published columns were known first. Lean certifies that conclusions follow from the premises,
not the premises. Pulls are K_z/(2 pi G) at R 8.122 kpc, 1.1 kpc up, in Msun/pc^2, over the record's four halo-free baryon rows.

## 1. The equations of the record

- **Law, standing clock:** div[mu(|grad Phi|/a0) grad Phi] + mu_K^2 Phi = 4 pi G rho_b, mu(x) = x/(1+x)
  (`closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md`:206). It gives the law only at
  mu_K = 0. At the adopted mu_K = 1e9 per Mpc no static solution of the action gives the law in galaxies (same line).
- **Cold component:** the conserved charge of the clock, rho_Q = div P + mu_K^2 (Q-1)/K, no source (same file :95-96; the term
  K(Q) in `closure_2026_11_07/FINAL_THEORY_2026_11_07.md`:22).
- **How it moves:** where the clock falls the charge is cold dust (:132). With v = grad phi: phi_t + |v|^2/2 + Phi = 0.
- **Pressure:** p = K rho^2/(2 mu_K^2) from the same term. It acts over about pi/mu_K = 3e-6 kpc at the adopted value, so none in a galaxy.
- **How it reaches a galaxy:** not fixed. SHO6 finds the amount is initial data. Rule 6 places it by hand (:138).
- **Past the first crossing of streams** the clock has no equation (CPF1).
- **Flattened** = the exact field above at mu_K = 0; cold density = Lap(Phi)/(4 pi G) - rho_b. HLZ1 shows that its QUMOND twin (PD) is
  within 0.001 dex here.
- **Round (RM-v)** = Newton of the baryons plus a spherical cloud with M_c(<r) = r v_law^2/G - M_b(<r)
  (`campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/FROZEN_CRITERIA.md`:31). No equation of the record gives it
  (decision 12-07n, :52).

## 2. The law's own extra pull is not round (A1)

| | canonical | alt | a round cloud |
|---|---|---|---|
| extra vertical / extra radial pull, 1.1 kpc up | 0.49-0.87 | 0.49-0.87 | 0.14 |
| same, 2 kpc up | 0.59-0.96 | 0.59-0.96 | 0.25 |
| axis ratio of its density at the Sun | 0.06-0.11 | 0.07-0.11 | 1 |
| half of the extra column lies below | 0.15-0.22 kpc | 0.15-0.21 kpc | |

Here the shape is an output. Above a wide flat disc the baryons' pull stops changing with height, so the law's pull does too, and no
cold charge sits there (`standing_charge_in_the_disc`).

## 3. The falling clock leaves the shape free (A2, A3)

1. **Before streams cross.** In a round harmonic field phi = -w tan(wt) r^2/2 solves the clock equation (`clock_equation`), and its elements
   follow a cos(wt) (`element_moves_with_clock`). A cloud that starts with axis ratio q keeps q, for every q (`falling_keeps_shape`).
2. **After, if streams pass through each other** (added premise). For any harmonic field, any charge M and any q > 0 there is a steady
   state with that charge and that axis ratio (`invariant_steady`, `rho_closed`, `total_charge`, `every_axis_ratio`). Two different q
   are two explicit solutions.
3. **In the Milky Way's field.** Steady states whose distribution depends on energy and spin only pass the stress test from q = 0.05 (the lowest
   tried) up to 1.0 (canonical) and 1.0-1.1 (alt). This test is necessary, not sufficient; its upper end depends on the radial profile
   (DEPARTURES 2), and states with a third integral can go further.
4. **Orbits.** Clouds that fall in for 8 Gyr remember their start (one row, canonical):

| start q | 0.2 | 0.5 | 1.0 | 1.6 |
|---|---|---|---|---|
| final q, sideways speed 40 km/s | 0.37 | 0.64 | 0.87 | 0.99 |
| final q, sideways speed 120 km/s | 0.60 | 0.82 | 0.99 | 1.09 |

The disc and phase mixing narrow the range but do not erase it. **The shape is an input**: it needs the cloud's starting shape and its angular
momentum. A round start ends at 0.87-0.99, so "round" can be had, by starting round.

## 4. Prediction (table in `PREDICTION.md`) and comparison

| | q | pull canonical | pull alt | cold column canonical | cold column alt |
|---|---|---|---|---|---|
| A1, clock stands | 0.06-0.11 | 70.8-84.9 | 75.0-89.3 | 36.6-43.6 | 41.5-49.4 |
| A2/A3, clock falls | free, tested 0.05-1.05 | 43.5-112.0 | 44.4-121.0 | 16.8-68.7 | 19.0-77.8 |
| round, by hand | 1 | 43.9-64.3 | 44.8-65.7 | 17.2-19.7 | 19.4-21.7 |
| C1 (section 5) | 0.72-0.82 | 47.2-67.1 | 48.2-68.7 | 19.1-20.8 | 21.5-23.0 |

**Not blind, moves no gate word.** Distance of each range from the measured value, in its errors (66.4 +- 2.2 is this record's fit to the 43 rows of Bovy & Rix 2013, who print 67; citation corrected 2026-12-22, KTG1):

| measured | A1 can / alt | round can / alt | C1 can / alt | A2/A3 |
|---|---|---|---|---|
| 66.4 +- 2.2 | 2.0 / 3.9 | 0.9 / 0.3 | 0 / 0 | 0, because the range is wide |
| 66.0 +- 4.5 | 1.1 / 2.0 | 0.4 / 0.1 | 0 / 0 | 0, same reason |

Round and C1 come near the value only on the heavier baryon rows; on the lightest row they sit 8 to 10 errors (of 2.2) low. So the comparison tests the baryons as
much as the shape. The amount in all lines but A1 comes from rule 6, not from the action.

## 5. Mutations: one premise changed at a time

| round | id | premise changed | shape | cost |
|---|---|---|---|---|
| 1 | A1, A2, A3 | none / streams pass | flattened / free / free | above |
| 2 | B1 | mu_K = 198 per Mpc, pressure acts | output: level surfaces are equipotentials (`pressure_fixes_shape`), q 0.67-0.87 | against the adopted constant; the cloud ends within 16 kpc; run with the law off, though a standing clock has it on |
| 3 | **C1** | the distribution depends on energy alone | output given the in-plane profile: rho = F(Phi) (`energy_only_fixes_shape`), q 0.72-0.82 | not in the action; see below |
| 4 | D1 | streams stick | a sheet, q -> 0 | the wrong way; not run |
| 5 | E1 | round start | 0.87-0.99 | the answer is put in at the start |

**C1 is the only candidate that replaces "round" by an equation.** It would be CONDITIONAL on "the motions are the same in all
directions". Nothing in the action supplies that: without collisions the starting spread is kept. It also clashes with rule 6's
amount: that in-plane density does not fall outward everywhere (in the lightest row it rises 2.5 times between 3 and 5 kpc), and an
energy-only state needs it to fall. C1 predicts slightly flattened, not round.

## 6. Found in the record

- `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md`:22 says RM-v's speed in the plane is the law applied to the
  baryons' in-plane pull. It is 3 to 7 per cent higher (canonical 154.0-218.2 against 148.5-206.4 km/s at the Sun), because M_c subtracts the baryon mass inside the
  sphere, not the disc's larger pull. RKZ2's own table shows the same speeds. With the amount set to the law in the plane the round pull is 1 to 3 lower.
- Rule 6 says "the law's own halo". Read literally around a disc that is the flattened density of A1, not a round one.

## 7. What a blind grade would need

First an adopted equation; today there is none. If C1 were adopted, this text could be registered before the data are opened:

> The cold component's density is constant on the surfaces of equal total potential, and its amount is set by the law's pull in the plane.
> No shape number is free. Statistic: s = (extra vertical pull)/(extra radial pull), extra = measured minus baryons, at R = 16 kpc and 1.1 kpc above the
> plane of the Milky Way, from the flaring of gas or stars not used before. Predicted: s = 0.075-0.078 (canonical), 0.074-0.077 (alt).
> A round cloud gives 0.069; the standing clock gives 0.205-0.343 / 0.205-0.344.
> PASS: total error on s at most 0.04, |s - predicted| at most 2 errors, and the standing clock's lowest value at least 3 errors away.
> FAIL: s at least 3 errors from the prediction. Otherwise NOT DECIDED. The same rule with its own computed s for one edge-on galaxy, named beforehand.

This separates "nearly round" from "flattened". It cannot tell C1 from a perfect sphere: that needs an error near 0.012 at the Sun (0.170-0.200 against
0.135), baryons included.

## 8. Checks and limits

- `sho24.py` exit 0: closed-form spheroid 7e-15, HLZ1's exact field to 1 per cent, RKZ2's round reading to 2 per cent, memory of the start. MUTATE exit 1:
  K1, K3, K5 fail as they must; K2 and K4 use q = 1 and are not touched by the planted errors.
- `SHO24.lean`: 12 theorems, exit 0, axioms propext, Classical.choice, Quot.sound. `SHO24_MUTATE.lean`: all 12 altered copies fail, exit 1.
- The Lean solutions are for test charge in a given harmonic field; the cloud's own gravity is not in them. The orbit runs use a fixed round cold field and one
  baryon row. The passage from the action to "cold dust" is quoted from the record, not proved.
- C1's statement in Lean covers the premise "same energy law everywhere", not that such a state is reached.
- Trials: 7 shape candidates in 5 rounds, 6 with numbers. **No kappa trial**: this lane adds 0 to 238.
