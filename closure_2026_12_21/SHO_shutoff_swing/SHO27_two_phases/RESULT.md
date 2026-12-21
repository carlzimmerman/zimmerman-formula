# NO-SELECTION

Coexistence of a cold phase and a dark-energy phase does not fix kappa. The vacuum constant either drops out of the condition because both phases
carry it, or it is traded for another number: the field at the wall, or the depth of a second well. Six variants do give a fixed value; all miss. Three of
them are relations between kappa and the share 5.41, and all three are wrong by a factor of 3 or more. kappa = 1/2 and 5.41 stay FITTED. Information only; adopts nothing.

Two results are useful beyond kappa:
- **A stable medium cannot carry the law if the field shifts its chemical potential through the squared acceleration** (`stable_medium_no_law`).
- **One equation of state gives both the cold term and the law** if the size of the acceleration enters instead (candidate B6). It leaves both numbers free.

## 1. Already dead

Full table in `PRIOR.md`. The main rows: dark energy inside the law's switch (K847, kappa free); law phase against Newtonian phase (SHO2, wrong side);
superfluid with two phases (QX28, PA1, PA2, fail on Cassini, clusters and growth); its scale tied to the dark energy (K643, free coupling; PA4, contradicted);
one P(X) for law and vacuum (K280, K780); Chaplygin gas and fixed cold/dark ratio (K647, CFG508); one field for both jobs (CFG635); 15 links between
cold and dark energy (CFG496, none).

## 2. Conventions

x = g/a0, energies in a0^2/(8 pi G), p = x/(1+x), 2G = 2[x - ln(1+x)], law phase P = 2G - V, V = 8 pi/kappa^2. m is the clock's rate, n = dP/dm.
The phase with the larger pressure wins. Alt values are canonical values times sqrt(0.685). Window: kappa 0.47 to 0.71.

## 3. Candidates

| id | what | kappa canonical | alt | killed by |
|---|---|---|---|---|
| A1 | double well, law phase against dust phase | free | free | V traded for the wall field X (54.28 at 1/2); law on the wrong side; at zero field the dust phase always wins |
| A2 | van der Waals: dense drops inside the vacuum | free | free | V is common to both phases |
| A3 | two fluids with exchange | none | none | a fixed ratio is not dust (factor 8 at z = 1) |
| A4 | one root, Chaplygin-like | 5.013 | 4.149 | MISS; falling pull; sound speed squared 0.52. Repeat of SHO19 C3 |
| A5 | cold density in the law's scale | free | free | a0 changes with place and epoch |
| A6 | own: vacuum at a spinodal, field through x^2 | none | none | the stable branch has the wrong sign |
| B1a | wall where the cosmic share is used up, X = 1/5.41, equal field | 28.72 | 23.77 | MISS |
| B1b | same, equal flux | 64.04 | 53.01 | MISS |
| B2 | drops that do not feel the law | free | free | V still common |
| B3 | exchange that stops | none | none | would start the cold component at z = 0.37 |
| B4 | roots of any power | free | free | every member tried pushes or has a falling pull |
| B5 | scale set by the drops' own density | free | free | one more ratio; the early universe forces a coefficient below 1e-5 |
| **B6** | one function of (rate + size of the field) | free | free | V is an additive constant; no second phase |
| C1 | law phase as a false vacuum above a dense phase of zero energy | free | free | depth and shape of the second well put in by hand |
| C2 | dense phase further up the rising branch | none | none | WRONG-SIGN, V <= 0 |
| C3 | critical point with zero pressure | 14.87 | 12.30 | MISS |
| C4 | share read as a filling, X = 5.41 | 1.881 | 1.557 | MISS |
| C5 | mean cold density equals the medium's unit | 3.128 | 2.589 | MISS; true at one epoch only |

**Trials: 18, no hit.** 238 + 18 = 256 without the other lanes of this round. Six fixed values; one hit by luck would have come with 60 %.

## 4. Why coexistence does not fix kappa

1. The law phase at zero field has pressure -V. A cold phase with pressure zero or more always beats it (`no_balance_at_zero_field`).
2. The law's own energy can pay the difference, at 2G(X) = V. Every kappa has exactly one such X (`balance_every_kappa`), and the law is on above
   it (`law_wins_above`). This is SHO1's trade and SHO2's wrong side again.
3. If the cold phase sits at -V too, the condition no longer contains V (`common_constant_drops_out`).

So coexistence does contain V and a0 together only in case 2, and there it brings one new unknown with it.

**What case 3 does give (A2).** Any mixture of drops and vacuum at the same pressure has energy V + m times the mean charge and pressure -V
(`mixture_is_constant_plus_dust`). That is exactly a constant plus dust, with zero sound speed for the mean flow and no tuning. The amount of charge is free. The drops must be
denser than the cold component ever was, so more than 1e10 times the dark-energy density. They fall into galaxies like any dust, so the open problem that galaxies hold
little of the cold component is not touched.

## 5. The spinodal idea and its theorem

At a spinodal the pressure has a 3/2 power, and with m shifted by b x^2 that becomes x^3, the deep law. It fails on sign, and the failure is general:

1. A stable medium has dn/dm >= 0, so P is convex in m, and so convex in Y = x^2 for either sign of b.
2. The law needs dP/dY = p/x = 1 - mu, which falls with field.
3. A convex function has no falling slope. Contradiction (`stable_medium_no_law`; `adopted_boost_falls` for the adopted law).

SHO10's `class_dielectric_no_kappa` is the sister statement for a hidden state variable. The new one is about the law itself, with no reference to P1, P2 or kappa.

## 6. B6: one medium for the cold term and the law

P = -V + 2[d - ln(1 + d)], d = (Q - 1) c^2 mu_K/a0 + abs(A)/a0.

- Small d without field: d^2, which is the action's K(Q) = mu_K^2 (Q-1)^2.
- At rest: the adopted law. The pull is half the density, and "the pull never falls" is the same as "the medium is stable".
- V is free, and so is the mean density (`one_medium_two_free_numbers`: every kappa > 0 with every density below the ceiling).

Consequences that could fail:

| | canonical | alt |
|---|---|---|
| largest density a0 mu_K/(4 pi G) for mu_K = 1e9/Mpc, over today's mean cold density | 1.6e12 | 1.9e12 |
| so the cold component stops being dust before z = | 1.17e4 | 1.24e4 |
| mu_K needed for dust back to z = 1e6 | 6e14/Mpc | 5e14/Mpc |

The law also needs x^2 > c(1 - x), c = local cold density over the ceiling (within a relative correction c) (`cold_density_limits_law`). At mu_K = 1e9/Mpc that is x > 8e-7 at
the mean density and 8e-4 at a million times it. This form is a sketch: the full mode problem, the P field with its L* term, and the CMB were not computed.

## 7. C1: a sign result

SHO13 found that every zero of energy on the rising branch gives V <= 0, and C2 repeats that with a dense phase. C1 avoids it: the zero of energy belongs to another phase, and the
law phase is metastable. V is then positive with a pull that rises up to the end of the phase. The price is a free depth, and a law phase that ends
at x = 0.03 to 107 a0 at kappa = 1/2, depending on the shape of the well (power 4 to 1024). Its decay rate was not computed.

## 8. kappa against 5.41

| relation | from | kappa for 5.41 (canonical / alt) | share needed for kappa = 1/2 (canonical / alt) |
|---|---|---|---|
| kappa^2 = 4 pi/[1/R - ln(1 + 1/R)] | B1a | 28.7 / 23.8 | 0.018 / 0.026 |
| kappa^2 = 4 pi/[R - ln(1 + R)] | C4 | 1.88 / 1.56 | 54.3 / 38.1 |
| kappa^2 = 8 pi R Omega_b/Omega_DE | C5 | 3.13 / 2.59 | 0.14 / 0.20 |

All fail on both footings. Lean: `relation_supply_end` (kappa > 25 for R >= 5), `relation_filling` (kappa > 1.5 for R from 5 to 6), `relation_mean_density`
(kappa > 2.7 for a cold/dark ratio of 0.3 or more). B1's edge was also looked for in rotation curves and not seen (CFG496 C14). C4's reading of the share is a guess of mine, not
a consequence of the medium.

## 9. Against the ten conditions of SHO19

A1 meets condition 1 (link) and fails 2 (no free ratio). B1a meets 1 and 2 and fails 3 (size). B6 meets 6 (health, as far as tested) and fails 1. No candidate meets 1, 2 and 6 with the right size.

## Limits

- Static, weak field, zero temperature, sharp walls. Wall tension and drop sizes were not used.
- Stability means dn/dm >= 0 and a pull that does not fall. Full mode problems were not solved.
- A2, A3, A5 and B2 to B5 were killed by the cheapest test and not studied further.
- The candidates are not a complete list. A coexistence condition with a new link between m and a0 is not excluded.
- "Not found in the record" means not found by the search words in `PRIOR.md`.
- Lean certifies that conclusions follow from premises, not the premises. Not in Lean: A4, B4, B5, C1, C3, the flux version B1b, the redshifts of section 6.

## Files

- `SHO27.lean`, `compile.txt`: exit 0, 21 statements (14 main theorems), axioms propext, Classical.choice, Quot.sound only.
- `SHO27_MUTATE.lean`, `compile_MUTATE.txt`: exit 1. True statements kept, 14 wrong twins added, each fails on its own.
- `sho27.py`, `sho27.out`: 23 of 23, exit 0. `sho27_MUTATE.out` (sign of the law's term flipped): 6 checks fail, exit 1.
- `PRIOR.md`, `CANDIDATES.md`, `CANDIDATES_R2.md` (rounds 2 and 3), `DEPARTURES.md`.
