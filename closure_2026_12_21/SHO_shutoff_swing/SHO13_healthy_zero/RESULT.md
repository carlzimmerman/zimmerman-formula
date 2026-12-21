# WRONG-SIGN

For a law whose extra pull never falls, the natural replacements for P1 all give a dark energy that is zero or negative: zero energy density
at strong field, the finite part after removing the level pull, zero trace, zero mean pressure. This holds for every such law with a
finite missing area (Lean, except the mean pressure). The replacements that give the right sign either miss the window or leave a number free. 48
trials, none in the window 0.47 to 0.71. kappa = 1/2 stays FITTED. Information only; adopts nothing.

The adopted law p = x/(1+x) has an infinite missing area. There the finite part needs a scale inside a logarithm, and that scale is free.

## 1. Conventions and sign

- Metric (-+++), S = (c^4/16 pi G) Int sqrt(-g)[R - 2J] + matter. The lapse equation gives H^2 = J c^2/3 for constant J, so
  J(0) > 0 is a positive dark energy (`desitter_sign`). Same as SHO1.
- x = g/a0, p = x(1 - mu), G = Int_0^x p, J = (a0^2/c^4)[V - 2G]. kappa^2 = 8 pi/V, and V <= 0 leaves no kappa. kappa = 1/2 is V = 32 pi.
- Uniform field, units a0^2/(8 pi G): Lagrangian 2G - V, **energy density V + 2W** with W = x p - G (`lapse_variation`). W is the
  action's own W: -p - ln(1-p) for the adopted law (`adopted_W`).

**Lagrangian and energy are different here.** P1 as used in SHO1 sets the Lagrangian to zero: V = 2G. Setting the energy density to zero gives
V = -2W. They agree if x p -> 0 at strong field, which is the old finite case. For a healthy law x p grows, and the two have opposite signs.

## 2. The general theorem

Premises: (H) p never falls; the condition named in each line; and P2, the Einstein equation and the definition of kappa, as in SHO1.
A = p_inf is the level. D = Int (A - p) dx is the missing area.

| theorem | statement |
|---|---|
| `energy_zero_wrong_sign` | If V + 2W(X) + rho = 0 at any field X, with rho >= 0 the density that would source the extra pull, then V <= 0 and no kappa exists. |
| `finite_part_wrong_sign` | If V - 2G + 2Ax -> 0, then V <= -2x(A - p(x)) for every x, so V <= 0 and no kappa exists. |
| `finite_part_strict` | V < 0 as soon as p is below its level at one field x > 0. |
| `finite_part_is_energy_zero` | For a healthy law the finite-part condition implies V + 2W -> 0. Removing the level pull is the same as asking for zero energy density. |
| `trace_zero_wrong_sign` | The same sign for zero trace, finite part. |
| `equal_source_wrong_sign` | The same sign if energies are compared at equal source (needs also mu >= 0). |
| `flat_state_only_without_field` | Zero energy density and zero pressure together need x = 0 or p = 0. |

Proof in one line: W(x) = x p(x) - Int_0^x p >= 0 when p never falls.

**Which extra premise flips the sign?**

1. A pull that rises above its level and falls back. `positive_needs_falling_pull`: V > 0 with the finite-part condition forces this, and it
   breaks (H). This is the premise SHO9 excludes.
2. The integral taken in the total pull but the level term removed in the Newtonian pull (M1). The sign is then open, but V <= A^2
   (`newtonian_variable_bound`). kappa <= 0.71 needs a level above 7 a0 (`newtonian_variable_level`); kappa = 1/2 needs at least 10.03 a0.
   The adopted level is 1 a0.
3. A log scale below a0, for the adopted law. V = -2 ln s exactly (`adopted_log_scale`). Every kappa has exactly one s
   (`log_scale_no_selection`). kappa = 1/2 needs s = exp(-16 pi) = 1.5e-22 (`log_scale_at_half`). A scale at or above a0 gives no kappa.
4. J = 0 at a finite field X. The sign is right and V = 2G(X): SHO1's trade of kappa for X.

The class is not empty: `example_law` shows p = (1 - e^(-2x))/2 is healthy, has level 1/2 and gives V = -1/2.

## 3. All candidates

Laws: S = adopted. Q = p = A[1 - (1 + x/(Aq))^(-q)], A = (q+1)/(2q), for q = 1.5, 2, 3 and infinity; same low-field law, D = A^2 q/(q-1).
"-" means no kappa. Unless noted the law itself stays healthy, since only the zero of energy is moved.

| id | statement | finite? | V | kappa canonical | kappa alt | killed by |
|---|---|---|---|---|---|---|
| Z1 | finite part, linear term removed; Q | yes | -4.17 to -0.50 | - | - | sign |
| Z2 | same with the log, scale a0; S | yes | 0 | - | - | no dark energy |
| Z3 | log scale c^2/L\* | yes | -42.2 | - | - | sign |
| Z4 | J = 0 at x = c^2/(L\* a0); S | yes | 8.2e16 | 1.8e-8 | 1.5e-8 | far too small; needs a length of 573 / 474 Mpc, not 21.7 / 22.9 pc |
| Z5a | J = 0 at a neutron-star surface | yes | 7.6e42 | 1.8e-21 | 1.5e-21 | far too small |
| Z5b | J = 0 at the Planck acceleration | yes | 1.4e122 | 4.2e-61 | 3.5e-61 | far too small |
| Z6 | zero energy density at P = a0; S and Q | S no, Q yes | Q as Z1 | - | - | sign |
| Z7 | zero trace; S (scale a0) | yes | 1 | 5.01 | 4.15 | MISS; log scale free |
| Z7 | zero trace; Q | yes | as Z1 | - | - | sign |
| Z8 | zero mean pressure; S (scale a0) | yes | 2/3 | 6.14 | 5.08 | MISS; log scale free |
| Z8 | zero mean pressure; Q | yes | as Z1 | - | - | sign |
| Z9 | zero total for a bound system, edge at the cosmic push | - | - | - | - | no solution; the edge falls where the pull is c^2/R |
| Z10 | zero average over the sphere gN > a0; S / E | yes | 4.75 / 3.00 | 2.30 / 2.89 | 1.90 / 2.39 | MISS |
| Z11 | flat space exact at x = 1 | - | 0.61 and -0.39 | - | - | the two demands contradict each other |
| Z12 | zero average over the universe | yes | <= 0.0094 | >= 52 | >= 43 | set by the environment; far too large |
| M1 | level removed in the Newtonian pull; S (scale a0) | yes | 2 | 3.54 | 2.93 | MISS; log scale free |
| M1 | same; Q | yes | -2.78 to 0 | - | - | sign |
| M2 | all at equal source; S (scale a0) | yes | 1 | 5.01 | 4.15 | MISS; log scale free |
| M2 | same; Q | yes | -3.47 to -0.25 | - | - | sign |
| M3a | log scale = de Sitter acceleration; S | yes | 1.05 | 4.89 | 4.05 | MISS |
| M3b | log scale = c sqrt(G rho); S | yes | 2.36 | 3.26 | 2.70 | MISS |
| M4 | zero average over the de Sitter static patch; S | yes | 1.01 | 4.98 | 4.12 | MISS |
| M5 | average energy density zero in the sphere; S | yes | -1.25 | - | - | sign |
| M6 | sphere ends where extra = Newtonian pull; S | yes | 2.24 | 3.35 | 2.77 | MISS |
| M7 | level taken out of the law; Q | yes | as Z1 | - | - | sign, and the pull is negative (unhealthy) |

For Z4 and Z5 a0 is solved together with kappa. The alt column is the canonical value times 0.8275; for Z4, alt solved with its own L\* gives
1.53e-8.

**Why the misses are so far off.** V = 32 pi needs fields near 54 a0. A rule tied to a0 gives V of order 1 and kappa of 2 to 6. A
rule tied to a strong field of nature gives kappa below 1e-7. The sphere average reaches kappa = 1/2 only for a radius 0.238 times that of gN = a0, and
nothing singles that out.

## 4. Counting

48 trials here (14 give a kappa on the canonical footing), 0 in the window. With the earlier 168: 216. 1 - (6/7)^216 = 1 - 3.5e-15. For 48 random
closed forms at least one hit was 99.9 % likely, so zero hits is itself less than expected; the values are not spread like random forms.
No value needed the DERIVED test.

## 5. Premises that died, round by round

- Z1 (variable = total pull) -> M1: sign open, level too low. M1 (mixed variables) -> M2, equal source: wrong sign again.
- Z2 (scale a0) -> M3a, M3b: right sign, miss.
- Z10 (volume) -> M4, M6; Z10 (averaged quantity) -> M5: miss, miss, wrong sign.
- Z1 (level kept in the law) -> M7: same V, and unhealthy.

## 6. Earlier lanes

- The expectation in A5 is confirmed: J(0) <= 0 for the finite part. For the adopted law it depends on the log scale.
- P1's name "zero energy" is loose. It is a zero of the Lagrangian. No earlier result changes, since both agree when x p -> 0.
- No numerical error was found in SHO1, SHO2, SHO9 or SHO10. They were read, not re-audited.

## Limits

- Lean certifies that conclusions follow from premises, not the premises. Not in Lean: Z4, Z5, Z8 to Z10, Z12, M3 to M7 as numbers, and the pressures.
- Energy density and pressures are for a uniform static field. In a real field the density rho that would source the extra pull is added;
  for rho >= 0 it makes V more negative (`energy_zero_wrong_sign`). Its size around a mass was not computed.
- The theorems need a finite level or a named field X. A healthy law with an unbounded pull is covered by the energy-density theorem only.
- Z10, Z12, M4 and M5 are conditions on averages. No action that yields them was written down. M4 ignores back-reaction.
- Z7, Z8, M1 and M2 for law S use a0 as the log scale. Another scale moves V to any value.
- These are the zeros of energy tried here. The list is not proved complete.

## Files

- `SHO13.lean`, `compile.txt`: exit 0, 25 statements, axioms propext, Classical.choice, Quot.sound only.
- `SHO13_MUTATE.lean`, `compile_MUTATE.txt`: exit 1. The true statements are kept and 20 wrong twins added; all 20 fail, each on its own.
- `sho13.py`, `sho13.out`: 15 of 15, exit 0. `sho13_MUTATE.out` (sign of the law's term flipped): exit 1.
- `CANDIDATES.md`, `CANDIDATES_R2.md`, `DEPARTURES.md`.
