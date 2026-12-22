# MBF15 RESULT: can the co-falling layer of charge move with the body?

**Word: LAYER-CLAIM-HOLDS, with the conditions below.** For MBF4's co-falling state as described, which has a layer
of charge at D's edge, the result is **CO-FALLING-NOT-EQUILIBRIUM** at mu_K = 0.

- **No element moves with the body.** Every element of the layer accelerates differently from the body it should move
  with. Both halves lag, away from the host.
- **No way round without a layer.** A zone of charge between the body and the host must shear. A gap with no charge
  cannot carry the change in the deep limit.

Information only, and only for mu_K = 0. P9 is not evaluated. No gate word moves. kappa = 1/2, 5.41 and L* are FITTED.
The footings are never pooled.

**Sourcing bound:**
- **SOURCING-BOUND-BITES for the wide binary at the Sun's place:** 45-53% of D's surface cannot carry MBF4's layer at
  all, on both footings.
- **SOURCING-BOUND-CLEAR** for Pal 4, Pal 3 and Draco.

**Comparison with part A** (AGREES / DISAGREES-WITH-PART-A) is made only after MBF9 and MBF10 report. It is not
done here, and nothing here was passed to them.

**Where the claim came from.** The claim was supplied by the coordinating session and checked here, not trusted. The
contract is `../FROZEN_CRITERIA_LAYER_CLAIM_ADDENDUM.md`, local 0e94fa6864, committed alone before any number.

**Equations.** V3_FULL_PICTURE lines 23-30 at mu_K = 0, with J_Y = mu - 1 and mu(x) = x/(1+x):
- Poisson: lap phi = 4 pi G (rho_b + rho_tau);
- hold equation: div[(1 - mu) grad Xi] = 4 pi G rho_tau;
- the charge's acceleration: a = -grad phi + grad Xi.

Write F(E) = a0 E/(a0 + |E|), the hold flux, and G(E) = E|E|/(a0 + |E|). Then E = F + G.

## Steps

| step | claim | check | word |
|---|---|---|---|
| 1 | at a sheet, [a_n] = G(E_out) - G(E_in) | sympy for all four sign branches; Lean `jump` | HOLDS: phi and Xi continuous, no baryons on the sheet |
| 2 | exact on D's surface | for MBF4's sphere, Xi is constant on D (radial inside), so grad Xi is normal on both sides | HOLDS for the sphere, see note |
| 3 | [a_n] = 0 only where sigma = 0, and sign([a_n]) = sign(sigma) | F and G strictly increasing (Lean `F_strictMono`, `G_strictMono`, `jump_zero_iff`, `jump_pos_iff`); sign checked on every sourceable point of each system | HOLDS |
| 4 | the layer's own elements cannot move with D | stronger than the claim's "mean": in a one-signed layer of any thickness, d_n phi - F(E) is constant across it, so a = G(E) - K with E monotone, and every interior element lies strictly between a_in and a_out (Lean `between`, `mean_between`; numerical sin^2 profile, mass-weighted fraction 0.34-0.76 of the jump) | HOLDS, conditions below |
| 5a | without a sheet, charge between D and the host shears | same formula: a is continuous wherever the density is finite | HOLDS |
| 5b | a gap with no charge cannot carry a from A to 0 | deep limit: Xi - phi is harmonic, and the Cauchy data A.x + C on D fix it to A.x + C, so a = A across the gap (sympy modes l = 0..3; Lean `gap_l0`, `gap_l1`) | HOLDS in the deep limit; outside it, over-determined but not shown impossible |
| 6 | the layer cannot be sourced where it would push |F| past a0 | Lean `F_bound`, `far_side`, `host_side`; shares below | BITES for the wide binary, CLEAR for the others |

**Step 2 note.** The claim says the formula is exact "for any shape", because grad Xi is radial inside. That reason
holds only for a sphere. The conclusion still holds for any shape:
- With a tangential field E_t, continuous across the sheet, the normal flux is F_n = a0 E_n/(a0 + |grad Xi|), and
  [a_n] = [G_n] with G_n = E_n |grad Xi|/(a0 + |grad Xi|).
- At fixed E_t, both increase strictly in E_n. The numerators are a0^2 + a0 E_t^2/|grad Xi| and
  a0 E_n^2 + |grad Xi|^2 (a0 + |grad Xi|), both positive; this is checked in sympy on a grid.
- So steps 3 and 4 go through for any shape.

**Conditions for step 4, stated beside the word:**
- The charge is pressureless.
- The layer is at rest relative to D.
- The layer is one-signed locally. This holds, because sigma's sign is set by cos(theta).
- **Open: whether a stationary flow of charge through the layer could replace a layer at rest.** This check does not
  close it. The record's constant-velocity result (NO STEADY STATE at mu_K = 0, `RESULT.md`, origin c8ff112ae3) bears
  on it, but it is a different set-up.

**Step 5b outside the deep limit.** The hold operator is nonlinear there, and Xi - phi is no longer harmonic. The
Cauchy data from inside still fix the gap's solution, so asking for a = 0 at the gap's outer edge is an extra
condition. This check does not show that it can never be met.
- How deep the systems are at the edge: x_e is 0.08-0.12 for Pal 4, Pal 3 and Draco, where 1 - mu is about 0.9, so they
  are nearly deep.
- The wide binary, with x_e 1.6-2.5, is not deep.

## MBF4's layer and the sourcing bound

**The layer MBF4 needs.** The record's layer, sigma = sigma0 cos(theta) with z toward the host, gives a uniform field
inside D (sympy: harmonic on both sides, phi continuous, [d_r phi] = 4 pi G sigma0 cos(theta)). Cancelling the uniform
part of grad Xi inside, with A = mu_e g_ext, needs exactly:

    sigma0 = -3 (1 - mu_e) g_ext / (4 pi G)

This is a statement about Poisson only, so it holds whatever the medium. The hold equation then asks for:

    F_out = F_in + 4 pi G sigma = a0 x_e (1 - 3 cos theta) / (1 + x_e)

At R = r_t,law, F_in = F(x_e a0), with x_i = x_e.

**Where it can be sourced.** Since |F| < a0:
- far side: cos(theta) > -1/(3 x_e);
- host side: cos(theta) < (1 + 2 x_e)/(3 x_e).

The claim's symmetric form, |cos theta| > 1/(3 x_e) on both sides, is right on the far side. **It overstates the host
side**, where the margin is larger.

| system, footing | x_e | far-side share unsourceable | host-side share | total | claim's symmetric form | [a_n]/g_ext at cos theta = -1, -0.5, 0, +0.5, +1 |
|---|---|---|---|---|---|---|
| wide binary, canonical | 1.8995 | 0.412 | 0.079 | **0.491** | 0.825 | none, none, 0, -0.739, none |
| wide binary, canonical (2nd x_e) | 2.4786 | 0.433 | 0.099 | **0.532** | 0.866 | none, none, 0, -0.792, none |
| wide binary, alt | 1.5718 | 0.394 | 0.061 | **0.455** | 0.788 | none, none, 0, -0.697, none |
| wide binary, alt (2nd x_e) | 2.0509 | 0.419 | 0.085 | **0.504** | 0.837 | none, none, 0, -0.755, none |
| Pal 4, canonical | 0.0920 | 0 | 0 | 0 | 0 | +1.778, +0.527, 0, -0.104, -0.455 |
| Pal 4, alt | 0.0840 | 0 | 0 | 0 | 0 | +1.580, +0.477, 0, -0.096, -0.416 |
| Pal 3, canonical | 0.0979 | 0 | 0 | 0 | 0 | +1.930, +0.564, 0, -0.110, -0.484 |
| Pal 3, alt | 0.0887 | 0 | 0 | 0 | 0 | +1.694, +0.506, 0, -0.101, -0.439 |
| Draco, canonical | 0.1176 | 0 | 0 | 0 | 0 | +2.495, +0.693, 0, -0.130, -0.582 |
| Draco, alt | 0.1064 | 0 | 0 | 0 | 0 | +2.164, +0.619, 0, -0.119, -0.527 |

"none" marks a point that cannot be sourced. The jump grows without bound toward the edge of the sourceable band. The
two x_e values for the wide binary are MBF5's two conventions (`mbf5_systems.json`, `xe_list`). n points outward:
- on the far side [a_n] > 0, so the element falls toward the host more slowly than A;
- on the host side [a_n] < 0, the same.

Both halves lag.

**Time for the layer to leave.** Where the layer can be sourced, the jump is of order g_ext (0.1 to 2.5 g_ext). So the
layer leaves D's edge in about sqrt(2R/g_ext), the stripping time, as the claim says. This is an order of magnitude,
not a run.

## Checks, Lean and mutation

**Script.** `mbf15_layer.py` writes `mbf15_layer.out` and `mbf15_layer.json`: 39 checks, 0 FAIL. Its inputs are x_e
from `../MBF5_hosted_numerics/mbf5_systems.json`. No grid solve. One process, nice'd.

**Script mutation.** `MBF15_MUTATE=1` makes the charge feel -grad phi only. Output: `mbf15_layer_MUTATE.out` and
`.json`, with 4 FAIL, all four of the step-1 identity branches (residual E_in - E_out). The step-4 and step-6 checks
still pass under the mutation, because they do not test the acceleration law itself. That is stated, not hidden.

**Lean, `MBF15.lean`.** It compiles, with 13 theorems; `compile.txt` holds the full output.
- Theorems: `split`, `jump`, `F_strictMono`, `G_strictMono`, `jump_zero_iff`, `jump_pos_iff`, `between`,
  `mean_between`, `F_bound`, `far_side`, `host_side`, `gap_l1`, `gap_l0`.
- Each depends only on propext, Classical.choice and Quot.sound. There is no sorry.
- The premises (the two jump conditions, the acceleration law) are hypotheses. Lean certifies that the conclusions
  follow, not the premises.

**Lean mutant, `MBF15_MUTATE.lean`.** It claims the same identity with a = -grad phi. It fails to compile (`linarith
failed`, exit 1; see `compile_MUTATE.txt`).

## What this does and does not say

**Does say:**
- MBF4's co-falling state, with its layer at rest on D, is not an equilibrium at mu_K = 0.
- Removing the layer leaves either a shearing zone of charge or, in the deep limit, an impossible gap.
- For the wide binary at the Sun's place, about half of the layer MBF4 needs cannot exist at all.

**Does not say:**
- how far the state erodes, or how fast beyond an order of magnitude; that is part A's job (MBF9, MBF10);
- that a stationary flow through the layer is impossible (open);
- that a charge-free gap is impossible outside the deep limit (not shown).

It moves no row and no gate word.

**Expectation for part A, to be compared and not assumed.** COFALLING-UNSTABLE, or erosion on about the stripping
time. If part A keeps the state for many stripping times, the place to look is step 4, the layer's own acceleration,
and the flow loophole above.
