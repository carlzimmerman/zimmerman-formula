# MBF layer-claim addendum: FROZEN CRITERIA for the check that the co-falling layer cannot move with the body

This addendum was committed alone on 2026-12-22, before any script or number of this check. It was added under Carl's
request that the lane keep going. It answers MBF14's caveat (`MBF14_sum_rule_blind/RESULT.md`): the co-falling state
needs a layer of charge with no net force on it.

It checks a claim supplied by the coordinating session. The claim is checked, not trusted. Its comparison with part A
(MBF9, MBF10) is made only after those lanes report. Nothing here is passed to them before then.

Standing conditions:
- information only, and only for mu_K = 0. P9 is not evaluated;
- no gate word moves, and rows keep their grading;
- kappa = 1/2, 5.41 and L* are FITTED;
- the footings are never pooled;
- nothing here says the data favour the framework;
- README, STANDING, the flagship and the website are untouched.

The charge is cold dark energy, never a particle.

## L1. The claim (the steps to be checked)

The equations are those of V3_FULL_PICTURE lines 25-60 at mu_K = 0:
- Poisson: lap phi = 4 pi G (rho_b + rho_tau);
- hold equation: div[(1 - mu) grad Xi] = 4 pi G rho_tau;
- the charge's acceleration: a = -grad phi + grad Xi.

Write F(E) = (1 - mu(abs(E) / a0)) E and G(E) = mu(abs(E) / a0) E = E - F(E).

**Step 1, the jump at a sheet.** Take a single layer of charge with surface density sigma, with phi and Xi continuous
across it.
- Poisson gives [d_n phi] = 4 pi G sigma.
- The hold equation gives [F(E_n)] = 4 pi G sigma, where grad Xi is normal on both sides.
- Tangential derivatives are continuous.
- So [a_n] = -4 pi G sigma + [E_n] = G(E_out) - G(E_in).

**Step 2, why the formula is exact on D's surface.** In the co-falling state grad Xi is radial inside D, because the
isolated law holds there. Xi's tangential derivative is continuous, so grad Xi is normal on the outer side of the
surface too. The formula of step 1 therefore holds at every point of D's surface.

**Step 3, signs.** F and G strictly increase.
- sign(sigma) = sign(E_out - E_in) = sign([a_n]).
- So [a_n] = 0 only where sigma = 0.

**Step 4, the sheet's own elements.** These accelerate at a value between the two sides: the claim says the mean.
- The check uses the version that follows from resolving the thickness: the mass-weighted acceleration across a layer
  of finite thickness lies strictly between a_in and a_out.
- With a = A inside and a = 0 outside, the layer cannot move with D. Both halves of MBF4's layer lag, away from the
  host.
- Conditions to state beside the word:
  - the charge is pressureless;
  - the check covers a layer at rest relative to D;
  - whether a stationary flow of charge through the layer could replace a layer at rest is said plainly, as open or
    closed.

**Step 5, no sheet or a gap.**
- Without a sheet, a is continuous wherever the density is finite. So a zone of charge that shears between A and 0 must
  exist, and it is not an equilibrium.
- A charge-free gap is over-determined. In the deep limit Xi - phi is harmonic there, with Cauchy data A.x + C on the
  inner surface. By unique continuation it cannot become constant on the outer surface unless A = 0.

**Step 6, sourcing.** With mu = x / (1 + x), abs(F) < a0. MBF4's linear-medium layer needs
[F] = -3 (1 - mu_e) g_ext cos(theta), which cannot be met where it would carry F past +-a0.
- With x_i = x_e at r_t,law, the far-side limit is abs(cos theta) < 1 / (3 x_e) and the host-side limit is
  abs(cos theta) < (1 + 2 x_e) / (3 x_e). Which side is which follows from the sign of sigma.
- Report the share of the sphere where the layer cannot be sourced, per system and footing: the wide binary or star at
  the Sun's place, Pal 4, Pal 3, Draco.

## L2. Words (frozen before any number)

**Overall:**
- **LAYER-CLAIM-HOLDS:** steps 1 to 5 hold, each with its conditions. The co-falling state is then not an equilibrium
  at mu_K = 0: CO-FALLING-NOT-EQUILIBRIUM.
- **LAYER-CLAIM-FAILS-AT-STEP-n:** with the term that breaks it.

**Step 6, per system and footing:**
- **SOURCING-BOUND-BITES:** a share > 0 of D's surface cannot carry the layer. The share is given.
- **SOURCING-BOUND-CLEAR:** the share is 0.

**Comparison with part A, after MBF9 and MBF10 report:**
- **AGREES-WITH-PART-A:** part A ends COFALLING-UNSTABLE or COFALLING-ERODES on about the stripping time.
- **DISAGREES-WITH-PART-A:** part A keeps the state for many stripping times. The place to look is then step 4 (the
  layer's own acceleration).

## L3. Lane and rules

**MBF15_layer_jump** is done by the lead:
- sympy checks of steps 1 to 4 and 6;
- a numerical thickness-resolved check of step 4 (no grid solve: a 1-D layer profile only);
- step 6 per system and footing, with MBF5's inputs;
- Lean: the jump identity, and strict monotonicity giving [a_n] = 0 iff sigma = 0 and the strict betweenness of step 4,
  with a mutant twin that must fail.

Rules:
- At most 1 process at a time, nice'd. The machine is heavily loaded.
- Commits use explicit paths inside the folder only. Nothing is pushed until the whole addendum is finished.
