# MBF14: sum rule for a co-falling body, blind analytic lane (derivation plan)

Committed alone, before any script, output or result. Information only; adopts nothing; moves no gate
word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical a0 = 9.3603e-11 m/s^2 and alt
a0 = 1.1312e-10 m/s^2 are never pooled. The charge is cold dark energy, not a particle.

## Inputs (the only file read)

`covariant_push_2026_10_22/V3_FULL_PICTURE.md` lines 25 to 60: the weak-field system at mu_K = 0,

    Xi = phi - d_t sigma + |grad sigma|^2 / 2
    4 pi G rho_tau = - div( J_Y grad Xi ),        J_Y = mu(x) - 1,  x = |grad Xi| / a0,  mu = x/(1+x)
    lap phi = 4 pi G (rho_b + rho_tau)
    D v_tau / Dt = - grad phi + grad Xi ,         D v_b / Dt = - grad phi

and the held state Xi = phi + C, which turns the pair into the line-47 law div( mu grad phi ) = 4 pi G rho_b.
No other file of the MBF folder, nor U1, KSD1 or MVS1, is opened.

## Assumptions to be stated (each named in RESULT.md)

- S1 weak field, mu_K = 0, the system above taken as exact at this order.
- S2 each species (baryons, charge) obeys continuity, so a species' momentum is d/dt of its mass moment
  int rho x dV; the charge's density may be negative in places (a surface layer), and its inertia is its
  density.
- S3 the host's field is uniform over the body and over a surrounding region much larger than the radius where
  the body's own field falls below g_ext (intermediate asymptotics, as in an external-field problem).
- S4 the host's charge is held at the body's place: Xi_host = phi_host + C', so grad Xi_host = grad phi_host.
- S5 outside the sphere R the charge is held (Xi = phi + C' throughout the exterior), i.e. not carried.
- S6 inside R the carried charge M_D and the baryons M_b move rigidly; the layer at R has surface density
  proportional to cos(theta) about the host-field axis and moves with the unit as a fixed pattern.
- S7 the force on a surface layer is the limit of the force on a thin smooth layer (defined by the jump of the
  stress across it).
- S8 the instant considered has the unit at rest relative to the exterior charge (or speeds small), so
  momentum fluxes of order rho V^2 through R are dropped.

## Routes

1. Item 1 (A). Build the two stress tensors that the equations imply:
   - gravity: rho (-d_i phi) = - (1/4piG) d_j [ d_i phi d_j phi - (1/2) delta_ij |grad phi|^2 ] (from Poisson);
   - charge's Xi force: rho_tau d_i Xi = - (1/4piG) d_j [ J_Y d_i Xi d_j Xi - (1/2) delta_ij Jcal(s) ],
     s = |grad Xi|^2, dJcal/ds = J_Y (from the hold equation).
   The total force on the matter inside any closed surface is then a surface integral. Check: (a) the body's
   own held charge gives no net self-force (isolated body, symmetric far field); (b) in a held region the sum of
   the two tensors is the line-47 (AQUAL) stress with F' = mu, divergence-free where there are no baryons;
   (c) the flux identity: the vector grad phi + J_Y grad Xi has divergence 4 pi G rho_b, whatever the charge
   does. Push the surface from just outside R through the held exterior to the linear far field, linearise about
   the uniform host field, and read the force on the unit. Divide by the unit's inertia (baryons + carried charge
   + layer, the layer's net mass to be computed). Say whether the host's pull acts on the carried charge by
   splitting the host's phi-pull and Xi-pull on an unscreened charge element.
2. Item 2 (G_eff). Gauss on Poisson gives the angle-averaged radial pull at separation r as G times the
   Newtonian mass inside r: baryons + carried charge + charge left behind between R and r. The far field (linear
   about g_ext) is the anisotropic point solution of the linearised line-47 operator; read the pull along and
   across the host-field axis and the angle-averaged Newtonian mass, each as G_eff.
3. Item 3. Form (G_eff/G)(A/g_ext); find for which R / carried shares / directions / separations it equals 1
   and name the term that breaks it otherwise.
4. Item 4. Isolated held charge of the line-47 law inside r: from Gauss on the hold equation; evaluate at the
   radius where the isolated field equals g_ext; give A via mu(x_e), x_e = g_ext / a0; compare with the host's
   Newtonian baryons-only field (via the host's own line-47 relation, stating when that relation is exact).
5. Not-held host: let h = grad(Xi_host - phi_host) at the body be nonzero and uniform; redo routes 1 to 3 with
   the linearised Xi stress about grad Xi_host = grad phi_host + h; state the extra assumption needed for the
   exterior.

## Word (as set by the lane brief)

SUM-RULE-HOLDS if a relation of the form (G_eff/G)(A/g_ext) = 1 follows, with its conditions;
SUM-RULE-FAILS otherwise, with the term that breaks it.

## Checks

- `mbf14_sum_rule.py` (sympy + small numpy quadrature, one process, nice -n 10): the two stress identities with a
  generic Xi and a generic Jcal, then with the action's J and a concrete Xi at random points; the held-stress
  reduction; the flux identity; the linearised stress reduction about a uniform field (held and not held);
  quadrature over a sphere of the anisotropic far-field solution: flux, force on the unit, axis / perpendicular /
  angle-averaged pull; the isolated charge profile; the momentum budget and the product; per-footing numbers
  for illustrative g_ext values (no data used). Output `mbf14_sum_rule.out`.
- Mutation `MBF14_MUTATE=1`: the host's pull acts on the carried charge as on baryons (the +grad Xi term of the
  charge's force law is dropped for the host's field, and the Xi stress is dropped from the force budget). The
  check of the base word must change. Outputs `mbf14_sum_rule_MUTATE.out`, separate files.
- DEPARTURES.md for anything that departs from this plan.
