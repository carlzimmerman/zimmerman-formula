# MBF14 RESULT: sum rule for a co-falling body (blind analytic lane)

**Word: SUM-RULE-HOLDS, with conditions.** From form B's weak-field system at mu_K = 0, momentum balance
gives

    A = M_b g_ext / (M_b + M_D)                         (force M_b g_ext, inertia M_b + M_D)
    G_eff(r)/G = M_N(<r) / M_b,   M_N(<r) = M_b + M_D + M_left(<r)       (angle-averaged pull, Gauss)
    (G_eff/G)(A/g_ext) = M_N(<r) / (M_b + M_D) = 1 + M_left(<r) / (M_b + M_D)

The product is exactly 1 at the edge of the carried sphere (r = R+), for every R and every carried share,
provided the host's charge is held at the body's place. The term that breaks it elsewhere is
M_left(<r)/(M_b + M_D), the charge left behind between R and the test body. For a distant test body (linear
far field) the product is 1 only along the host-field axis and only if M_D = M_b (1/mu(x_e) - 1), which is
the isolated line-47 charge inside r_t,law. There A = mu(x_e) g_ext, which equals the host's Newtonian
baryons-only field when the host is spherical and held.

Information only. Nothing is adopted, no gate word moves, and P9 is not evaluated. The lane works at
mu_K = 0, in the weak field, with the simple mu = x/(1+x). kappa = 1/2, 5.41 and L* are FITTED. The two
footings are never pooled. The charge is cold dark energy. The lane read only `V3_FULL_PICTURE.md`
lines 25 to 60 (see DEPARTURES.md).

Checks: `mbf14_sum_rule.py` writes `mbf14_sum_rule.out`. It runs 70 checks and none fail. The mutation
(`MBF14_MUTATE=1`) writes `mbf14_sum_rule_MUTATE.out`. Its word changes to SUM-RULE-FAILS and 8 checks fail.

## 0. Equations and assumptions

These are the equations of lines 53 to 56 at mu_K = 0. Here s = |grad Xi|^2, and J_Y = mu(sqrt(s)/a0) - 1
= dJcal/ds, with Jcal(s) = -2 a0^2 [u - ln(1+u)] and u = sqrt(s)/a0. Constant Lambda and the factors of c^4
are dropped (check 1c).

    lap phi = 4 pi G (rho_b + rho_tau),     4 pi G rho_tau = - div(J_Y grad Xi)
    D v_b/Dt = - grad phi,                  D v_tau/Dt = - grad phi + grad Xi

- **S1.** Weak field, mu_K = 0, and the system above is taken as exact at this order.
- **S2.** Each species obeys continuity. The momentum of a species is therefore d/dt of its mass moment,
  int rho x dV. The charge density may be negative in places, as in the layer, and its inertia is its density.
- **S3.** The host's field g_ext = -grad phi_host is uniform over the body and over a surrounding region much
  wider than r_t,law (intermediate asymptotics). In that region the body's perturbation is linear about g_ext.
- **S4.** The host's charge is held at the body's place: grad Xi_host = grad phi_host. Section 5 drops this.
- **S5.** Outside R the charge is held (Xi = phi + C'). Every exterior element therefore feels no net force,
  and none of it is carried.
- **S6.** Inside R the baryons and the carried charge M_D move rigidly. The layer at R has
  Sigma = Sigma_0 cos(theta) about the host-field axis and moves with the unit as a pattern of fixed
  amplitude.
- **S7.** The force on the layer is the thin-smooth-layer limit, which is the jump of the stress across it.
- **S8.** The result is for an instant at which the unit is at rest relative to the exterior charge (or speeds
  are small). Momentum fluxes of order rho V^2 through R are dropped.

## 1. The acceleration A of the unit

**1.1 Momentum identities.** Poisson and the hold equation each turn a force density into a divergence
(checks 1a and 1b with a generic Xi and a generic J_Y; check 1e with the action's J at random points; the
negative control 1e' bites):

    rho (-d_i phi)     = -(1/4piG) d_j [ d_i phi d_j phi - (1/2) delta_ij |grad phi|^2 ]
    rho_tau d_i Xi     = -(1/4piG) d_j [ J_Y d_i Xi d_j Xi - (1/2) delta_ij Jcal(s) ]

So the total force on the matter inside any closed surface is a surface integral:

    F_i[V] = -(1/4piG) oint [ d_i phi d_j phi + J_Y d_i Xi d_j Xi - (1/2) delta_ij (|grad phi|^2 + Jcal) ] n_j dA

Neither equation contains a time derivative of the fields beyond those inside Xi. The identity therefore holds
at every instant, there is no field momentum at this order, and the total momentum
int(rho_b v_b + rho_tau v_tau) of an isolated system is conserved.

**1.2 No self-force.** For an isolated held body (Xi = phi + C), the bracket becomes the line-47 stress
mu d_i phi d_j phi - (1/2) delta_ij F(s), with dF/ds = 1 + J_Y = mu (check 1d). This stress is divergence-free
wherever there are no baryons, so the force equals the integral at infinity. There the field is radial to
leading order, oint n_i (mu g^2 - F/2) dA = 0, and the corrections fall off. The body's own held charge
therefore exerts no net self-force. Once a host is present, "self" and "host" cannot be separated in the
nonlinear Xi stress, so the lane computes only the total.

**1.3 Flux identity.** div(grad phi + J_Y grad Xi) = 4 pi G rho_b, whatever the charge does (check 1f). The
flux of this vector through any surface is therefore 4 pi G times the enclosed baryons. In a held region the
vector is mu grad phi.

**1.4 The force on the unit.** The exterior is held (S5), so the stress has no divergence there. The surface
just outside R can therefore be pushed out to the linear far field, where grad phi = -g_ext + grad psi and
Xi = phi + C'. Linearising (checks 2a to 2c) gives

    T n |_lin = (grad phi_host) (n . D grad psi) + [curl terms],     D = mu_e (I + L z z),  L = 1/(1 + x_e)

The curl terms integrate to zero on a closed sphere, and the quadratic terms vanish at large r. The flux
identity sets oint n . D grad psi = 4 pi G M_b. So

    F_unit = M_b g_ext

This holds whatever R, M_D, the layer or the interior solution are. The quadrature of section 3 confirms it on
the anisotropic far-field solution at x_e = 0.1, 0.5, 1, 2 and 10. The force does not depend on r, and its
transverse components are zero.

**1.5 Inertia.** By S2, the momentum is d/dt of the mass moment. The baryons and the carried charge move at
the unit's speed V and carry (M_b + M_D) V. The layer's net mass is oint Sigma_0 cos(theta) dA = 0, and its
mass moment, (4 pi/3) Sigma_0 R^3 along the axis, is fixed, so the layer carries no momentum (check 4c).
Hence

    A = M_b g_ext / (M_b + M_D)

**1.6 Does the host's pull act on the carried charge?** Yes, through phi. The charge's force law contains
-grad phi, so the host's phi pull acts on every charge element exactly as on a baryon. A held host also
pushes with +grad Xi_host = grad phi_host, and on an unscreened element this cancels the pull exactly: the
host's net force per unit charge is h = grad(Xi_host - phi_host) = 0. Inside the layer the host's Xi is
screened, so locally the carried charge does feel the host's phi pull. Summed over the whole unit, however,
the stress identity leaves only M_b g_ext. The remaining -M_D g_ext sits in two places: the Xi force on the
layer and the pull of the charge left outside R. How it splits between them needs the interior solution; A
does not.

**1.7 Limits of the posited state.** The lane assumes the brief's state; it does not show that the state
exists.

- **A rigid layer of fixed amplitude needs zero net force on the layer.** If that force, F_layer, is not zero,
  the layer's mass moment changes and A becomes (M_b g_ext - F_layer)/(M_b + M_D).
- **The held exterior stays at rest while the unit accelerates.** Its elements feel no force, so a held
  pattern cannot follow the unit.

The result is therefore an instantaneous acceleration (S8). It is not a steady state.

## 2. The pull on a distant test body (G_eff)

- **Gauss (exact).** The angle-averaged radial pull at separation r is G M_N(<r)/r^2, with
  M_N(<r) = M_b + M_D + M_left(<r). Here M_left(<r) is the net charge left behind between R and r. Define
  G_eff(r) = G M_N(<r)/M_b. At R+ this gives G_eff = G (M_b + M_D)/M_b, because the layer's net mass is zero.
- **Linear far field (r well beyond r_t,law).** The body's perturbation is the anisotropic point solution of
  the linearised line-47 operator. Its flux is M_b, whatever R and M_D are:

      psi = - G M_b / (mu_e sqrt(1+L)) * (x^2 + y^2 + z^2/(1+L))^(-1/2)

  - Along the host-field axis: G_eff = G / mu_e, exactly.
  - Perpendicular to it: G_eff = G / (mu_e sqrt(1+L)).
  - Angle-averaged: G_eff = G f(L)/mu_e, with f(L) = arcsin(sqrt b)/(sqrt b sqrt(1+L)) and b = L/(1+L).

  Equivalently, M_N(inf) = f(L) M_b / mu_e, so the net charge left behind out to infinity is
  M_left = f(L) M_b/mu_e - M_b - M_D. Shells inside the linear region carry no net charge. All of this is
  confirmed by the quadrature of section 3.

## 3. The relation and its conditions

    (G_eff(r)/G) (A/g_ext) = M_N(<r)/(M_b + M_D) = 1 + M_left(<r)/(M_b + M_D)

- **At R+ the product is 1 exactly, for every R and every carried share (check 5a).** This is momentum balance
  itself. The force is M_b g_ext. The inertia is the carried Newtonian mass. The near pull is G times the same
  carried Newtonian mass, so whatever charge the unit carries raises its pull by the same factor that it
  lowers its fall.
- **Distant test body, along the axis:** the product is M_b/(mu_e (M_b + M_D)). It equals 1 if and only if
  M_D = M_b (1/mu_e - 1) (check 5b).
- **Distant test body, angle-averaged:** f(L) M_b/(mu_e (M_b + M_D)).
- **Distant test body, perpendicular:** M_b/(mu_e sqrt(1+L) (M_b + M_D)).
- **No single carried share makes the far-field product 1 in every direction.** The charge left behind is
  anisotropic, while the carried unit's monopole is not.
- **The isolated line-47 profile carried out to a general R:** A = mu(x_R) g_ext, and the far-axis product
  is mu(x_R)/mu(x_e), with x_R = g_iso(R)/a0 (check 5c). It is above 1 inside r_t,law, 1 at r_t,law and
  below 1 beyond.

**The breaking term is M_left(<r)/(M_b + M_D).** In the far field it takes the form of the factors f(L) and
(1+L)^(-1/2) off the axis.

## 4. Carried charge = the isolated held charge inside r_t,law

- **The held charge.** By Gauss on the hold equation, the isolated held charge inside r is
  M_tau(<r) = M_b (1/mu(x) - 1) = M_b a0/g(r) (checks 4a and 4b).
- **The radius.** The isolated field equals g_ext at r_t,law = sqrt(G M_b/(mu_e g_ext)). There
  M_D = M_b (1/mu_e - 1) = M_b/x_e, with x_e = g_ext/a0.

      A = mu(x_e) g_ext = g_ext x_e/(1 + x_e)

- **Comparison with the host's Newtonian field.** A spherical held host obeys mu(x_e) g_ext = g_N,host exactly
  at the body's place. So A = g_N,host: the unit falls at the host's Newtonian baryons-only field. For a
  non-spherical host the two differ by the line-47 curl term.
- **The products at r_t,law.**
  - At R+: 1.
  - Far along the axis: 1.
  - Far, angle-averaged: f(L).
  - Far, perpendicular: (1+L)^(-1/2).

Illustrative g_ext values (no data used), with M_b = 1 solar mass for r_t,law. Each footing has its own table.

| canonical a0 = 9.3603e-11 | x_e | mu_e = A/g_ext | M_D/M_b | r_t,law [AU] | far avg | far perp |
|---|---|---|---|---|---|---|
| g_ext = 1e-11 | 0.1068 | 0.09652 | 9.360 | 78391 | 0.7996 | 0.7248 |
| 3e-11 | 0.3205 | 0.24271 | 3.120 | 28541 | 0.8229 | 0.7544 |
| 1e-10 | 1.0683 | 0.51652 | 0.936 | 10716 | 0.8738 | 0.8210 |
| 3e-10 | 3.2050 | 0.76219 | 0.312 | 5093 | 0.9304 | 0.8988 |
| 1e-9 | 10.683 | 0.91441 | 0.094 | 2547 | 0.9729 | 0.9598 |

| alt a0 = 1.1312e-10 | x_e | mu_e = A/g_ext | M_D/M_b | r_t,law [AU] | far avg | far perp |
|---|---|---|---|---|---|---|
| g_ext = 1e-11 | 0.0884 | 0.08122 | 11.312 | 85456 | 0.7973 | 0.7219 |
| 3e-11 | 0.2652 | 0.20961 | 3.771 | 30712 | 0.8174 | 0.7474 |
| 1e-10 | 0.8840 | 0.46922 | 1.131 | 11243 | 0.8642 | 0.8083 |
| 3e-10 | 2.6521 | 0.72618 | 0.377 | 5218 | 0.9213 | 0.8860 |
| 1e-9 | 8.8402 | 0.89838 | 0.113 | 2570 | 0.9681 | 0.9528 |

## 5. The host's charge not held at the body's place

Let h = grad(Xi_host - phi_host) be nonzero and uniform at the body. The host's charge there then feels a net
force and falls with acceleration h. One extra assumption is needed:

- **N1.** Outside R the body's own perturbation is held relative to the host, i.e. Xi - phi = Xi_host - phi_host
  + const there. Each exterior element then feels h.

Under N1, the linearised stress (checks 2b and 2d) and the quadrature at h/g = +0.3 and -0.4 give the
following:

- **The force on the big sphere** is F_big = M_b g_ext + h M_tau,enc. Subtracting the force h M_left on the
  exterior charge leaves

      F_unit = M_b g_ext + M_D h,     A = (M_b g_ext + M_D h)/(M_b + M_D)

  At the r_t,law share this is A = mu_e g_ext + (1 - mu_e) h.
- **The sum rule fails.** At R+ the product is 1 + (M_D/M_b)(h_par/g_ext), so the breaking term is
  (M_D/M_b)(h_par/g_ext).
- **The far field changes.** Its operator becomes mu(x_H)(I + L(x_H) H H), with x_H = |grad Xi_host|/a0 (check
  2d). Along H, G_eff = G/mu(x_H): the far field is now set by the host's Xi gradient, not by its phi gradient.
- **Other changes.** The exterior charge is no longer left at rest; it accelerates at h. The host no longer obeys
  line 47 at the body's place, so A = g_N,host is lost.
- **Special case h = g_ext (grad Xi_host = 0).** Then A = g_ext for any M_D, the same as the mutation. The far
  field then sits at x_H = 0, outside this linear treatment.

## 6. Mutation (MBF14_MUTATE=1)

The mutation lets the host's pull act on the carried charge as on baryons: the +grad Xi term of the charge's
force law is dropped (c_Xi = 0), both in the budget and in the Xi stress of the surface integral.

- The surface integral gives F_big = M_N(inf) g_ext instead of M_b g_ext. For example, at x_e = 1 it is
  1.7408 g_ext instead of 1.0000.
- A = g_ext.
- The product is (M_b + M_D)/M_b at R+ and 1/mu_e far along the axis at the r_t,law share.
- The breaking term is M_D g_ext.
- **Word: SUM-RULE-FAILS.** Eight checks fail: five F_big checks plus 5a, 5b and 5c.

The base word therefore depends on the Xi term of the charge's force law. The check bites.

## 7. What this does not do

- It does not show that the posited state exists. That state needs a rigid layer with no net force and exact
  screening.
- It is not a steady state. A held exterior cannot follow the unit.
- It does not evaluate P9, covers only mu_K = 0 with the simple mu, and makes no statement about data. No gate
  word moves.
