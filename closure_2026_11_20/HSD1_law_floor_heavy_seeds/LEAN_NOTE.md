# HSD1 Lean certificate

`HSD1.lean` (63 theorems, `hsd1_A1` to `hsd1_M2`) certifies the algebra that the HSD1 lane's numbers rest on. Each
theorem is stated over the reals, with every positivity it needs given as a hypothesis. It is algebra only. It does
not certify physics (the law, the brackets, the chemistry, the halo model or any literature limit), any number the
runs produced or any input's source, or any label (no kill-test verdict, window or vs-LCDM word).

- **A, virial fragment scale.**
  - A1 and A2 are the uniform-sphere virial integrals: int_0^1 3x^4 = 3/5 (Newton) and int_0^1 3x^(7/2) = 2/3 (deep
    law). A3 is the deep integrand: x^2 x sqrt(x) = x^(7/2).
  - A4: the Newtonian virial balance gives M^2 = (5 s2/G)^3 (3/(4 pi rho)), the textbook virial Jeans mass.
  - A5: the deep balance 3 s2 = (2/3) sqrt(a0 G M) gives the density-free floor M = 81 s2^2/(4 G a0).
- **B, the floor M = f 81 sigma^4/(4 G a0).**
  - B1: sigma^4 scaling.
  - B2: with s2 = k T/m, M(T2) T1^2 = M(T1) T2^2. This is the 8000 K to 1e4 K ratio.
  - B3: antitone in a0, which is how the canonical and alt values are ordered.
- **C, r_M and the a0-crossing density.**
  - C1: g(r_M) = a0. C2 and C3: the field is >= a0 inside r_M and <= a0 outside it.
  - At the floor mass: C4 gives r_M = 9 s2/(2 a0), and C5 gives rho_cross = a0^2/(6 pi G s2), proportional to 1/T.
  - C6, for a general mass: rho_cross^2 (16 pi^2 G^3 M) = 9 a0^3.
  - C7: a sphere of the same mass that is denser than rho_cross has its own field >= a0. This is the algebra behind
    "n_loiter is above n_cross".
- **D, Newtonian virial Jeans mass.**
  - D1: M_J^2 = (375/(4 pi)) sigma^6/(G^3 rho), so M_J is proportional to sigma^3/sqrt(G^3 rho).
  - D2: M_J scales as sigma^3. D3: it scales as rho^(-1/2). D4: it is antitone in rho.
- **E, law versus Newton at the crossing density.**
  - E1: M_J(rho_cross(M_L))^2 x 729 = 1000 M_L^2. The ratio is (10/9)^(3/2).
  - E2: that ratio lies in (1.171, 1.172). E6: the KA script's analytic form, (5 sqrt5 x 3/sqrt2/20.25)^2, equals
    1000/729.
  - E3: the self-consistent M = 25 s2^2/(G a0) satisfies M_J(rho_cross(M)) = M. E4: it equals (25/20.25) M_L, the
    pre-seal hand number.
  - E5: below rho_cross(M_L), Newton's Jeans mass exceeds M_L. So the floor adds nothing at lower density.
- **F, the kernel nu(y) = sqrt(1 + 1/y).**
  - F1: nu >= 1. F2: nu is antitone.
  - F3: the closed form g nu(g/a0) = sqrt(g^2 + a0 g).
  - F4: the Newtonian limit, law <= g + a0/2. This is the algebra under MUTATE-1, where a0 -> 1e-30.
  - F5 and F6: the deep limit, sqrt(a0 g) <= law <= sqrt(a0 g) + g.
  - F7 and F8: the fields on the gas in brackets a and b are >= bracket N's.
  - F9: bracket b's self-gravity lies between N's and a's, because the dust's field lowers nu.
  - F10: the law's field is strictly increasing in g_N.
- **G, root order.**
  - G1: if phi_N <= phi_L pointwise and phi_L is strictly increasing, then equal levels are reached at
    x_L <= x_N. Applied to |W|/(3 M s2) at fixed rho and to T_vir, this gives "the law can only lower the unit" and
    the lower atomic threshold.
  - G2: chi = W_L/W_N >= 1 and T_vir,br >= T_vir,N.
- **H, K3 and K4 decision algebra.**
  - H1: y >= 1 exactly when g >= a0. H2: a smaller a0 raises y. H3: y_a <= y_b.
  - H4: the K3 count "6 or more of the halos have y >= 1" is kept under a pointwise larger y.
  - H5: K4's tolerance |log10 r| <= log10 3 holds exactly when 1/3 <= r <= 3.
- **I, collapse time and inflow.**
  - I1: t_coll^2 = pi^2 R/(8 g). I2: the Newtonian edge field gives rho_eff = rho.
  - I3: a stronger field gives a shorter t_coll and a larger M/t_coll.
- **J, A1-2 free fall.**
  - J1: d/dbeta(beta + sin beta cos beta) = 2 cos^2 beta.
  - J2: n R^3 is conserved. J3: t(0) = 0 and t(pi/2) = t_coll.
- **K, Eddington growth M0 exp(D dt/t_S).**
  - K1: it solves dM/dt = (D/t_S) M. K2: QSG2's log_M_reached formula.
  - K3: the seed needed for a target. K4: z_latest's dt reaches exactly the target.
  - K5: a smaller seed must start earlier. K6: duty D/2 gives half the log-growth.
- **L, K1 and the window.**
  - L1: f_max < 1 exactly when the all-halo seed density exceeds rho_BH. L2 and L3: the meanings of f <= f_max and
    f >= f_min.
  - L4: the window is non-empty exactly when f_min <= f_max.
  - L5 to L7: the seed clip lies in [lo, hi], every clipped seed exceeds K1b's 1500 Msun line, and the clip is
    monotone.
- **M, NFW dust field.**
  - M1: the normalisation G M_d m/(m_c r^2) = 4 pi G rho_s r_s (m/x^2).
  - M2: the small-x series behind g_d(0) (1 - 4x/3).

No statement turned out false. Drafting changed only tactics.

`HSD1_MUTATE.lean` changes one factor, sign, exponent or inequality in each statement (`hsd1_mut_A1` to
`hsd1_mut_M2`) and keeps the proof. Every twin fails: compile_MUTATE.txt ends exit 1, with 67 errors, at least one
inside each of the 63 twin theorems' line ranges and none outside. compile.txt is exactly "exit 0": no error, no
warning, no sorry. Both were compiled one file at a time with
`lake env lean ../../closure_2026_11_20/HSD1_law_floor_heavy_seeds/<file>` from `fable_independent_2026/lean_2026`.
kappa = 1/2 FITTED; not theory closed.
