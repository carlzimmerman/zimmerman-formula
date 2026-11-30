# Neon's pre-registered read of NEON07 (received before NEON07's criteria existed)

Received 2026-11-30T01:21Z (UTC), pasted by the owner. At that moment `neon_push/work/NEON07*` did not exist, so these
predictions came before NEON07's criteria and numbers. They were NOT passed to the NEON07 subagent, which keeps the lane
independent of them. They are graded against NEON07's result in `../01_WHAT_CAME_OF_YOUR_ANSWERS.md`.

Summary of the predictions, in Neon's terms:

- **(A)** Its own wording was wrong: a stiffness keyed on s = K|P|/a0 does not reproduce AEK1's negative inertia at
  p = 0. Near p = 0 a decreasing smooth mu^2(p) has (mu^2)''(0) < 0, so D_p(0) > W''(0) > 0. It predicts a ghost
  anyway at p > 0, where positivity forces (mu^2)'' > 0 near mu_in, with K_pp / W'' = ((1-s)^2/2)(K N_d/a0)^2
  (d^2 mu^2/ds^2)/mu^4 > 1, of order 1e2-1e3 at galaxy dust densities. It also predicts that the P equation's extra
  +|(mu^2)'| h^2 / 2K term reproduces NEON06's screening deadlock.
- **(B)** In spherical symmetry, eta < 1 rules out even a local keep-out, for any nonlinear coupling
  F_mn u^m G(p) Phat^n with G(0) = 0. The pointwise ghost condition is |G'(p)| < sqrt(K)/(1-s), so
  |G| < (a0/sqrt K) ln(1/(1-s)), and F_rep/g < (q_B/sqrt K)(1-s) ln(1/(1-s))/s < q_B/sqrt K < 1 at every radius.
  The open corners it names: non-spherical discs (curl of G Phat nonzero) and the derivative coupling F_mn u^m a^(u)n.
- **(C)** The units hold: [zeta_P] = K L^2, m_P / c_L = mu_K, and 1/mu_K = 0.112 pc at the BBN line. But its
  Maxwell-only wall breaks with a non-Maxwell term -(zeta_grad/2)(grad P)^2. Then
  c_L = sqrt(1/(A zeta_P) + zeta_grad/zeta_P) and m_P / c_L = 1/sqrt(mu_K^-2 + L_scr^2), with
  L_scr = sqrt(zeta_grad/K). The generalized wall is max(1/mu_K, L_scr) >~ R_k, and L_scr ~ 100 kpc screens the static
  law across the galaxy. An unswitched (div P)^2 term is Hadamard ill-posed wherever rho_tau < 0.
