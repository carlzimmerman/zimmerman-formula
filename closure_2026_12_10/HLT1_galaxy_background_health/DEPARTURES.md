# HLT1 DEPARTURES (written after the runs)

- **D1 (finding against the by-hand guess; one check re-stated after run 1).** The frozen guess said B0' would give a
  gradient density equal to Pi0. Run 1 (`hlt1_derive_run1.out`) graded that as a check: FAIL. The density is
  kappa Pi0 + rho_d, with kappa = 1 + gamma_L F'(Pi0). The graded check is now `..._EL_gradient_equals_kappa_rho`, and
  the run-1 statement is printed beside it as a NOTE. The cause: the relativistic Pi depends on the leaf tilt
  (F(Pi) carries -gamma_L F' P.A), while H4 / H2N1's PN Lagrangian writes F(div P). kappa >= 1, and it is 1 on the soft
  side, so no sign or word changes. This is reported as a correction for the record's PN coefficient on the stiff side,
  where D.P is a lower bound.
- **D2 (B0' background, before grading).** The first attempt was off-shell, because its W was Taylor-expanded about
  K P0(x) and the P equation's kappa A was missing. That run crashed before any symbol was graded (euler_equations
  returns an empty list on identically-zero expressions), and its output was not kept. The fixes: W is one function
  about the constant K P0; N = exp((g x + K^2 W2 s x^2/2)/kappa); |P0 + s x| = P0 + s x near x = 0. Run 1 shows the
  intermediate state (on-shell check FAIL only through Abs).
- **D3 (code).** sympy's euler_equations was replaced by an explicit total-derivative EL helper (same expression),
  after the empty-list crash above.
- **D4 (regime detector).** The gradient-instability flag was written as "Omega^2 < 0 at k = 1e3 and 1e6 with ratio
  > 1e5 (k^2 scaling)". It was set before any regime row was printed, because the first run crashed in B0.
- **D5 (MUTATE).** The criteria list (a)-(c) and say each must bite. They are run one at a time (`--mutate=a|b|c`) so
  each bite is attributable. Mutant (b)'s determinant loses the record's root entirely: K2 FAIL, "non-zero roots []".
- **D6 (B2 numbers).** The inputs are illustrative: masses, x_e, speeds, r = 2 and 5 r_e, and local x ~ x_e. rho_d = 0,
  and the host's smooth positive phantom is ignored (the static worst case). The relevance word rests on these rows and
  on H5's record (N_path <= 0.048, worst radial apocentre 0.46), which is cited, not re-run.
