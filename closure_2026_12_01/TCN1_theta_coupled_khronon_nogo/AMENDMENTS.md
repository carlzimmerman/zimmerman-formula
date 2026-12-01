# TCN1 AMENDMENTS

## A1 (POST HOC): full-FRW integration added after the reduced FRW model was seen

- What was seen first: the frozen Q3(c) reduced model (quasi-Minkowski coefficients + Hubble friction, tcn1_frw.py)
  gives GR + dust (alpha_a = 0, beta = 0) a spurious ln-growth of Psi of 2.65 (k = 0.1 h/Mpc) between z = 1100 and 0.
  GR + dust must keep Psi constant in the matter era (the brief's known answer). The section-3 known answer KA-B2 was
  frozen in its Minkowski form only (it passes), so the reduced model was not stopped by the frozen rules. But it
  carries an O(H) error of about 2.6 e-folds. That is the size of the margin in the canonical-floor k = 0.1 row
  (N = 10.12 against the line 10).
- What was added: tcn1_frw_full.py. It is the same covariant action on a flat FRW background a(t), with khronon
  tau = T(t) + pi, K = K_2 (Q - 1)^2 and a Lambda term, in Newtonian gauge.
  - The tadpoles vanish on shell; this is checked.
  - Phi is eliminated (it is algebraic).
  - The (Psidot, pidot) kinetic matrix is degenerate on shell (checked symbolically and numerically). One direction
    zeta = Psi + r(t) pi is dynamical, and pi is then algebraic.
  - The integrator runs from z = 1100 to 0.
  - Background: the dust is all of the matter (Omega_m = 0.315), with Lambda 0.685 and no radiation. This differs from
    Q3(b)'s Omega_DM(1100) input, and it is PROVISIONAL.
- Known answer for this integrator: GR + dust keeps zeta constant until Lambda. It is reported beside the graded rows.
- Grading: the frozen word is read from the frozen reduced model (Q3(c)). The full-FRW reading is reported apart as
  POST HOC, and RESULT.md says which one the conclusion rests on.

## A2 (POST HOC): known answer KA-A2 as Neon stated it

- KA-A2 ("L3's C = 1 reproduces L3K1's beta") is false as stated. C[L3 mu] = 1 - (2/3) 2^(1/3) = 0.16005, at
  x = 2^(1/3); this is exact by sympy.
- L3K1's beta is reproduced differently. It comes from L3's own f, f(s) = (1 + lambda^3 s^3)^(2/3) with
  lambda = 2/sqrt(beta), which fixes beta = 4 eps^2 = (4/9)(a0/(c H0))^2. That beta lies 1/C = 6.25 times above the
  floor for the same mu. This was checked symbolically: 1/g = (1 + sigma^3)^(1/3) = 1 + I(x).
- This is a wrong step in the claim, not a machinery failure. Q1's word carries it as "WITH A CORRECTED STEP".
