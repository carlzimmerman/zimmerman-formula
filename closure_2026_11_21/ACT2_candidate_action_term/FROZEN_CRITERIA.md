# ACT2 frozen criteria: candidate C* written as an action term (2026-11-21)

Frozen before any derivation script or output exists. Never edited after hashing (FROZEN_SHA256.txt); changes go in
AMENDMENTS.md, marked POST HOC if written after numbers. Scratch lane, untracked (commit freeze until Gaia DR4); nothing
committed or pushed. Cold dark energy is a gravitating field component, never a particle. Footings canonical
a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. Sibling lanes RTN1 and XCF1 are not touched.

**Disclosure of what was seen before freezing.** I read MBS1 RESULT / REQUIREMENTS, CPF1 FROZEN_CRITERIA / RESULT,
EQUATIONS_IN_ORDER.md, SLR1 REQUIREMENTS.md, SLR2a RESULT.md (first 80 lines), THEORY_ASSEMBLED (first 60 lines),
PAY1 RESULT.md (first 40 lines), and the setup code of RRG1 and MBS1. By hand I expect: (i) the Legendre coupling
h div P of the adopted action already moves charge from mu^2 h/K into div P at fixed N when mu_K drops, so no new
coupling term is needed for S2; (ii) the switch does positive work at fixed configuration (lowering mu at fixed N raises
the energy), so a pure action with conserved energy will not exist and the expected lane word is ONLY WITH A
NON-CONSERVATIVE SOURCE; (iii) the unswitched region outside R_k Gauss-neutralises the polarization in a skin of width
~1/mu_out. Before freezing I also ran one throwaway numerical comparison (scratch, not kept): the energy functional of
section 4 (E3) with the polarization tail kept to infinity reproduces PAY1's closed form E_H(Q) at Q = 2, 10, 59.5 to
~1e-10. That comparison is therefore KA6 below and is not blind. The expectation is not blind; the checks below, not the
sketch, set each word.

## 1. Setting (CPF1 section 1, Newtonian order, spherical where numbers are needed, gamma_L = 0)

Clock potential phi, v = grad phi; h = -(phi_t + |grad phi|^2/2 + Phi); A = -grad h; K = 4 pi G; constitutive
K P = a0 A / (a0 + |A|); N = mu_K^2 h / K + div P; d_t N + div(N v) = 0; lap Phi = K (rho_b + N).
The Lagrangian density written for it (to be checked, KA4 and check B):

    L0 = -|grad Phi|^2/(2K) - rho_b Phi + (mu_K^2/(2K)) h^2 + h div P - W(|P|),
    W(p) = -a0 p - (a0^2/K) ln(1 - K p/a0)        (so W'(p) = |A|, the inverse of the constitutive law)

The gamma_L / Pi^6-blend stiffness term of the adopted action acts on D.P only; ACT2 does not change it.

## 2. The candidate (ACT2) and its three readings

ACT2 = L0 with mu_K -> mu_K(n), n the element's crossing count (Morse index: number of zeros of the element's
Jacobian J along its history; D_t n = sum of delta(t - t_j) at J = 0; n = 0 before the first crossing).
mu_K(n) = mu_out (n < k), mu_in (n >= k); mu_out = 8.89e6 per Mpc (record BBN line), mu_in in (0, 1.00] canonical /
(0, 0.765] alt per Mpc (KiDS ceilings); k in {2, 3} declared, not fitted. Covariantly: K(Q) = mu_K(n)^2 (Q - 1)^2, n the
Morse index of the khronon's flow line. Multi-stream regions: one P, shared by the streams at a point with equal
constant weights (a stated choice; total N is conserved for any constant weights). No new coupling term is added unless
check B shows the transfer does not happen without one.

Three readings, each graded:
- **(V) fully variational**: n = n[phi] is varied with phi.
- **(M) multiplier**: n promoted to a field with a Lagrange multiplier lambda enforcing D_t n = sum delta(...).
- **(O) operational**: the action is varied at fixed n; n is updated from the solution (a rule). Energy is then
  non-conservative at switch events and the work is booked explicitly.

## 3. Checks

| id | check | how |
|---|---|---|
| A1 | n < k (incl. n = 0 everywhere): ACT2 identical to the adopted Newtonian action with mu_K = mu_out | sympy: difference of densities = 0 |
| A2 | n >= k, static (v = 0, A = grad Phi): field equation = row 2.5 with mu_K = mu_in, and at mu_in -> 0 = law S; mu_in inside the ceilings | sympy + the record ceilings |
| B1 | N = mu_K(n)^2 h/K + div P conserved identically: EL_phi + [d_t N + div(N v)] = 0 for arbitrary mu_K(t, x) (3D, vector P, arbitrary W) | sympy identity, residual 0 |
| B2 | across the switch N is continuous (flux N v bounded; phi and v continuous), and the partition re-solves: dust share after = mu_in^2 h_+/K, held share = div P_+ | linear mode: polarization share f_P = k^2/(mu^2 + k^2); numbers at mu_out and mu_in at k = 2 pi / R_k; plus the spherical solve (section 4) |
| C1 | no ghost: kinetic coefficient > 0 on both sides | sympy, linear mode about a uniform background |
| C2 | no gradient instability / Hadamard: sup_k Im(omega) bounded on both sides, with and without self-gravity | sympy dispersion relation |
| C3 | constraint (h from N) strictly convex / elliptic where solved: Hessian of W positive definite for K|P| < a0 | sympy eigenvalues W''(p), W'(p)/p |
| C4 | across the switch: solvable iff s = G N(<r)/(r^2 a0) < 1 at every radius of the switched region (W3); graded on the supply layouts L1, L2 at the 16 KiDS cells per footing | number: s_max < 1 |
| C5 | reading (M): Hamiltonian of the multiplier pair bounded below? | sympy: H linear in the momentum lambda means unbounded (ghost-like) |
| C6 | reading (V): the jump of the Lagrangian at the switch Delta L = L_+ - L_- is zero? If not, the varied equations carry an impulsive term -Delta L delta(t - t_k) dt_k/dphi built from the flow map's Jacobian (higher derivatives, memory) | number: Delta L / (M_b v_f^2) per cell |
| D1 | early universe (n = 0 everywhere): count n = 0 on FRW (J = a^3 > 0); ACT2 = adopted action at mu_out, so H1-H3 carry the record's numbers; f_P at k = 1, 100, 1e4 per Mpc | numbers; H13 and the minihalo epoch reported, not gated |
| E1 | at fixed n the energy H = (mu^2/2K) h^2 + W(P) + N v^2/2 + N Phi + gravity is conserved and >= 0 in the clock part | sympy (Legendre) |
| E2 | switch work at fixed N and layout: dH/d(mu^2)|_N = -h^2/(2K) < 0, so lowering mu does work W_sw > 0; numbers W_sw / (M_b v_f^2) for L1, L2 | sympy + numbers |
| E3 | relaxation release R = E_ACT2[L1] - E_ACT2[L2] (energy functional E = Int_0^{x_k} x^2 w(s) dx - Int (1 + X) X'/x dx, w(s) = -s - ln(1 - s), units M_b v_f^2, r_M) and whether L2 (the law's profile) is the minimum: second variation sign A'(g_h) - 1 >= 0 | sympy + numbers |
| E4 | channel table: element kinetic energy at the k-th crossing (radial v = 0 at the caustic, CPF1 (c)); infall; baryons; vacuum; the multiplier; a dissipative sink. Each matched to SLR1 section 4 / MBS1 R8 closed keys | table |

Layouts (spherical, units M_b and r_M = sqrt(G M_b / a0)): L1 = the supply MBS1 used, RRG1's NFW reference layout
C_R(x) for x <= x_k (cells, x_k, X_s, x_ta from rrg1_budget.json; x_s from SRH1's halo(), executed read-only as RRG1
does); L2 = the law's profile min(X_law(x), Q_k) for x <= x_k with Q_k = C_R(< x_k). The 16 KiDS cells: log M_b 9.4,
10.45, 10.7, 10.9; k 2, 3; z 0, 0.3.

## 4. Words (lane; first applicable)

- **NOT CONSTRUCTIBLE (<obstruction>)**: no reading meets A1, A2 and B1-B2.
- **ACTION FORM EXISTS (healthy)**: reading (V) or (M) meets A1-A2, B1-B2, C1-C4 (C5 for (M), C6 for (V)) and E1-E2
  with zero net switch work (energy conserved), on both footings.
- **EXISTS BUT <failure>**: reading (V) or (M) is written and meets A and B but fails a C or E row; named by the first
  failing row. Reported for each of (V) and (M).
- **ONLY WITH A NON-CONSERVATIVE SOURCE (<accounting>)**: (V) and (M) do not give ACTION FORM EXISTS, and reading (O)
  meets A1-A2, B1-B2, C1-C4 on both footings with W_sw > 0; the accounting states W_sw, R, and the channel table E4.
  If C4 fails in some cells, the word carries "FAILS C4 IN <n> / 16 CELLS" beside it.
- If every channel of E4 is closed or empty, the accounting says "every available channel closed" (or names the one
  that is not closed and why it is not in the action).

## 5. Known answers (all must pass, else every word reads NO VERDICT)

- **KA1 (row 2.3):** J = Lambda - 2 a^2 [u - ln(1+u)], Y = a^2 u^2: J_Y = -1/(1+u) and 1 + J_Y = u/(1+u) (sympy, 0).
- **KA2 (row 9.3):** J = 1 - A sin(Omega tau) solves J'' = Omega^2 (1 - J), J(0) = 1; min J = 1 - A; folds iff A >= 1;
  scan A in {0.5, 0.999, 1.0, 1.5} folds exactly for {1.0, 1.5}.
- **KA3 (CPF1 (b2) H12):** dust-only quadratic action about h0 > 0, v0 = 0: kinetic mu^2/(2K) > 0, gradient
  h0 mu^2/(2K), c_s^2 = h0 = K N0 / mu^2 (diverges as mu -> 0 at fixed N0).
- **KA4:** the static limit of L0 (v = 0, h = -psi) gives div[mu(|grad psi|/a0) grad psi] + mu_K^2 psi = K rho_b with
  mu(x) = x/(1+x) (row 2.5), and balance mu(g/a0) g = g_N iff g^2 = g_N (g + a0) (row 4.1).
- **KA5:** X_law(60.00) = 59.50 and x_t(X) = sqrt(X (1 + X)) inverts X_law; RRG1's C_law at x_k equals X_law(x_k).
- **KA6 (not blind, disclosed):** E functional of E3 with the tail W kept to infinity on the law profile truncated at
  x_t(Q) equals PAY1's E_H(Q) at Q = 2, 10, 59.5 (relative 1e-6).

## 6. MUTATE twin (`MUTATE` argument; each must make a named check fail, else NO VERDICT)

- **M1:** flip the sign of the transfer coupling (h div P -> -h div P): B1 must fail for the stated N (residual != 0)
  and KA4's law must fail.
- **M2:** drop N's dust term (stated N = div P only): B1 must fail.
- **M3:** W -> -W (wrong-sign polarization energy): C1 or C3 must fail.

## 7. Compute and limits

Light: one sympy script and one numeric script (`nice -n 19 python3 -I -B`), seconds. Newtonian, spherical for numbers,
point-mass baryons. The supply is MBS1's upper bound. Nothing downloaded; no existing file edited; reads only.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
