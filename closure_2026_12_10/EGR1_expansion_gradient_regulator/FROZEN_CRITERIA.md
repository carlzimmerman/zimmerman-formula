# EGR1 frozen criteria: a gradient term in the clock's expansion as a regulator

2026-12-10. Committed alone before any script, Lean file or graded number. Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; not theory closed.
Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. Cold dark energy.

## 0. Question

FLK1 closed every twice-differentiable expansion-keyed stiffness m(theta_e): where the law is on and
m''(theta_e) > 0 the equations are of elliptic type (rate sqrt(D l_2) k, l_2 = m'' S^2/(2K), D = W''(P) - K), and
every held zone crossed that band. The wrong-sign piece is +(l_2/2)(delta theta_e)^2 in the reduced cold term.
A term -(1/2) c (d_x theta_e)^2 with c > 0 is zero on a static zone and on the homogeneous mean (the expansion is
uniform on both) and adds a right-sign gradient energy. Does such a term remove the band, and what does it cost?

## 1. Object and the lead's derivation (to be checked independently; say so plainly if any part is wrong)

L_reg = L_TKS1 - (1/2) c (theta_xxx)^2 in 1+1, theta_e = theta_xx; c a constant, or a function c(P) of the law's field.
- Charge law: N_t + (N v)_x = -d_x d_x [m'(theta_e) S^2/(2K)] - d_x^3 (c theta_xxx). For c(P), the P equation gains a
  term proportional to c'(P) theta_xxx^2. Every added term vanishes where theta_xxx = 0 identically.
- Static uniform frozen background (v = 0, m' = 0, no gradients), perturbations exp(i k x + sigma t):
  sigma^2 A = -N_eff J, with A = m/K + k^2/W'', J = k^2 (W'' - K)/W'' - m, N_eff = Nbar - l_2 k^2 + c k^4.
  Law on, short waves (J > 0): growth only if N_eff < 0. Law off (W'' = K, J = -m): sigma^2 = K m N_eff/(m + k^2),
  the record's throttled gravitational growth (TKS1's uniform mode system) with N_eff in place of Nbar.
- So c > 0 removes the short-wave band where the law is on (sigma^2 -> -D c k^4) and makes every law-off state
  elliptic (sigma^2 -> K m c k^2); the homogeneous mean has P = 0, W'' = K at every point. c < 0 does the reverse.
  A coefficient that is positive where the law is off fails there; one that works must vanish with the law.
  With c = lam D the rate is bounded uniformly in k and in D >= 0:
  sigma^2 <= max( l_2^2/(4 lam), K Nbar + lam m^2 W''^2 ). With c proportional to D^2 (what a coefficient smooth in
  P at P = 0 gives, since D ~ 2 K^2 |P|/a0 there) the bound is lost as D -> 0.
- With coefficients that vary in space the test is the quadratic energy, not frozen roots: on a static background
  and for short waves the perturbation v = delta theta_x obeys v_tt = -D H v, H = Nbar + d_x l_2 d_x + d_x^2 c d_x^2
  (symmetric; in Fourier Nbar - l_2 k^2 + c k^4), so growth exists exactly when H has a negative direction.

## 2. Lean targets (file EGR1.lean, namespace EGR1; may import TKS1)

Rate function, as given by E1 (not defined as a conclusion):
G(K, m, W2, Nb, l2, c, k) = -(Nb - l2 k^2 + c k^4) (k^2 (W2 - K)/W2 - m) / (m/K + k^2/W2).
- E1 `dispersion_from_linear_relations`: amplitudes and sigma in the complex numbers (or any field with i^2 = -1),
  K, W2, k nonzero: from dS = sigma dth + dPhi, drho = -(m/K) dS, i k dS = W2 dP, dN = drho + i k dP,
  -k^2 dPhi = K dN, sigma dN = k^2 (Nb - l2 k^2 + c k^4) dth it follows that
  sigma^2 (m/K + k^2/W2) dth = -(Nb - l2 k^2 + c k^4)(k^2 (W2 - K)/W2 - m) dth.
- E2 `mode_pair_grows`: where G > 0 and J != 0, the pair th = exp(g t), n = -(A k^2 g/J) exp(g t), g = sqrt(G),
  solves th' = -(J/(A k^2)) n, n' = k^2 N_eff th (HasDerivAt statements).
- E3 `reg_bounded_law_on`: K, m > 0, W2 > K, Nb >= 0, l2 >= 0, c > 0: there is B with G <= B for every k.
- E4 `reg_unbounded_law_off`: K, m > 0, W2 = K, c > 0: for every M there is k with M < G.
- E5 `neg_reg_unbounded_law_on`: K, m > 0, W2 > K, c < 0: for every M there is k with M < G.
- E6 `no_coefficient_sign_works`: with l2 > 0: c > 0 gives E4's conclusion at W2 = K; c < 0 and c = 0 give
  unbounded G at every W2 > K.
- E7 `law_keyed_bounded_uniform`: K, m, lam > 0, Nb >= 0, l2 >= 0, Dmax >= 0: for every D in [0, Dmax] and every k,
  G(K, m, K + D, Nb, l2, lam D, k) <= max( l2^2/(4 lam), K Nb + lam m^2 (K + Dmax)^2 ). A different explicit bound
  is acceptable if stated.
- E8 `quadratic_keyed_unbounded` (may be left out, said plainly): lam, l2, m, K > 0: for every M there are D in
  (0, Dmax] and k with M < G(K, m, K + D, Nb, l2, lam D^2, k).
- E9 `regulator_inert_on_uniform_expansion`: if f (standing for theta_xxx at fixed time) is zero everywhere, then
  the third derivative of c f, the energy -(c/2) f^2 and the first variation -c f eta are zero everywhere.
- E10 `mode_energy_conserved`: for any differentiable pair with th' = -(J/(A k^2)) n, n' = k^2 N_eff th, the quantity
  (J/(A k^2)) n^2 + k^2 N_eff th^2 is constant in time; and `mode_bounded_of_positive`: if J/(A k^2) > 0 and
  k^2 N_eff > 0 then th^2 <= that constant / (k^2 N_eff) at all times.
- Twins, each must fail (exit 1) on the planted claim only: M1 E3 claimed at W2 = K; M2 E4 claimed at W2 > K;
  M3 E7 claimed with lam D^2 in place of lam D; M4 E5 claimed for c > 0.
- Rules: standard axioms only, 0 sorryAx, never import ChainCert or bare Mathlib, lakefile.toml untouched, lean
  binary called directly, LEAN_NUM_THREADS=2, the chain rebuilt from source into the temp dir as FLK1's build
  script does. Outputs `egr1_axioms.out`, `egr1_twins.out`. No silent weakening.

## 3. Numbers

- N1 (sympy; method fixed): the 1+1 Euler-Lagrange equations of L_reg with general smooth m, W and c(P).
  KA1a on theta = alpha(t) + beta(t) x + gamma(t) x^2/2 every added term of every equation is identically zero.
  KA1b the charge law of section 1, sign included. KA1c for c with c(0) = 0, the equations linearised about P = 0
  and uniform expansion equal those with c = 0. KA2 the determinant of the system linearised about a static
  uniform frozen background (m' = 0) is a nonzero factor times sigma^2 A + N_eff J. KA3 on an arbitrary moving
  background (every background derivative its own symbol): with W'' > K and c > 0 the leading behaviour is
  sigma^2 = -(W'' - K) c k^4; with W'' = K it is sigma = -i k v + s k, s^2 = K m c; neither contains a
  background-derivative symbol. Also printed: the part of the action quadratic in the clock's perturbation on a
  static background, -(1/2)[Nbar th_x^2 - l_2 th_xx^2 + c th_xxx^2] up to total derivatives (checked or corrected).
- N2 exact dispersion G on the layout rows of FLK1's N3 (key Q4, 6e10 Msun, r = 10, 30 kpc, expansion 0.01, 0.1,
  1 H0, both footings; 1e9 and 2e11 Msun added as information), on a grid of 200001 log-spaced k from 1e-4 to
  1e4 per kpc. Reference constants per footing from the row r = 10 kpc, 1 H0: lam_ref = l_2/(m W''), l2_ref = l_2.
  Law-keyed c = f lam_ref D, f = 0.01, 1, 100, and constant c = l2_ref ell^2, ell = 1, 100 kpc: the largest
  sqrt(max(G, 0)) and its wavelength. KA5: G <= the bound of E7 (Dmax = the row's D) at every grid point, every
  row and f.
- N3 (i) global problem on a true static solution: the held layout of 6e10 Msun with TKS1's quadratic key (m_2
  from `tks1.json`; l_2(r) = m_2 Sbar(r)^2/(2K) > 0 at rest), 2 <= r <= 60 kpc, Dirichlet ends, n = 100, 200, 400
  points, planar: S = D^(1/2) H D^(1/2) with H = diag(Nbar) - G1^T diag(l_2 at half points) G1 + G2^T diag(c) G2
  (G1 the first difference, G2 the second difference), symmetric eigensolver; largest growth rate
  sqrt(max(-smallest eigenvalue, 0)). Runs: c = 0; law-keyed c(r) = f lam_q D(r), lam_q = l_2/(m W'') of this layout
  at r = 10 kpc, f = 1e-4, 0.01, 1, 100. KA4: with c = 0 the n = 400 rate is within 1 % of `tks1.json`'s N5 rate at
  n = 400, per footing (TKS1's operator was spherical and not symmetrised).
  (ii) the mean at z = 0 and z = 2 (P = 0, W'' = K, cold mean density Omega_c h^2 = 0.11958 as in `tks1.py`'s
  constants, key Q4, S = -K rho/m, expansion 3 H(z), v = 0, no gradients), constant c = l2_ref (1 kpc)^2: the root
  of the full determinant with the largest real part at wavelengths 1, 0.5, 0.25 kpc.
- N4 information, no gate: constant c: the zone's cap sqrt(D l_2)/(2 ell) beside the mean's rate at 1 kpc, for
  ell = 0.1, 1, 10, 100 kpc, and their product. Law-keyed: per row the window of lam in which both terms of E7's
  bound stay below K Nbar; for each key family of FLK1 and each mass, with the end state's zone values and the
  expansion set by hand across the band: sqrt(max l_2 max(m W'')/2), the smallest rate one constant lam can
  guarantee, beside sqrt(K Nbar); labelled illustrative. The regulator length sqrt(c/l_2) and the layout's
  oscillation frequency at 1 kpc beside Omega. The P equation of the law-keyed form at P = 0, printed. The real
  part a frozen root acquires from the gradient of c (lead's unchecked hand estimate: a pair
  +-(3/2) sqrt(D c)(c_x/c) k), computed at the reference row and labelled amplitude transport, not growth, if N3 (i)
  shows none.
- MUTATE (outputs `egr1_num_MUTATE.out`, `.json`): (a) N3 (i) with the law-keyed sign reversed, f = 1: the n = 400
  rate exceeds the c = 0 rate and the rate grows by more than 2.4 per doubling of n; (b) on the mean, c = 0 and c
  reversed: no root above 1 % of the c > 0 value at the same wavelength; (c) at the reference row of N2 with D
  lowered by hand to 1e-2, 1e-3, 1e-4 K: the largest rate rises at each step for c = lam_ref D^2/D_row and stays
  within 1 % of its row value for c = lam_ref D.
- One thread, nice -n 15; deterministic; wall time printed to the screen only.

## 4. Gates and words

- G-MEAN (per footing): at z = 0 and z = 2 the mean has a root with positive real part at each of the three
  wavelengths, growing by 1.6 to 2.4 per halving, each within 5 % of sqrt(K m c k^4/(m + k^2)).
- G-GLOBAL (per footing), on N3 (i): control c = 0: the rate grows by 1.6 to 2.4 per doubling of n. f = 1e-4: the
  rates at n = 200 and 400 agree to 1 % and do not exceed sqrt(max_r l_2^2/(4 lam)). f = 0.01, 1, 100: no negative
  eigenvalue at any n, with the smallest eigenvalue above 100 machine epsilons times the largest.
- **REGULATOR THEOREMS PROVED** if E1 to E7, E9 and E10 build on standard axioms, 0 sorryAx, twins fail as
  planted (E8 named if missing).
- **CONSTANT REGULATOR: MEAN ELLIPTIC** if E4 is proved, KA3 holds and G-MEAN passes on both footings.
- **LAW-KEYED REGULATOR: BAND REMOVED (linear, static layout)** if E7 is proved and KA5 and G-GLOBAL pass on both
  footings.
- Lane word: **REGULATOR FOUND IN ONE FORM ONLY (coefficient proportional to W'' - K; POSTULATE with one new
  constant; linear level)** if both lines above hold. **NO REGULATOR IN THE CLASS** if the constant form fails on
  the mean and the law-keyed form fails G-GLOBAL or KA5. **CONSTANT REGULATOR WORKS** if G-MEAN finds no growth and
  N1 contradicts section 1. **NOT EVALUABLE** if a known answer fails.

## 5. Limits fixed in advance

- "Found" is not adopted and not derived: a new term with a new constant lam and no data handle (it is zero on
  static layouts, on the mean and in the mean's linear growth by construction).
- Linear, classical, Newtonian weak field, 1+1; the Lean theorems are algebra on the mode system and real
  analysis of G; the mode system rests on N1. N3 (i) is the short-wave operator of the quadratic action in planar
  form on one layout and one key; the ordering of its lower-order terms is a choice.
- Not done: evolving a zone through the crossing; whether a held zone forms with the term; a covariant form;
  the health of the full nonlinear system. The law-keyed coefficient has a kink at P = 0 (D ~ |P|), so the P
  equation is set-valued there when theta_xxx != 0: flagged, not resolved. Short waves disperse as omega ~ k^2.
- G11a stays FAILS; rule 6 stays an input; the card is unchanged.

## 6. Disclosed before freezing

- Lead's scratch (sympy and numpy), canonical unless said. The dispersion identity of section 1 held on a
  simplified system. Reference row: D/K 3.153, Omega 26.9 per Gyr, sqrt(K Nbar) 15.2 per Gyr, unregulated 11017 per
  Gyr at 1 kpc. Constant c, ell = 1 kpc: zone 876 per Gyr (cap 877), mean 12.3 / 24.9 / 49.9 per Gyr at 1 / 0.5 / 0.25 kpc
  at z 0 and 105 / 211 / 422 at z 2 (alt 12.7 / 25.7 / 51.5 and 114 / 229 / 459); ell = 100 kpc: mean 1253 per Gyr at
  1 kpc. With c = 0 or reversed the mean showed no growth. Law-keyed on the k grid: the largest rate 15.1 (r 10 kpc)
  and 5.5 (r 30 kpc) per Gyr at the longest wavelength, for f from 1e-2 lam* to 100 lam*; D lowered by hand: c ~ D
  stayed at 15.09, c ~ D^2 gave 18.1 / 57.6 / 182 per Gyr at 1e-2 / 1e-3 / 1e-4 K.
- N3 (i) in scratch: c = 0: 6.26e4 / 1.44e5 / 3.17e5 per Gyr at n 100 / 200 / 400 (ratios 2.31, 2.19; alt 5.98e4 /
  1.37e5 / 3.01e5), against TKS1's 317228 and 300961 at n 400; f = 1e-4: 293.2 at every n against a bound 697;
  f = 0.01, 1, 100: no negative eigenvalue (alt checked at 0.01 and 1).
- A first draft of these criteria gated the law-keyed form on frozen-coefficient roots with background gradients
  kept. It was dropped before any such run: the lead's hand estimate is that the gradient of c gives a frozen
  root a real part proportional to k that is amplitude transport, not growth. The estimate is unchecked (N4).
- The lead expects the lane word REGULATOR FOUND IN ONE FORM ONLY.
- Read before freezing: TKS1's and FLK1's files; the record was searched for an earlier expansion-gradient term
  (none found; V4K1's eps is a different term in a different action).
