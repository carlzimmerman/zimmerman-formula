# OCT1 LEDGER (append-only; one entry per candidate, each its own commit)

> kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## O0 known answers (`scripts/verify_o0_known.py`, shared algebra `scripts/oct_lib.py`)

- Cayley-Dickson doubling (a, b)(c, d) = (ac - conj(d) b, da + b conj(c)) of the quaternions gives an algebra that is
  left and right alternative, Moufang, norm-multiplicative, with e_i^2 = -1 and anticommuting imaginary units, and NOT
  associative: [e1, e2, e4] = 2 e7. The octonion table is reproduced.
- Imaginary quaternions: u v = -u.v + u x v, componentwise.
- KDL1's identity: I1 = a0^2/Lambda = kappa^2/(8 pi); kappa = 1/2 iff I1 = 1/(32 pi).
- Output: `verify_o0_known.out` ALL PASS, exit 0. Twin (`--mutate`: conj(d) -> d in the doubling) bites: alternativity,
  Moufang, the norm and the unit table FAIL, exit 1 (`verify_o0_known_MUTATE.out`).
- Status: known answers reproduced; the machinery is fit for the candidates.

## S structural check of the coordinator's observation (`scripts/verify_s_structure.py`)

- Setting: ds^2 = -N^2 dt^2 + psi^4 delta_ij dx^i dx^j, tau = t, N and psi arbitrary functions of (t, x, y, z), P_m =
  (0, P1, P2, P3) arbitrary. Found: A_0 = 0, A_i = d_i ln N; nabla_m P^m = D_i P^i + P.A, so
  **Pi = nabla_m P^m - P.A = D_i P^i, the slice's own 3-divergence: A drops out of Pi.**
- Flat slice: the coordinator's identity (grad - A)P = -(div P - A.P) + (curl P - A x P) holds componentwise.
- But it equals the screen invariant only when "div P" is the 4-divergence, whose own P.A the connection term cancels.
  Read consistently on the slice (the only place a 3-vector quaternion lives), -Sc[(grad - A)P] = Pi - A.P, which
  differs from Pi by A.P; on the law's static branch P is parallel to A, so A.P = |A||P| != 0.
- The consistent quaternionic reading is connection-free: Pi = -Sc[grad P] (the 3D Dirac / Moisil-Teodorescu operator
  on the slice; on a curved slice its spin connection is the slice's, not A), and the unused vector part is the slice
  curl, curl P (the "- A x P" is not there).
- Output ALL PASS, exit 0; twin (sign of P.A in Pi flipped) FAILS the Pi = D_i P^i check, exit 1.
- Status: the observation survives as algebra but not as structure: A is not a connection on P in form B; the packaging
  is a rewriting of Pi as the scalar part of a Dirac derivative. Carried into O3 / O4 with curl P as the vector part.

## O1 (T1) symmetry tie of a0, b, Lambda (`scripts/verify_o1_symmetry.py`)

- Known answer first: W(K|P|) = K|P|^2/2 + K^2|P|^3/(3 a0) + ...; a0 first appears at cubic order, F has no quadratic
  term, Lambda multiplies no non-metric field. The quadratic part L2 = mu_K^2 dQ^2/(2K) - K|P|^2/2 + P.A contains none
  of a0, b, Lambda (KDL1 C1 reproduced). So no symmetry of the quadratic part can tie them.
- (a) Potential part with the packaging q = (dQ, K P / c): the form mu^2 dQ^2 - c^2 |KP/c|^2 is indefinite, so no
  compact SO(4) (hence no Spin(7) / G2 acting with dQ inside) preserves it; SO(1,3) preserves it iff c = mu_K. With the
  theory's own unit c = a0 (no new constant) the tie is mu_K = a0/c^2 = 1.04e-27 / 1.26e-27 per m (canonical / alt),
  against P9's 3.24e-14 per m: a factor 3.1e13 / 2.6e13. It ties I4 to I1 (I4 = I1), never fixes I1, and contradicts
  the adopted P9. With a free c it ties nothing (HOSTS, NOT FORCES).
- (b) The gradient coupling P.A = -P.grad dQ is not invariant under the dQ-P mixing: its variation is non-zero and not a
  total derivative (Euler-Lagrange operator non-zero). Even L2 has no such symmetry.
- (c) G2 = Der(O) computed (dimension 14); its only invariant symmetric forms on Im O are multiples of the identity.
  In any slot assignment of (P, A, one scalar), L2 has P^2 coefficient -K/2 and A^2 coefficient 0 (A = -D ln Q; the
  lapse gradient enters ADM's sqrt(-g) R only through a total derivative), so G2 invariance needs K = 0. Lambda, as a
  constant multiplying no field, is a singlet of every field symmetry and cannot be tied by one.
- Output ALL PASS (12 checks), exit 0. Twin (an a0-dependent quadratic term planted in W) FAILS the first check, exit 1.
- **Status: KILLED, FAILS (the packaged Lagrangian is not invariant under SO(4), G2 or Spin(7); the one tie the
  potential admits, mu_K = a0/c^2, contradicts P9 by 13 orders and does not touch I1 or K b/Lambda).**

## O2 (T1) norms, identities, Jordan 1/2, doubling (`scripts/verify_o2_norms.py`)

- Every Cayley-Dickson structure constant is 0 or +-1; the Jordan product, Re, the norm, the associator and the
  alternativity / Moufang identities have rational coefficients; dimension ratios are rational. Octonion algebra
  supplies pi-weight 0 only.
- In the action's units (K = 4 pi G, Lambda = 2 K rho_DE), a0^2 = q K rho_DE gives kappa^2 = 4 pi q and
  a0^2 = q Lambda gives kappa^2 = 8 pi q; kappa = 1/2 needs q = 1/(16 pi) or 1/(32 pi): no rational reaches it
  (KDL1 C5's weight rule, reproduced).
- Only the G-type relation a0^2 = q G rho_DE (premise A by name) gives kappa^2 = q. Over octonion-natural rationals:
  q = 1 (norm) -> 1.000; 1/2 (Jordan, Re; H/O) -> 0.707; 1/4 (Jordan squared) -> 0.500; 1/8 (1/dim O) -> 0.354;
  3/8 -> 0.612; 1/7 -> 0.378; 2/7 -> 0.535; ... Values 1.000, 0.707, 0.354 and 0.612 are already in the kappa ledger
  (0.354 in K818's menu). No equation of form B puts a0 as a Jordan product; "1/4 = (1/2)^2" is a count.
- Output ALL PASS, exit 0. Twin (a pi planted in the Jordan factor) FAILS the rationality check, exit 1.
- **Status: KILLED, MENU (and CONDITIONAL on premise A by name, which does not lift the word; NUMEROLOGY for the
  Jordan-squared reading).**

## O3 (T2) the unused vector part or an associator as a fold indicator (`scripts/verify_o3_fold_indicator.py`)

- Static unscreened law (E2, F' = 0): K P = a0 A/(a0 + |A|) (sympy inversion), so P is parallel to A and A x P = 0:
  both readings of the vector part (S's curl P, the coordinator's curl P - A x P) are curl P on this branch.
- Spherical: curl P = 0. Aspherical single-stream static solution (oblate cored potential ln N = (1/2) ln(1 + x^2 + y^2
  + z^2/0.81), units K = a0 = 1): K rho_b = div(A - K P) > 0 at the four sample points, and |curl K P| = 1.6e-2,
  9.0e-3, 2.5e-3, 2.1e-4 there. The vector part is non-zero on a single-stream solution with no fold.
  The octonion associator [P, A l, curl P] (P and curl P in the first quaternion copy, A in the second) is non-zero
  at the sample point (1.0, 0.3, 0.8).
- Planar infall (all vectors along x, functions of (t, x); the K-sym planar class where the Zel'dovich-type fold
  forms): curl P = 0 identically and every associator of x-aligned packaged fields vanishes identically, before and at
  shell crossing. The object cannot switch on at a planar fold.
- General point: at a fold the single-valued clock ceases to exist (its gradient diverges), so any local object built
  from the packaged fields is either a smooth function on single-stream solutions or undefined at the fold; it cannot be
  zero on one and non-zero exactly at the other. As an action term (for example |curl P|^2): P carries no time
  derivative, so P4 is not broken (3 DOF), but P1 changes (the static aspherical law is altered wherever curl P != 0),
  and FT does nothing at the planar fold.
- Script faults fixed before grading (recorded): the first run used flattening z^2/0.49 and then z^2/0.64; both gave
  K rho_b < 0 at the sample point (0.2, 0.1, 3.0) (a flattened logarithmic potential has negative density along the
  minor axis when flattened strongly), so the check K rho_b > 0 failed; replaced by z^2/0.81, positive at all sample
  points. On a wider grid the density at z = 10 core radii on the axis is still slightly negative (-2.3e-4); the
  conclusion is local (curl P at a point depends only on N near it), so the region where rho_b > 0 suffices.
- Output ALL PASS, exit 0. Twin (law inversion replaced by K P = A, curl-free on a gradient) FAILS the curl and
  associator checks, exit 1.
- **Status: KILLED, NOT A FOLD TERM (non-zero on aspherical single-stream solutions; identically zero at a planar
  fold); as an action term FAILS P1.**

## O4 (T2) Fueter-type regularity (`scripts/verify_o4_fueter.py`)

- (a) 3D (Moisil-Teodorescu) operator on f = s + P: D f = -div P + (grad s + curl P) (componentwise). Not a rewriting:
  E2 is algebraic in P and E3 is the divergence of the clock current; neither is div P = 0. As a constraint it removes
  the law: on the static branch K rho_b = div(A - K P), so div P = 0 deletes the law's own phantom source. Spherical:
  div P = 0 gives K P = C/r^2; with K|P| = a0 g/(a0 + g) this forces g = C a0/(a0 r^2 - C), with r g -> 0 at large r
  (Newtonian tail, no flat curve) and no positive g inside r^2 = C/a0, against form B's r g -> sqrt(a0 G M).
  FAILS P1 (static limit: the law is lost).
- (b) 4D Fueter operator (d_t + D)(s + P) = 0: d_t s = div P, d_t P = -grad s - curl P; then d_t^2 P = -lap P (sympy),
  plane waves omega^2 = -k^2: Hadamard growth (the Fueter system is elliptic, the Euclidean Cauchy-Riemann system),
  P6(a) FAILS. Four new real fields on a first-order evolution add two canonical pairs (DOF 3 -> 5), P4 FAILS; if s is
  identified with the clock rate instead, P still gains three first-order evolution equations, so P4 fails all the
  same (at least one new pair).
- Output ALL PASS, exit 0. Twin (sign of div P flipped in the 3D operator) FAILS (a1), (b1), (b2), exit 1. Checks (b3)
  and (b4) are bookkeeping (the dispersion root and the pair count), stated as such; (b2) carries the derivation.
- **Status: KILLED, FAILS (3D: P1, the law's halo removed; 4D: P4, DOF 5, and P6(a), Hadamard growth).**

## O5 (T1, own addition, frozen in the criteria) unit-norm packaging (`scripts/verify_o5_unit_norm.py`)

- q = (Q, K P/c), |q| = 1. With c = a0 (the theory's own unit, no new constant) on the static law branch
  (K|P| = a0 u/(1 + u)): Q = sqrt(1 - (u/(1+u))^2). At the law's transition u = 1, 1 - Q = 1 - sqrt(3)/2 = 0.134,
  against |Phi|/c^2 <~ 1e-5 in galaxies: a redshift four orders too large where the law is unscreened. On the
  unscreened branch u -> infinity gives Q -> 0 (infinite lapse); inside the 25 pc screen P is suppressed, so (1c) is
  stated for the unscreened branch only and is not used as the Solar-System reading. FAILS P1.
- With c free: 1 - Q = (K|P|/c)^2/2 + ...; a redshift bound gives only c >= ~7e3 a0 (illustrative, Earth-orbit-size
  1e-8 with K|P| at its ceiling a0): a bound, not a value; a0 and I1 untouched (HOSTS, NOT FORCES).
- Output ALL PASS, exit 0. Twin (square dropped in the norm) FAILS (1a), exit 1.
- **Status: KILLED, FAILS P1 at c = a0; HOSTS, NOT FORCES with c free.**
