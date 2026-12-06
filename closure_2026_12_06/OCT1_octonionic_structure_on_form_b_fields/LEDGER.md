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
