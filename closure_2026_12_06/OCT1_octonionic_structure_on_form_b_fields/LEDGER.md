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
