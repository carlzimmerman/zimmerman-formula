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
