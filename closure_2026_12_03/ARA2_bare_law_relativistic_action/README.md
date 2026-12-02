# ARA2 — the bare a0 law made relativistic: one action, and the Solar-System test it fails

> **The Gaia DR4 wide-binary fit carried NO registered label when this was written.** Nothing here reads it as a pass or
> a fail. kappa = 1/2 FITTED; footings never pooled; rule 6 stays ADOPTED; form B stays the form the record closes on;
> this lane adopts nothing.

Owner decision 2026-12-02l (6d275b778c); criteria `FROZEN_CRITERIA.md` (c5c38532f1), committed alone first; departures
D1 and D2 are in `DEPARTURES.md`; the inventory behind it is ARA1 (704b42a377).

## Result

**The construction gives the registered Arm A kernel exactly and fails the Solar System.** At the prereg's primary
Galactic field its external-field quadrupole is |Q2| = 3.19e-26 s^-2 (canonical) and 3.58e-26 s^-2 (alt). That is 6.13x
and 6.89x the Park et al. 2026 two-sigma bound, and 3.54x / 3.98x Hees et al. 2014. Row S3 reads FAILS on both footings
and at every external field tried (up to 8.69x).

## The action

The starting point is the record's own khronon action v3/v3s. Its literature parents are Blanchet & Marsat 2011 and
Blanchet & Skordis 2024. Three changes were made:

1. J(Y) is replaced so that 1 + J' is the AQUAL form of nu = 1/(1 - exp(-sqrt y)).
2. The stiffness term and its P sector are removed.
3. The dust term is removed.

    S = (c^3/16 pi G) Int sqrt(-g) [R - 2 J(Y)] + S_m,    J(Y) = Lambda - 2 a^2 F(sqrt(Y)/a),
    F(u) = Int_0^u [1 - mu(s)] s ds,    a^2 = Lambda/(32 pi)   (a0 = c^2 sqrt(Lambda/32 pi) = (1/2) c sqrt(G rho_Lambda))

## The constraint rows (`constraint_table.json`)

- **W, wide binaries:** NOT EVALUATED, by rule, because the fit has no label. The construction's prediction is Arm A's
  band, by limit (b).
- **PASSES:**
  - S1, PPN gamma and beta: 10^-3457 from GR at 1 AU.
  - S2, the planets: 10^-2269 at Mars and 10^-361 at Saturn.
  - L1, lensing: Phi = Psi.
  - G, gravitational-wave speed: c_T = c in the principal part; the algebraic term is <= 3.6e-41 at 100 Hz.
  - H1, no ghost.
  - H2, the elliptic constraint at every non-zero field.
- **FAILS:**
  - S3, Q2.
  - H3: an instantaneous constraint, so strict light-cone causality fails; its size is not computed.
  - C, clusters: 1.65-2.0x the baryons missing at R500.
  - B, the CMB with no cold component.
- **NOT EVALUATED:**
  - S4, alpha1 and alpha2.
  - M, the DR4 Milky Way curve: the registered scorers take no law input.
  - R, SPARC labels for this kernel at the framework a0.
  - L2, galaxy-galaxy lensing data.

**Found on the way.** The vacuum energy inside strongly accelerated regions is 0.742 of the cosmic value (C = 12.988).
Its pull at Saturn is 1.2e-24 m/s^2, and its cosmology is unexamined.

## How it was checked

- **First calculation:** `ara2_derive.py` (all checks pass) and `q2_aqual_new.py`, the new AQUAL solver (controls pass).
- **Second, independent calculation:** `ara2_verify_si.py` (every check passes). The record's own AQUAL solver agrees
  within 0.5-1.0 % on a refined grid (D2), and a QUMOND integral done two ways reproduces the record's 0.2748.
- **Twins:**
  - T1, the J sign: fails S3, S5 and G2.
  - T2a, mu -> 1/2: fails S5 and G1.
  - T2b, the simple mu: fails S5 and G1.
  - T3b, inside the Q2 operator: fails C2, C3 and C4.
  - Audit twins AT1-AT3: caught.
  - T3 on the far boundary did not bite (D1).
- **Lean:** `lean/ARA2_arith.lean` compiles and its `_MUTATE` twin fails.
- **The paper:** `paper/ARA2_paper.pdf`, built by `ara2_paper.py` and passed by `ara2_audit.py`.
- **Deposit kit:** `ara2_publish.py --check` passes every gate. The deposit itself waits for the owner's yes in the
  session chat (gate G7).

kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.
