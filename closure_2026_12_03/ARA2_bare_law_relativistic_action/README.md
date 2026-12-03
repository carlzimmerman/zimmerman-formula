# ARA2 — the bare a0 law made relativistic: one action, and the Solar-System test it fails

> **The Gaia DR4 wide-binary fit carried NO registered label when this was written.** Nothing here reads it as a pass or
> a fail. kappa = 1/2 FITTED; footings never pooled; rule 6 stays ADOPTED; form B stays the form the record closes on;
> this lane adopts nothing.

Owner decision 2026-12-02l (6d275b778c); criteria `FROZEN_CRITERIA.md` (c5c38532f1), committed alone first; departures
D1 and D2 are in `DEPARTURES.md`; the inventory behind it is ARA1 (704b42a377).

## Result (revised 2026-12-02 about 23:15 UTC, after the red team and ARA3 family N)

**The construction fails.** The first two points hold for a system at rest in the clock frame.
- **Solar System.** Its slow weak-field limit is exactly the registered Arm A kernel, and it fails the Solar System:
  - |Q2| = 3.19e-26 / 3.58e-26 s^-2, which is 6.13x / 6.89x the Park et al. 2026 two-sigma bound;
  - a third, blind code gives 6.11x / 6.87x, so three codes agree within 1.3 %;
  - the quadrupole's radial tide alone is 3.5-4.9x the planetary bounds.
- **Motion.** The real Sun and real wide binaries move through the clock field at >= 220 km/s, against a clock response
  of about 0.33 km/s. ARA2's own equations then strip the MOND response (ARA3 family N, scripts re-run): the moving Sun
  gets |Q2| <= 0.013 of the bound (an estimate) and wide binaries go Newtonian. So Arm A's band is this action's
  prediction only for binaries at rest in the clock frame.
- **Health.** Carried by a dynamical clock, Arm A's kernel violates the clock-inertia condition (yq)' >= 0. The record's
  review of 2026-09-22 (lines 270-276) finds a ghost or a tachyon, and family N finds the clock's longitudinal
  coefficient changing sign above 3.187 a0. H1 and H2 now read FAILS.
- **The registered DR4 wide-binary label is UNDECIDED on both footings** (R = 1.1033 +- 0.1590, also undecided).
- **Deposited 2026-12-03 as a note on a failed construction**, on the owner's yes typed in this session's chat
  (`OWNER_GO_ARA2_PUBLISH.md`): DOI 10.5281/zenodo.24782161 (concept 10.5281/zenodo.24782160), receipt
  `ARA2_publish_record.json`. It earns no name. Decision 2026-12-02m's name rule stands: every gate passed with Lean,
  or no name.

## The action

The starting point is the record's own khronon action v3/v3s. Its literature parents are Blanchet & Marsat 2011 and
Blanchet & Skordis 2024. Three changes were made:

1. J(Y) is replaced so that 1 + J' is the AQUAL form of nu = 1/(1 - exp(-sqrt y)).
2. The stiffness term and its P sector are removed.
3. The dust term is removed.

    S = (c^3/16 pi G) Int sqrt(-g) [R - 2 J(Y)] + S_m,    J(Y) = Lambda - 2 a^2 F(sqrt(Y)/a),
    F(u) = Int_0^u [1 - mu(s)] s ds,    a^2 = Lambda/(32 pi)   (a0 = c^2 sqrt(Lambda/32 pi) = (1/2) c sqrt(G rho_Lambda))

## The constraint rows (`constraint_table.json`)

- **W, wide binaries:** NOT EVALUATED. The registered label is UNDECIDED on both footings. Arm A's band is the prediction
  only at rest in the clock frame; moving binaries are Newtonian.
- **PASSES:**
  - L1, lensing: Phi = Psi for static lenses.
  - G, gravitational-wave speed: c_T = c in the principal part on FRW, Minkowski and the static weak field; the
    algebraic term is <= 3.6e-41 at 100 Hz.
- **FAILS:**
  - S2, the planets: the quadrupole's tide is 3.5-4.9x the bounds for a Sun at rest.
  - S3, Q2, for a Sun at rest.
  - H1 and H2, health: the clock-inertia condition fails for this kernel.
  - H3: an instantaneous constraint.
  - C, clusters.
  - B, the CMB with no cold component.
- **NOT EVALUATED:**
  - S1: gamma = 1 is derived, beta is not.
  - S4, alpha1 and alpha2.
  - M, the DR4 Milky Way curve.
  - R, SPARC labels.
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
- **Deposit kit:** `ara2_publish.py --check` passes every gate. G7, the owner's yes in the session chat, was met on
  2026-12-03. `--publish` made a new record. The public record was read back: published, same title, and the PDF's md5
  (2561b720...) equals the local file's.

kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.
