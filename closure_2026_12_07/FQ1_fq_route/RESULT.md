# FQ1 RESULT: the f(Q) route (FPP2's surviving cell O5b) graded at items 1-5

kappa = 1/2 FITTED. Footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2. Form B, rule 6 and P9
stay ADOPTED. Not theory closed. **Adopts nothing.**

- Criteria: `FROZEN_CRITERIA.md`, committed and pushed alone before any number (local eba3b1d8a5, origin 61997d6a42).
- Departure: `DEPARTURE_D1.md` (local 29ae58f469, origin 54bdb74c77), committed alone after run 1 stopped in item 1 on a
  code defect and before any item 2-5 number. K0 showed flat FRW Q = -6 H^2 in FPP2's convention, not the frozen +6 H^2
  (the literature's opposite overall sign). Consequence: the FRW and static pieces of Q add, and the law's f applies on FRW
  with no extension, so E1/E2 are moot. No line or threshold moved.
- Script: `fq1.py` -> `fq1.out` / `fq1.json` (13 s); `fq1.py --mutate` -> `fq1_MUTATE.*` (exit 1 = bites). One thread,
  nice 15. Lean: `FQ1.lean` exit 0, `FQ1_MUTATE.lean` exit 1 (planted "law kept in cosmology", 534 <= 100, refused).
- Prior art: D'Ambrosio, Garg, Heisenberg, arXiv:2004.00888 build MOND from f(Q) in the coincident gauge, with
  f ~ z^{3/2} at small z. That is the same construction as item 1. Whether they treat the cosmological embedding of
  item 5b was not checked.

## FINAL WORD: FAILS AT 2 (both footings; items 3 and 5b also FAIL)

| item | canonical | alt | deciding number |
|---|---|---|---|
| 1 static law (asymptotically Minkowski) | **PASSES** | **PASSES** | f'(Q) = u/(1+u) exactly (sympy); Plummer max rel 4.4e-16; Kuzmin curl / div <= 3.4e-7 |
| 2 Solar System + lensing | **FAILS (CASSINI)**; lensing HOLDS | **FAILS (CASSINI)**; lensing HOLDS | Q2 3.114e-26 / 3.480e-26 s^-2 = 3.46x / 3.87x the 9.0e-27 line (CQ2X1's solver, q 0.2642 / 0.2221 reproduced to 2e-4); gamma = 1 -> MGMI1 eta = 0, inside the KiDS window |
| 3 DOF / strong coupling | **STRONGLY COUPLED (FAILS)** | same | f(0) = f'(0) = 0: the quadratic action around Minkowski vanishes for every mode, tensors included; the leading term is -(4/3) l (-Q/2)^{3/2} |
| 4 GW speed (FRW) | **PASSES** | **PASSES** | c_T^2 = 1 exactly (sympy, generic f); Planck mass^2 x f'(Q_FRW) = 0.9238 / 0.9093 |
| 5a background | **SANE** | **SANE** | Omega_f = +0.0225 (H0 67.4) / +0.0200 (73); alt +0.0297 / +0.0264. The sqrt(-Q) term drops out of Friedmann |
| 5b galaxy in the FRW connection | **LAW LOST IN COSMOLOGY (FAILS)** | **same** | nu_eff = 1.083 vs nu = 3.702 at y = 0.1 (-0.534 dex); alt 1.100 (-0.527 dex) |

## What decides it, plainly

1. **The static limit is exactly the law.** f(Q) = -(4/l^2)[u^2/2 - u + ln(1+u)] with u = l sqrt(-Q/2) and l = c^2/a0.
   Then f'(Q) = mu = x/(1+x) exactly, and f -> Q (GR) at large |Q|. Since FPP2 showed the static sector is AQUAL with
   mu = f', this is the record's law with gamma = 1.
2. **That static limit is unscreened AQUAL, so it inherits CQ2X1's Cassini fail to the digit.** f(Q) adds no static
   freedom in this gauge, since f enters only through f'. Lensing as boosted as dynamics is the good half.
3. **f'(0) = 0 is forced by the law.** The deep-MOND limit needs it, and D'Ambrosio et al. find the same z^{3/2}. Around
   Minkowski the theory then has no quadratic action at all, not even for the graviton. This is worse than AQUAL, whose
   graviton stays GR's. On FRW the literature (arXiv:2311.04201, PROVISIONAL) independently finds every flat-FRW branch
   of nonlinear f(Q) infinitely strongly coupled or ghostly.
4. **The cosmological background switches the law off (new; the deciding physics beyond Cassini).** In the coincident
   connection that is FRW at infinity, a bound galaxy's metric in comoving coordinates still carries a(t). So the scalar
   the switch sees is Q_tot = -(6 H^2/c^2 + 2 g^2/c^4)(1 + O(Phi)), checked in sympy (every other term carries H x Phi).
   The two pieces add, and Q_FRW / Q_static(g = a0) = 3 (c H0/a0)^2 = 147 (canonical) / 101 (alt). So f' sits at
   mu(u_F ~ 12) ~ 0.92 through the whole MOND regime. Galaxies are Newtonian with G/0.92, and the law is gone:
   -0.99 / -0.53 / -0.18 dex at y = 0.01 / 0.1 / 1. The a0 ~ cH0 coincidence that the record likes works against f(Q)
   here, because Q is one Lorentz scalar that mixes cosmic expansion and static gradients.
   - Control K3 (H = 0) returns the law to 2e-16. MUTATE M2 (H = 0) flips the word to LAW KEPT.
   - In this embedded reading, item 2's Cassini fail is moot (no MOND anywhere), but the law is lost, which is worse.

## Controls and MUTATE
- K0:
  - FRW Q = -6 H^2/N^2 (D1 sign).
  - Static Q = -2 |grad Phi|^2.
  - The embedded leftover terms all carry H x Phi.
  - The minisuperspace Friedmann equation 12 H^2 f' + f = 2 kappa rho reduces to GR's 3 H^2 = kappa rho for f = Q.
- K1: Newton |q| = 1.1e-13; CQ2X1's q reproduced to 1.7e-4 / 2.0e-4.
- K2: f = Q gives c_T^2 = 1 with the (h_t)^2 coefficient a^3/2.
- K3: 2.2e-16.
- MUTATE (exit 1): M1 (mu_2 in item 1) makes item 1 FAIL (2.1e-1). M2 (H = 0) gives LAW KEPT. M3 (drop Q.Qtilde) makes
  the static Q +2 |grad Phi|^2.

## Hand expectation vs result
Every word was as expected: 1 PASSES, 2 FAILS, 3 STRONGLY COUPLED, 4 PASSES, 5a SANE, 5b LAW LOST. The sign of Q_FRW was
wrong, though (D1). I had expected the FRW and static pieces to cancel, giving a sign change at g ~ 12 a0; they add. The
5b conclusion was unchanged, and the hand numbers (nu_eff ~ 1.08, -0.53 dex, Omega_f ~ 0.02) landed.

## Not covered
- Connections that follow physical (non-comoving) coordinates inside bound systems, i.e. a different Stueckelberg
  branch that would have to be solved dynamically and matched to FRW. That is the only escape from 5b this lane names.
- The other two flat-FRW connection branches. The literature says they are strongly coupled or ghostly (PROVISIONAL).
- Non-coincident static connections (Bahamonde-Jarv 2208.01872), the f(Q) Hamiltonian DOF count (disputed, 7-8), PPN
  beyond gamma, and GW propagation through galaxies (where f' = mu(x) is small).

**Reading (not a word).** The f(Q) cell closes at the next gate on three independent counts: Cassini, the Minkowski
vacuum, and the cosmological embedding. Of FPP2's open cells, the DEW-2011 preferred-frame nonlocal class and O6a
(UNDECIDED) remain.
