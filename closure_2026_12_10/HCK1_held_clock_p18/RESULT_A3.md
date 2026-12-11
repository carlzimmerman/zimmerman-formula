# HCK1 A3 RESULT: P18M switch tied to L*, R1, H3, H4

Criteria `FROZEN_CRITERIA_A3.md` (committed alone, origin 771121156b). Carl's decision (2026-12-11). Information only:
adopts nothing, changes no gate word, applies no spine patch. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## Verdict

| Item | Word |
|---|---|
| 1. switch tied to L* | **L*-SWITCH FOUND (class W_g, isolated point mass)**; **NO-GO (class W_P)**, which contains A2's class W |
| 2. R1 | **R1 SAFE** (reading (i)); reading (ii) beside also SAFE against 10 km, but 1/Lambda_s = 0.25-0.28 mm |
| 3. H3 | **NOT DECIDED** (screen: GR; no unbounded short-wavelength growth anywhere; junction and (A)'s own estimate not done) |
| 4. H4 | **CTS1 branch: PASSES**, both footings; **constant branch: NOT DECIDED** (bound fails embedded, central passes) |

## 1. A switch tied to L*

- **NO-GO in W_P** (P-sector and matter fields, any number of derivatives; contains A2's algebraic class W). Lean
  `L1_no_unique`, `L1_two_radii`. P14's interior has P = 0 and no matter, so every W_P scalar takes one constant value
  there. A rule that makes L* self-consistent then also makes every R >= L* self-consistent: it cannot select L*.
- **FOUND in W_g** (adds the metric and its curvature; no clock): a "distance reader".
  - Outside the screen, r_P = -2p(1 - p)/((2 - p) p') with p = K|P|/a0 and p' = Phat.grad p. It equals r exactly on the
    law (sympy symbolic; Lean `L2a_law_reader` from the implicit derivative).
  - Inside the screen, r_g = 6/sqrt(|grad ln Kr|^2 + 72 sqrt(Kr/48)) with Kr the Kretschmann scalar. It equals r
    exactly on Schwarzschild: Kr = 48 M^2/r^6 and |grad ln Kr|^2 = 36(r - 2M)/r^3 were computed from the Riemann tensor
    (Lean `L2b_kretschmann_reader`).
  - Rule: Psi = r_g where P = 0 and r_P where P != 0; the region is screened iff Psi < L*.
  - Uniqueness scan: 0.1, 1, 10, 1e3, 1e5 and 1e6 Msun on both footings, with independent mpmath derivatives. The
    interior is screened and the exterior is not; |Psi(L*)/L* - 1| <= 2.6e-32 against the frozen tolerance 1e-6.
  - MUTATE (the deep-MOND reader -p(1 - p)/p') fails the tolerance: worst 0.40, 8.9e-4 at 1 Msun. It bites.
- What this buys: P18M's mirror can sit exactly on P14's sphere by a local covariant rule, using the length L* that
  is already in (A) (gamma_L = K L*^2/2).
- Costs:
  - **P14 is not derived.** Newton inside L* still comes from P14. Lean `L3_P_zero_needs_A_zero`: K W'(0) = 0, so
    P = 0 is not a state of (A)'s P-sector where A != 0; P14 must replace the P-sector inside, not follow from it.
  - **Isolated masses only.** For the Sun inside the Milky Way (point-mass galaxy, 1e11 Msun at 8.2 kpc), the reader
    at r = L* reads the Galaxy: Psi/L* = -377 / +379 (canonical, toward GC / away) and -357 / +359 (alt). It is not
    tied there. The ball of radius L* around the Sun also holds thousands of stars, so P14's radius form is itself
    ambiguous in the Galaxy.
  - **Higher derivatives.** The reader uses third derivatives of the metric inside the switch, so the layer is
    higher-derivative. This is not analysed (see H3).
- Beside (Q-tie): with P14 kept as a separate postulate, the algebraic class-W rule "s = 1 iff P = 0" puts the mirror
  exactly on P14's screen. It ties P18M to P14 without deriving it.

## 2. R1, strong coupling

- **Reading (i), the one A1's grades use.** P14 replaces the P-sector inside by P = 0, so there is no P fluctuation
  mode inside. The clock pair is pure gauge (A2), so no clock mode interacts: Lambda_s = infinity. **SAFE.**
- A2's R1 premise (P fluctuating about 0 inside) is not a background of (A), by L3.
- **Reading (ii), beside.** (A)'s P-sector kept inside, P saturated: J(|A|) = (a0^2/K)[u - ln(1 + u)] expanded about
  |A0| = g.
  - Quadratic coefficients: c2 long = a0^2/(2K(g + a0)^2), c2 trans = a0/(2K(g + a0)). Both are positive, so there is
    no ghost.
  - Cubic coefficients: c3 lll = -a0^2/(3K(g + a0)^3), c3 ltt = -a0/(2K(g + a0)^2).
  - The binding pairing is the longitudinal one, and its Lambda_s does not depend on g:
    Lambda_s = 7.07e-4 eV (canonical) / 7.78e-4 eV (alt), so 1/Lambda_s = 0.28 / 0.25 mm. This holds at every frozen
    environment: Sun surface, Mercury, Earth, Mars, the Double Pulsar orbit, a neutron-star surface and L*.
  - Against 10 km this is SAFE. Beside: it lies above the 50 micrometre laboratory scale, so torsion-balance tests at
    sub-mm would probe this reading's strong-coupling regime. That reading is not P18M's graded one.

## 3. H3, well-posedness

- **(a) Screened (s = 1).** Clock-shift gauge fixed (tau = tau' = t, lambda = 0), the system is GR + matter:
  hyperbolic in harmonic gauge (Choquet-Bruhat, cited).
- **(b) Layer and outside.** The K(Q) symbol has f' = a(1 - 1/Q) and no-ghost coefficient f' + 2Xf'' = a > 0, so
  c_s^2 = 1 - 1/Q. The (1 - s) factor leaves it unchanged (`L4_symbol`). It is zero at Q = 1 and negative for Q < 1
  (`L4_degenerate_and_sign`).
- **(c) The J term.** Its transverse Hessian (c2 > 0) adds c2 k^2 omega^2. The principal dispersion becomes
  omega^2 = a(1 - 1/Q)k^2/(a + c2 k^2), and its growth is bounded by a(1/Q - 1)/c2 for every k (`L4b_bounded_growth`).
  So nothing grows without bound at short wavelength, and the ILL-POSED rule is not met.
- **Not done:**
  - the Kreiss-Lopatinskii condition of the transmission problem at Sigma;
  - a nonlinear hyperbolic-elliptic estimate for (A) itself (not in the record);
  - the higher-derivative layer of the W_g reader.

## 4. H4, boundary stress (Mars, G1, Double Pulsar tidal; Cassini gamma - 1 = 0 and alpha-hat = 0 by construction)

| Branch | Isolated (bound / central) | Embedded, Q - 1 = 1.7e-6 (bound / central) | Word |
|---|---|---|---|
| constant, canonical | Mars 3.0e-17 / 4.1e-23; G1 3.5e-17 / 4.9e-23 | Mars **17.6** / 2.5e-5; G1 **20.7** / 2.9e-5 | NOT DECIDED |
| constant, alt | Mars 2.7e-17 / 4.1e-23 | Mars **17.6** / 2.7e-5; G1 **20.7** / 3.2e-5 | NOT DECIDED |
| CTS1, canonical | Mars 3.7e-31 / 5.2e-37 | Mars 2.2e-13 / 3.1e-19; G1 2.6e-13 / 3.7e-19 | **PASSES** |
| CTS1, alt | Mars 2.0e-31 / 3.1e-37 | Mars 1.3e-13 / 2.0e-19; G1 1.5e-13 / 2.4e-19 | **PASSES** |

- Ratios are fractions of each bound. Double Pulsar tidal / g_orbit, as a fraction of 1.3e-4, is at most 1.6e-15.
- The tidal value is F 4 pi G L_K r/c^2, independent of L* (`L5_tidal`). The CTS1 canonical Mars bound is a Lean
  numeric (`L5b_cts1_mars`).
- Flag (not graded): embedded, the constant branch's L_K = 1.16 J/m^3. That is about 2000 times the local matter
  energy density, and the layer-mass scale is 2.4e7-2.9e8 Msun. If K(Q) energy at that level sits anywhere
  unscreened in a galaxy, galaxy dynamics would have to be graded.

## Lean and checks

- `HCK1_A3.lean`: 10 theorems, exit 0, axioms {propext, Classical.choice, Quot.sound} on all 10, 0 sorry; 5.78 GB
  maximum RSS (mapped oleans).
- MUTATE twin `HCK1_A3_MUTATE.lean`: exit 1, 4 errors (M1 uniqueness in W_P, M2 the deep-MOND reader, M3 c_s^2 > 0 at
  Q = 1/2, M4 the constant-branch embedded bound).
- sympy MUTATE bites (item 1).
- sympy: 1.2 s, 66 MB.
- Departures A3-D1 to A3-D4.

Files: `hck1_a3.py` / `.out` / `.json`, `hck1_a3_MUTATE.out` / `.json`, `HCK1_A3.lean`, `HCK1_A3_MUTATE.lean`,
`hck1_a3_lean.out`, `hck1_a3_mutate_lean.out`, `HCK1_A3_S12D_PATCH.md` (not applied).
