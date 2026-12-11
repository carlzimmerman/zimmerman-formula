# HCK1 A3 — P18M: switch tied to L*, R1 strong coupling, H3 well-posedness, H4 boundary stress (frozen criteria, 2026-12-11)

Committed ALONE, before any A3 script, Lean file or number. Carl's decision (2026-12-11): keep pushing theory; data
decide; Lean certifies. Information only: adopts nothing, changes no gate word, applies no spine patch. kappa = 1/2,
5.41 and L* FITTED. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled; L* = 21.7 / 22.9 pc;
mu_K branches: constant 8.890e6 / 8.889e6 per Mpc, CTS1 upper ends 1.00 / 0.765 per Mpc.

## 1. Read before this file (not blind)

DRV1 A21 (origin a90c85f210): H1 consistent in class W, not tied to L*; H2 met for P = 0 inside; R1, H3, H4 open.
QX17 (action (A)): W(p) = (a0^2/K)[-p/a0 - ln(1 - p/a0)], K W'(K|P|) = a0 K|P|/(a0 - K|P|), W'(0) = 0;
gamma_L = K L*^2/2; leaf equation (1 + gamma_L Pi_+) A + gamma_L D Pi_+ = K W'(K|P|) Phat; at gamma_L = 0
K|P| = a0 x/(1 + x), x = |A|/a0; Gauss gives g = g_N + K|P|, hence the law x^2 = x y + y (y = g_N/a0).
P14 (DRV1 S12b): Newton inside L* (g = g_N, so K|P| = 0), the law outside, a jump at L*. HCK1 A2: P18M is (A) with
mu_K^2 -> (1 - s) mu_K^2; step-switch layer of strength L_K = mu_K^2 (Q - 1)^2/(2K) at Sigma.
Noted now, by hand: since W'(0) = 0, P = 0 solves (A)'s leaf equation only where A = 0; so P14's interior is not a
state of (A)'s P-sector (A2's R1 premise "P fluctuating about 0 inside" is not a background of (A)).

## 2. Item 1: a switch tied to L* (isolated static point mass, P14's profile)

Self-consistency: a screen radius R is consistent for a rule "screened iff Psi in U" if Psi on the interior profile
(Newton, P = 0) lies in U for every vacuum r < R and Psi on the exterior profile (the law) lies outside U for every
r > R. The switch is TIED TO L* if R = L* is the unique consistent radius, with |R/L* - 1| <= 1e-6, for every M in
[0.1, 1e6] Msun, both footings. Classes:
- **W_P**: Psi built from the P-sector fields and matter with any finite number of derivatives (contains A2's W).
- **W_g**: W_P plus the metric and its curvature with finitely many derivatives (no clock).
Tests: Lean L1 (W_P): on P14's interior P = 0 and matter = 0, so every W_P scalar is one constant c0 there; then
L* consistent implies every R >= L* consistent (no uniqueness). Candidate W_g reader (sympy + Lean algebra):
outside, r_P = -2p(1-p)/((2-p) p') with p = K|P|/a0, p' = Phat.grad p (equal to r on the law exactly); inside,
r_g = 6/sqrt(J + 72 sqrt(Kr/48)) with Kr the Kretschmann scalar, J = |grad ln Kr|^2 (equal to r on Schwarzschild
exactly); Psi = r_g where P = 0, r_P where P != 0; screened iff Psi < L*. Also beside (not graded): (Q-tie) the
algebraic rule "s = 1 iff P = 0" given P14 as a separate postulate; (embedded) the reader for the Sun inside the
Milky Way (point-mass galaxy 1e11 Msun at 8.2 kpc, the law on the summed g_N).
Words: **L*-SWITCH FOUND (class)** for the smallest class with a tied switch; **NO-GO (class)** for each class where
L1 or a counterexample shows none. Both are reported, per class.

## 3. Item 2: R1, strong coupling (both footings)

Reading (i), P14 as the record grades it (P = 0 imposed inside, P-sector replaced there): count the P fluctuation
modes inside; with none and the clock pair pure gauge (A2), there is no interacting clock mode: Lambda_s = infinity.
Reading (ii), beside: (A)'s P-sector kept inside (P saturated, P14 not imposed): expand J(|A|) =
(a0^2/K)[u - ln(1 + u)] about |A0| = g to third order in dA (longitudinal and transverse), L = c2 dA^2 + c3 dA^3,
Lambda_s = (c2^(3/2)/|c3|)^(1/2) for every pairing, in natural units (hbar = c = 1, K = 4 pi/M_pl^2). Environments:
Sun surface, Mercury, Earth, Mars orbits, Double Pulsar orbit (a = 8.8e8 m, M = 2.59 Msun), neutron-star surface
(10 km, 1.4 Msun), and r = L* around the Sun. Scales compared: 1/Lambda_s against 10 km (smallest frozen
astrophysical scale), the screen's L*, and (beside) 50 micrometres (laboratory).
Word **R1 SAFE** if in reading (i) there is no interacting clock mode, or 1/Lambda_s < 10 km everywhere; **UNSAFE**
otherwise. Reading (ii) gets its own SAFE / UNSAFE beside and does not move the word.

## 4. Item 3: H3, well-posedness

Principal symbols: (a) screened (s = 1): after fixing the clock-shift gauge (tau = tau' = t, lambda = 0), the system
is GR + matter: hyperbolic in harmonic gauge (Choquet-Bruhat, cited). (b) layer and outside: the clock's K(Q) symbol
sigma = (1 - s)[f'(X) g^mn xi_m xi_n - 2 f''(X)(d tau . xi)^2]: no-ghost coefficient f' + 2 X f'' and sound speed
c_s^2 = f'/(f' + 2 X f''), and their dependence on s; (c) the P-sector's J term in unitary gauge (lapse gradients:
an elliptic lapse equation); (d) junction: the transmission problem at Sigma (Kreiss-Lopatinskii).
Words: **H3 WELL-POSED** if (a)-(d) all give a hyperbolic (or hyperbolic-elliptic with a proved elliptic estimate)
system with a uniformly satisfied Lopatinskii condition at Sigma; **ILL-POSED** if a principal symbol in a region
the theory reaches has a real-exponential growth mode at arbitrarily short wavelength that no other term of the full
system removes; **NOT DECIDED** otherwise (each part reported).

## 5. Item 4: H4, boundary stress (per mu_K branch, both footings)

Layer: surface energy <= F L_K L*/c^2 per unit area on a sphere of radius L* about the system, F = 10 (bound) or 1
(central). Q - 1 at Sigma, two conventions: isolated (GM/(c^2 L*), A2's J4) and embedded (|Phi_MW at Sun|/c^2 =
1.7e-6, v_esc 550 km/s). Quadrupole fraction eps2: bound 1; central 2 (L*/R_gal)^2, R_gal = 8.2 kpc. Grades:
Mars tidal G m_L eps2 r/L*^3 <= 1.4e-15 m/s^2 (r = 1.524 AU); G1 G m_L eps2/L*^3 <= 5.2e-27 s^-2; Cassini gamma: the
layer adds no 1/r term (gamma - 1 = 0); pulsars alpha-hat1, alpha-hat2: the layer has no preferred-frame coupling
(0), plus tidal on the Double Pulsar orbit vs its Pdot precision (1.3e-4 relative; tidal/g_orbit).
Words per branch: **H4 PASSES** if the bound (F = 10, eps2 = 1) passes all grades in both conventions and footings;
**FAILS** if the central value (F = 1, central eps2) fails any; **NOT DECIDED** if the bound fails and the central
passes.

## 6. Lean, checks, MUTATE

`HCK1_A3.lean` (standard axioms, zero sorry): L1 no-uniqueness in W_P; L2 the law reader identity (algebra on the
implicit derivative) and the Schwarzschild reader identity; L3 P = 0 with A != 0 violates the gamma_L = 0 leaf
equation; L4 K(Q) symbol: f' = a(1 - 1/Q), f' + 2Xf'' = a, c_s^2 = 1 - 1/Q, unchanged by the (1 - s) factor,
zero at Q = 1, negative for Q < 1; L5 the layer's tidal is F 4 pi G L_K r/c^2 (independent of L*) and the CTS1
canonical Mars bound passes (numeric). MUTATE twin (must fail): M1 L1 with uniqueness claimed; M2 the reader with
the deep-MOND formula -p(1-p)/p' claimed equal to r on the law; M3 c_s^2 > 0 at Q = 1/2; M4 the constant-branch
embedded bound passes at Mars. sympy MUTATE (env HCK1A3_MUTATE=1): the reader uses -p(1-p)/p'; item 1 must then fail
the 1e-6 tolerance. Peak RSS <= 6 GB on the job's own process tree; no lakefile edit (standalone `lake env lean`).
