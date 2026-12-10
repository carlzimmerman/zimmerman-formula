# MCM1 FROZEN CRITERIA — can one microscopic clock medium fix both kappa and L*? (the "locked pair" test)

Lane MCM1, 2026-12-10. Carl's decision (2026-12-10): keep pushing on the honest gaps. Committed alone, before any script
or computed number of this lane (a by-hand estimate in section 8 was done in the head, before this file, and is
disclosed there). Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 (read as a free initial
condition, Carl's decision 2026-12-10) and L* stay POSTULATE-FITTED unless Carl decides otherwise. Footings never
pooled. Cold dark energy is a gravitating field component (never "cold dark matter", never a particle in form B);
the Path A class (C4) is the quarantined particle reading, labelled as such, and nothing from it is the framework's.
DRV1's files are not edited.

## 1. Where the record stands (read before freezing; not blind)

- DRV1 POSTULATES: P6 kappa = 1/2 (POSTULATE-FITTED), P11 X = 5.41 (POSTULATE-FITTED to the CMB), P14 / S17 the screen
  and its length L* (POSTULATE-FITTED). S13d: the cold sector's linear equations are CDM's at w = c_s^2 = 0.
- SKY1 (3fa3c90a7c): the screen's key is action (A)'s stiffness term gamma_L F(Pi), gamma_L = K L*^2 / 2, Pi = D.P;
  L* is an independent coupling (the field equations and Bianchi hold for every gamma_L >= 0).
- LSM1 (78631f3a3d): NO MECHANISM. L* enters as a Ginzburg-Landau coherence length; M1 L* = 1/mu_K excluded by the
  record's mu_K bounds (BBN mu_K >= 8.89e6 /Mpc gives L* <= 0.112 pc, G6 fails; galaxy bounds give >= 142 kpc);
  M4: lengths from (a0, c, H0, rho_DE) need a pure number 8e-10 to 5.6e-9 (NUMEROLOGY); M3 Jeans length trades L*
  for c_s and has the wrong density sign; dSph diagnostic L* < 101 / 106 pc (not a gate).
- HFX1: windows L* in [21.8, 270.5] pc canonical, [22.9, 270.5] pc alt (G6 below; LMAX of G12/G16 above);
  kappa in [0.30, 0.70] (BK1's a0 data window, HFX1 D2). Forced-constant alphabet: kappa and L* NUMEROLOGY-LEVEL.
- BST1: self-consistency fixes no constant (kappa numerology, base rate 17 %). XKP1: the share-kappa tie
  X = (4/3)/kappa^2 INCONSISTENT. CHQ1: a charge quantum renames 5.41, does not derive it.
- PA4 (Path A, quarantined): a P(X) = X^(3/2) superfluid with Lambda_s^4 = rho_DE gives a0 = alpha^3 Lambda_s^2 / M_Pl
  (reduced), so alpha^3 = kappa / sqrt(8 pi) (a one-for-one TRADE); m = 0.2076 / 0.2172 eV from QX28's K_min;
  breakdown radius low by 2e4 and in the opposite sense.
- Record densities per footing (PA4 `pa4_common.py`): rho = Omega x rho_crit(H0 = 67.4), Omega = 0.6847 canonical,
  1.0 alt; with these, kappa = 1/2 reproduces a0 = 9.3603e-11 / 1.1312e-10 m/s^2 (checked in K0 below).

## 2. The question and what counts

Action (A)'s clock + law sector carries two dimensionful couplings beside G and c that the record fits: the law scale
a0 = kappa c sqrt(G rho_DE) (kappa fitted) and the stiffness ratio L*^2 = 2 gamma_L / K (L* fitted). A microscopic
medium explains them if its long-wavelength limit reproduces that sector and its parameters fix kappa and L*.

- **Record-fixed (not inputs):** G, c, hbar, the footing's rho_DE (section 1), H0, baryon and cold densities as frozen
  in section 4, Pal 4 / Sun / MW environments as in LSM1. a0 per footing is used only to grade, never as a micro input
  when deriving kappa (that would be circular).
- **Inputs:** every micro mass, coupling, length, sound speed or vev not derived from the above. An identification
  (e.g. "the medium's energy density is rho_DE") is listed as a postulate, not counted as a numeric input. A pure
  number counts as forced only if a derivation produces it from a named symmetry, quantisation or normalisation
  (e.g. canonical gradient normalisation of a relativistic field, a coupling of exactly gravitational strength).
- **Outputs counted:** kappa, L* (and X = 5.41 as a bonus). An output is "fixed" only if it lands in its window.
- **Compression:** a class compresses iff (number of free micro inputs) < (number of outputs it fixes in-window).
  A one-for-one trade (one micro input exchanged for one fitted constant) is NOT a compression.

## 3. Classes (look-elsewhere: 5 families, 13 forced members listed here in advance)

Each class: write the micro Lagrangian, take its long-wavelength limit with sympy, map its scales onto (a0, L*),
count inputs and outputs, compute every forced member's kappa and L* on both footings.

| id | class (micro Lagrangian) | matching to compute | forced members (no free input left) |
|---|---|---|---|
| C0 | any medium without hbar (classical fluid / solid / network built from G, c, rho_DE, a0 and O(1) numbers) | dimensional theorem: every length is L_H = c/sqrt(G rho_DE) times a function of kappa and O(1) numbers; the pure number L*/L_H needed; can kappa in [0.30, 0.70] with |powers| <= 4 and O(1) prefactors in [1/(4 pi)^2, (4 pi)^2] reach it? | C0a c^2/a0; C0b c/sqrt(G rho_DE); C0c a0/(G rho_DE) (LSM1 M4 forms, recomputed here as kappa-locked lengths) |
| C1 | Gross-Pitaevskii condensate clock: L = i hbar psi* d_t psi - hbar^2/(2m) |grad psi|^2 - (g/2)|psi|^4 (phase = clock, |psi|^2 = n) | Bogoliubov dispersion omega^2 = c_s^2 k^2 + (hbar k^2/2m)^2 against action (A)'s static clock kernel K k^2 (1 + (gamma_L/K) k^2): sympy gives L* in terms of (m, c_s); a0: does the GP medium produce the law (needs P ~ X^(3/2)) or not | C1a quantum Jeans length of the cold component at its cosmic mean density, L* = pi^(3/4) (hbar^2/(G m^2 rho_c))^(1/4), with m forced only if some record bound fixes it (else TRADE); C1b density = rho_DE / c^2 |
| C2 | elastic / aether medium: (C2a) Einstein-aether-type vector P with c2 (D.P)^2 stiffness and a law function W(K|P|) of scale a0; (C2b) a lattice / frustrated domain-wall network (tension sigma, spacing b) whose energy density is rho_DE c^2 | (C2a) L*^2 / (c^2/a0)^2 = dimensionless stiffness coupling needed; c_T^2 = 1/(1 - c13): does the stiffness enter the tensor sector? (C2b) L* = b (TRADE), and the forced lock "the network's own wall gravity 2 pi G sigma / c^2 sets a0" | C2b-lock b = kappa c / (2 pi sqrt(G rho_DE)) |
| C3 | relativistic Ginzburg-Landau clock with one scale set by dark energy: L = |d Phi|^2 - lambda (|Phi|^2 - v^2)^2, condensation energy lambda v^4 = rho_DE c^2 (identification), canonical gradient normalisation (forced by Lorentz invariance) | sympy: amplitude-mode mass m_r and coherence length L* = hbar/(m_r c) as a function of (lambda, v) at fixed rho_DE; one free number left (v, or lambda) | C3a v = reduced Planck mass (Goldstone couples with gravitational strength); C3b v = Lambda_DE = (rho_DE c^2)^(1/4) / (hbar c)^(3/4) units (single scale, lambda = 1); C3c the exponent grammar v = Lambda_DE^(1-s) M_Pl^s, s = p/q, 1 <= q <= 12, 0 < s < 1: hits in the window and expected count under a uniform-s null |
| C4 | Path A two-phase medium (QUARANTINED, labelled; PA4's P(X) = (2 Lambda (2m)^(3/2)/3) X sqrt|X| superfluid with alpha theta rho_b / M_Pl coupling, Lambda^4 = rho_DE) | sympy: c_s^2 from the EOS; healing length xi = hbar/(m c_s) in terms of (Lambda, m, rho); kappa = sqrt(8 pi) alpha^3 | C4a xi at PA4's forced m (0.2076 / 0.2172 eV) at the frozen densities (section 4); C4b alpha = 1 (gravitational strength) -> kappa |

Bonus (X = 5.41): in each class with a conserved charge (C1, C3, C4), is the share forced or an initial condition?

## 4. Frozen numbers

- SI: G 6.674e-11, c 2.99792458e8, hbar 1.054571817e-34, eV 1.602176634e-19 J, pc 3.0857e16 m, Msun 1.98847e30 kg,
  H0 = 67.4 km/s/Mpc, Omega per footing as in section 1; rho_crit = 3 H0^2 / (8 pi G); M_Pl reduced = sqrt(hbar c /
  (8 pi G)).
- Densities for density-dependent lengths: cosmic mean cold component rho_c = 0.2607 rho_crit (Omega_c h^2 0.1200 at
  h 0.674 is 0.264; frozen 0.2607 = 5.41 x Omega_b 0.04819); solar neighbourhood baryons 0.084 Msun/pc^3 (LSM1); MW-like
  dark-medium point 1e7 Msun/kpc^3 (PA4); Pal 4 halo environment 3.4e-6 Msun/pc^3 (LSM1).
- Windows: kappa [0.30, 0.70]; L* [21.8, 270.5] pc canonical, [22.9, 270.5] pc alt; LSM1's dSph top 106 / 101 pc printed
  beside (not a gate). Matching factor: where the map from a micro length to L* has an O(1) convention ambiguity,
  the band [1/2, 2] x is carried and printed; a member lands only if its whole band overlaps the window.
- Gate proxies outside the window (record, not re-run): L* below 21.8 / 22.9 pc -> G6 FAILS (Pal 4; LSM1 M1a/b,
  9/6/2/0); L* above 270.5 pc -> G12 / G16 NOT GRADED (LMAX); L* above ~5 kpc -> the screen swallows the law (LSM1 M1c,
  law deviation 0.97-1.00); L* below ~1000 AU -> G1 (Cassini) with the Solar System outside the screen: graded only
  by citation (LSM1 M5b breaks at 0.03 AU).
- Any forced member whose band lands inside a window is graded with MUT1's record code `evaluate` (step at L*, both
  footings, 17-word tally), as LSM1 did.

## 5. Consequences graded per class (where the class says something)

- G8 / c_T (GW170817 |c_T - 1| <~ 1e-15): C2a only (does the stiffness coefficient enter the tensor speed?).
- BBN bound on mu_K (LSM1 M1): only if the class gives the clock (khronon / phase) itself a mass. A separate amplitude
  mode is reported, not graded against mu_K.
- CMB S13d (w = c_s^2 = 0 at linear order) and the forest bound on the cold component's c_s (<= 6-13 km/s, LSM1 M3):
  for C1 / C4 when the medium is the cold component.
- dSph diagnostic (L* < ~105 pc) and the density sign (LSM1 M3: a length that grows as density falls screens the
  dwarfs first): for every density-dependent member.
- Cassini / G1 screen and G6 via the window (section 4).
- Path A quarantine: C4 numbers stay inside this lane's C4 section, labelled; never quoted as the framework's.

## 6. Words

Per class: **LOCKS-PASSES** (fewer free inputs than in-window outputs, no gate broken) / **LOCKS-BREAKS** (a forced
relation fixes the outputs but a value leaves its window; name the gate) / **TRADES** (one micro input per fitted
constant; name it) / **NO LAW** (the class does not produce a0's law at all; kappa stays fitted beside it) /
**NUMEROLOGY** (a landing that the frozen look-elsewhere count expects by chance, p > 0.05).

Lane word:
- **LOCKED PAIR**: some class has one free input (or none) that fixes kappa and L* inside their windows, no gate
  broken. Reported to Carl before anything is adopted.
- **PARTIAL COMPRESSION**: some class fixes one of the pair from the other's input, or relates them by a forced
  number, with the predicted value inside its window.
- **NO COMPRESSION**: every class needs at least as many free inputs as the outputs it fixes in-window.
- **NOT EVALUABLE**: a step above cannot be completed.

## 7. Controls, MUTATE, Lean

- K0: kappa = 1/2 with the footing densities gives a0 = 9.3603e-11 / 1.1312e-10 (to 0.1 %).
- K1: PA4's numbers reproduced: alpha^3 = kappa/sqrt(8 pi) = 0.099736; Lambda_s = 2.2401 / 2.4626 meV.
- K2: LSM1's M4 ratio for c^2/a0 (25 pc needs 8.0e-10 canonical) reproduced.
- MUTATE (script flag): (a) plant a fake forced vev s = log(v/Lambda)/log(M_Pl/Lambda) at the value that puts C3's L*
  at 25 pc with a forced kappa = 1/2 attached: the lane must then read LOCKED PAIR (the test can see a lock);
  (b) plant C2b's lock with a pure number 1e-9 inserted: it must read LOCKS-PASSES for that member.
- Lean (library file `fable_independent_2026/lean_2026/MCM1.lean`, `lake env lean`, no lakefile edit): the input /
  output counting per class (no class has inputs < in-window outputs), the forced members outside their windows
  (norm_num on the frozen numbers), the C0 bound (kappa-locked classical lengths exceed the window top), the C4
  algebra (c_s^2 = rho^2 / (4 Lambda^2 m^6) implies 1/(m c_s) = 2 Lambda m^2 / rho), the C1 matching identity.
  0 sorry, standard axioms; twin `MCM1_MUTATE.lean` must fail. No Lean run while another lane's Lean build runs (ps).

## 8. By-hand guess (before any script; numbers estimated in the head before this file was written)

- C0: LOCKS-BREAKS. Classical media only make Hubble-scale lengths (c/sqrt(G rho_DE) ~ 5e26 m); kappa's window
  cannot bridge 1e-9. The wall-network lock puts L* near a Gpc.
- C1: TRADES (L* for m c_s); GP does not produce the law (P ~ X^2, not X^(3/2)), so kappa stays beside: NO LAW for kappa.
- C2: C2a TRADES (stiffness coupling ~ 1e-18, unforced), c_T unaffected by a (D.P)^2 term if c13 = 0; C2b TRADES (b) or
  LOCKS-BREAKS (Gpc).
- C3: C3a LOCKS-BREAKS (v = M_Pl gives L* ~ Hubble length), C3b LOCKS-BREAKS (v = Lambda gives L* ~ 0.1 mm, Cassini /
  G1 and G6 fail); C3c: a seesaw exponent near 5/7 lands (head estimate: log10(L*/l_DE) ~ 21.9 against
  log10(L_H/l_DE) ~ 30.7 in the "lengths" form; in the "vev" form s ~ 0.73), but with ~30 fractions of q <= 12 and a
  window ~0.04 wide in s, about one hit is expected by chance: NUMEROLOGY.
- C4: LOCKS-BREAKS: PA4's forced m and Lambda give a healing length of micrometres to metres at galaxy densities
  (~20 decades below L*), density-dependent with the wrong sign; alpha = 1 gives kappa = sqrt(8 pi) ~ 5, outside.
- X: an initial condition (conserved charge asymmetry) in every class; not derived.
- Lane word guess: **NO COMPRESSION**. Structural reason expected: in every class kappa is a pure number of the law's
  coupling, while L* needs a second, independent micro scale (a mass, sound speed or vev); with hbar, one tiny
  dimensionless number (~1e-9 to 1e-22 depending on the reference length) is always left over.

## 9. Files

`FROZEN_CRITERIA.md` (this, alone first); `mcm1_derive.py` (sympy matching + numbers both footings, `.out`, `.json`;
MUTATE `*_MUTATE.*`); MUT1 `evaluate` only if a member lands in-window; Lean `MCM1.lean` / `MCM1_MUTATE.lean` and logs
here; `DEPARTURES.md`; `RESULT.md`.
