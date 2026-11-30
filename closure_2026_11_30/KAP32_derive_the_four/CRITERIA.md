# KAP32 frozen criteria: can a stated physical principle derive the 4 (kappa = 1/2)?

Written and hashed before any script or graded number. A derivation search, not a fit. kappa = 1/2 and 5.41 FITTED.
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. Adopts nothing.

## 0. The target

The law needs a0 = kappa c sqrt(G rho_DE) with kappa = 1/2 FITTED. With Lambda = 8 pi G rho_DE / c^2 this is the same
statement as each of: a0^2 / c^4 = Lambda / (32 pi); 1/kappa^2 = 4; A_dS a0^2 / c^4 = 3/8 with A_dS = 12 pi / Lambda;
kappa_dS^2 / a0^2 = 32 pi / 3 with kappa_dS = c H_Lambda the de Sitter surface gravity; u_g(a0) / u_DE = 1/(32 pi) with
u_g = g^2 / (8 pi G). k05: "32 pi has no geometric content beyond the integer 4". The job: derive the 4 from a
principle stated before the number, with no free factor. Finding another ratio equal to 4 does not count.

## 1. Inputs (the record's, not fitted here)

- H0 = 67.4 km/s/Mpc, Omega_Lambda = 0.685, flat; G = 6.674e-11, c = 2.99792458e8, Mpc = 3.0857e22 m (as HZN1's hzn1.py).
- rho_DE = Omega_Lambda 3 H0^2 / (8 pi G); rho_crit = 3 H0^2 / (8 pi G); H_Lambda = H0 sqrt(Omega_Lambda);
  de Sitter radius L = c / H_Lambda = sqrt(3 / Lambda); surface gravity kappa_s = c^2 / L = c H_Lambda;
  T_GH = hbar c / (2 pi k_B L); A = 4 pi L^2; S_GH = k_B A c^3 / (4 G hbar); Euclidean S^4 action I_E = -S_GH / k_B;
  Gauss-Bonnet chi(S^4) = (1/32 pi^2) int E sqrt(g) = 2 with E = Riem^2 - 4 Ric^2 + R^2.
- Footings, exactly as HZN1 defines them: kappa_can = a0_principle / (c sqrt(G rho_DE)), kappa_alt = a0_principle /
  (c sqrt(G rho_crit)). Each footing's own value is 1/2 (canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2). Both
  reported, never pooled. Ratios a0_principle / a0_footing reported for each.
- Measured kappa (rho_DE definition, one H0 convention): 0.417 +- 0.095 combined; band [0.227, 0.607] (2 sigma).

## 2. The principles tried (fixed now; nothing is added after a number is seen except in AMENDMENTS.md as POST HOC)

Each is stated as a condition that fixes a universal acceleration from the vacuum. Wherever a factor is a choice
(horizon radius de Sitter / Hubble / event, H_Lambda vs H0, a 2 pi from temperature, which entropy or dof count,
which energy), the choice is listed, and the default is the one a textbook statement of the principle uses.

| id | principle | default choices |
|---|---|---|
| P1 | Thermal match: the transition acceleration is the one whose Unruh temperature equals the horizon's Gibbons-Hawking temperature, T_U(a0) = T_GH | de Sitter radius; H_Lambda |
| P2 | Milgrom 1999 net temperature: inertia proportional to T_U(sqrt(g^2 + kappa_s^2)) - T_GH; the deep limit fixes a0 | as printed |
| P3 | Thermal wavelength: a0 = c^2 / lambda_T with lambda_T = hbar c / (k_B T_GH) the horizon's thermal wavelength (k03, "reduced" form) | reduced wavelength (2 pi L), de Sitter |
| P4 | Padmanabhan holographic equipartition for a bound mass M: the sphere r where the surface dof N_sur = A(r) / L_P^2 equals the bulk dof of M at the horizon temperature, N_bulk = 2 M c^2 / (k_B T_GH); a0 := G M / r^2 there (universal if M cancels) | N_sur = A / L_P^2 (Padmanabhan), N_bulk = 2E / kT; Komar energy of M = M c^2 |
| P5 | Verlinde entropy matching: volume-law dark-energy entropy inside r, S_DE(r) = S_GH (r / L)^3, equals the Bekenstein displacement of the mass, S_M(r) = 2 pi k_B M c r / hbar; a0 := G M / r^2 there | no elastic averaging; Verlinde's 1/(d - 1) listed as a choice |
| P6 | Euclidean saddle comparison: the share of the S^4 action inside r, I_E (r / L)^3, equals the Euclidean action of the mass over one horizon period, beta M c^2 / hbar with beta = 2 pi L / c | volume share; horizon period |
| P7 | Curvature-squared matching: the Gauss-Bonnet density of the mass's exterior (Schwarzschild, E = 48 G^2 M^2 / (c^4 r^6)) equals that of de Sitter (24 / L^4); a Weyl^2 version | Gauss-Bonnet; Weyl^2 listed |
| P8 | Gibbons-Hawking-York boundary term: on a static sphere in Schwarzschild-de Sitter, the acceleration part of the boundary's extrinsic-curvature trace, a / c^2, is set equal to the horizon's (kappa_s / c^2), or the mass part equal to the vacuum part | both readings |
| P9 | Field-energy equipartition: the Newtonian field energy density at a0, u_g = a0^2 / (8 pi G), equals the vacuum energy density rho_DE c^2 | rho c^2; active |rho + 3p| and the graviton normalisation (1/32 pi G)(d h)^2 with h = 2 Phi / c^2 or the trace-reversed 4 Phi / c^2, two polarisations, listed as choices |
| P10 | Dynamical time: a0 = c / t_ff with t_ff = sqrt(3 pi / (32 G rho)) the free-fall time of a uniform ball of the vacuum's density | rho_DE; active 2 rho_DE listed |
| P11 | Horizon first law / Misner-Sharp: a0 is the Schwarzschild surface gravity c^2 / (2 r_s) of the horizon of the Misner-Sharp mass inside the de Sitter horizon (r_s = 2 G M_MS / c^2) | de Sitter radius |
| T1 | Structural statement to be checked: every principle linear in horizon quantities gives kappa = sqrt(8 pi / 3) q with q a rational times an integer power of pi; then kappa = 1/2 needs q^2 = 3 / (32 pi), so pi^(2n+1) rational, impossible as pi is transcendental (Lindemann 1882). Principles quadratic in a0 (P9-type) give kappa^2 = rational x pi^m and need m = 0, i.e. a 1/(32 pi) in the comparison | (a statement, graded TRUE / FALSE by the script's enumeration) |

## 3. Words per attempt

- **DERIVES 1/2**: the principle, with its default choices, gives kappa_can = 1/2 exactly (sympy), no factor chosen
  after the number; hypotheses listed.
- **GIVES kappa = X**: state X (canonical and alt), whether X is in the band [0.227, 0.607], and the factor that would be
  needed to reach 1/2.
- **NOT A DERIVATION**: a ratio, not a principle; or the condition fixes no universal acceleration (NO UNIVERSAL SCALE:
  the "a0" it gives depends on M or r).
- Each choice variant is also reported, marked "(variant)"; a variant reaching 1/2 earns at most GIVES kappa = 1/2 BY
  CHOICE, never DERIVES.

## 4. Numerology guard (mandatory, frozen)

Pool: kappa_can = b f1 f2, with
- base b, the horizon accelerations divided by c sqrt(G rho_DE): kappa_s (de Sitter), c^2 sqrt(Lambda), c^2 / sqrt(A),
  c^2 / L_S with L_S = sqrt(S_GH L_P^2 / k_B) (from the entropy), each on H_Lambda and on H0 (8 bases);
- factors f1, f2 from F = {1, 2, 3, 4, 6, 8, 2 pi, 4 pi, 8 pi, 16 pi, 32 pi, pi^2, 32 pi^2}, each with exponent in
  {+1, -1, +1/2, -1/2} (T_GH, S_GH, I_E and chi add no new base: T_GH and I_E reduce to kappa_s and L_S, chi = 2 is in F).
Report: number of forms (with multiplicity) and distinct values; the fraction in the band [0.227, 0.607]; the fraction
within 1 % of 1/2; the number exactly 1/2. Also for the "linear class" sub-pool (exponents +-1 only, the class of
P1-P6, P8, P11). A hit is worth more than numerology only if it comes from a principle in section 2 AND its class's
base rate within 1 % of 1/2 is small (below 1 %). Prior from the record: a 260k-form pool hit Omega_Lambda at 0.11
sigma 65 times (STANDING.md near lines 227-228).

## 5. Known answers (must pass)

- KA1: c H_Lambda / 2 pi gives kappa_can = sqrt(6) / (3 sqrt(pi)) = 0.460659 (k03).
- KA2: c H0 / 6 gives kappa_can = 0.5829 (HZN1 H1a 0.583).
- KA3: at kappa = 1/2, a0^2 / c^4 = Lambda / (32 pi) identically (sympy), and the canonical and alt footings are
  reproduced to 0.1 % (0.5 c sqrt(G rho_DE); c H0 / sqrt(32 pi / 3)).
- KA4: Gauss-Bonnet on the round S^4 of radius L: (1/32 pi^2) int E sqrt(g) = 2 (sympy).
- KA5: Padmanabhan's equipartition holds identically in de Sitter, N_sur = N_bulk with Komar |rho + 3p| (sympy).

## 6. Wrong twins (must bite)

- MT1 (in the main run): P1 and P4 with the Hubble radius c / H0 in place of the de Sitter radius: kappa_can must change
  by the factor 1 / sqrt(Omega_Lambda) = 1.208; a twin that returns the same kappa fails the lane.
- MUTATE run (`--mutate`): the temperature's 2 pi dropped and the Hubble radius used; KA1 must FAIL and the run must exit
  non-zero.

## 7. Priors and what had been seen

Seen before freezing: the brief (target, an outside model's list of where 32 pi and 32 pi^2 appear natively), the record's
k01-k05 (kappa_closure/README.md; k05: natural vacuum constructions give 2.894, 1.447, 0.461, 4.19, 8.38, none 1/2),
HZN1's RESULT (Verlinde 0.583 / 0.482, covariant EG 0.507, Gibbons-Hawking 0.461, Milgrom 5.79 / 2.89), and
neon_push/04 section 1. Prior: no principle here derives 1/2; P1, P2, P3, P5 (with elastic factor), P11 are expected to
reproduce known numbers; P6 and P7 are expected to fix no universal scale (curvature compares 1/length^2, an
acceleration needs a first derivative); T1 is expected TRUE. Nothing in this lane is expected to change the record.

## 8. Method

sympy exact for every kappa; one process, nice 10. Lean 4 only for the algebra of a DERIVES result and its MUTATE twin
(following closure_2026_11_30/SSG1_screened_star_superposition/); if nothing derives, Lean is not needed and the result
says so. POST HOC ideas go in AMENDMENTS.md, marked, and cannot earn DERIVES. No record file outside this folder is
changed.
