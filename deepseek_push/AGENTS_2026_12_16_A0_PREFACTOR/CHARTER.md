# A0_PREFACTOR — charter (frozen before any script or number in this folder)

Lane `deepseek_push/AGENTS_2026_12_16_A0_PREFACTOR`. Information only; adopts nothing; changes no
gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled (canonical a0 = 9.360324825e-11,
alt 1.131203541e-10 m/s²; c = 299792458, G = 6.67430e-11, H0 = 67400 (m/s)/Mpc, Omega_Lambda =
0.6847 canonical / 1.0 alt, Mpc = 3.0856775814913673e22 m).

## The brief worked here

A theoretical-physicist brief asks, for the AQUAL law with a0 = (1/2) c sqrt(G rho_Lambda)
(= c^2 sqrt(Lambda/(32 pi)), Lambda = 32 pi a0^2/c^4):

1. Derive the exact prefactor 1/2 from a covariant or thermodynamic mechanism, testing
   Avenue A (Misner-Sharp mass, unified first law), Avenue B (covariant action / symmetry),
   Avenue C (Unruh, Verlinde, vacuum elasticity), with every algebraic factor shown;
2. Pick the optimal interpolating function mu(x) that pairs with the locked a0: (a) Cassini/Solar
   System at |grad Phi| >> a0, (b) SPARC residuals (standard MOND fits 1.20e-10);
3. Relativistic viability: minimal completion with c_GW = c (GW170817) and lensing;
   rank the avenues (most to least defensible); end with a concrete next Python calculation.

Critics' two objections, to be tested as stated: R_dS = sqrt(3/Lambda) = sqrt(3/8pi) c/sqrt(G rho),
not r = c/sqrt(G rho); and the de Sitter surface gravity is kappa_dS = c^2/R_dS with no 1/2.

## What this lane will compute (scripts to be written after this commit)

- **A1** the exact dictionary: a0 = (1/2) c sqrt(G rho) = c^2 sqrt(Lambda/32pi) = kappa_sg sqrt(3/32pi);
  kappa_sg = c H_Lam = sqrt(8pi/3) c sqrt(G rho) = sqrt(32pi/3) a0; numbers on both footings.
- **A2** Avenue A: Misner-Sharp mass m(r) = H_Lam^2 r^3/(2G) = (4pi/3) rho r^3; m(L) = c^2 L/(2G);
  the first-law energy T S = m c^2; every Newtonian-type acceleration the construction offers:
  G m(L)/L^2 = kappa_sg/2 = sqrt(8pi/3) a0; the vacuum ball at R* = c/sqrt(G rho):
  (4pi/3) G rho R* = (8pi/3) a0; the surface gravity itself sqrt(32pi/3) a0. Which, if any, is a0.
- **A3** Avenue B: the master formula eps_vac = D a0^2/(16pi G) => kappa^2 = 16pi/D (D = 64pi for
  kappa = 1/2); the v3s action's scalar sector with (a0, Lambda) as independent constants; the
  scaling check that a0 can be absorbed into the khronon normalisation while Lambda cannot.
- **A4** Avenue C: the de Sitter temperature T_dS = hbar c/(2 pi k_B L); the thermal acceleration
  k_B T_dS c/hbar = kappa_sg/(2 pi) -> kappa = sqrt(8pi/3)/(2 pi) = 0.460659; Unruh matching
  T_U(a) = T_dS -> a = kappa_sg (kappa = 2.89441); Verlinde 1/6 on H_Lam -> 0.482402; the
  Bekenstein-quarter equipartition 0.72360; the ratios to 1/2 and the transcendental ratio
  kappa_1/2/kappa_2pi = sqrt(3pi/8).
- **A5** the identification the 1/2 does have: a0 = c^2/(2 R*), R* = c/sqrt(G rho) = sqrt(8pi/3) L;
  the chain G rho r_s^2/c^2 = 1, K_Sigma = G rho/c^2, Lambda ell_0^2 = 32pi, A Lambda = 32 pi^2
  (r_s = c^2/(2a0), ell_0 = c^2/a0); and the no-go: R* lies outside the de Sitter horizon
  (R* sqrt(Lambda) = sqrt(8pi) = 5.013 > sqrt 3), the SdS mass that would place a horizon there is
  negative (M sqrt(Lambda) = -18.49), A Lambda at R* = 32 pi^2 > 12 pi.
- **A6** mu(x): identities nu <-> mu for mu_Q(x) = x/(1+x) (nu = 1/2 + sqrt(1/4 + 1/y)), the
  "standard" mu(x) = x/sqrt(1+x^2), the mu_n family mu_n(x) = 1 - (1+x/n)^-n; a scan of the SYMMETRIC
  residuals on the committed SPARC RAR export (qwen_4_push/QW_MONKEY_LAB/data/rar_sparc_a0units.json,
  3389 points, x = gbar/a0_can, y = gobs/a0_can, Upsilon = 0.70): rms and mean log offset at the
  locked a0_can, the best-fit a0 of each family, the ranking of families at the locked a0.
- **A7** relativistic viability: the list of conditions (c_T = c to GW170817, |gamma-1| Cassini,
  lensing = dynamics, no ghost) and the record's committed numbers for the v3s action (c_T = c to
  6e-32; PPN gamma = beta = 1 to 1e-12; Cassini margin >= 4.8e7; slip <= 5.9e-15); no new compute.

## Words (what this lane will report)

- **A1/A2/A3/A4/A5**: each gives its exact identity (PASS if the sympy residual is 0) and the
  number; the word for each avenue is `NO-DERIVATION` unless a candidate equals a0 exactly with no
  chosen constant, in which case `DERIVED` with the step shown.
- **A6**: `MU <name>` = the family with the smallest rms at the locked a0 (ties within 0.005 dex in
  rms are reported as a tie and the mean log offset decides the recommendation); the recommendation
  is stated with the two criteria separately (Cassini / SPARC).
- **A7**: the viability statement is the record's, quoted with its lanes; no new number.

## Out of scope

No gate word; no Lean; no new data; no adoption. Every number here is reproducible from the two
scripts in this folder.
