PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA4 result: CONTRADICTED / CONTRADICTED. Setting the superfluid scale equal to the dark-energy scale reproduces none of the record's other numbers

Criteria: `CRITERIA.md`, frozen and committed alone (1efcb87e16) before any script or number. Both footings, never
pooled. kappa = 1/2 and 5.41 FITTED. POST HOC, information only. A pass is not an adoption, and no gate word of the
framework changes. Adopts nothing. Inside this folder the 5.41 x baryon component is called the dark medium.

The owner's words (2026-12-06, about 18:45 UTC): "dig into the coincidence because its probably not".

## Lane word

**CONTRADICTED on the canonical footing, CONTRADICTED on the alt footing.** By the frozen rule, two numbers are
counted, and each is off by more than a factor of 10:
- (a) the transition speed against v*, high by 17.3 (canonical) and 13.4 (alt);
- (b) the breakdown radius around a 1 Msun star against L*, low by 2.0e4 (canonical) and 1.7e4 (alt).

The identification reproduces 0 numbers beyond its inputs.

## What the Lagrangian gives (step 1, sympy; `pa4_step1.out`, every check PASS)

- **(i) Equation of state.** n = dP/dX = 2 sqrt(2) Lambda_s m^(3/2) X^(1/2), and X(rho) = rho^2 / (8 Lambda_s^2 m^5).
  This gives **P = rho^3 / (12 Lambda_s^2 m^6)** and c_s^2 = rho^2 / (4 Lambda_s^2 m^6) = 3 K rho^2.
- **(ii) The a0 the field gives.** In the gradient-dominated regime the static field obeys
  div(2 Lambda_s |grad theta| grad theta) = alpha Lambda_s rho_b / M_Pl, with spherical solution
  |grad theta| = sqrt(alpha M / (8 pi M_Pl)) / r. The force on baryons, alpha Lambda_s grad theta / M_Pl, gives
  **a0 = alpha^3 Lambda_s^2 / M_Pl exactly, with no extra factor**, for the reduced M_Pl (G = 1/(8 pi M_Pl^2)).
  With the unreduced M_P the formula is a0 = sqrt(8 pi) alpha^3 Lambda_s^2 / M_P.
- **(iii) When the dark medium condenses** (ideal Bose gas). It condenses iff m < m_*, where
  m_*^4 = (2 pi)^(3/2) hbar^3 rho / (zeta(3/2) sigma^3). This is PA2's rule.
- **(iv) Breakdown radius.** Two criteria give **the same radius** (sympy):
  - B1, the Landau criterion: the superflow |grad theta|/m reaches c_s;
  - B2: X changes sign, i.e. the gradient term reaches the rest chemical potential at the ambient density.

  The radius is **r_b = sqrt(alpha M / (8 pi M_Pl)) x 2 Lambda_s m^2 / rho**. The law-like regime (X < 0, a
  supersonic flow) lies inside r_b, and the subsonic regime outside it. So in this Lagrangian the law-like region is
  the same region where the Landau criterion is violated. The sense is also opposite to the record's L*: the record
  screens the law inside L* and has the law outside it.

## Alpha and m per footing (steps 1-2)

| | canonical | alt |
|---|---|---|
| Lambda_s = rho^(1/4) (rho_DE / rho_crit) | 2.2401 meV | 2.4626 meV |
| alpha^3 (natural route = SI route) | 0.099736 = kappa / sqrt(8 pi) | 0.099736 = kappa / sqrt(8 pi) |
| alpha (reduced M_Pl) | 0.4637 | 0.4637 |
| alpha' (unreduced, a0 = alpha'^3 Lambda^2 / M_P) | 0.7937 = kappa^(1/3) | 0.7937 |
| m from K_min = 1/(12 Lambda_s^2 m^6) | **0.2076 eV** | **0.2172 eV** |
| Lambda_s m^3 (QX28 printed 2.0058e-5 / 2.5252e-5) | 2.0053e-5 eV^4 | 2.5246e-5 eV^4 |
| PA2 G3 window (ellipticals) | OUTSIDE, below by 25.3 | OUTSIDE, below by 24.7 |
| PA2 G5 window (groups) | INSIDE | INSIDE |
| PA2 G4 (X-COP) | no m passes | no m passes |
| MW-like point (1e7 Msun/kpc^3, 156 km/s): m_*/m | 90.5, CONDENSED | 86.5, CONDENSED |
| cluster point (1e5 Msun/kpc^3, 1000 km/s): m_*/m | 7.11, CONDENSED | 6.79, CONDENSED |

- **Sensitivity.** m scales as K_min^(-1/6) Lambda_s^(-1/3): a factor of 10 in K_min moves m by only 0.68.
- **alpha is a TRADE.** It is a free coupling, and the identification trades kappa for it one for one. Nothing later
  constrains it.
- **The alt variant**, Lambda_s^4 = rho_DE with alt's a0, gives alpha = 0.4940.
- **Does the galaxy condense and the cluster not? NO.** At 0.21 eV the dark medium is condensed in both.

## Step 3: predictions with nothing left to adjust

| item | canonical: model / record / ratio / word | alt: model / record / ratio / word |
|---|---|---|
| (a) V_c = sqrt2 sigma_c at the medium's share of 200 rho_crit (2.13e4 Msun/kpc^3), **counted** | 11,530 / 668.5 km/s / 17.3 / OFF BY 17.3 | 10,860 / 807.9 km/s / 13.4 / OFF BY 13.4 |
| (a') same at QX28's rhoX 184.2 Msun/kpc^3 (reported) | 2,368 km/s / 3.54 / OFF BY 3.54 | 2,230 km/s / 2.76 / OFF BY 2.76 |
| (a'') same at 1e7 Msun/kpc^3 (reported) | 89,670 km/s / 134 | 84,430 km/s / 105 |
| (b) r_b around 1 Msun at 1e7 Msun/kpc^3, **counted** | 0.00123 pc (254 AU) / 25 pc / 4.9e-5 / OFF BY 2.0e4 | 0.00148 pc (306 AU) / 25 pc / 5.9e-5 / OFF BY 1.7e4 |
| (b) r_b around 1e6 Msun | 1.23 pc / no record number / NOT COMPARABLE | 1.48 pc / NOT COMPARABLE |
| (b, POST HOC) r_b around 1e11 Msun at 1e7 / 1e5 Msun/kpc^3 | 0.39 / 38.9 kpc | 0.47 / 46.8 kpc |
| (c) c_s at 1e7 Msun/kpc^3 (K-ONLY) | 21,800 km/s | 17,300 km/s |
| (c) self-gravitating TF radius, 5.562e11 Msun (K-ONLY) | 152 / 142 kpc (QX28, with baryons) / 1.07 / MATCHES (tests K_min) | 138.7 / 131 kpc / 1.06 / MATCHES (tests K_min) |
| (d) comoving lambda_J at z 10 / 100 / 1089 (K-ONLY) | 4.31 / 1,101 / 4.21e5 Mpc against 0.646: OFF BY 6.7 / 1.7e3 / 6.5e5 | 3.42 / 874 / 3.34e5 Mpc: OFF BY 5.3 / 1.35e3 / 5.2e5 |
| abundance 5.41 | NOT COMPARABLE: set by initial conditions in this model | same |
| third caustic | NOT COMPARABLE: an equilibrium condensate has no infall caustic, and R_3 = 0.535 R_fold has no single record number | same |

- **The K-ONLY items depend on K_min alone.** c_s^2 = 3 K rho^2, the TF radius and lambda_J do not depend on how K
  splits into Lambda_s and m. So they test the inherited equation of state, not the identification. Item (d) is PA2's
  P3b failure, reproduced to within 3 %.
- **The POST HOC r_b for a galaxy** shows that at galaxy-core densities the law-like region around a 1e11 Msun galaxy
  is under half a kiloparsec. It is reported only.

## Step 4: the count

- **Inputs:** 1 postulate (Lambda_s^4 = rho) and 2 record numbers (kappa fixes alpha; K_min fixes m).
- **Counted outputs:** (a) and (b). Neither MATCHES, and both are off by more than 10.
- **Reproduced beyond the inputs:** 0 numbers.
- **The word if the K-ONLY items were counted too** (not the lane word): still CONTRADICTED, since lambda_J is off by
  1e3-1e5. The TF radius MATCHES only because K_min was fitted to the galaxies' cores.

## Step 5: the alternative reading (Lambda_s left free)

Fix Lambda_s by K_min together with a mass the PA2 gates prefer:
- **PA2's diagnostic mass** (2.02 / 2.69 eV) gives Lambda_s = 2.43 / 1.30 micro-eV. That is **920 / 1,900 times
  below** rho^(1/4), and a0 then needs alpha = 44 / 71.
- **PA2's G3 window centre** (5.40 / 5.56 eV) gives Lambda_s = 0.127 / 0.147 micro-eV. That is **1.8e4 / 1.7e4 times
  below** rho^(1/4), with alpha = 314 / 304.

Lambda_s scales as m^-3 at fixed K, so the masses the PA2 gates prefer put the superfluid scale three to four orders
of magnitude away from the dark-energy scale. The "few meV" coincidence holds only if m is about 0.2 eV. That mass
lies outside PA2's elliptical window. At that mass the dark medium is condensed in clusters as well, and the
transition speed is more than ten times v*.

## Step 6: the owner's condition

**MEETS THE CONDITION.** Everything used is unlike baryonic matter:
- a bosonic field of mass about 0.2 eV with a conserved number (a U(1) phase);
- a self-interaction in X^(3/2);
- a coupling alpha Lambda_s theta rho_b / M_Pl to the baryon mass density;
- an ideal-gas condensation criterion.

The medium is not standard-model baryons and is not counted in the baryon density. It has no electromagnetic or
strong interaction, and no dark atoms, chemistry or radiative cooling. The theta rho_b coupling is a new force on
baryons, not a baryon-like property of the medium. PA1 showed it carries its own Cassini and MICROSCOPE burden.

## What would turn the identification from a postulate into a result

1. A mechanism in the Lagrangian that ties Lambda_s to the vacuum energy, for example the condensate's own pressure or
   chemical potential being the dark energy. It would have to fix alpha too, not leave it as a trade for kappa.
2. A mass near 0.2 eV that also gives a phase boundary at v*. Here it gives a transition V_c of about 1e4 km/s at
   virial densities. That needs a condensation rule other than the ideal-gas one, which puts every galaxy and cluster
   deep in the condensed phase.
3. A second independent number reproduced, for example the screen length or the dividing speed, within a factor of 2
   with nothing refitted, together with an EOS that is dust-like at the cosmic mean (lambda_J <= 0.646 Mpc). The same
   K that fits the galaxies' cores fails that line by 1e3-1e5 at z 100-1089.

## Checks

- **Known answers, all PASS:**
  - P(rho) and the a0 formula from the Lagrangian (sympy);
  - a0 = kappa c sqrt(G rho) reproduces 9.3603e-11 / 1.1312e-10 to 1e-4;
  - the energy density in eV^4 agrees by three routes (CODATA hbar c, hbar c built from hbar and c, Planck units) to
    1e-6;
  - helium-4 T_c is 3.134 K;
  - c_s from K in km/s equals c_s from Lambda_s and m (natural units) to 1e-6;
  - m_*, sigma_c, r_b and R_TF each agree between an SI route and a natural-unit route;
  - Lambda_s m^3 agrees with QX28's printed value to 0.03 %;
  - Lane-Emden n = 1/2 gives xi1 2.75270 and omega 3.78865 (QX28 KA1);
  - lambda_J reproduces PA2's to 3 %.
- **A correction to my own known answer, made before any reading.** I first entered omega = 3.7871 for Lane-Emden
  n = 1/2 from memory. That check failed against the integrator, and the record's QX28 KA1 value 3.78865 replaced it.
  No criterion line changed.
- **Twins, all BITE (exit 1).** The mutate runs fail 6 / 2 / 9 / 2 / 4 checks in steps 1-5:
  - step 1: P with X^(5/4), and alpha^2;
  - step 2: K read without its km to m factor;
  - step 3: r_b with m^3, and a Lane-Emden n of 1;
  - step 4: v* read 10 times too large;
  - step 5: Lambda_s ~ m^-2.
- **No Lean certificate.** None was asked for in this brief. The algebra is certified by sympy only.

## Limits

- **Comparison points chosen by hand.** The ambient densities and dispersions (1e7 and 1e5 Msun/kpc^3; 156 and
  1000 km/s) were frozen by hand. The counted (a) uses the virial mean of the medium.
- **Robustness of the lane word.** The word holds at every reported density: the smallest factor is 2.76, at QX28's
  rhoX, which is outside "MATCHES". To reach a factor of 2 the transition would have to be taken at a density about 650 times lower than
  the primary point (sigma_c scales as rho^(1/3), and (17.3/2)^3 is about 650).
- **Ideal-gas condensation.** Interactions shift T_c by O(1), and a heating efficiency f_h would scale the effective m
  by f_h^(-3/8) (PA2). Neither removes a factor of 13-17 in speed, which is a factor of 2,400-5,200 in density.
- **The breakdown radius** uses the plain Lagrangian. BK-type extensions (a beta term for X < 0) are not included.
- **No data fetched.** Every number comes from the record's files as pinned in CRITERIA.md.

## Files

All in `particle_path_a/PA4_vacuum_scale_coincidence/`:
- the criteria: CRITERIA.md;
- shared code: pa4_common.py;
- the step scripts and their outputs: pa4_step1.py to pa4_step5.py, each with .out and .json and a _MUTATE.out and
  _MUTATE.json twin;
- run_commands.txt and this file.

kappa = 1/2 and 5.41 FITTED. POST HOC. A Path A result, not the framework's. A pass is not an adoption. Adopts nothing.
