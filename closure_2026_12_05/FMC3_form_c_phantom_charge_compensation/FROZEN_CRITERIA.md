# FMC3 frozen criteria: where form C's law-clock puts the compensation of its phantom charge (wall W1)

**POST HOC, information only.** Form C adopts nothing. This lane changes no gate word of form B. It decides FMC1's open
wall W1 by calculation, for the law-clock alone.

- **Committed alone,** before any script of this lane and before any number it forms.
- **The ask.** The session that owns the FMC prefix assigned lane FMC3: decide FMC1's W1 between "BYPASSED BY
  CONSTRUCTION" and "OPEN" (`closure_2026_12_05/FMC1_form_c_first_build/FROZEN_CRITERIA.md:61`, RESULT.md:48), plus a
  third word if the criteria need one.
- **The programme.** `closure_2026_12_05/OWNER_DECISION_2026-12-05_BUILD_FORM_C.md`. JCL1's row H11 is lifted for FMC
  lanes only. Form B stays adopted, with rules 1-6 and P9.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2. Rule 6 and
  P9 stay ADOPTED. The cold field sigma is a field, never a particle. No download.

**Hand estimate made before freezing (disclosed).** In the deep regime the law's potential runs as v_L^2 ln r with
v_L^2 = sqrt(G M_b a0). The mu_K^2 Phi term then acts as an extra enclosed mass of order mu_K^2 |Phi| r^3 / G. It rivals
M_b near r_K = (v_L^2 / (a0 mu_K^2))^(1/3), about 1.1 Mpc for M_b = 6e10 Msun at mu_K = 0.1 per Mpc, scaling as
M_b^(1/6) mu_K^(-2/3). A WKB estimate of the deep-regime far field, (s^2 phi'|phi'|)' = -s^2 phi with s = mu_K r,
gives an oscillation whose amplitude falls as s^(-6/7) while the enclosed mass's swing grows as s^(6/7). So I expect
the law to be modified near 1 Mpc at form C's mu_K, and no finite radius at which an isolated source's charge is
compensated. These are expectations, not graded numbers.

## 1. The system (version 0 of form C, law-clock sector only)

- The law-clock tau with the v3s law sector, Legendre form, RTS1 section 2
  (`closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md:53-61`), with form C's
  values (FMC1 FROZEN_CRITERIA.md:19-25): integration constant I0 = 0, so on FRW Q-bar = 1 and P = 0; mu_K = 0.1 per
  Mpc.
- The charge: RTS1 (E3), line 96: rho_Q = div[(1 + gamma_L F') P] / Q + mu_K^2 (Q - 1) / K.
- The record's static weak limit (RTS1 line 201, [R28]): div(mu(|grad Phi| / a0) grad Phi) + mu_K^2 Phi = 4 pi G rho_b,
  mu(x) = x / (1 + x).
- sigma and the barrier do not enter the field equation solved here. sigma enters only in section 7 (lensing), as the
  statement that it is excluded inside the step radius r_step = 100 r_M (FMC1 RESULT.md:111-113).
- The Pi^6 screen: gamma_L = K L*^2 / 2 with L* = 25 pc and b = rho_DE (RTS1 lines 57-59). It is set to zero in the
  solutions, and the run prints the largest |gamma_L F'(Pi)| on every solution grid, with the line 1e-6. If any grid
  exceeds it, that is a departure before any word is read.

## 2. The derivation (sympy, script `fmc3_derive.py`)

- **S1, the static weak-field equation from the action.** Isotropic static metric
  ds^2 = -e^{2 eps Phi} dt^2 + e^{-2 eps Psi} (dr^2 + r^2 dOmega^2); the clock standing (tau = t), so Q = e^{-eps Phi}
  and A_r = eps Phi'; a radial P_r = eps p(r); a0 = eps alpha and rho_b = eps rho so the law sector is O(eps^2);
  sqrt(-g) R computed from the metric by sympy (no textbook Lagrangian copied); dust matter at rest,
  S_m = -Int rho* N d^3x. The O(eps^2) reduced Lagrangian is varied in Phi, Psi and p.
  - PASSES if, after Psi = Phi from the Psi equation and K p from the p equation, the Phi equation equals the record's
    printed equation identically (residual 0). The run prints the sign and coefficient of the mu_K^2 term as derived.
  - The meaning is printed: with + mu_K^2 Phi on the left, the Newtonian operator is Helmholtz, (lap + mu_K^2) Phi,
    whose Green's function oscillates (cos(mu_K r) / r); with - it is Yukawa (exp(-mu_K r) / r).
- **S2, the charge split.** rho_Q = rho_P + rho_K with rho_P = div P / Q (the phantom) and rho_K = mu_K^2 (Q - 1) / K.
  For the static clock, Q = e^{-Phi} (weak-field Q = 1/N), so rho_K = -mu_K^2 Phi / K + O(Phi^2). sympy prints the
  series. The n n component of T^Q (RTS1 line 102) is simplified by sympy; expected (mu_K^2 / 2K)(Q^2 - 1), negative
  exactly where Q < 1, i.e. where Phi > 0 (Phi measured from the cosmic clock rate). The polarization sector's
  O(Phi) energy density is div P (the (nabla.P) n n term of T^P). These are printed, not assumed.
- **S3, Gauss.** In spherical symmetry the enclosed clock charge is Q_enc(r) = r^2 g_r / G - M_b(< r), with g_r =
  dPhi/dr; it is zero exactly where g_r equals the Newtonian pull of the baryons alone. sympy checks the identity
  from the field equation.
- **S4, Green's functions.** sympy checks (lap + k^2)(cos(k r) / r) = 0 and (lap - k^2)(exp(-k r) / r) = 0 for r > 0.

## 3. Solutions (script `fmc3.py`)

**Equation solved, spherical:** with F(r) = r^2 mu(|g_r| / a0) g_r,
    Phi' = g_r,   F' = -s_K mu_K^2 r^2 Phi - G dM_bg/dr     (r > 0; the point baryons enter through F(r0)),
F(r0) = G M_b, with s_K = +1 (the derived sign; the twin uses -1) and M_bg the cell's uniform mean-baryon background
(zero for the isolated solution). g_r is recovered from F by the law's exact inversion. Units kpc, km/s, Msun,
G = 4.30091e-6. Point baryons. r0 = 0.01 r_M.

**One free constant.** At fixed M_b the solution is fixed by C = Phi(r_M) (the clock-rate offset at r_M). The equation
is not shift-symmetric in Phi, so C is physical.

- **Isolated selection (primary).** For the Helmholtz case the source fixes the cos(kr)/r part and the free
  homogeneous part sin(kr)/r only adds to the far-field amplitude; the Green's function is the minimum-amplitude member.
  The lane uses the same rule for every case: C* minimises E(C) = max |Phi| over r in [30, 60] / mu_K. C is scanned on
  a grid of at least 81 values spanning [-60, +20] v_L^2 (wider if the minimum sits on an edge), then refined by a
  bounded scalar minimiser to relative 1e-8 in C.
  - **The selection band:** every C on the grid with E(C) <= 2 E(C*). The words are read at C* and at both ends of the
    band.
  - If E has no interior minimum on the widest scan, the isolated selection is NOT PLACED.
- **Cell selection.** Wigner-Seitz cell of radius R_cell = n^(-1/3) / 2 with zero flux, F(R_cell) = 0. The baryons'
  mean is subtracted inside the cell (uniform background holding M_b), so zero flux is cell neutrality of the clock's
  charge. C is found by bracketing sign changes of F(R_cell; C) on the scan and bisection. If there is more than one
  root, the one with the smallest Int |Phi| r^2 dr over the cell is used and the count is printed. If there is none,
  the cell is NOT PLACED.
  - **Number density:** the Driver+2022 GSMF double Schechter in the record's
    `closure_program_2026_10_27/population/inputs.json` ("driver2022": log10_Mstar 10.745, log10_phi1 -2.437,
    log10_phi2 -3.201, alpha1 -0.466, alpha2 -1.53, h70 = 1), with M* = M_b (the convention WL1 A1 used) and
    n = n(M* >= M_b / sqrt(10)). Beside it (information): the baryon-closure cell R_b = (3 M_b / (4 pi rho_b-bar))^(1/3),
    rho_b-bar = omega_b 2.775e11 Msun / Mpc^3 with omega_b = 0.0223081 (same file).
- **Grid.** M_b = 1e8, 1e9, 1e10, 1e11, 1e12 Msun; both footings, never pooled; mu_K = 0.01, 0.1 (form C), 0.765 and
  1.00 per Mpc. The last two are TK1's A5 KiDS ceilings, 1.00 canonical / 0.765 alt
  (`closure_2026_11_10/TK1_expansion_keyed_dust/RESULT.md:37`, `tk1_a45.py:61`); both values are run on both footings,
  and the table marks which ceiling belongs to which footing. Integration to r_max = 60 / mu_K (at least 30 Mpc).

**Reported per (footing, mu_K, M_b), isolated and cell:**
1. g / g_law at 100 kpc, 300 kpc, 1, 3, 10 and 30 Mpc (g_law the law for a point M_b; cell rows only inside R_cell).
2. The first radius where g / g_law leaves [0.9, 1.1].
3. The first zero of g_r (a shell where the pull reverses), if any.
4. Q_enc(r), its phantom part (r^2 (1 - mu) g_r / G, the flux of P) and its K part, at the six radii.
5. R_comp: the first radius where Q_enc returns to <= 0 (the phantom's charge fully compensated).
6. The first radius where rho_K < 0 (Q < 1, negative K-sector energy density), where rho_P < 0, and where
   rho_Q = rho_P + rho_K < 0.
7. Cell only: the share of the compensating (negative) charge beyond 0.8 R_cell and inside 0.5 R_cell. Label: AT THE
   CELL EDGE if the share beyond 0.8 R_cell is >= 0.75; INNER if the share inside 0.5 R_cell is >= 0.5; SPREAD
   otherwise. The cell-averaged density of the law-clock's charge, (3 / (4 pi R_cell^3)) Int rho_Q dV, computed from
   the profile, must vanish (|value| <= 1e-6 of the mean phantom density inside 100 kpc; both printed), consistent
   with FMC1 A1 (Q-bar = 1 at I0 = 0; RTS1 line 205, [R30]).

## 4. Known answers, before any graded number (any failure: NO VERDICT, with the would-be words printed)

| id | what must hold |
|---|---|
| KA1 | mu_K = 0: g / g_law = 1 to 1e-8 at every reported radius, for every mass and footing; Q_enc(r) grows without bound (Q_enc(30 Mpc) / Q_enc(3 Mpc) > 5). Printed meaning: at mu_K = 0 no finite radius compensates the charge; with I0 = 0 the compensation would have to sit at infinity |
| KA2 | Newtonian regime (a0 -> 1e-8 of its value, mu -> 1): the isolated selection reproduces Phi = -G M_b cos(mu_K r) / r with relative error <= 1e-4 in g_r at the six radii (away from zeros of g: compared as |g - g_exact| / max|g_exact| over the radius decade) and C* within 1e-4 of the exact offset; the Yukawa twin's isolated selection reproduces -G M_b exp(-mu_K r) / r to the same line |
| KA3 | deep regime near the source: for M_b = 1e8 Msun at mu_K = 0.1, d ln g / d ln r = -1 to 2e-2 and g r / sqrt(G M_b a0) = 1 to 2e-2 at r = 30 r_M |
| KA4 | convergence: rtol 1e-9 vs 1e-11 changes no reported g / g_law by more than 1e-5; r_max and the selection window doubled ([60, 120] / mu_K) changes no reported g / g_law at r <= 3 Mpc by more than 1e-3 for form C's mu_K, at M_b 1e10 on both footings |
| KA5 | second route: for 3 cases (1e9 canonical mu_K 0.1; 1e11 alt mu_K 1.00; 1e12 canonical mu_K 0.01) a separate fixed-step RK4 integrator in SI units, written apart from the main solver, gives g_r at the six radii (inside R_cell for cells) at C* to 1e-4 |

## 5. Twins that must bite

| id | plant | bites if |
|---|---|---|
| T1 | s_K = -1 (the opposite sign of the mu_K^2 term) | the Newtonian KA2 run shows no zero of g within 60 / mu_K while the s_K = +1 run shows at least one; and at form C's mu_K for M_b 1e10 canonical the twin's g / g_law at 3 Mpc differs from the main run's by more than 0.05 |
| T2 | a planted I0: Q-bar - 1 = q0 = 1e-6 in the cell's K term, Q - 1 = q0 - Phi, zero flux kept | the cell-averaged law-clock density computed from the profile is nonzero, |mean| >= 0.5 mu_K^2 q0 / K |
| T3 | the cell's background subtraction dropped (M_bg = 0) | the cell root, if any, gives a nonzero cell-averaged density, or no root is found (either is printed; the twin bites if the computed mean differs from the main cell's by more than 1e-3 of the mean phantom density inside 100 kpc) |

## 6. H5 / E17 (read, then stated premise by premise)

Sources: NOGO1 THEOREM.md:34 (H5: "No negative charge", N_dust >= 0, Q >= 1) and :127-129; MBS1 RESULT.md:89 (D2);
CPF1 RESULT.md:37-41 (A2's layer: -7.5 to -19.7 / -8.4 to -21.9 M_b; exterior at most M_b (1 + 1.727); 5-28 % of the
law at 100 kpc). The lane states each premise of that test (where the charge inside comes from, where the layer sits,
what the field is beyond it, whether Q < 1 is allowed, what H9 needs) and says, from its own solutions, which hold in
form C. This sets no word.

## 7. Lensing at 0.5-3 Mpc (information only; not a grade of G11a)

- ESD(R) = Sigma-bar(< R) - Sigma(R), projected from the 3D density rho(r) = (dM/dr) / (4 pi r^2), M(r) = r^2 g_r / G
  (lensing = dynamics, G5 / G11c), for the four KiDS bins at the median log M_b of KRR1 (`krr1.out:3`: 10.111, 10.567,
  10.771, 10.951), single mass (not stacked), physical Mpc.
- Rows: the law (form A's point-mass law, projected to 1 Gpc); form C isolated (projected to r_max); form C cell
  (projected within R_cell, the mean subtracted). Printed: ESD_C / ESD_law at 0.5, 0.75, 1.0, 1.5, 2.0, 3.0 Mpc and
  r_step = 100 r_M per bin (beyond r_step sigma may add mass; not computed).
- Beside them, the record's numbers for the law itself against B21's raw profile: KRR1 `krr1.out` [A|canonical] and
  [A|alt] (UNCORRECTED and CENTRAL G1M and G3M) and RESULT.md:73-79. KSY1 and HFG1 graded form B's harness, not the
  law; they are cited for the host-free reading only. Nothing is re-measured. The translation
  log(data / C) ~ log(data / law) - log(ESD_C / ESD_law) is printed as an indication only.
- KA-L: the projection code gives a point mass's ESD = M / (pi R^2) to 1e-3 and an SIS's ESD = v^2 / (4 G R) to 1e-3.

## 8. The word for W1 (per footing, per mu_K; read from the isolated solutions over the five masses, at C* and at both
ends of the selection band; the cell rows printed beside)

Reported first, whatever the word: any reversal of the pull (g_r <= 0), any negative clock energy density (rho_Q < 0,
and separately rho_K < 0) at r <= 3 Mpc, and any mass for which the law leaves [0.9, 1.1] inside 1 Mpc.

| word | numeric lines |
|---|---|
| **BYPASSED BY CONSTRUCTION** | max over masses of \|g / g_law - 1\| <= 0.01 at every reported radius from 100 kpc to 3 Mpc, no reversal and rho_Q >= 0 at r <= 3 Mpc; at C* and both band ends |
| **BYPASSED WITH A STATED COMPENSATION** | not the above; g / g_law in [0.9, 1.1] at every r from 100 kpc to 3 Mpc (first-exit radius > 3 Mpc) for every mass, no reversal and rho_Q >= 0 at r <= 3 Mpc; at C* and both band ends. Printed with where the compensation sits (R_comp isolated; the cell label of section 3) and its cost (the largest \|g / g_law - 1\| inside 3 Mpc) |
| **NOT BYPASSED: THE COMPENSATION CUTS THE LAW INSIDE 3 Mpc** | at C* and both band ends, some mass leaves [0.9, 1.1] at r <= 3 Mpc, or reverses, or has rho_Q < 0 at r <= 3 Mpc. Printed with the first-exit radius per mass |
| **OPEN** | the static problem does not place the compensation: the isolated selection is NOT PLACED, or the words at C* and the band ends differ (printed OPEN (SELECTION) with each), or every cell is NOT PLACED |

- What would make it read OPEN is therefore stated in advance: no interior minimum of the far-field amplitude, or a
  selection band wide enough to change the word.
- The word is per footing and per mu_K. Form C's own value is mu_K = 0.1 per Mpc; its word is the lane's headline.
  The other three mu_K are reported beside it.
- Lane word: "W1 [footing, mu_K 0.1]: <word>", followed by the other mu_K.

## 9. Review, commits and outputs

- Commit order: this file alone; then `fmc3_derive.py` (+ out), `fmc3.py`, known answers; then graded outputs and
  twins; then RESULT.md. Changes after this commit go in DEPARTURES.md, each committed alone before use.
- An independent Opus review reads the scripts against these criteria if the compute budget allows; its findings are
  departures.
- Outputs: `fmc3_derive.py` -> `fmc3_derive.out`; `fmc3.py` -> `fmc3.out` / `fmc3.json`; `RESULT.md`.
- **What this lane cannot say.** It solves a static, weak-field, spherical, point-mass problem with the Hubble flow
  left out. Beyond a galaxy's turnaround radius the static solution is a statement about the equation, not about the
  universe. It does not solve the coupled sigma / barrier equations, W-C1, or the formation history that would select
  C dynamically.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
