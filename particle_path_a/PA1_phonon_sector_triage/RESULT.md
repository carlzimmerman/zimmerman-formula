PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

**New constants (candidate C): beta, K_sf, a_* (Neon's; a0 = eps5 beta a_*, eps5 = K_sf beta^2 / K), the medium's pressure function k(h) with its scales (a mass m and a stiffness c_k), the frame u (a vector field that is not the condensate's own flow), and the medium's particle mass that sets T_c. Choices on top: beta^2 = eps5, and the reading of rho_b in the coupling. Control R adds no constant.**

# PA1 result: Neon's phonon sector does not give the a0 law, and lensing does not match dynamics. It FAILS at G1, G5 and G6 on both footings; G2, G3 and G4 need choices

Criteria: `CRITERIA.md`, sha256 90c95532...498f5e, frozen 2026-11-30T01:44:20Z, committed alone (8b3e535243). Both
footings, never pooled. kappa = 1/2 and 5.41 FITTED. A pass is not an adoption. Adopts nothing. Inside Path A the
5.41 x baryon component is called the dark medium.

## 1. Words per gate per footing

**Candidate C (primary: Neon's explicit phonon action)**

| gate | canonical | alt | the line, in one phrase |
|---|---|---|---|
| G1 health + law | **FAILS (G1b)** | **FAILS (G1b)** | Best case g = g_N + sqrt(a0 g_N). That is +0.097 dex off the law at its worst (y = 2.25) and +0.092 at the knee, against a 0.01 line. Health (G1a) clears only if u and k are chosen |
| G2 Cassini, MICROSCOPE, screen | **NEEDS A CHOICE** | **NEEDS A CHOICE** | Needs three things: eps5 <= 1.15e-5; either rho_b read as total mass or eps5 <= 1.22e-12; and beta^2 = eps5. Whether the screen carries over to galaxies is NOT EVALUABLE here |
| G3 phase boundary | **NEEDS A CHOICE** | **NEEDS A CHOICE** | "Normal at z = 1100, condensed in galaxies" FAILS on the entropy line. "Condensed and dust-like at z = 1100, normal in hot clusters" is possible if k(h) and T_c are chosen. That reading brings the record's W1 wall back unchanged |
| G4 what fixes a0 | **NEEDS A CHOICE** | **NEEDS A CHOICE** | a0 = eps5 beta a_*. The link to rho_DE holds only if a constant is set to make it hold |
| G5 lensing vs dynamics | **FAILS (G5a)** | **FAILS (G5a)** | Lensing / law <= 0.405 against KiDS 1.270 +- 0.207 / 1.161 +- 0.189, which is 4.18 / 4.00 sigma short |
| G6 SPARC knee (data) | **FAIL** | **FAIL** | rms 0.0556 / 0.0583 is inside the 0.110 line, but median U is 0.39 / 0.34, outside [0.50, 0.80]. On alt the law itself fails this U line (0.44) |

Overall for candidate C: **FAILS at G1, G5 and G6 on both footings.** G2, G3 and G4 NEED A CHOICE.

**Candidate R (control: the medium's phase is the record's clock, matter minimally coupled).** Every word is carried
from the record, not recomputed.

| gate | word (both footings) | source |
|---|---|---|
| G1 | CLEARS ON PAPER (carried) | the law in PAPER70's spherical static reduction (Lean); exact field PASS / PASS (QX8) |
| G2 | CLEARS ON PAPER (carried) | C6P margin >= 4.8e7; minimal coupling, so eta = 0 |
| G3 | NEEDS A CHOICE | the phase boundary would be rule 6 and rule 5's hot branch under new names; no thermal phase is derived |
| G4 | NEEDS A CHOICE | as in the record: a0 = kappa c sqrt(G rho_DE) by definition, kappa = 1/2 FITTED |
| G5 | CLEARS ON PAPER (carried) | lensing = dynamics: phi = psi at O(GM) (EQUATIONS_IN_ORDER 7.1) |

R is v3s under another name. It passes what v3s passes and adds nothing on the joint.

## 2. Derivations (pa1_derive.py, sympy; ALL PASS on the run kept)

Candidate C read in the static frame u = d_t, with D theta = grad theta and y = |grad theta|. The first term written
"K_sf(h_theta)" in the relayed message is read as a pressure function k(h_theta). It is distinct from the constant
K_sf.

- **D1. The P equation.** Varying P gives K_sf P = a_* y/(a_* + y). This is a maximum: d2L/dP2 = -K_sf (a_* + y)^2 / a_*^2.
  Neon's claim is verified.
- **D2-D4. The theta equation.** Eliminating P leaves a static gradient energy E(y) with
  E'(y) = y^2 / (K_sf (a_* + y)) and E''(y) = y (y + 2 a_*) / (K_sf (a_* + y)^2) > 0. The Euler-Lagrange equation of
  -beta theta rho_b gives div[(1/K_sf)(y/(a_* + y)) grad theta] = beta rho_b. Neon's claim is verified.
- **D5. The force law.** With a_ph = beta y, eps5 = K_sf beta^2 / K and a0 = eps5 beta a_*, the force obeys
  a_ph^2 / (a0 + eps5 a_ph) = g_N. Neon's claim is verified. The root is
  a_ph = [eps5 g_N + sqrt(eps5^2 g_N^2 + 4 a0 g_N)]/2.
  - As eps5 -> 0, a_ph = sqrt(a0 g_N) at every g_N.
  - So the stars feel g_N + sqrt(a0 g_N): nu(y) = 1 + y^-1/2.
  - The record's law is nu = 1/2 + sqrt(1/4 + 1/y). The two agree only in the deep limit.
  - eps5 > 0 only raises a_ph, so no value of beta, K_sf or a_* reaches the law.
- **D6. The knee.** At g_N = a0 the candidate gives 2 a0 and the law gives the golden ratio, 1.618 a0: +0.09204 dex.
- **D7. Health.** c_par^2 = E''/k'' and c_perp^2 = E'/(y k'') are both >= 0 for y > 0 when k'' > 0.
  - Both vanish as y -> 0. Where grad theta = 0, which includes the FRW background and every saddle point, the phonon
    has no quadratic gradient energy and is strongly coupled.
  - At large y both tend to 1/(K_sf k''), so the phonon is subluminal only if K_sf k'' >= 1 (c = 1).
  - The frame u must differ from the condensate's flow. If u were proportional to d theta, D theta would vanish.
- **Current.** The coupling breaks theta's shift symmetry: d_m J^m = -beta rho_b. Baryons therefore source or sink the
  medium's U(1) charge, and the medium's conserved number (the 5.41 share) is not conserved near baryons. The rate is
  fixed only once theta's charge is mapped to the medium's mass, which is a choice.
- **D8. Pi in vacuum.** For candidate C, r^2 P = a_* cc / (K_sf y), which grows outward. So Pi = div P > 0 in vacuum
  and the Pi^6 screen has something to act on. For a Legendre dual of |grad theta|^3 alone, P = beta M/(4 pi r^2)
  exactly, so Pi = 0 and the screen is idle. Neon's claim is verified.
- **D9. The screened (hedgehog) residual.** In the quadratic branch, at small P:
  - Pi = K_sf beta M / (4 pi gamma_L r) and P_h = K_sf beta M / (8 pi gamma_L).
  - The residual force on baryons is a_res = eps5 (K_sf/K) G M / L*^2.
  - The v3s limit (K_sf = K, beta = 1) gives back C6P's hedgehog, G M / L*^2.
- **D10. An exact rescaling.** Set theta = (eps5/beta) theta', P = beta P', K_sf = eps5 K / beta^2.
  - Then candidate C's static Lagrangian is **eps5 times v3s's static form in (theta', P'), with scale
    a' = a0 / eps5^2**, and the force on baryons is eps5 grad theta'.
  - The screen maps to gamma' = gamma_L beta^2 / eps5, so L'^2 = L*^2 beta^2 / eps5. Its blend knot moves to
    b' = rho_DE / beta.
  - L' = L* if and only if beta^2 = eps5, that is K_sf = K. This is the relation G2 needs.
  - Candidate C is therefore a second, weakly coupled copy of v3s's polarization sector, acting on baryons only and
    sitting on top of unmodified gravity.
- **D11. Cassini.** Inside the screen, baryons feel (1 + eps5) g_N and photons see the metric only. So
  (1 + gamma_eff)(1 + eps5) = 2, which gives gamma_eff - 1 = -2 eps5/(1 + eps5).
- **D12-D13 and MT3. The entropy line.** n lambda_dB^3 = exp(5/2 - s/k_B), which falls as the specific entropy s rises.
  Under adiabatic non-relativistic expansion (n ~ a^-3, T ~ a^-2), n lambda^3 is exactly constant. The twin with
  T ~ a^-1 gives a^-3/2, so the check has power.
- **D14-D15. The dust-like condensate.** With k = c_k (h - m)^2, w = (h - m)/(h + m), which tends to 0, so the
  condensate is dust-like. Its Jeans wavenumber is k_J^2 = 4 pi G c_k h (h + m), with no density in it. That is the
  record's "one length" (JCL1). So the W1 wall carries over exactly to a dust-like condensate.
- **D16.** M_lens / M_dyn = (g_N + g_sf)/(g_N + g_sf + a_ph) < 1 whenever a_ph > 0.

## 3. Numbers (pa1_numbers.py, SI; ALL PASS)

| quantity | canonical | alt |
|---|---|---|
| G1b max offset at eps5 = 0 or at the Cassini edge (y = 2.25) | +0.0969 dex | +0.0969 dex |
| G1b offset at y = 0.01 / 0.1 / 1 / 10 / 100 | +0.020 / +0.051 / +0.092 / +0.081 / +0.037 | same (it depends on y only) |
| G2a eps5 for \|gamma - 1\| < 2.3e-5 | < 1.150e-5 | < 1.150e-5 |
| G2b reading N, eta at the Cassini edge | 9.42e-9: 9.4e6 x the 1e-15 line (1.35e6 x R541A's 7.0e-15) | same |
| G2b reading N needs | eps5 <= 1.221e-12 (8.55e-12 on R541A's line) | same |
| G2c at beta^2 = eps5 = 1.15e-5, L* = 24 / 50 / 90 pc: planet residual / Mars line | 2.0e-6 / 4.6e-7 / 1.4e-7 | same |
| G2c Cassini Q2 / Hees line (24 pc) | 2.1e-16 | 2.0e-16 |
| MT2, no screen: phonon anomaly / bound at Earth, Mars, Saturn | 8.2e7, 3.4e8, 1.1e7 | 9.0e7, 3.7e8, 1.2e7 |
| G4 beta a_* = a0/eps5 at the Cassini edge; at the MICROSCOPE (N) edge | 8.14e-6; 76.7 m/s^2 | 9.84e-6; 92.6 m/s^2 |
| G4 the copy's scale a' = a0/eps5^2 at the Cassini edge | 0.708 m/s^2 | 0.855 m/s^2 |
| G5a largest lens/law bound (y = 0.1, dynamics <= 10^0.10 law) | 0.405, 4.18 sigma below 1.270 +- 0.207 | 0.405, 4.00 sigma below 1.161 +- 0.189 |
| G5a if dynamics are exactly the law, lens/law at y = 0.01 | 0.049 | 0.049 |
| G5b Euclid (N = 3,192) median y_E [16-84 %] | 4.94 [2.79, 8.06] | 4.09 [2.31, 6.67] |
| G5b Delta_dyn = log10(1 + a_ph/g_law) at the median [range] | 0.141 [0.120, 0.167] | 0.1495 [0.128, 0.175] |
| G5b M_lens/M_dyn at the median | 0.723 | 0.709 |
| G3b Jeans length 2 pi/mu at the record's W1 values | cold by z 3400: <= 31.7 kpc; BBN: <= 0.71 pc; KiDS wells >= 6.3 Mpc; SPARC wells >= 0.89 Mpc | KiDS >= 8.2 Mpc; SPARC >= 1.12 Mpc |

G5b reads CLEARS ON PAPER on the frozen scale on both footings. On alt it is fragile: 0.1495 against the 0.15 hold
line. It does not change G5's word, because G5a fails.

## 4. G6, the SPARC knee (pa1_sparc.py; the record's algebraic grader, QX8's logic copied)

| | canonical | alt |
|---|---|---|
| law (KA6) | 0.054087 @ U 0.52, PASS (P4 reproduced) | 0.053718 @ U 0.44, FAIL on U (P4 reproduced) |
| candidate C, eps5 = 0 | 0.055564 @ U 0.39, **FAIL**; 34 % of galaxies at the U = 0.30 floor | 0.058330 @ U 0.34, **FAIL**; 43 % at the floor |
| candidate C, eps5 = 1.15e-5 | identical | identical |
| MT6 Newton | 0.2528 @ 1.20, FAIL (bites) | same |

The knee shape is absorbed almost entirely by the stellar mass-to-light ratio. The rms rises by only 0.0015 / 0.0046,
but the median U falls by 0.13 / 0.10, below the population-synthesis band. This is with the dark medium contributing
nothing (g_sf = 0). Any medium mass inside the discs pushes U lower still.

## 5. Known answers and twins

- **Known answers, all PASS:**
  - KA1: at eps5 = 1 with no separate Newton term, a_ph is the law exactly (sympy; to 1e-12 numerically). v3s's
    slaving K P = a0 g/(a0 + g) holds.
  - KA2: beta = 0 gives Newton only.
  - KA3: D9's residual reduces to C6P's G M/L*^2.
  - KA4: (1/2) c sqrt(G rho_DE) returns each a0 to 1e-12, with rho_DE = 5.842e-27 / 8.533e-27 kg/m^3.
  - KA5: C6P's I2 at E0 is reproduced to 1e-12 (-2.488046246911 / -2.234646159387), and so is its alt Q2 at 24 pc
    (9.296847e-35).
  - KA6: P4's SPARC rms and U are reproduced exactly.
- **Twins, all BITE:**
  - MT1a: dropping the Newton-like term makes E'' = -a_*^2/(K_sf (a_* + y)^2) < 0, which is gradient unstable.
  - MT1b: eps5 = 1 with Newton added gives a knee of +0.209 dex and a maximum of +0.299.
  - MT2: with no screen, the anomaly is 1e7 to 4e8 x every planet bound.
  - MT3: T ~ a^-1 breaks the adiabatic invariant.
  - MT4: kappa = 1 misses by exactly 2.
  - MT5: if photons also saw a_ph, lens/dyn would be 1 and G5a's word would flip. So the fail hangs on that coupling
    alone.
  - MT6: Newton fails SPARC.
- **Lean.** PA1.lean has 22 theorems: exit 0, no error, no sorry (compile.txt). PA1_MUTATE.lean has 22 false
  variants: exit 1, with an error inside each of the 22 theorems (compile_MUTATE.txt). The certificate covers the
  algebra only, not the physics.

## 6. Said plainly

Neon's sector is well formed as algebra, and four of its claims check out:
- the P and theta equations;
- the force law;
- Pi > 0 in vacuum, so the Pi^6 screen bites;
- no h_theta-P mixing in the statics. This holds by construction in the static frame, because k depends on h_theta
  only and P couples to D theta only. It is not derived beyond that.

Underneath, it is a second copy of the record's polarization sector, coupled only to baryons and laid on top of
ordinary gravity. Three things follow, and none of them depends on the values of beta, K_sf or a_*.

- **The interpolation is not the law.** The phonon force tends to sqrt(a0 g_N) at every g_N instead of saturating at
  a0. That leaves the curve 0.02 to 0.10 dex above the law across SPARC's range. On SPARC, the stellar
  mass-to-light ratio then has to drop to 0.39 / 0.34 to absorb it.
- **Light does not feel the phonon.** In the deep regime the phonon is almost the whole of the law's extra pull. So
  wherever the dynamics follow the law, lensing sees a small fraction of it. Weak lensing around isolated late types
  reads at the law's level (1.27 / 1.16 x). The candidate cannot reach more than 0.40 x without putting dynamics more
  than 0.1 dex above the law. In the record's own design, lensing equals dynamics because the halo is a source of
  gravity. Moving the force into a matter coupling gives that up.
- **"Normal at recombination, superfluid in galaxies" runs entropy backwards.** For an ideal medium, the degeneracy
  that decides the phase is fixed by its specific entropy. It is constant through the expansion, and shocks and
  virialisation only raise the entropy. A medium that is normal at z = 1100 never condenses in a galaxy unless
  something cools it.
  - The order that can work is the reverse: condensed and dust-like early, normal in shocked clusters.
  - In that order the condensate's Jeans length has no density in it. This is the record's own W1 wall, a factor
    8.9e6 / 1.2e7, unchanged.

The Solar System is not the problem. Cassini, the planets and MICROSCOPE can all be met with choices: eps5 at or below
1e-5 (1e-12 if the coupling is to baryon number), and beta^2 = eps5 so the screen length is the record's L*. The
problem is galaxies and lensing.

The tie a0 = (1/2) c sqrt(G rho_DE) survives only as a definition. In candidate C, a0 is a product of three new
constants.

Candidate R, the record's clock read as the medium's phase, passes G1, G2 and G5 because it is v3s. Calling the
phases "normal" and "condensed" renames rule 6 and does not derive it.

## 7. Limits

- Statics only, spherical, with u the static frame. The time-dependent two-fluid system, the finite-temperature
  phonon and non-spherical screens are not built.
- G1b and G6 take g_sf = 0, the least harmful case. G5 takes eps5 = 0, also the least harmful case.
- G5a compares two samples (KiDS lensing at 100-300 kpc and SPARC rotation curves) at matched y. It is not a
  same-object lens-and-dynamics measurement, and the 0.10 dex allowance is a frozen choice.
- G5b's y_E uses the catalogue's Salpeter stellar surface density inside R_E with sources at infinity, as EUC1 does.
  It is reported against a scale, not as a verdict of row 39.
- G2c's carry of the record's screen to the copy at a' = a0/eps5^2 is shown for the Solar System (hedgehog and Q2) but
  not for galaxies. Whether SPARC stays unscreened in the copy is NOT EVALUABLE here.
- G3 uses an ideal Bose gas; interactions shift T_c by O(1) factors and do not change the monotone link between
  entropy and degeneracy.
- The MICROSCOPE reading N uses Delta b(Ti, Pt) = 8.19e-4 for the pure elements, not the alloys.
- Compute: seconds for each script; the SPARC grade takes under 0.2 s at about 50 MB peak RSS.

## 8. The next lane's gates (not graded here)

| gate | the record's line and numbers | file |
|---|---|---|
| X-COP | HO1: \|mean\| <= 0.05, rms <= 0.10 dex. QX28: normal phase +0.120 / 0.139; always condensed -0.21 / -0.26 | `closure_2026_11_06/QX28_superfluid_two_phase/README.md`, `FROZEN_CRITERIA.md` |
| groups | QX5's band [f_st 1, f_st 0] meets 0 within 0.05. QX28 normal [+0.129, +0.430], condensed [-0.19, +0.01] | same; `closure_2026_11_06/QX5_cluster_terms/` |
| ellipticals | QX18: \|D\| <= 0.15. QX28 condensed -0.161 / -0.172, normal +0.203 / +0.181. Candidate C adds about +0.08 dex at y 1-10 | QX28 README; QX18 |
| G6a cold early | comoving Jeans length <= 0.42/h Mpc at z = 10, 100 and 1089. With dust-like k this is W1: mu >= 198 /Mpc (cold by z 3400) and >= 8.89e6 /Mpc (BBN), against <= 1.00 / 0.77 (KiDS) and <= 7.08 / 5.62 (SPARC) | QX28 FROZEN_CRITERIA; `closure_2026_11_20/SLR1_second_law_requirements/REQUIREMENTS.md` |
| G6b growth | Delta chi^2 <= 4 on PR4 lensing (QX3 iter2 solver), read with the Limber-kernel erratum | QX28; `closure_2026_11_07/GL1_limber_kernel_reread/` |
| web phonon force | SLR1 H5: the law's phantom off on the linear web, F_web <= 0.0048 / 0.0044. Candidate C's phonon acts wherever the medium is condensed | SLR1 REQUIREMENTS.md H5 |
| CMB | SLR1 H1: a cold, pressureless, photon-decoupled share of 5.41 (P-ACT cut 5.214 +- 0.058, CSA1). The phonon force on baryons at z = 1100 must be off | SLR1 H1 |
| Bullet | SLR1 H11: collisionless, with lensing peaks on the galaxies. QX28 G9 NOT EVALUABLE: needs a merger run with the phase change and the self-interaction | QX28 README |
| the copy's galaxies | solve candidate C's galaxy statics at a' = a0/eps5^2 with L' = L*: does SPARC stay unscreened? | this lane, D10 |
| charge budget | the rate d_m J^m = -beta rho_b, once theta's charge is mapped to the medium's mass | this lane, section 2 |
| KiDS outer | KRR1: form B short by 0.16-0.18 dex at 0.5-1 Mpc. Candidate C's lensing sees only g_N + g_sf there | `closure_2026_11_24/KRR1_kids_large_radius_reread/RESULT.md` |

## 9. Files

All in `particle_path_a/PA1_phonon_sector_triage/`:
- the criteria: CRITERIA.md, CRITERIA_SHA256.txt;
- the scripts and their outputs: pa1_derive.py / .out / .json, pa1_numbers.py / .out / .json, pa1_sparc.py / .out /
  .json, run_sparc_time.txt;
- the Lean certificate and its twin: PA1.lean, PA1_MUTATE.lean, compile.txt, compile_MUTATE.txt;
- run_commands.txt, AMENDMENTS.md and this file.

The JSON files carry the banner as their first key, because a JSON file cannot begin with a text line.

kappa = 1/2 and 5.41 FITTED. Not theory closed. A Path A result, not the framework's. Adopts nothing.
