# MBF4 RESULT: hosted, accelerated bodies in form B, analytically (H-C3, effect (ii), effect (i), named systems)

Lane MBF4_hosted_analytic of `../FROZEN_CRITERIA_HOSTED_ADDENDUM.md` (H7). `CANDIDATES.md` was committed alone first
(beace98307); scripts, outputs and the Lean pair next (be88126340). MBF5 and MBF6 were not read before this file.

**Words (H5 lines; mu_K = 0 and 0.1 per Mpc; each footing on its own, never pooled):**

| reading | footing | form B as adopted (L* screen) | screen moved below 200 AU (HSX's open door) |
|---|---|---|---|
| single-stream (SS) | canonical | **HOSTED-LAW-STRIPPED** | **HOSTED-LAW-STRIPPED** |
| single-stream (SS) | alt | **HOSTED-LAW-STRIPPED** | **HOSTED-LAW-STRIPPED** |
| multi-stream (MS) | canonical | **HOSTED-LAW-WEAKENED** at the record's edge r_t (Pyxis 0.55 from S-EFE; Pyxis 0.66 and Pal 4 0.52 from S-ISO); STRIPPED at the law-field edge | **HOSTED-LAW-WEAKENED** (every start and edge) |
| multi-stream (MS) | alt | **HOSTED-LAW-STRIPPED** from S-EFE (either edge) and S-ISO at the law-field edge; WEAKENED from S-ISO at r_t (Pyxis 0.56) | **HOSTED-LAW-WEAKENED** (every start and edge) |

- No reading gives KEPT on a footing, so the lane word is **not SPLIT-BY-READING**. The SS word is the one the record
  led one to expect (H1, KSD1). The MS word is not U1's simple "kept inside r_t": the clusters' held edge closes at
  pericentre.
- **mu_K = 1e9 per Mpc (P9, form B's adopted value): NOT EVALUABLE**, as in the main lane: there is no static law at P9 to
  host (lead `RESULT.md` lines 23-26).
- The optional Fornax is KEPT or WEAKENED in every MS cell. With it counted, every MS cell reads WEAKENED.
- Per-system words are in section 4d and in `mbf4_estimates.out` (word tally, lines 400-420).
- **H-C2: REPRODUCES-STATIC** (exact; section 2).
- **H5a wide binaries.** Screen as adopted, every reading: gamma = 1 + 2.0e-5. That is TENSION (z 2.89) on canonical and
  EXCLUDED (z 3.23) on alt, the record's state. Screen below 200 AU:
  - MS from S-EFE: gamma_pred 1.156-1.177 (canonical) and 1.185-1.220 (alt), both **CONSISTENT**;
  - MS from S-ISO: 1.29-1.53 and 1.35-1.64 (band-scaled and raw), **EXCLUDED**;
  - SS: Newton, so TENSION (canonical) and EXCLUDED (alt).
- **H5b Solar System.** MS: **STABILISER-STILL-NEEDED** on both footings. SS: **NEWTON-WITHOUT-STABILISER** on both
  footings (at mu_K = 0 and 0.1 per Mpc).
- **H5c clusters: DOES-NOT-ORDER** in every reading, footing, start, edge and screen. Pal 4 always keeps at least as much
  as Pal 3. **POST HOC.**
- **H5d dwarfs: WORSE** in every reading.
  - MS: +0.275 to +0.301 dex on canonical, +0.292 to +0.331 on alt;
  - SS: +0.490 on canonical, +0.507 on alt.
- **H5e L\*:** **NEEDED** under MS (count 3, unchanged); **REDUNDANT** under SS (count 2: kappa and 5.41).
- **H5f: no survivor.** So there is no seventeen-row table and no sealed DR5 number.

Information only. This lane moves no gate word and adopts nothing.
- README, STANDING, the flagship and the website are untouched.
- kappa = 1/2, 5.41 and L* are FITTED.
- Footings (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) are never pooled.
- The clock's charge is cold dark energy, a gravitating field component, never a particle.
- Nothing here says the data favour the framework.

Card state, for reference only:
- the addendum (line 15) has 9 PASS / 4 FAILS / 4 NOT DECIDED on each footing;
- Carl's later decision (`../../MGR1_milky_way_gate_rescore/CARLS_DECISION_2026-12-22_G12_ALT_FAILS.md` lines 7-8) has
  9 / 4 / 4 on canonical and 9 / 5 / 3 on alt.

This lane changes neither.

## 1. H-C3: the free-fall map (sympy `mbf4_equations.out`, 22 of 22; Lean `MBF4.lean`)

The map is x' = x - g t^2/2 and v = v' + g t. The host's uniform part comes off phi: phi = phi' - g.x. The clock takes the
matching shift sigma = S(x', t) - t g.x + h(t).

1. **Xi is a scalar of the map.**
   - Xi_lab(x, t) = Xi'(x', t) exactly when h'(t) = |g|^2 t^2/2 (`HC3_xi_scalar`; Lean `xi_scalar`, `xi_scalar_iff`:
     the Bernoulli constant is forced).
   - Otherwise the two differ by a spatial constant. At mu_K = 0 that is a gauge. At mu_K > 0 it is a uniform Bernoulli
     charge (`HC3_xi_offset`, as MBF1's C4).
2. **The whole weak-field system is form-invariant.** Each of continuity, Poisson (lap(g.x) = 0), both Euler equations
   and the hold equation takes the same value in both frames (the eight `HC3_*` checks). The hold equation reads only Xi
   and grad Xi, which the map leaves unchanged (Lean `grad_invariant`).
3. **A uniform host field cannot be removed from |grad Xi|.**
   - The map removes g from phi, not from Xi.
   - The host's held clock has Xi_host = phi_host + C (U1 T3, `rebuild_2026_10_22/U1_v3_dust_content/README.md` lines
     97-123). In the falling frame it reads Xi'_host = C - g.x' - |g|^2 t^2/2, so grad' Xi' = -g (`HC3_host_xi`; Lean
     `host_xi_grad`, `efe_not_removable`).
   - So the external field in the hold equation survives free fall.
   - In the falling frame the host's charge streams at -g t and feels -g. It stays at rest in the host
     (`HC3_host_streams`, `HC3_host_force`).
4. **What a co-falling held charge needs, and where the force comes from.**
   - A charge co-accelerates with the unit at a only if Xi - phi = a.x + C on it (`CF1_force`).
   - Inside such a held region D, hold plus Poisson give div[mu(|grad Xi|/a0) grad Xi] = 4 pi G rho_b. That is AQUAL
     with the baryons as the only source (`CF2_aqual_inside`; Lean `aqual_inside`). The baryons move with the unit only
     if grad Xi has no uniform part at them, so **inside D the law is the isolated law**.
   - The force that turns the charge's Xi - phi into a.x comes only from the baryons' own pull. The host acts on the
     baryons only (host Newton and hold cancel on held charge, T3).
   - Momentum then gives **a = g M_b/(M_b + M_D)**, and a = g only if M_D = 0 (`CF3_fall_rate`; Lean `fall_rate`,
     `cofall_at_g`). This is U1 T3's "cannot keep its EFE phantom" as an identity.

## 2. H-C2 and H-C2b (effect (ii) alone)

- **H-C2, held at rest: REPRODUCES-STATIC, exactly** (`HC2_held_state`).
  - Take Xi = phi + C and v_tau = 0 everywhere. Every charge element is force-free (-grad phi + grad Xi = 0).
  - The hold equation 4 pi G rho_tau = div[(1 - mu) grad phi] - mu_K^2 (phi + C) then fixes rho_tau, and Poisson closes
    the system with grad phi -> -g far away.
  - So the static EFE solution the hosted rows were graded with is an exact held state, **for a body held by a
    non-gravitational force F = M_b g**. That gives f_EFE = 1 identically, and there is no solver difference to report.
  - With F = 0 the baryons accelerate and the state is not static.
- **H-C2b, falling freely.** The unit falls at a = g M_b/(M_b + M_D). It holds charge only inside the edge where its own
  pull can supply a. Two edges are printed:
  - **r_t = sqrt(G M_b/g_ext)**, the record's edge: Newtonian point mass, U1 T3;
  - **r_t,law**, where the body's own isolated law field equals g_ext (the two edges are compared in `DEPARTURES.md` D1).
  - At r_t,law, law S gives (M_b + M_D)/M_b = 1/mu(x_e). So the momentum fall rate equals mu(x_e) g. That is the fall
    rate of a hold-screened sphere in a medium of permittivity 1 - mu_e, with surface charge
    -3 (1 - mu_e) g cos(theta)/(4 pi G) (`CF4`, `CF5`; Lean `dielectric_consistency`).
  - The lag of the held charge, |p|/M_D, equals R exactly there (`CF6`; Lean `lag_equals_R`), so the edge is marginal.
  - Charge beyond the edge stays at rest in the host clock. Beyond the radius where the isolated profile holds the
    dragged charge Q, the extra pull is G Q/r^2 (approximation A3).
  - The shares that survive are those of section 4. The state is reached in the local stripping time
    sqrt(2 R_D/g_ext): about 0.1 Myr for the binaries, 0.4-16 Myr for clusters and Draco, 60 Myr for Fornax. In the
    orbit it is set at the first pericentre (P_r 1.1-6.7 Gyr), within 10 Gyr in every case.
- **The effect on orbits (U1).**
  - A unit falls at a/g = M_b/(M_b + M_D): 0.92-0.97 for the clusters with the screen as adopted and the r_t edge, and
    0.55-0.70 with the screen moved. Pal 14 and Segue 1 hold nothing, so they fall at 1.
  - Its circular speed at fixed R is sqrt(a/g) times a bare test body's.
  - For a solar-mass star or wide binary with the screen moved, a/g = 0.79 / 0.82 on canonical (graded / measured field)
    and 0.76 / 0.80 on alt (`mbf4_estimates.out`, wide-binary block). That is a fall rate that depends on what the body
    has gathered: stars would orbit about 10 per cent slower than gas clouds of another held fraction, which would touch
    G12. This is information, not graded.
  - With the screen as adopted it is 1 - 2.5e-6: negligible.

## 3. Effect (i), single-stream: capture, swept charge, pile-up

- **Capture.** Lambda_N(r) = 2 G M_b/(r w^2) = R_A/r: own clock only inside R_A = 2 G M_b/w^2 (`SS1_capture`; Lean
  `capture_iff`; KSD1 `closure_2026_12_09/KSD1_satellite_dwarf_clock/RESULT.md` lines 36-75).
  - Reproduced: wide binary 2.5e-5 / 2.5e-6 at 2 / 20 kAU; Pal 4 0.103 / 5.7e-4 (KSD1 lines 71-72; check R2).
  - R_A at pericentre: 0.0006-0.0027 pc for the clusters, 0.09 pc for Draco, 6.8 pc for Fornax. Lambda_N(r_h) at
    pericentre is 1e-6 to 4e-3 (table 4c).
  - The wide binary has R_A 0.05 AU at 229.8 km/s and 2.96 AU at the 30 km/s sensitivity speed. Both are far inside the
    graded separations.
- **Host charge.** rho_G(R) = (4 pi G R^2)^-1 d[R^2 (g_law - g_N)]/dR, for the record's Milky Way baryon model: PAL1's
  Hernquist, 6.0e10 Msun (E_mid), a_H 3 kpc, the law with the actual-field e_N
  (`closure_2026_12_07/PAL1_outer_halo_globulars/pal1.py` lines 30-34, 69-75; PAL1 `RESULT.md` line 103).
  - At 8.2 kpc it is 3.83e-22 / 4.30e-22 kg/m^3. MBF1 quotes 5.2e-22 / 5.8e-22 from its own model (MBF1 `RESULT.md`
    line 218).
  - At the systems it is 1.6e-24 to 4.7e-23 kg/m^3.
- **Swept charge.** The ratio of host charge through pi r_h^2 over 10 Gyr to the own charge inside r_h (orbit-averaged
  rho_G w): 3.5 (Fornax) to 10-60 (Pal 3, Pal 4, Crater, Pyxis, Draco), 1.3e3-1.7e3 (Pal 14) and 0.8e4-1.0e4 (Segue 1).
  The density ratio rho_G/rho_own(r_h) is 1e-4 to 0.4.
- **Pile-up.** A piled-up charge dM at scale r shifts Xi - phi by G dM mu_e/((1 - mu_e) r) (`SS3_pileup`).
  - chi_h/w^2 is 1e-9 to 2e-6 for one crossing and at most 7e-3 for 10 Gyr of sweeping (Pal 14).
  - **So chi_h is not ~ w^2 at the front.** The front runs at w/2, the lower end of the lead's (chi_h + w^2/2)/w bracket
    (`SS2_front`), and crosses r_h in 0.05-0.6 Myr for the clusters.
- **Result: f_EFE at r_h is 1e-27 to 2e-6 in every SS cell.** STRIPPED for every system on both footings, as KSD1 found.
- **The multi-stream reading of effect (i).** A uniform host stream through a body at constant velocity is exact (MBF1
  C4, force-free streams). Its correction is set by rho_G/rho_own, printed per cell. It does not move any MS share above.

## 4. Named systems (both footings; `F_TABLE_HOSTED.tsv`, `mbf4_estimates.out`)

Inputs are as in H3 (addendum lines 121-133):
- M_b, r_h, R_GC, pericentre and apocentre, w_rel;
- the record's actual-field x_e (check R1: Pal 4 0.0922 / 0.0836 and Pal 14 0.1410 / 0.1275, against PAL1 `RESULT.md`
  line 75);
- law-orbit pericentres where the record has them: Pal 4 65 / 61 kpc, Pal 14 0.64 kpc (PAL1 lines 49, 73).

Orbits are integrated in the law potential of the same Milky Way model. Pyxis on both footings, and Crater on alt, use
the record's peri / apo directly.

The shares are taken at the end of 10 Gyr, after stripping at pericentre with the Jacobi radius as a cap (A4, A5). The
columns are f_EFE / f_iso.

### 4a. Form B as adopted (L* screen; screened shares from D10's kernel, see `DEPARTURES.md` D3)

| system | footing | r (pc) | static extra/N | MS S-EFE r_t | MS S-EFE r_t,law | MS S-ISO r_t | MS S-ISO r_t,law | r_s (pc), r_t / r_t,law | t_f (Myr) | SS f_EFE |
|---|---|---|---|---|---|---|---|---|---|---|
| Pal 3 | canonical | 20.2 | 0.49 | 0.16 / 0.13 | 0 / 0 | 0.17 / 0.14 | 0 / 0 | 14.1 / 4.0 | 5.8 | 2e-19 |
| Pal 3 | alt | 20.2 | 0.46 | 0.13 / 0.11 | 0 / 0 | 0.14 / 0.12 | 0 / 0 | 13.2 / 4.0 | 5.5 | 1e-19 |
| Pal 4 | canonical | 15.9 | 0.34 | 0.48 / 0.43 | 0 / 0 | 0.52 / 0.46 | 0 / 0 | 15.7 / 3.2 | 7.4 | 9e-19 |
| Pal 4 | alt | 15.9 | 0.32 | 0.37 / 0.33 | 0 / 0 | 0.40 / 0.36 | 0 / 0 | 14.7 / 3.2 | 6.6 | 5e-19 |
| Pal 14 | canonical | 27.6 | 0.69 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 5.5 / 5.5 | 0.4 | 4e-23 |
| Pal 14 | alt | 27.6 | 0.67 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 5.5 / 5.5 | 0.4 | 3e-23 |
| Crater | canonical | 19.6 | 0.50 | 0.25 / 0.21 | 0 / 0 | 0.27 / 0.23 | 0 / 0 | 15.7 / 3.9 | 8.4 | 1e-19 |
| Crater | alt | 19.6 | 0.47 | 0.21 / 0.18 | 0 / 0 | 0.23 / 0.20 | 0 / 0 | 14.7 / 3.9 | 7.9 | 1e-20 |
| Pyxis | canonical | 17.1 | 0.33 | 0.55 / 0.44 | 0 / 0 | 0.66 / 0.52 | 0 / 0 | 18.1 / 3.4 | 6.0 | 2e-19 |
| Pyxis | alt | 17.1 | 0.31 | 0.48 / 0.39 | 0 / 0 | 0.56 / 0.45 | 0 / 0 | 16.9 / 3.4 | 5.6 | 1e-19 |
| Draco | canonical | 257 | 1.98 | 0.06 / 0.01 | 0 / 0 | 0.17 / 0.03 | 0 / 0 | 89.6 / 51.4 | 15.9 | 2e-15 |
| Draco | alt | 257 | 2.10 | 0.05 / 0.01 | 0 / 0 | 0.13 / 0.02 | 0 / 0 | 86.5 / 51.4 | 14.9 | 1e-15 |
| Segue 1 | canonical | 23.9 | 0.46 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 4.8 / 4.8 | 1.4 | 2e-27 |
| Segue 1 | alt | 23.9 | 0.44 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 4.8 / 4.8 | 1.3 | 1e-27 |
| Fornax (opt.) | canonical | 927 | 2.76 | 0.69 / 0.38 | 1.68 / 0.93 | 1.12 / 0.62 | 1.80 / 1.00 | 1342 / inf | 62.8 | 5e-8 |
| Fornax (opt.) | alt | 927 | 2.92 | 0.64 / 0.34 | 1.67 / 0.89 | 1.08 / 0.58 | 1.88 / 1.00 | 1252 / inf | 58.7 | 3e-8 |

Notes on 4a:
- At 2 r_h, Pal 3, Pal 4 and Pal 14 keep less: at most 0.12. The full table is in `mbf4_estimates.out`.
- With the screen as adopted, no cluster or Draco has a region where its own screened field beats the host field at
  pericentre. So r_t,law = 0 and nothing is held there. The record's point-mass r_t still gives 11-14 pc.
- The solar-mass star and the wide binary have static extra/N under 10 per cent at every graded separation (2.0e-5 at
  20 kAU, check R4 against RHOC2 `G2/RESULT.md` line 20). So the lines do not apply to them. Their MS f_EFE is 1.00 out
  to 5 kAU and 0.50 / 0.13 / 0.06 at 10 / 20 / 30 kAU, because the hedgehog charge beyond r_t is left behind.

### 4b. Screen moved below 200 AU (bare law at the graded radii)

| system | footing | static extra/N | MS S-EFE r_t | MS S-EFE r_t,law | MS S-ISO r_t | MS S-ISO r_t,law | r_s (pc), r_t / r_t,law | SS f_EFE |
|---|---|---|---|---|---|---|---|---|
| Pal 3 | canonical | 2.20 | 0.40 / 0.18 | 0.77 / 0.34 | 0.78 / 0.35 | 1.59 / 0.70 | 17.4 / 36.0 | 7e-12 |
| Pal 3 | alt | 2.34 | 0.37 / 0.16 | 0.77 / 0.33 | 0.75 / 0.32 | 1.66 / 0.71 | 16.2 / 36.0 | 6e-12 |
| Pal 4 | canonical | 2.27 | 0.72 / 0.39 | 1.62 / 0.87 | 1.22 / 0.65 | 1.86 / 1.00 | 24.7 / inf | 2e-11 |
| Pal 4 | alt | 2.41 | 0.64 / 0.33 | 1.56 / 0.80 | 1.11 / 0.57 | 1.95 / 1.00 | 20.7 / inf | 1e-11 |
| Pal 14 | canonical | 1.77 | 0 / 0 | 0 / 0 | 0.01 / 0 | 0 / 0 | 5.5 / 5.5 | 4e-14 |
| Pal 14 | alt | 1.88 | 0 / 0 | 0 / 0 | 0.01 / 0 | 0 / 0 | 5.5 / 5.5 | 4e-14 |
| Crater | canonical | 2.79 | 0.52 / 0.24 | 1.52 / 0.70 | 0.98 / 0.45 | 2.16 / 1.00 | 20.8 / inf | 7e-12 |
| Crater | alt | 2.96 | 0.48 / 0.21 | 1.52 / 0.67 | 0.94 / 0.42 | 2.26 / 1.00 | 19.4 / inf | 2e-12 |
| Pyxis | canonical | 1.22 | 0.76 / 0.31 | 1.42 / 0.57 | 1.72 / 0.69 | 2.48 / 1.00 | 29.4 / inf | 8e-12 |
| Pyxis | alt | 1.31 | 0.71 / 0.28 | 1.42 / 0.55 | 1.66 / 0.64 | 2.58 / 1.00 | 26.5 / inf | 6e-12 |
| Draco | canonical | 1.98 | 0.08 / 0.01 | 0 / 0 | 0.44 / 0.07 | 0 / 0 | 92.8 / 51.4 | 2e-10 |
| Draco | alt | 2.10 | 0.07 / 0.01 | 0 / 0 | 0.41 / 0.07 | 0 / 0 | 89.6 / 51.4 | 2e-10 |
| Segue 1 | canonical | 0.98 | 0 / 0 | 0 / 0 | 0.06 / 0 | 0 / 0 | 4.8 / 4.8 | 8e-17 |
| Segue 1 | alt | 1.05 | 0 / 0 | 0 / 0 | 0.06 / 0 | 0 / 0 | 4.8 / 4.8 | 8e-17 |
| solar-mass star, 10-30 kAU | canonical | 0.22-0.28 | 0.967-0.970 | 0.987-0.991 | 1.79-1.88 (S-ISO r_t,law) | | | 0 |
| solar-mass star, 10-30 kAU | alt | 0.26-0.33 | 0.965-0.969 | 0.987-0.992 | 1.85-1.94 (S-ISO r_t,law) | | | 0 |
| wide binary, 10-30 kAU | canonical | 0.22-0.28 | 0.967-0.973 | 0.987-0.995 | gamma 1.31-1.38 (r_t) / 1.40-1.53 (r_t,law) | | | 0 |
| wide binary, 10-30 kAU | alt | 0.26-0.33 | 0.966-0.972 | 0.988-0.996 | gamma 1.36-1.44 (r_t) / 1.49-1.64 (r_t,law) | | | 0 |

Notes on 4b:
- Times are as in 4a.
- Fornax is as in 4a: it is unscreened at r_h either way.
- The held edges are as follows:
  - star: r_t 5.78 / 5.06 kAU (graded / measured field); r_t,law 7.14 / 5.99 kAU on canonical, 7.39 / 6.17 kAU on alt;
  - wide binary: r_t 7.07 / 6.19 kAU (check R3: the Sun's r_t 5776 AU, MBF1 `RESULT.md` line 233); r_t,law 8.74 / 7.34
    kAU on canonical, 9.05 / 7.55 kAU on alt.
- The charge held from S-EFE is Q/M_b = 0.27 / 0.22 (canonical) and 0.32 / 0.26 (alt). From S-ISO at r_t,law it is
  0.53 / 0.40 and 0.64 / 0.49.

### 4c. Orbits and single-stream numbers (canonical; alt within 10 per cent unless printed)

| system | peri / apo (kpc) | P_r (Gyr) | r_J(peri) (pc) | x_e now / peri | rho_G now (kg/m^3) | R_A peri (pc) | Lambda_N(r_h) peri | swept/own, 10 Gyr | chi_h/w^2 crossing / 10 Gyr |
|---|---|---|---|---|---|---|---|---|---|
| Pal 3 | 44.6 / 127.1 | 2.29 | 140 | 0.098 / 0.219 | 3.5e-24 | 0.0024 | 5.9e-5 | 46 | 3e-9 / 2e-4 |
| Pal 4 | 65.0 / 123.4 | 2.48 | 170 | 0.092 / 0.149 | 3.1e-24 | 0.0027 | 8.4e-5 | 33 | 1e-9 / 1e-4 |
| Pal 14 | 0.64 / 119.7 | 1.76 | 12 | 0.141 / 7.63 | 7.2e-24 | 0.0006 | 1.1e-5 | 1272 | 1e-8 / 6e-3 |
| Crater | 82.7 / 147.5 (alt 244.7) | 3.03 (alt 4.19) | 185 | 0.065 / 0.117 | 1.6e-24 | 0.0022 | 5.7e-5 | 29 | 1e-9 / 8e-5 |
| Pyxis | 38.7 / 432.4 | 6.69 | 153 | 0.255 / 0.254 | 2.2e-23 | 0.0021 | 6.0e-5 | 11 | 8e-9 / 4e-5 |
| Draco | 53.4 / 124.6 | 2.36 | 506 | 0.118 / 0.182 | 5.1e-24 | 0.089 | 1.7e-4 | 48 | 5e-7 / 2e-3 |
| Segue 1 | 22.0 / 75.6 | 1.31 | 27 | 0.358 / 0.456 | 4.2e-23 | 0.0001 | 1.3e-6 | 7805 | 5e-8 / 1e-3 |
| Fornax | 81.8 / 156.4 | 3.14 | 2711 | 0.066 / 0.118 | 1.6e-24 | 6.8 | 3.7e-3 | 3.5 | 2e-6 / 3e-3 |

Notes on 4c:
- Pal 14's law-orbit pericentre puts its Jacobi radius (12 pc) inside r_h. Everything there is tidal, PAL1's
  NOT EVALUABLE (TIDES) (PAL1 `RESULT.md` lines 46-52), and its zeros are tidal zeros.
- Segue 1's x_e reproduces H3's 0.358 / 0.321.

### 4d. Per-system and lane words (K KEPT, W WEAKENED, S STRIPPED, - lines do not apply; canonical / alt)

From `mbf4_estimates.out` lines 400-420. "adopted" is form B's L* screen; "moved" is the screen moved below 200 AU.

| system | adopted: MS S-EFE r_t | adopted: MS S-EFE r_t,law | adopted: MS S-ISO r_t | adopted: MS S-ISO r_t,law | adopted: SS | moved: MS S-EFE r_t | moved: MS S-EFE r_t,law | moved: MS S-ISO r_t | moved: MS S-ISO r_t,law | moved: SS |
|---|---|---|---|---|---|---|---|---|---|---|
| Pal 3 | S / S | S / S | S / S | S / S | S / S | S / S | W / W | W / W | K / K | S / S |
| Pal 4 | S / S | S / S | W / S | S / S | S / S | W / W | K / K | W / W | K / K | S / S |
| Pal 14 | S / S | S / S | S / S | S / S | S / S | S / S | S / S | S / S | S / S | S / S |
| Crater | S / S | S / S | S / S | S / S | S / S | W / S | K / K | K / K | K / K | S / S |
| Pyxis | W / S | S / S | W / W | S / S | S / S | W / W | K / K | K / K | K / K | S / S |
| Draco | S / S | S / S | S / S | S / S | S / S | S / S | S / S | S / S | S / S | S / S |
| Segue 1 | S / S | S / S | S / S | S / S | S / S | S / S | S / S | S / S | S / S | S / S |
| Fornax | W / W | K / K | K / K | K / K | S / S | W / W | K / K | K / K | K / K | S / S |
| wide binary | - / - | - / - | - / - | - / - | - / - | K / K | K / K | K / K | K / K | S / S |
| solar-mass star | - / - | - / - | - / - | - / - | - / - | K / K | K / K | K / K | K / K | S / S |
| **lane (required systems)** | W / S | S / S | W / W | S / S | S / S | W / W | W / W | W / W | W / W | S / S |
| lane, with Fornax | W / W | W / W | W / W | W / W | S / S | W / W | W / W | W / W | W / W | S / S |

## 5. Grading H5a-H5f

**H5a, wide binaries (G2).** The comparison is with DR4 gamma_hat 1.1375 +- 0.0475 (canonical) and 1.1575 +- 0.0487
(alt) (RHOC2 `G2/RESULT.md` line 85).

| reading | screen as adopted | screen below 200 AU (graded and measured field, 10-30 kAU) |
|---|---|---|
| MS, S-EFE, either edge | 1 + 2.0e-5: TENSION z 2.89 / EXCLUDED z 3.23 | 1.156-1.177, z 0.39-0.82: **CONSISTENT** / 1.185-1.220, z 0.57-1.29: **CONSISTENT** |
| MS, S-ISO | as above | r_t 1.31-1.38, r_t,law 1.29-1.34 band-scaled (1.40-1.53 raw): **EXCLUDED** / r_t 1.36-1.44, r_t,law 1.35-1.44 (1.49-1.64): **EXCLUDED** |
| SS | as above | 1 (R_A 0.05 AU): TENSION z 2.89 / EXCLUDED z 3.23 |

Notes on H5a:
- The screened column is the record's hedgehog: gamma_v - 1 = 1.985e-5 / 1.789e-5 at 20 kAU (check R4 1.994e-5 /
  1.796e-5).
- The unscreened MS S-EFE number is the record's static band, Arm A [1.1614, 1.1814] / [1.1917, 1.2267] (G2 `RESULT.md`
  lines 76, 78), times the hosted share f_EFE 0.966-0.996 (`DEPARTURES.md` D2). My own monopole static gamma is 1.22-1.33.
  Graded on it directly, S-EFE reads TENSION / EXCLUDED, which is why the band is used.
- At 5 kAU, inside the held edge, f_EFE is 1.09-1.15, so the isolated law exceeds the static EFE.
- The 30 km/s sensitivity: SS R_A is 2.96 AU and gamma = 1. MS does not depend on w (C4).
- No sealed DR5 number is given, because there is no survivor.

**H5b, the Solar System (G1, G3; Cassini).** The lines:
- Park's Q2 line, 5.2e-27 s^-2 (HSX5 `SOURCES.md` line 59);
- gamma - 1 <= 2.3e-5 (RHOC2 `RESULT.md` lines 25, 27);
- Mars 1.40e-15 m/s^2 (HSX5 `SOURCES.md` line 59).

The readings:
- **MS: STABILISER-STILL-NEEDED, both footings.**
  - 1-200 AU lie inside the held edge (r_t,law 7136 / 5990 AU on canonical, 7388 / 6167 AU on alt). There the co-falling
    state is the isolated law (CF2).
  - Without a stabiliser, its extra/Newton is 1.6e-8 at 1 AU, 2.3e-5 at 38 AU and 6.3e-4 at 200 AU (alt 1.9e-8 to
    7.6e-4). So the gamma - 1 line is crossed beyond about 38 AU.
  - Its extra field, a0 itself (9.4e-11 / 1.1e-10 m/s^2), is 6.7e4 / 8.1e4 times Mars's line.
  - The tidal scale at the held edge, (1 - mu_e) g/R_D, is 5.7e-26 to 8.2e-26 s^-2. That is an upper estimate, not a
    solved l = 2 term, and it is above Park's line.
  - With the L* screen the extra is 3.0e-16 / 2.7e-16 m/s^2 and the record passes, unchanged. The hosted solution does
    not supply Newton by itself.
- **SS: NEWTON-WITHOUT-STABILISER, both footings, mu_K = 0 and 0.1 per Mpc.**
  - The Sun's own charge lies only inside R_A = 0.034 AU (KSD1 line 73).
  - At 1-200 AU there is only the host stream's wake: relative acceleration 7.3e-19 / 8.4e-19 m/s^2, which is 5.2e-4 /
    6.0e-4 of Mars's line; Q_eff 8.5e-33 / 9.8e-33 s^-2; the mu_K = 0 core cap 8.5e14 kg (MVS1
    `closure_2026_12_04/MVS1_moving_sources_at_p9/RESULT.md` lines 109-112).
  - At 0.1 per Mpc the Bernoulli charge mu_K^2 w^2/(4 pi G) is 7e-28 kg/m^3, 2e-6 of rho_G at the Sun, so nothing moves.
  - MVS1's unbounded core is a P9 statement (its lines 23-27), and P9 is NOT EVALUABLE here.

**H5c, clusters (G6). POST HOC: the needed ordering was known from HSX5.**
- The key is f_EFE at r_h after 10 Gyr. ORDERS-AS-NEEDED would need Pal 3 >= 0.5 with Pal 4 and Pal 14 < 0.5 on one
  reading.
- **DOES-NOT-ORDER, in every one of the 10 cells per footing** (2 starts x 2 edges x 2 screens for MS, plus SS under
  each screen).
- Ordering under form B as adopted, MS S-EFE r_t:
  - canonical: **Pal 14 0.00 < Pal 3 0.16 < Crater 0.25 < Pal 4 0.48 < Pyxis 0.55**;
  - alt: Pal 14 0.00 < Pal 3 0.13 < Crater 0.21 < Pal 4 0.37 < Pyxis 0.48.
- With the screen moved (S-EFE r_t, canonical): Pal 14 0 < Pal 3 0.40 < Crater 0.52 < Pal 4 0.72 < Pyxis 0.76.
- The order follows the field at pericentre against the cluster's own pull. Pal 4's wider pericentre (65 kpc against
  44.6) lets it keep more than Pal 3 in every cell. That is the reverse of the needed pair.
- HSX5's static key X orders them Crater < Pal 4 < Pal 3 < Pal 14 < Pyxis (HSX5 `RESULT.md` lines 72-77). This dynamical
  key differs from it, and it fails too.
- SS: all five are 0.
- The swept-charge ratio and Lambda_N at pericentre are in 4c. Both put Pal 4 on the keeping side of Pal 3 (swept 33
  against 46; Lambda_N 8.4e-5 against 5.9e-5), the reverse of the needed pair.

**H5d, dwarfs.**
- The record's misfit is KSD1's RB2 form B row (`KSD1 RESULT.md` lines 94-102), with per-system Delta_g at lines
  101-102 and alt from `ksd1.out` lines 55-57. Its class median of |log sigma_pred - log sigma_obs| = |Delta_g|/2 is
  **0.120 / 0.100 dex**.
- **MS:**
  - edge r_t: 0.421 / 0.431, **WORSE, +0.301 / +0.331**;
  - edge r_t,law: 0.395 / 0.392, **WORSE, +0.275 / +0.292**.
  - Per dwarf at r_t,law, Fornax, Leo I, Leo II and Sculptor keep S ~ 1. Carina, Draco, Sextans and Ursa Minor keep 0:
    their own field never beats the field at pericentre.
  - S-EFE and S-ISO coincide here, because RB2's reference has no host field.
- **SS:** Newton, as KSD1's tie members, 0.610 / 0.607: **WORSE, +0.490 / +0.507**.

**H5e, the 24 pc screen L\*.**
- **MS: NEEDED** (count 3: kappa, 5.41, L*).
  - At 1-200 AU the hosted state is the isolated law, which G1 and G3 cannot take.
  - With the screen moved, Pal 4 keeps 0.64-1.95 of the static excess at r_h, so G6 still needs a screen. Its fitted
    value would move with that share.
- **SS: REDUNDANT** (count 2: kappa, 5.41).
  - G1 and G3 are Newton without it.
  - G6's clusters are Newton, which fits: D10 "No finite L* beats Newton" (via MVS1 `RESULT.md` lines 17-18).
  - So L* is neither fixed by nor used by any row it served.
  - SS pays for this elsewhere: wide binaries stay Newton (G2 FAILS stands) and dwarfs are WORSE by 0.49-0.51 dex.

**H5f, survivor: none.**
- MS with the screen moved is the only cell with the wide binary KEPT and CONSISTENT. But:
  - it is STABILISER-STILL-NEEDED, and no stabiliser below 200 AU is on record (HSX found no healthy one,
    `../../HSX_healthy_screen_model_a/SYNTHESIS.md` lines 3-5);
  - its dwarfs are WORSE by 0.28-0.33 dex;
  - Pal 4 keeps the law where G6 needs Newton;
  - its fall rate of 0.79-0.82 g for stars is a new effect that no row has passed.
- MS with the screen as adopted, and SS, leave the wide binary Newton (TENSION / EXCLUDED).

So there is no seventeen-row table and no sealed DR5 number.

## 6. The assembly the isolated result rests on (not a new fail)

- The isolated law, and every MS share above, hold for a body that has already gathered its charge.
- Cosmic infall alone supplies under 1 per cent of it in 10 Gyr:
  - MBF1: at w = 0, 10 Gyr of infall brings 6.3e8 / 6.3e9 Msun against the 2.5e11-8.5e11 Msun the law needs inside
    100 kpc, a ratio of 0.002-0.008 (MBF1 `RESULT.md` lines 202-204);
  - MBF3: an unheld body keeps f <= 0.004 at every graded radius for 10 Gyr (MBF3 `RESULT.md` line 15). At w = 0 it
    gathers from the centre outward. Its K1 bound reaches f(10 kpc) <= 0.11 by 10 Gyr, still far from the law (lines
    21-24).
- So survival rests on assembly: rule 6's charge, which row G0b records as not delivered by the action's own dynamics
  (`closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md` line 24; FAILS on the letter on the card).
- This is not a new fail. It is the row the card already carries.

## 7. Approximations (A1-A5 of `CANDIDATES.md`) and checks

- **Approximations:**
  - A1: monopole bookkeeping, with the lag from momentum (CF6), not a 3-D solve;
  - A2: two edges, r_t and r_t,law, both printed;
  - A3: charge beyond the edge left at rest in the host clock, with no re-gathering;
  - A4: local uniform field along the orbit, with the stripping time (0.1-63 Myr) far below P_r (1.1-6.7 Gyr) for every
    system; the pericentre sets what is left;
  - A5: the Jacobi cap at pericentre.
- **Geometry.** Under MS the streams are exact (C4), so the direction of w against g does not enter. Under SS, R_A does
  not depend on direction. No perpendicular bracket is needed at this order.
- **D10 screen check (CANDIDATES section 3), missed by more than 10 per cent.** For Pal 4 on canonical:
  - my (sigma/sigma_N)^2 is 3.27 unscreened and 1.43 at L* 24 pc, against D10's 4.96 and 1.74 (D10 README line 29);
  - the screened / unscreened ratio of the extra pull is 0.191 against 0.187.
  - So the screened column is an approximation with a 41-43 per cent miss in the absolute extra pull. The shares f are
    ratios within one model, and the miss largely cancels in them (`DEPARTURES.md` D3).
- **Record checks, 5 of 5 pass** (R1 PAL1 x_e, R2 KSD1 Lambda_N, R3 MBF1 r_t, R4 hedgehog, H-C1 host off: max
  |f - MBF1| = 0.000 against the 0.05 line). The MUTATE twin (A_H 1 kpc, w/2 in Lambda_N, fall rate without the held
  charge) fails R1, R2 and M_fall_rate and exits 1 (`mbf4_estimates_MUTATE.out`).
- **Sympy: 22 of 22.** The MUTATE twin (h' = |g|^2 t^2/3; mu in place of 1 - mu in the hold equation; a = g) fails 5
  and exits 1 (`mbf4_equations_MUTATE.out`).
- **Lean.** `MBF4.lean`: 18 theorems, exit 0, no sorry, axioms [propext, Classical.choice, Quot.sound] printed
  (`compile.txt`). `MBF4_MUTATE.lean` alters 14 of the 18 statements (h' with /3, gradient 0, a = g, wrong dielectric factor,
  reversed drag and capture inequalities, AQUAL with rho_tau, lag 2, and shifted word lines). Every altered statement fails:
  15 errors, the 14 plus `efe_not_removable`, which uses the altered gradient. The file exits 1 (`compile_MUTATE.txt`).
- **Not done here:** the time-dependent non-linear runs (MBF5) and the blind check (MBF6). This lane's numbers are
  analytic estimates for them to test.
