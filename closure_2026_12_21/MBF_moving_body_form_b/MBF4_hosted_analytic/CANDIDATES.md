# MBF4_hosted_analytic: CANDIDATES (committed alone, before any number of this lane)

Lane of `../FROZEN_CRITERIA_HOSTED_ADDENDUM.md` (H7: the analytic lane). Its lines H1-H7 are followed as frozen; where
it is silent, `../FROZEN_CRITERIA.md` holds. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and
L* are FITTED. Footings (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) are never pooled. The clock's charge is cold
dark energy, a gravitating field component, never a particle. MBF5 and MBF6 folders are not read before this lane's
RESULT is written.

## 1. Equations used (no others)

`covariant_push_2026_10_22/V3_FULL_PICTURE.md` lines 47 and 53-56 (static limit; Xi = phi - d_t sigma + |grad sigma|^2/2;
hold 4 pi G rho_tau = div[(1 - mu(|grad Xi|/a0)) grad Xi] - mu_K^2 Xi; Poisson; Euler for charge and baryons), with the
switched stiffness as a function of the charge only (MBF1 RESULT section A). mu_K = 0 and 0.1 per Mpc graded; P9 is
NOT EVALUABLE as in the main lane (no static law to move).

## 2. Derivations planned (sympy, `mbf4_equations.py`; Lean `MBF4.lean` + `MBF4_MUTATE.lean`)

- **H-C3, free-fall map.** x' = x - g t^2/2, v' = v - g t, phi' = phi + g.x (host uniform part removed), and the matching
  sigma shift sigma = S(x', t) - t g.x + h(t). Find h(t) such that Xi_lab(x, t) = Xi'(x', t); check, in 3-D with generic
  functions, continuity, Poisson, both Euler equations and the hold equation (generic mu, stiffness as a function of the
  charge) term by term. State (a) whether the system is form-invariant, (b) whether a uniform host field can be removed
  from |grad Xi| (expected answer to be tested: Xi is a scalar of the map, so the map removes g from phi but not from
  Xi; the host clock's Xi = phi_host + C keeps |grad Xi| >= g in every frame), (c) what a co-falling held charge needs
  (Xi - phi = a.x + C on the charge) and where that force can come from (only the baryons' Newtonian pull and the
  charge's own rearrangement; momentum then fixes a = g M_b/(M_b + M_held), T3).
- **H-C2 analytically.** Whether the static EFE state (Xi = phi + C everywhere) is an exact held state for a body held at
  rest relative to the host charge by a non-gravitational force; the equation that says so.
- **Effect (ii), multi-stream: the co-falling held state.** Conditions on the held region D (Xi - phi = a.x + C on the
  charge): the hold and Poisson equations then reduce to an AQUAL-type equation for Xi inside D with the baryons as the
  only source, and a charge-free hold region outside. Planned approximations, each stated in RESULT:
  - A1 spherical (monopole) bookkeeping of the held charge; the dipole of the charge (its lag) estimated from the
    momentum balance, not solved in 3-D;
  - A2 the edge of D from the condition that the internal pull at the edge equals the needed acceleration: the record's
    r_t = sqrt(G M_b/g_ext) (Newtonian baryons) and a law-field version r_t,law (internal law field = g_ext), both printed;
  - A3 charge beyond D is left at rest in the host clock (no re-gathering: the PN charge has no dissipation, MBF1 B/C3);
    beyond D the body's extra pull is the Newtonian pull of the held charge, f(r) = M_held/M_ph(<r);
  - A4 uniform-field (local) treatment along the orbit, valid when the stripping time sqrt(2 r/g_ext) is much shorter
    than the orbital time (checked per system); the minimum r_t along the orbit (pericentre) sets what is left;
  - A5 tides at pericentre from the Jacobi radius in the record's law field (PAL1 convention), printed beside.
  Outputs: r_t, r_t,law, M_held/M_b, a/g (the unit's fall rate, U1) and its effect on a circular orbit's speed, the lag,
  t_f, f_EFE(r), f_iso(r).
- **Effect (i), single-stream.** KSD1's Lambda_N(r) = 2 G M_b(<r)/[r (w^2 + c_K^2)] and R_A = 2 G M_b/w^2 at present,
  pericentre and apocentre; front time r/(w/2) to r/(2 w) (MBF3 / MBF2 bracket, lead RESULT section 2); the host charge
  density rho_G(R) = (4 pi G R^2)^-1 d[R^2 (g_law - g_N)]/dR of the record's Milky Way baryon model (PAL1: Hernquist,
  6.0e10 Msun E_mid, a_H 3 kpc, law with the actual-field e_N; `closure_2026_12_07/PAL1_outer_halo_globulars/pal1.py`
  lines 30-31, 34, 85-97); swept ratio = (host charge through pi r^2 over 10 Gyr of the orbit)/(own charge inside r);
  the pile-up Bernoulli term chi_h estimated from the hold equation for the swept charge, compared with w^2.
- **Multi-stream, effect (i):** the exactness of a uniform host stream through a body at constant velocity (C4 plus
  force-free streams), with the density-ratio correction rho_G/rho_own(r) printed.
- **Orbits:** energy and angular momentum from the record's peri/apo (H3 table; law-orbit values where the record has
  them) in the record's spherical law potential of the Milky Way baryons; speeds at peri/apo, period, orbit-averaged
  rho_G w. No N-body, no 3-D field solve.

## 3. Static references the shares are taken against (stated, not tuned)

- isolated law: law S (V3_FULL_PICTURE line 47 at mu_K = 0, spherical);
- static EFE (the graded state): the record's angle-averaged law with the external field (PAL1 `g_law`,
  `pal1.py` lines 69-75), monopole; for the wide binary also the record's own static number where it exists (G2 band);
- the L* screen as adopted: a linear-EFE high-pass factor from D10's kernel m/(1 - m + (k L*)^2 m/2)
  (`doors_push_2026_10_22/D10_native_Lstar/README.md` line 38), checked against D10's printed Pal 4 / Pal 14 sigma
  (line 29-31 there) before use; if the check misses by more than 10 per cent the screened column is reported as an
  approximation with the miss.

## 4. Systems, words and grading

Systems and inputs exactly as H3 (each number cited file:line in RESULT). Per system, reading (MS, SS), footing and start
(S-EFE, S-ISO): f_EFE and f_iso at the graded radii, t_f, r_s, the per-system word by H5's lines; then the lane words per
reading and footing, and H5a-H5f with the frozen lines (H5c flagged POST HOC). The dwarf misfit on record is located
(expected: KSD1 RESULT lines 94-102, RB2) and used for H5d. Survivor table and sealed DR5 number only if H5f is met.
Section 6 of the brief (the isolated result needs an assembled halo; cosmic infall supplies under 1 per cent in
10 Gyr; row G0b marks the assembly as postulated) is checked against MBF1 / MBF3 numbers and stated.

## 5. Files and controls

- `mbf4_equations.py` (sympy) -> `mbf4_equations.out/.json`; MUTATE mode -> `mbf4_equations_MUTATE.out/.json`, exit 1.
- `mbf4_estimates.py` (numbers) -> `mbf4_estimates.out/.json`, `F_TABLE_HOSTED.tsv`; MUTATE -> `*_MUTATE.*`, exit 1.
  Controls inside: H-C1 (host off recovers the isolated law: f = 1 at g_ext -> 0, rho_G -> cosmic, MBF1 numbers within
  0.05), H-C2 (static EFE held state: f_EFE = 1 identically), reproduction of record numbers (KSD1 Lambda_N for the wide
  binary and Pal 4, MBF1's r_t, PAL1 x_e).
- `MBF4.lean` exit 0, no sorry, axioms printed, output in `compile.txt`; `MBF4_MUTATE.lean` exit 1, `compile_MUTATE.txt`.
- `RESULT.md` (words first), `DEPARTURES.md`. Small nice'd single processes. Commits with explicit paths only.
