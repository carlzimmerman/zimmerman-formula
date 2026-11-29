# TSD4 tidal criteria: can a tidal history bring DF4 into agreement with form B? (frozen before any TSD4 script or number)

2026-11-19. TEST lane. Adopts nothing, relabels nothing, changes no scorecard word (row 36 stays as CJ1 has it).
kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never a particle.
Footings canonical (a0 9.3603e-11 m/s^2) / alt (1.1312e-10), never pooled. Numbers already seen before this freeze:
RT36's tidal lines (r_J = r_1/2 needs d <= 11 to 17 kpc from NGC 1035; remnant cut to 0.25 r_1/2 reads -0.24; Newton
-0.10), RB2's DF2 / DF4 numbers, NH2's TIDES CANNOT REACH from NGC 1052. Nothing about NGC 1035 has been computed here.

## 1. What "the phantom is stripped" means in form B (from the record)

Record lines (quoted):
- Owner decision `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md` l.10-12: "Cold dark energy (a
  gravitating field component with w about 0 and the cosmic amount, never a particle) clumps everywhere. Around condensed
  baryons the a0 law describes how that component sits. The law is not a second force on top of it."
- Same file l.12: "This is the single-counting reading graded in PD1 and PD2"; l.39: "No equation of motion makes the
  cold component take the law's shape around a disc."
- PD1 `closure_2026_11_09/PD1_phantom_is_dust/FROZEN_CRITERIA.md` l.10-11: "One conserved cold field ('dust') ...
  Baryons move on the plain metric: no nu acts on baryons anywhere. Gravity is Newtonian (GR) with the total mass."
- PD1 RESULT l.163: "The phantom profile is a phenomenological closure put in by hand, not a consequence of the stated
  action."
- RB2 `closure_2026_11_09/RB2_form_b_hosted_rows/FROZEN_CRITERIA.md` l.10-13: "A dwarf's cold component is real mass that
  fell in with it ... Tides strip the cold component outside the Jacobi radius r_J; inside r_J it stays."

Reading frozen here:
- **R1 (primary; the record's own operational form B, RB2 / PD1).** The cold component is a conserved, collisionless,
  gravitating field component. The law fixes only its initial (pre-infall) profile around the dwarf's baryons. After
  that it moves under Newtonian gravity with the total mass, like the stars. So it has its own extent, tides can remove it,
  and stripped cold component stays stripped (conservation; no rule regrows it). Its dynamics are then those of a
  two-component collisionless system (stars + cold component), which is a well-posed N-body problem.
- **R2 (reported; the closure read as a local rule).** If the law shape is imposed at every instant on the current baryons
  (the closure as a constitutive law, PD1 P7's div Pi = -rho (nu - 1) g_N,b), the boost is a local function of the
  present baryons and cannot be stripped separately. Stripping then helps only by (a) removing baryons and (b)
  non-equilibrium (heating, inflation). Both are quantified analytically: deep-regime sigma^4 = (4/81) G M_b a0 is
  independent of radius, so inflation does not lower sigma; mass loss enters as M_b^(1/4).

## 2. Inputs (PROVISIONAL literature look-ups; brackets)

- DF4 (record / RB2): M* 1.5e8 Msun (Upsilon_V 2), R_e 1.6 kpc, D 20 Mpc. Dispersion: fiducial 6.3 +2.5 -1.6 (record);
  brackets 8.0 +2.3 -1.9 (KCWI stars, Shen 2023) and 4.2 +4.4 -2.2 (7 GCs, van Dokkum 2019).
- NGC 1035 (host): Montes 2020 quote M_dyn = 1.9e10 Msun (Truong 2017, 17 Mpc; 2.2e10 at 20 Mpc, scaled with D).
  K = 9.13 (2MASS) gives L_K about 1.8e10 at 20 Mpc, M* about 0.9-1.5e10. Form B's host: baryons M_b in
  {0.5, 1.5, 3}e10 (RT36's bracket; 1.5e10 central), host total M(<d) = d^2 g_law(G M_b / d^2) / G (flat V_f =
  (G M_b a0)^(1/4) far out). Projected separation 222 arcsec = 21.5 kpc at 20 Mpc; line-of-sight velocity difference
  about 207 km/s (1444 vs 1237).
- Jacobi radius as RB2: g_iso(r_J) / r_J = k G M_host(<d) / d^3; k = 3 primary (RB2), k = 2 (circular, flat curve) and
  k = 1 + (V_t / V_c)^2 at a pericentre with tangential speed V_t (reported).

## 3. Computations

- A. r_J / r_1/2 at d = 5 to 40 kpc for each host bracket and k; the pericentre needed for r_J = r_1/2, 0.5, 0.25.
- B. Stellar mass outside r_J (Plummer) at each required cut, against the observed 7 +- 1 % in tails (Montes 2020; a
  lower limit on loss).
- C. Impulse approximation: energy injected per unit mass at r_1/2 for one passage (Spitzer's distant-tide formula,
  with the adiabatic correction), and the resulting sigma change, for d_peri 5-20 kpc, V_peri 150-350 km/s.
- D. R2 analytic: sigma after losing a fraction f of baryons, and after inflation by factor q (deep regime).
- E. Small N-body under R1: stars (Plummer, 1.5e8 progenitor, a = r_1/2 / 1.305) + cold component (the law's phantom
  of the stars, tapered at r_t = 8 and 20 kpc), each from its Eddington distribution in the total potential; Newtonian
  monopole self-gravity about the dwarf centre; host = form B's NGC 1035 (law field of a point baryon mass with core
  1 kpc). Orbits: pericentre 5, 8, 12 kpc, speed at 21.5 kpc set by the line-of-sight difference (a fast, eccentric orbit)
  and one slower bound orbit (apocentre 40 kpc); 4 to 6 Gyr; N <= 9e4. Controls: isolated run (equilibrium drift) and a
  Newton-only dwarf (no cold component).
- Readout per snapshot: bound stellar fraction f*, projected R_e of bound stars, line-of-sight sigma of bound stars
  inside R_e (three axes averaged), and S = 2 log10(sigma_rem / sigma_B,iso(remnant M*, R_e)), the tidal suppression
  in dex against B's isolated law for the remnant's own baryons.

## 4. Words (per footing)

Form B's tidal prediction for DF4 is R_tidal = R_baseline - S (R in dex in g, as RB2 / RT36).
- **TIDES CAN REACH**: some run with a pericentre >= 5 kpc gives, at a time after a pericentre, R_tidal + 2s >= 0 for the
  fiducial dispersion WITH f* >= 0.5 and remnant R_e within 1.2-2.2 kpc (the observed body), and the run's cold component
  stays stripped (R1).
- **TIDES CANNOT REACH**: no run or analytic bound gets R_tidal + 2s >= 0 for the fiducial dispersion under those
  morphology conditions, under R1, and R2 cannot by construction.
- **NO VERDICT**: the answer turns on the host bracket, r_t, or the dispersion bracket (e.g. reach only with the 8.0 km/s
  stars, or only with f* < 0.5).
- **FRAGILE** is added when one bracket edge alone flips the word.
- Equal scrutiny: state what LCDM needs for DF4 (near-total halo stripping) in the same terms.

## 5. Known answers (must pass before reading)

- KA1: the analytic sigma for B isolated and Newton reproduce RT36 / RB2's DF4 baselines to 0.01 dex.
- KA2: the N-body isolated control keeps the stellar sigma inside R_e within 5 % over 4 Gyr, and its sigma matches the
  analytic Wolf-type B prediction within 10 %.
- KA3: the Newton-only dwarf's N-body sigma matches the analytic Newton prediction within 10 %.
- MUTATE: host mass x 30 must strip the dwarf (f* falls, S falls); host mass x 0 must return the isolated control.
