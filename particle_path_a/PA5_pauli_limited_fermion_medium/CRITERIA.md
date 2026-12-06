PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA5 criteria: a light fermion dark medium limited only by the Pauli phase-space ceiling

Frozen before any PA5 script or number. Lane id PA5, folder `particle_path_a/PA5_pauli_limited_fermion_medium/`.
Written 2026-12-06 (local clock 19:08 UTC at freezing start) on local main at c7b0528371. kappa = 1/2 and 5.41 FITTED.
Footings canonical a0 = 9.3603e-11 and alt a0 = 1.1312e-10 m/s^2, graded separately, never pooled. POST HOC
throughout: every data set here was seen by earlier lanes (QX8, QX28, PA2, PA3), so every word below is information
only and no gate word of the framework changes. A pass here is not an adoption. Adopts nothing. Nothing here is
"derived". Inside this folder the 5.41 x baryon component is called the dark medium.

## 0. The owner's words (verbatim) and the condition

The coordinating session noted a coincidence: for a light fermion of 11 eV the Pauli (Tremaine-Gunn) ceiling lets a
Milky-Way-like galaxy hold about 0.6 of its baryon mass inside 30 kpc (the amount PA3's D2 measured as the single-radius
SPARC tolerance there, 0.61 / 0.66 M_b), and one thermal species of 11 eV has Omega h^2 = 0.118. The owner asked "how
deeply we looked into this?" and, told it was ten minutes of arithmetic, answered (2026-12-06, about 19:20 UTC as
relayed by the coordinating session):

> "go go.. i will use reset but use opus 5.5 on medium as much as you can"

Condition (`closure_2026_12_06/OWNER_DECISION_2026-12-06b_PARTICLE_RULE_AND_UNLIKE_BARYONS.md`): "you can drop never
a particle if you need to.." / "but it must be unlike barynoic matter". Binding reading: not standard-model baryons,
not in the baryon density, no electromagnetic or strong interaction, not a mirror copy of ordinary matter (no dark
atoms, no dark chemistry, no radiative cooling into discs). Graded in P7.

## 1. Priors (what was seen before this file)

- Read in full: `particle_path_a/README.md`; the owner decision above; PA2's `pa2.py`; PA3's `pa3_p56.py`.
- Read in part: PA2's `pa2.out` lines 1-60 (its known answers, m_* ranges, grid); PA3 RESULT.md lines matching
  "P5 / 0.6 / tolerat"; PA3's `pa3_oracle.out` (X-COP oracle floor rms 0.112 / 0.119); PA3 `pa3_p56.out` lines 5-29
  (law-only SPARC rms 0.0560 at f = 0, U 0.58, canonical); QX28 `qx28.py` lines 1-200; QX8 `qx8.py` lines 17-92;
  EQN1_facts.json keys (H0 67400 m/s/Mpc, Omega_L 0.6847, c, G; no baryon or CMB-temperature entry).
- Data structure only (names, no number): X-COP clusters A1795, A2029, A2142, A2319, A644, A85, ZW1215 (35 points);
  ellipticals NGC720, NGC1407, NGC4125, NGC4261, NGC4472, NGC4649, NGC6482; QX28's 10 groups (GR0-GR9 by index);
  dSphs Draco, Ursa Minor, Sculptor, Sextans (I), Carina, Fornax, Leo II, Leo I; 175 SPARC galaxies.
- Sketched by hand before this file (not graded; the scripts recompute every one):
  (a) MW-like, sigma 150 km/s, 11 eV, g_f 2: rho_max about 2.7e-23 kg/m^3, uniform inside 30 kpc about 4.5e10 Msun,
      about 0.75 of 6e10 M_b;
  (b) cluster, sigma about 1000 km/s, 11 eV: rho_max about 1e8 Msun/kpc^3, capacity inside 1 Mpc about 5e17 Msun, so
      hot systems look easy to supply and the X-COP bound on m_f is expected near or below the grid's low edge;
  (c) free-streaming of an 11 eV thermal species with neutrino temperature: 2 pi / k_fs about 41 Mpc/h at z 1089 and
      about 4 Mpc/h at z 10, far above PA2's 0.646 Mpc line;
  (d) Delta N_eff = 1 for g_f = 2 at the neutrino temperature; the (Delta N_eff)^-3 identity holds on paper when the
      occupancy scales the whole Fermi-Dirac shape (section 7).
  Sketch (b) and (c) mean the expected lane word, before running, is driven by the galaxies and by the early
  universe, not by the clusters. This is stated so the reader can weigh it.

## 2. P0, the ceiling (frozen convention)

- Frozen: rho_max = g_f m_f^4 sigma^3 / (2 (2 pi)^(3/2) hbar^3), g_f = 2: a Maxwellian coarse-grained distribution of
  one-dimensional dispersion sigma whose phase-space density may not exceed the fine-grained maximum g_f / (2 h^3) of
  a thermal (Fermi-Dirac, zero chemical potential) relic.
- Check C1: the coefficient at 11 eV, g_f 2 equals 8.005e-39 kg m^-3 (m/s)^-3 within 0.1 %. Twin T0: (2 pi)^3 in
  place of (2 pi)^(3/2) must miss by more than 1 %.
- Alternatives, each a constant factor F on rho_max, reported as F and as the shift F^(-1/4) on every m_f threshold:
  g_f = 4 (F = 2); g_f = 1 (F = 1/2); fully degenerate Fermi sphere, occupancy 1 to p_F, with sigma^2 = v_F^2 / 5,
  rho = g_f m^4 (5 sigma^2)^(3/2) / (6 pi^2 hbar^3) (F = 2 (2 pi)^(3/2) 5^(3/2) / (6 pi^2), computed).
- Because every part uses the same rho_max, a convention factor F moves every m_f threshold by the same F^(-1/4); a
  gap between two thresholds, as a factor, does not move. It moves only the comparison with the abundance mass (P5).

## 3. The dispersion sigma (frozen) and its alternative

- Frozen: sigma(r) = V_c(r) / sqrt(2), with V_c the observed circular speed at that radius: SPARC V_obs; hot systems
  V_c = sqrt(G M_obs(<r) / r); dSphs the law's circular speed at the half-light radius a (PA2's dSph "observed" mass
  is the law's). Between data points sigma is linear in r; inside the innermost point it is held at that point's value.
- Alternative: sigma = V_c / sqrt(3) everywhere: F = (2/3)^(3/2), every threshold times (3/2)^(3/8). Check C2: the
  script recomputes the SPARC and X-COP thresholds under the alternative and their ratio to the frozen ones must equal
  (3/2)^(3/8) to the grid step (1 step of the 3-30 eV grid).

## 4. P1, the galaxies

- The medium adds Newtonian gravity to the law: g_pred = nu(g_B / a0) g_B + G M_f(<R) / R^2 in each Upsilon column of
  QX8's grid, plus the exact-field term T as PA3 P5 adds it; graded with PA3 P5's grader (copied: `fit_mean`,
  `grade_f`): pooled weighted rms, weighted mean, median Upsilon; GATE = rms <= 0.0660 and 0.50 <= U_median <= 0.80.
- Two profiles for M_f(<R):
  - U (frozen, worst case, the medium filled to the ceiling): rho_U(r) = rho_max(sigma(r)) at every radius from 0 to
    R; integrated by trapezoid on 400 linear steps per galaxy to its last point.
  - D (reported): the core of a self-gravitating isothermal medium at the ceiling (Tremaine and Gunn 1979's
    construction, King's analytic form): rho_D = min(rho_max(sigma(r)), rho0 (1 + (r/r_c)^2)^(-3/2)),
    rho0 = rho_max(sigma_c), sigma_c = sigma at the galaxy's last point, r_c = 3 sigma_c / sqrt(4 pi G rho0). It is
    never above the ceiling and falls as r^-3 outside r_c. Justified as the equilibrium a ceiling-limited medium of
    one dispersion settles into; it holds less mass than U.
- Grid: m_f = geomspace(3, 30, 91) eV (the graded grid), plus geomspace(0.3, 300, 61) for reporting only.
- m_high = the largest graded-grid m such that the gate holds at every graded-grid m <= it. Word per footing
  GALAXIES TOLERATE m_f UP TO (m_high, profile U); if the gate fails at 3 eV: GALAXIES TOLERATE NO m_f IN THE GRID;
  if it holds at 30 eV: GALAXIES TOLERATE m_f UP TO AT LEAST 30 (the extension value reported). D's m_high reported.
- dSphs (PA2's grader): shift = log10((M_law(a) + M_f(<a)) / M_law(a)), M_f uniform at the ceiling inside a with
  sigma = V_law(a) / sqrt(2); G7 passes if the median shift <= 0.05. m_high,dSph defined as for SPARC.
- KA1 (known answer): m_f = 0 reproduces PA3 P5's law-only row (`pa3_p56.json`, TF541 f = 0: rms and mean) to 1e-9
  on each footing. Twin MT1: a ceiling that does not scale with m_f (held at its 11 eV value) must miss KA1 by > 1e-3.
- KA2: the MW-like D2 check: M_b 6e10, PA3's disc (expdisc with 3.2 rd_of), sigma 150 km/s flat (stated input), U
  inside 30 kpc at 11 eV, printed as M / M_b; must lie in [0.5, 1.0] (sketch (a)). Twin MT2 (sigma^2 in place of
  sigma^3, in SI) must leave that interval.

## 5. P2, the clusters (X-COP, G4: |mean| <= 0.05 and rms <= 0.10 dex)

- Per point: M_obs, M_b (QX28's). Base mass: reading (i) the law acts in clusters as the record's rules (and QX28's
  condensed phase) have it, M_base = glaw(G M_b / r^2, a0) r^2 / G; reading (ii) no law in clusters, M_base = M_b.
  Needed medium mass N_i = M_obs,i - M_base,i (cumulative, may be negative).
- Ceiling capacity of each shell C_i = integral over (r_{i-1}, r_i] of 4 pi r^2 rho_max(sigma(r)) dr (r_0 = 0; 200
  linear steps per shell). Best profile the ceiling allows, points in radial order:
  M_f,i = min(max(N_i, M_f,i-1), M_f,i-1 + C_i), M_f,0 = 0 (the needed mass where the ceiling allows it, the ceiling
  where it does not; mass is never removed). d_i = log10(M_obs,i / (M_base,i + M_f,i)).
- Free numbers: one shell mass per data point (35 over 7 clusters, 3-7 per cluster as the data give). This profile is
  free up to the ceiling and so fits far more easily than PA3's fixed layouts; the result says so plainly.
- m_low,X = the smallest graded-grid m such that G4 passes at every graded-grid m >= it. Word per footing and reading:
  CLUSTERS SUPPLIED FOR m_f AT LEAST (m_low,X) / NOT SUPPLIED AT ANY m_f IN THE GRID (best rms over the grid against
  0.10 and PA3's oracle 0.113 / 0.119; and the unlimited-ceiling floor, m_f -> infinity).
- KA3: with no ceiling (C_i infinite) and reading (ii), every point whose N_i is at least the running maximum of the
  earlier N reads d = 0 exactly; the script checks it. Twin MT3: capacity scaled as m^2 in place of m^4 must move
  m_low,X by more than one grid step.

## 6. P3, ellipticals (G3: |mean| <= 0.15) and groups (G5: lo <= 0.05 and hi >= -0.05 over the f* = 0 / 1 means)

- The same construction as P2 per host (EL points at 2, 4, 8 R_e with M_obs = Mtot, M_b = Mbar; groups with M_b =
  M_gas (1 + f*), f* in {0, 1}), both readings. m_low,EL and m_low,GR as in P2. Word per footing and reading:
  SUPPLIED FOR m_f AT LEAST (number) / NOT SUPPLIED AT ANY m_f IN THE GRID.

## 7. P4, one mass; held-out halves; the lane word

- Primary: profile U for galaxies, reading (i) for hot systems, frozen convention. Per footing
  m_low = max(m_low,X, m_low,EL, m_low,GR), m_high = min(m_high,SPARC, m_high,dSph).
- Lane word per footing (frozen rule):
  - if any hot gate fails even with no ceiling (the m -> infinity floor): NOT DECIDED (the hot systems are not a
    question of mass under this construction);
  - else if a hot gate is not supplied at 30 eV: m_low is a lower bound >= 30 eV;
  - A WINDOW EXISTS if m_low <= m_high (both defined on the graded grid): give [m_low, m_high];
  - GALAXIES AND CLUSTERS PULL APART if m_low > m_high: the gap factor m_low / m_high (a lower bound if m_low is at the
    grid's top edge or m_high at its bottom edge, stated as "at least");
  - the lane word is the per-footing word if both footings agree, NOT DECIDED (FOOTINGS DIFFER) otherwise.
  Reading (ii) and profile D give reported words.
- Held-out halves: an object is in half A iff int(sha256(name.encode()).hexdigest(), 16) % 2 == 0, else half B. Names:
  SPARC galaxy names; X-COP cluster names; elliptical names; groups "GR" + index (QX28 order); dSph names. Half A's
  window (the same rule on half A's objects only) is then checked on half B: HELD-OUT HOLDS if every gate of half B
  passes at some graded-grid m inside half A's window; HELD-OUT FAILS if not; NOT EVALUABLE if half A has no window.
  Half B's own words are reported.

## 8. P5, the abundance and its price

- Number density of a thermal Fermi-Dirac species (zero chemical potential, g_f 2) at temperature T:
  n = (3 zeta(3) / (4 pi^2)) g_f (k T / (hbar c))^3. T = T_nu0 (1 + z), T_nu0 = (4/11)^(1/3) T_cmb, T_cmb = 2.7255 K
  (a standard value stated here; the record pins none). rho_crit / h^2 = 3 (100 km/s/Mpc)^2 / (8 pi G).
  Omega h^2 = m n0 / (rho_crit / h^2). Check C3: Omega h^2 = 1 at m = 94.1 eV within 0.5 % (instant decoupling;
  the common 93.14 eV includes non-instant decoupling, stated). Twin T3: T_cmb in place of T_nu0 must miss by > 5 %.
- Cold component's amount: omega_d = 0.1196 (QX28's G6 corner, used by PA2) frozen; 0.120 reported. m_abund =
  the mass giving omega_d. Word: ABUNDANCE MASS INSIDE THE WINDOW / OUTSIDE (factor to the nearer window edge, or to
  m_high and m_low when there is no window), per footing.
- Delta N_eff = (g_f / 2) xi^4 for xi = T_x / T_nu (counted while relativistic, at nucleosynthesis; an 11 eV species is
  non-relativistic at z 1089, where it is matter, stated). Against 0.3: RADIATION LIMIT MET / EXCEEDED BY (factor).
- The identity: N_f flavours, temperature ratio xi, occupancy alpha (the whole Fermi-Dirac shape scaled by alpha, so the
  fine-grained maximum scales by alpha): n ∝ N_f alpha xi^3, Delta N_eff ∝ N_f alpha xi^4, rho_max ∝ N_f alpha m^4;
  fixing m n fixes m ∝ 1 / (N_f alpha xi^3), so rho_max ∝ (N_f alpha xi^4)^-3 = (Delta N_eff)^-3. Verified with sympy
  and with random numeric draws (relative error <= 1e-12), and certified in Lean (algebra only). Twin: occupancy
  entering the ceiling as alpha^2 must break it. Consequence reported: at fixed abundance, the ceiling-equivalent mass
  (the frozen-convention mass with the same rho_max) is m_eq = m_abund (Delta N_eff)^(-3/4); Delta N_eff <= 0.3 needs
  m_eq >= m_abund 0.3^(-3/4); whether that is inside the window is reported.
- On paper: which production histories evade the identity (a momentum distribution not a rescaled Fermi-Dirac: resonant
  or non-thermal production colder than thermal; a degenerate relic with a chemical potential; a medium that is not
  the whole cold component), and what each costs. No number is graded there.

## 9. P6, cold enough early

- For the masses that matter (window edges if a window exists; else m_abund, m_high and the P5 m_eq for Delta N_eff
  0.3), per footing: one-dimensional sigma of a thermal relic, sigma = sqrt(<p^2>/3) / m with <p^2> = 15 zeta(5) /
  zeta(3) (k T_x)^2, T_x = xi T_nu0 (1 + z); the comoving Jeans length with PA2's formula and corner (omega_d 0.1196,
  H0 65; `lamJ`) at z = 10 and 1089, graded against PA2's line 0.42 / h = 0.646 Mpc: PASSES if both are <= 0.646,
  else FAILS BY (largest ratio). Free-streaming 2 pi / k_fs with k_fs = 0.82 sqrt(Omega_L + Omega_m (1+z)^3) /
  (1+z)^2 (m / 1 eV) h/Mpc (neutrino-temperature formula; Omega_L 0.6847, h 0.674 from EQN1_facts) reported, scaled
  by xi where xi differs from 1. One sentence on small-scale structure (not graded).

## 10. P7, the owner's condition

MEETS THE CONDITION / FAILS THE OWNER'S CONDITION (which property), read against the four properties of section 0, and
noting what a thermal history needs (a non-electromagnetic, non-strong coupling to the plasma, or a dark sector).

## 11. Method

- Scripts: `pa5.py` (P0-P4, P6 numbers), `pa5_abund.py` (P5, sympy). PA2's library copied byte-identical from PA3
  (`pa2_lib.py`, blob 233562a07fe766ce3a53cab3a3108507bdfb2fd3); PA3's `fit_mean` / `grade_f` logic copied into pa5.py
  (from `pa3_p56.py`, blob 206127e4864fcc4b5b5d6af94a2a895af14e7d39). Nothing outside this folder is edited.
- nice 17, one thread, at most 4 processes, each under 1.5 GB; memory_pressure >= 35 % free and >= 158 GB free disk
  before each batch.
- Lean: `PA5.lean` (the identity, the m^4 shift rule F^(-1/4), the window comparison as algebra) exit 0;
  `PA5_MUTATE.lean` must fail in each theorem.
- Departures append-only in DEPARTURES.md, each committed alone before use.
- Wording: never "confirms", "supports", "rules out", "proves", "favours", "closes"; never the record's name for the
  cold component as a particle; "dark medium" here.

kappa = 1/2 and 5.41 FITTED. A pass is not an adoption. Adopts nothing.
