PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA1 criteria: feasibility triage of a Legendre + Pi^6 phonon sector for a two-phase dark medium

Frozen before any PA1 script, derivation output or graded number. Lane id PA1, folder
`particle_path_a/PA1_phonon_sector_triage/`. kappa = 1/2 and 5.41 FITTED. Footings canonical a0 = 9.3603e-11 and
alt a0 = 1.1312e-10 m/s^2, graded separately, never pooled. Light compute only (sympy, numpy, one SPARC pass of the
record's algebraic grader). A pass is not an adoption. Adopts nothing.

## 0. What was seen before this file (priors)

- The lead's brief (Neon round 2: a two-phase dark medium, normal at z ~ 1100 and in hot clusters, phonon phase in cold
  galaxy wells, phonon action in the Legendre form with the Pi^6 screen; Neon's three walls), and the lead's later
  message naming Neon's explicit candidate (section 1) with two added gates (G5, G6 below).
- Read: the owner decision of 2026-11-30; `neon_push/START_HERE.md`, `01_THEORY.md`, `03_THE_OPEN_PUZZLE.md` (first
  half); QX28's README and frozen criteria (`closure_2026_11_06/QX28_superfluid_two_phase/`); the Pi^6 adoption case
  (`closure_2026_11_07/PI6_BLEND_ADOPTION_CASE_2026_11_07.md`); C6P's criteria and README
  (`rebuild_2026_10_22/C6P_cassini_high_precision/`); `closure_2026_11_06/EQUATIONS_IN_ORDER.md` section 8; the
  head of EUC1's RESULT.md and its per-lens CSV header (`closure_2026_11_12/EUC1_eclipse_saturation_ceiling/`); the
  scorecard rows 11-13 and 39-41 (`closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md`); SLR1's H9 row; R541A's
  MICROSCOPE lines (grep only); QX8's grader code (`closure_2026_11_06/QX8_sparc_exact_field/qx8.py`). QXA1 had not
  landed (no `closure_2026_11_30/QXA1_*` folder at freeze).
- Worked on paper before freezing, not graded: the static P and theta equations of the candidate and the force law
  a_ph^2/(a0 + eps5 a_ph) = g_N (as the lead's message states it); that the candidate's best case at eps5 -> 0 is
  g = g_N + sqrt(a0 g_N), +0.092 dex over the law at g_N = a0 (the message states this); the sign of Pi in vacuum; the
  screened hedgehog residual scaling; a rough lens/dynamics ratio in the deep regime (well below 1); the entropy
  argument of G3a. The SPARC grade (G6) has not been run and no number of it is known.
- Prior (stated so a reader can discount it): I expect G1b (law identity) and G5 (lens vs dynamics) to fail on paper,
  G6 to fail or pass only with a low U, G2 to clear only with choices, G3a to fail, G4 to need a choice.

## 1. The candidates

**Candidate C (primary; Neon's explicit form, as the lead relayed it).** Condensate frame u^m, h_theta = u.d theta,
D_m theta = h_m^n d_n theta, auxiliary P with u.P = 0, Pi = D_m P^m:

    L_ph / sqrt(-g) = k(h_theta) - |D theta|^2 / (2 K_sf) + P^m D_m theta - W_sf(K_sf |P|) - gamma_L F(Pi)
                      + lambda u.P - beta theta rho_b,
    W_sf(p) = (a_*^2 / K_sf) [ -p/a_* - ln(1 - p/a_*) ],   F the record's adopted Pi^6 blend.

- The message writes the first term "K_sf(h_theta)". This lane reads it as a pressure function k(h_theta) of the
  chemical potential, distinct from the constant K_sf; the reading is stated in RESULT.md.
- Constants it declares: beta, K_sf, a_*; the claimed combination eps5 = K_sf beta^2 / K (K = 4 pi G) and
  a0 = eps5 beta a_*. Matter couples to the metric minimally and to theta through -beta theta rho_b.
- The frame u is not the condensate's own flow: if u^m were proportional to d^m theta, D theta would vanish
  identically. This lane names u as a choice (G1a) and runs the statics with u the static frame.

**Candidate R (control; record-native).** The medium's phonon phase is the record's clock tau itself, the phonon
sector is v3s's P^m A_m - W(K|P|) - gamma_L F(Pi) with A the clock's acceleration, and matter is minimally coupled
(no beta). Its gates are carried from the record, not recomputed, and are marked "carried".

## 2. Gates, lines and words

Every gate gets one word per footing: **CLEARS ON PAPER** / **FAILS (the line)** / **NEEDS A CHOICE (named; new
constant or not)** / **NOT EVALUABLE**. G6 is a data grade and gets PASS / FAIL per footing. Where a sub-gate depends
on a choice, the gate word is NEEDS A CHOICE unless a sub-line fails for every value of the declared constants, in
which case it is FAILS.

### G1 the condensed phase: health and the law

- **G1a health (static background u = d_t, D theta = grad theta, y = |grad theta|).** After eliminating P, the
  static gradient energy is E(y). Lines: no ghost, k''(h) > 0 at the background; gradient stability,
  c_par^2 = E''(y)/k'' >= 0 and c_perp^2 = E'(y)/(y k'') >= 0 for all y in (0, infinity). Reported, not graded:
  superluminality (c^2 > 1 needs a condition on the constants), the value at y = 0 (strong coupling if c^2 -> 0), the
  breaking of theta's shift symmetry by beta theta rho_b (what it does to the medium's conserved number).
- **G1b the law.** Static spherical source, eps5 in [0, 1.15e-5] and the medium's own field g_sf = 0 (its least
  harmful value, since g_sf >= 0 only adds). Line: max over y = g_N/a0 in [1e-3, 1e2] of
  |log10( (g_N + a_ph) / g_law(g_N) )| <= 0.01 dex, g_law = [g_N + sqrt(g_N^2 + 4 a0 g_N)]/2. Above the line: FAILS.
- **Known answers.** KA1: with K_sf -> K, beta -> 1 and theta read as the Newtonian potential (no separate Newton
  term), the candidate's static P and theta equations are v3s's: K P = a0 g/(a0 + g) and g_N = g^2/(a0 + g)
  (PAPER70, spherical, mu_K = 0). KA2: with beta = 0 (coupling off) the baryons feel only Newton, a_ph = 0.
- **Twins (must bite).** MT1a: drop the -|D theta|^2/(2 K_sf) term; E(y) must turn concave and G1a must report
  gradient instability. MT1b: eps5 = 1 (the phonon law read as the record's law in a_ph alone); G1b's offset must grow
  (double counting of Newton).

### G2 the Solar System and the equivalence principle, with the screen

- **G2a Cassini.** The baryons feel (1 + eps5) g_N in the screened region while photons see the metric only, so
  gamma_eff - 1 = -2 eps5/(1 + eps5) (derived in the lane, sympy). Line (the brief): |gamma - 1| < 2.3e-5.
- **G2b MICROSCOPE.** Line (the brief): |eta| < 1e-15; the record's R541A line 7.0e-15 is reported beside it. Two
  readings of rho_b, both graded: (N) baryon rest mass, m_N n_B, so eta = Delta b x (a_5 / g) with
  Delta b(Ti, Pt) = 8.19e-4 (R541A, from atomic masses) and a_5 the composition-carrying phonon acceleration at the
  test masses; (M) the total mass density, eta = 0 classically. Which reading is the candidate's is a choice.
- **G2c screen residual.** Derive the screened (hedgehog) residual of the phonon force on planets and compare with
  C6P's lines: Earth 8.7e-15, Mars 1.4e-15, Saturn 7.0e-15 m/s^2, at L* = 24, 50, 90 pc. Derive whether Pi = D.P > 0
  in vacuum around a point mass for candidate C (screen bites) and for a Legendre dual of |grad theta|^3 alone (the
  lead says it does not). Twin MT2: gamma_L = 0 (no screen); the planets' residual must exceed the lines by orders.
- **Word.** CLEARS ON PAPER if every G2 line is met by some values of beta, K_sf, a_* with no further choice; NEEDS A
  CHOICE if it needs the rho_b reading, a relation between beta and eps5, or the screen's length in the phonon sector;
  FAILS if no value of the declared constants meets a line. Whether the record's screen results (C6P, QX19, made at
  scale a0) carry to the candidate's sector is stated; if they carry only by an unchecked mapping, that part is NOT
  EVALUABLE and goes to the next lane.

### G3 the phase boundary

- **G3a normal at z = 1100, condensed in galaxies.** For a non-relativistic ideal Bose medium, the degeneracy
  n lambda_dB^3 as a function of specific entropy s (Sackur-Tetrode, n lambda^3 = exp(5/2 - s/k_B) on the classical
  side), and its behaviour under adiabatic FRW expansion (n ~ a^-3, T ~ a^-2). Line: a normal (n lambda^3 < 1)
  medium at z = 1100 can be condensed in a galaxy only if its specific entropy falls between the two. If the derivation
  shows that requires entropy removal and the candidate has no cooling channel: FAILS (this reading).
- **G3b condensed at z = 1100.** Pressureless then needs k(h) dust-like: w(z 3400) <= 0.01 and dust-like by
  z_on >= 5e4 (SLR1 H2). State what k must be, whether the record's W1 wall (one stiffness cannot be cold early and
  inert in galaxy wells; the gap 8.9e6 / 1.2e7) applies to it, and whether the phonon force is then on at z = 1100 and
  on the linear web (SLR1 H5: the law's phantom off on the linear web, F_web <= 0.0048 / 0.0044).
- **G3c hot clusters normal.** Whether shock heating can carry a condensed medium above T_c, and what constant sets T_c.
- **Word.** FAILS if no reading leaves a pressureless medium at z = 1100 and in hot clusters; NEEDS A CHOICE (named)
  if one reading can, given a choice; CLEARS ON PAPER if it follows with no choice. Twin MT3: T ~ a^-1 (a relativistic
  scaling wrongly used); the adiabatic invariance of n lambda^3 must break, so the check has power.

### G4 what fixes a0

- State a0 in candidate C's constants, the value beta a_* = a0/eps5 needs per footing at the Cassini edge, and whether
  a0 = (1/2) c sqrt(G rho_DE) (equivalently Lambda = 32 pi a0^2/c^4) holds as anything but a definition or a
  coincidence; whether a0(z) tracks rho_DE(z). Word: CLEARS ON PAPER only if a0 = (1/2) c sqrt(G rho_DE) follows from the
  sector with no constant set to make it; NEEDS A CHOICE if it holds by setting a constant (named); FAILS if it cannot
  hold. Known answer KA4: (1/2) c sqrt(G rho_DE) with rho_DE = 4 a0^2/(G c^2) returns each footing's a0 to 1e-12.
  Twin MT4: kappa = 1 in place of 1/2 must miss by a factor 2.

### G5 lensing against dynamics (the lead's gate iv; on paper, as a ratio)

- Photons see g_N + g_sf; stars feel g_N + g_sf + a_ph. Candidate C at eps5 = 0 (least harmful), any g_sf >= 0.
- **G5a, the deep overlap (KiDS against SPARC).** Allow the dynamics to exceed the law by at most 0.10 dex (the
  allowance is generous against SPARC's 0.056 rms). Then lens/law <= (10^0.10 g_law - a_ph)/g_law. Evaluate at
  y in {0.003, 0.01, 0.03, 0.1} and take the largest bound. Line: FAILS if that bound sits more than 2 sigma below the
  record's KiDS late-type reading, 1.270 +- 0.207 (canonical) / 1.161 +- 0.189 (alt) x the law (SLR1 H9).
- **G5b, Euclid strong lenses (row 39).** Row 39 reads EQUALS THE LAW (b_med -0.019 / -0.044 with sources at infinity,
  EUC1). Per lens, y_E = pi G Sigma*_mean / a0 from EUC1's per-lens CSV (Salpeter stellar surface density inside the
  Einstein radius). If lensing equals the law, candidate C's stellar dynamics at R_E are g_law + a_ph. Report
  Delta_dyn = log10(1 + a_ph/g_law) at the sample median y_E and its 16-84 % range, and M_lens/M_dyn = 10^-Delta_dyn.
  Reported against EUC16's hold line 0.15 and fail line 0.25 (as a scale, not a verdict of row 39): FAILS if the
  median Delta_dyn > 0.25, NOT EVALUABLE if between 0.15 and 0.25 (no stellar kinematics in the record for these
  lenses), CLEARS ON PAPER if below 0.15.
- Word for G5: FAILS if G5a or G5b fails; else as G5b. Twin MT5: photons also see a_ph; the ratio must return to 1 and
  G5a's word must flip, so the gate's word is shown to hang on the photon coupling alone.

### G6 the SPARC knee (the lead's gate iii; a data grade)

- The record's algebraic SPARC grader (QX8's loader, mask, weights, U grid 0.30-1.20 per galaxy, pooled rms), read
  from `real_research/data/` read-only; the grader is copied into the lane's script, nothing imported is edited.
- Prediction: g = g_N nu_C(g_N/a0) with nu_C(y) = 1 + y^-1/2 (candidate C at eps5 = 0, g_sf = 0; the least harmful
  case); eps5 = 1.15e-5 reported beside it.
- Line: the record's PAPER67 line, rms <= 0.110 and median U in [0.50, 0.80], per footing. Reported beside it: the law's
  algebraic 0.054087 @ 0.52 / 0.053718 @ 0.44 and the exact field's 0.0560 @ 0.58 / 0.0558 @ 0.52. On alt the law
  itself fails this U line algebraically (QX8); G6 alt is graded as frozen and that is said.
- KA6: the record's nu reproduces P4 0.054087 @ 0.52 / 0.053718 @ 0.44 to 1e-4 and the same U. Twin MT6: nu = 1
  (Newton) must fail the line.

## 3. Candidate R (control), words carried

G1 from PAPER70 / Lean (spherical static law); G2 from C6P (margin >= 4.8e7) and minimal coupling (eta = 0); G3 and G4
as the record's rules (the phase boundary would be rule 6 and rule 5's hot branch renamed). Carried, not recomputed.

## 4. Lean

`PA1.lean` certifies the algebraic cores (the P stationarity inversion, the flux identity, the force law from the flux
law, E's convexity, the knee values, the vacuum divergence of P ~ 1/r and P ~ 1/r^2, gamma_eff, the eta bound, the
adiabatic invariance of n T^-3/2, the lens/dynamics ratio below 1, KA4). `PA1_MUTATE.lean` holds a false variant of
each and must fail to compile with an error in each. Compiled as SLP1's run_commands.txt does
(`cd fable_independent_2026/lean_2026 && lake env lean <path>`).

## 5. Files

CRITERIA.md, CRITERIA_SHA256.txt (committed alone with particle_path_a/README.md); then pa1_derive.py (sympy),
pa1_numbers.py (SI), pa1_sparc.py (G6), their .out/.json, PA1.lean, PA1_MUTATE.lean, compile.txt,
compile_MUTATE.txt, run_commands.txt, RESULT.md, AMENDMENTS.md (POST HOC only).

kappa = 1/2 and 5.41 FITTED. Adopts nothing.
