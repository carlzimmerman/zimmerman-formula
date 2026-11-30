This lane adds a new constant: v_*, and the shape of the function B (q, and s0 for the smoothed q = 1 member).

# NEON06 CRITERIA: triage of "dark-sector conformal repulsion" (frozen before any script or number)

Written by Claude (Opus) on a proposal from Gemini's model "Neon" (its third reply). This is not Neon's own work.
Neon's estimates are not taken as given: every relation below is re-derived in `neon06_derive.py` (sympy) and every
number in `neon06_numbers.py` (numpy, SI). Cold dark energy is a gravitating field component, never a particle.
Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, run side by side, never pooled. kappa = 1/2 and 5.41
FITTED. Adopts nothing. Nothing here will say the data favour the framework or LCDM.

## 1. The construct under test

- Drop H1 and H3. The law's polarization P lives on AEK1's independent kinetic frame u
  (`closure_2026_11_28/AEK1_aether_kinetic_law_frame/`): L ⊃ P^m a_m^(u) - W(K|P|), with W fixed by the simple-mu law
  (4 pi G J'(a) = a0 a/(a0 + a)).
- The clock tau is the single cold carrier, with ONE constant stiffness mu_K >= 8.89e6 per Mpc (W1 BBN line). No switch.
  mu_K = 8.89e6 per Mpc is used everywhere (the least stiff allowed value; larger mu_K only strengthens a ghost term).
- Dust term made conformal to the law's amplitude: L_d = (mu_K^2/2K)(C Q - 1)^2, C(p) = 1 - (v_*^2/c^2) B(p/a0),
  B convex, nondecreasing, B(0) = 0. Baryons, photons, gravitons minimally coupled.
- Normalisation: FLH1's (L1, L5): the clock's charge density is rho_d = mu_K^2 w~/(4 pi G), w~ = c^2 (C Q - 1), so the
  Jeans length is exactly 1/mu_K. The frame term is (1/(4 pi G))[p a - W(p)], p = 4 pi G |P| = K|P|, so that
  g = g_N + p in spherical symmetry.
- Assumption carried from the brief: the frame stands, a^(u) = the local total field g. AEK1's central fold, its
  mode-speed window (s_gal <= s <= s_web, open only for low-mass cells, empty at the strict web line), c14 = 0 (a
  tuning) and the strong coupling at a = 0 are INHERITED UNSOLVED and are assumptions here, not results.

## 2. Family scanned (frozen)

- B_q(s) = s^q / q with q in {1, 1.1, 1.25, 1.5, 2, 2.5, 3, 4, 6, 8} (q = 1 is B = s, with a cone at P = 0).
- Smoothed q = 1: B(s) = sqrt(s^2 + s0^2) - s0 with s0 in {1e-4, 1e-3, 1e-2, 0.1, 0.3, 1}.
- v_* on a log grid from 1e-3 to 3e5 km/s, 0.025 dex steps.
- The supremum over the family is also computed in closed form at each radius for B = s (Section 4 bound), because
  B'' >= 0 can only lower the outward force (to be checked by the derivation; if the derivation contradicts this, the
  closed form is reported only).

## 3. Cells and inputs

- z = 0. Cells log M_b 9.0 (LSB dwarf), 9.4, 10.45, 10.9, 11.5. Both footings.
- Cold dust in Phase 1 at the record's reference layout: RRG1's C_R (FZS1 / FRZ1 NFW, Duffy concentration, Delta_ta(z),
  truncated at r_ta), the layout behind FLH1's M0 s_k. Reconstructed here from the halo model's formulas; it must
  reproduce RRG1's C_R(<R_k) (KA2). R_2, R_3, x_ta, X_s, demand from `rrg1_budget.json` (read only).
- Baryons. Record's resolved model (PAY1 BR-b, NEON02): Plummer, b = 0.3 r_M, for 9.4 / 10.45 / 10.9 / 11.5 (primary);
  brackets point mass, b = 0.1 r_M, b = 1.0 r_M (reported). LSB dwarf (9.0): Plummer b = 1.5 r_M, whose peak
  g_b = (2/3^1.5)(r_M/b)^2 a0 = 0.171 a0 < 0.2 a0 everywhere (primary); bracket b = 2.0 r_M (0.096 a0).
- Radii 0.01 r_M <= r <= r_ta on a log grid (800 points). Dust-dominated means g_d(r) >= g_b(r) (Newtonian fields of
  the reference dust and the baryons).
- KiDS lines: H9 (SLR1 REQUIREMENTS.md, census A.R18, B.R28): isolated lenses <= +0.05 dex excess over the law at
  100-300 kpc; late types 1.270 +- 0.207 (canonical) / 1.161 +- 0.189 (alt) times the law, flat 30 kpc-1 Mpc. KRR1
  (`closure_2026_11_24/KRR1_kids_large_radius_reread/krr1.json`, form A, corner "c only", EMR1 masses, no neighbour
  term): data/law amplitude A +- sigma in G100, G200, G300, G1M (0.5-1 Mpc), G3M (1.4-2.6 Mpc). A model with ESD ratio
  r to the law passes a group iff |A - r| <= 2 sigma.

## 4. The tests and the lines

### 4.1 Health (both footings)

- Derive (sympy) the Newtonian reduction, the P equation with the dust's screening term, and the quadratic kinetic
  matrix of (d_t delta v_u, d_t delta theta) with P eliminated exactly (it is auxiliary) and delta Phi eliminated by its
  constraint, for a WKB mode of wavenumber k on a static background (flow terms dropped).
- Report Neon's W_eff (at fixed charge) and the action's kinetic matrix (at fixed clock variable) separately.
- Graded: the kinetic matrix must be positive definite for every k > 0 at every radius on (a) the Phase 1 solution and
  (b) a cleared region (w~ = 0, the law on the baryons only), and at (c) FRW (s = 0).
- Also checked: the dust's own sector (c_s^2 = w~ must be > 0 wherever N_d > 0), and the sign of w~ inside a static
  cleared region of a single-valued clock.
- **HEALTHY** if at least one configuration (v_*, B) with max_r R(r) >= 0.1 (a barrier at least a tenth of gravity
  somewhere inside r_ta) passes (a)-(c) in every cell.
- **HEALTH FAILS (name it)** if every such configuration fails (a), (b) or (c) somewhere. Name the term.
- v_*,ghost(B) (the largest v_* passing (a)-(c)) is reported per cell.

### 4.2 Nucleation (the deciding test)

- At each radius, with P from the screened equation and the reference dust, the signed ratio
  R(r) = (outward barrier force -v_*^2 dB(s(r))/dr) / (inward total field g = g_N + p).
- Clearing can start at r if, for some (v_*, B) in the family, R(r) > 1 there AND the hill height H of
  Phi_eff = Phi + v_*^2 B over the contiguous interval with R > 1 that contains r is at least sigma^2 = g r / 2 at that
  interval's inner edge (the dust's own kinetic scale). The local-only reading (R > 1 alone, the brief's ratio) is
  reported beside it.
- Per cell: **DEADLOCK** if clearing cannot start at any dust-dominated radius. If it can start at baryon-dominated
  radii only, the word stays DEADLOCK with the named radius r_c (the largest such radius), compared with R_3 and with
  r_bd (where g_b = g_d). **CLEARS (where)** if it can start at some dust-dominated radius: name the radii, inside or
  outside R_3. **NO VERDICT** if a known answer fails, or if the solver fails on more than 1 % of grid points.
- Per footing: DEADLOCK if all five cells read DEADLOCK; CLEARS (cells named) if any cell reads CLEARS.
- General bound: derive a v_*-free, shape-free upper bound on max over (v_*, B) of R(r) from the screened equation, and
  check numerically that no grid value exceeds it where it is finite.
- Reported: the same max with the health constraint applied (only configurations passing 4.1 at that cell).

### 4.3 Phase 2 endpoint (static estimate)

- r_eq(v_*, B): the outermost radius where the dust-free barrier (law on the baryons only, no screening) equals gravity.
  KA: Neon's r_eq = (v_*^2/a0)^(1/q) r_M^(1-1/q) for a point mass in deep MOND.
- Static Phase 2: the reference dust inside r_eq moved into a shell of uniform density on [r_eq, 2 r_eq] (brackets
  [r_eq, 1.2 r_eq], [r_eq, 4 r_eq]); reference dust outside r_eq unchanged; P from the screened equation everywhere with
  g_N from all Newtonian mass (baryons and dust); law reference = the law on the baryons alone (form A). ESD by
  projection of the 3D densities. Bracket (reported): Sigma floored at the cosmic mean cold density beyond r_ta.
- Lines on the KiDS cells (9.4, 10.45, 10.9 for H9; 10.9 for KRR1): ESD ratio r at 100 / 200 / 300 kpc <= 10^0.05;
  r at 30, 100, 300, 1000 kpc within 1.270 +- 2 x 0.207 (canonical) / 1.161 +- 2 x 0.189 (alt); KRR1 |A - r| <= 2 sigma
  in G100, G200, G300, G1M, G3M (r at 0.5-1 and 1.4-2.6 Mpc: log-mean of 5 log-spaced radii).
- Per footing: **NOT REACHED** if the nucleation word is DEADLOCK (the shell is then a conditional reading, reported,
  not the word). Otherwise **SHELL PASSES** if some (v_*, B) passes every line in every KiDS cell, **SHELL FAILS KiDS**
  if none does.
- Reported: the v_* the KiDS window needs (per q), r_eq >= R_3 needs, and Sigma = 4 pi G rho_d v_*^2 / a0^2 at the
  reference dust density at 10 kpc and at R_3 for those v_* (does the v_* that KiDS needs screen the law in the galaxy?).
  Also the cold mass left inside R_3 against the SPARC-shape line 0.345 / 0.215 of demand.

### 4.4 Cosmology and inheritance (reported, no word)

- Sigma at recombination (z = 1090, mean cold density) and at the forest (z 2-3, mean and delta = 1-10) for the v_*
  values found above.
- Barrier on the web's dust at the forest scale: ratio of barrier force to gravity for a mode at k_h = 1.5-1.9 h/Mpc
  (NEON04's R_v = 1 scale), z 2-3, delta = 1, with s on the web bracketed by AEK1's web line (p/g_N = 0.03677) and the
  law fully on (NEON04: AEK1's law is on at forest scales).

### 4.5 Lane word (per footing)

- **DEAD ON PAPER** if HEALTH FAILS, or the LSB dwarf cell (9.0) reads DEADLOCK (Phase 1 there is FLH1's M0, which
  FAILS AT SPARC SHAPE), or the endpoint word is SHELL FAILS KiDS.
- **CANDIDATE SURVIVES TRIAGE** (a candidate, not a result; the 1D evolution is then the next step) if HEALTHY, CLEARS
  inside R_3 in all five cells, and SHELL PASSES.
- **NO VERDICT** otherwise, or if a known answer fails, or if neither wrong twin flips a word.

## 5. Known answers (all must pass, else every word is NO VERDICT)

- KA1: v_* -> 0 gives K|P| = a0 g/(a0 + g) at every radius (relative 1e-10) and the plain simple-mu law.
- KA2: FLH1's gathered cold part. The reconstructed reference layout reproduces RRG1's C_R(<R_k) in FLH1's 12 cells
  (9.4, 10.45, 11.5; z 0, 0.3; k 2, 3) to 1e-6 relative, hence FLH1's printed M0 range s_k 0.780-1.704 (canonical) /
  0.708-1.539 (alt).
- KA3: Neon's screened equation for q = 2, |a|/a0 = s/(1-s) + Sigma s, from the Lagrangian (sympy, residual 0); the
  dust's potential Phi_eff = Phi + v_*^2 B (sympy).
- KA4: Neon's r_eq formula (q = 1, 2) reproduced numerically for a point mass when r_eq >> r_M (1 %).
- KA5: at v_* = 0 the kinetic matrix reduces to AEK1's: the frame's |a|^2 coefficient C_law = 2 a0^2/(a0 + a)^2 (= 2 at
  a = 0), with the spin-0 combination proportional to C/(2 - C).
- KA6: SI check r_M(10.45, canonical) = 6.4783 kpc; a0/mu_K evaluated by hand.

## 6. Wrong twins

- MT1: the sign of v_*^2 flipped (C = 1 + (v_*^2/c^2) B): attractive, anti-screening. Required: its barrier force is
  inward wherever s decreases outward, and it reads DEADLOCK in every cell with no clearing start anywhere.
- MT2: screening removed from the P equation (Sigma -> 0 there, barrier kept): Neon's unscreened picture. Required:
  CLEARS in every cell.
- At least one twin must flip the frozen nucleation word in at least one cell (else NO VERDICT).

## 7. Priors (before any number)

HEALTH FAILS 85 %. Nucleation DEADLOCK in the dust-dominated region 75 %, with a baryon-dominated start in the
high-mass cells 60 %. LSB dwarf DEADLOCK 85 %. Endpoint, conditional reading, SHELL FAILS KiDS 80 %. Lane DEAD ON PAPER
85 %.

## 8. What I had seen when writing this

- Read: AEK1 RESULT.md; FLH1 RESULT.md and flh1_numbers.py; RRG1 RESULT.md and rrg1_budget.py, and four rows of
  rrg1_budget.json (10.45 k3 both footings, 9.0 k3 both, 11.5 k3 canonical); SRH1's srh1_lens.py and srh1_hm.py prefixes;
  FRZ1's frz1_hm.py prefix (halo_basics_z, Duffy c, Delta_ta); CFG556's h, Om, FB, RHO_M lines; NEON02 RESULT.md and
  its Plummer lines; NEON04 RESULT.md; `neon_push/02_RULED_OUT.md` sections 2.1, 2.4-2.7; SLR1 REQUIREMENTS.md H-lines;
  census A.R18 and B.R28; KRR1 RESULT.md and form A's grades (UNCORRECTED, CENTRAL, c only) in krr1.json.
- Back-of-envelope estimates made in my head before freezing (not lane numbers): a0/mu_K ~ (0.57 km/s)^2; a ghost-like
  mixing term mu_K^2 v_*^4 B'^2/a0^2 ~ 1e9 at v_* = 100 km/s; Neon's r_eq inverted for r_eq = 300 kpc at log M_b 10.45
  gives v_* ~ 930 km/s (q = 1) and ~ 6300 km/s (q = 2); the law acting on 60.5 M_b of Newtonian mass gives sqrt(60.5) ~
  7.8 times the law in deep MOND; Sigma at the cosmic mean ~ 2e-16 (v_* in m/s)^2; a crude outer-NFW bound on the
  ratio of about 0.2-0.5; for q = 1 the web ratio ~ v_*^2 k / a0 ~ 1 at v_* = 1000 km/s at the forest scale.
- Not read: NEON03A (another session's), NEON05.
