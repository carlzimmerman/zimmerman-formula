# CHQ1 frozen criteria: X, the charge field's quantum, one unit per baryon

Committed alone, before any CHQ1 code or number. Carl's words (2026-12-09): "we need to keep swinging physics", after
"can we figure out what the particle is to get us passing all gates?" and "like clearly defined". The no-particle rule
was removed by Carl on 12-08 for proposals; G7 is still graded as written, with a neutral reading beside it.

Adopts nothing. Changes no gate word. kappa = 1/2 and 5.41 FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt
(1.1312e-10 m/s^2) never pooled. No network: every constant below is a textbook value written here before any run;
any bound or paper that would be needed beyond them is listed in DEPARTURES.md and the lane stops there for Carl's GO.

## 0. The candidate, as frozen

- X: a complex scalar (spin 0), the quantum of form B's cold-dark-energy charge field.
- One unit of conserved X-number per baryon: a shared asymmetry, transferred early by one operator that decouples
  before BBN. Hence Omega_X / Omega_b = c_T m_X / m_p with c_T = n_X / n_b (c_T = 1 for the candidate as stated).
- Targets: the record's share R_rec = 0.1209 / 0.02236 = 5.40698 (F1A B2, as wave 8) and Planck 2018
  (TT,TE,EE+lowE+lensing) R_P = 0.1200 / 0.02237 with sigma from 0.0012 and 0.00015 in quadrature (about 5.364 +- 0.065).
  m_p = 0.938272 GeV.
- The symmetric part annihilates: sigma v >= 3e-26 cm^3/s (or more); couplings are gravity plus the khronon carrier;
  none to SM matter at low energy.
- Wave 8 (CHARGE_TOP Route E) already found that n_X = n_b makes m_X = 5.0732 GeV and called it a renamed fit:
  R = (n_q/n_b)(m_q/m_p), and nothing in the record makes 5 GeV. CHQ1 asks whether anything outside the record can.

## 1. Q1: can m_X be FORCED?

### 1a. Dark-confinement alphabet (frozen, finite, no continuous fit)

X (or its constituents) gets its mass from a dark SU(N_D) whose coupling equals QCD's at a unification scale M_U.

- N_D in {2, 3, 4, 5}.
- n_f in {1, ..., 6} light Dirac fundamentals (masses << Lambda_D; no new mass scale). Pure glue (n_f = 0) has no
  conserved baryon number, so it cannot carry an asymmetry: excluded by construction, printed as a count.
- M_U in {2e16 GeV (GUT), 2.435e18 GeV (reduced Planck), 1.221e19 GeV (Planck)}.
- Boundary coupling, two prescriptions:
  - (S) SM: alpha_3(M_U) from alpha_s(M_Z) = 0.1180 at M_Z = 91.1876 GeV, run with the SM 1-loop b_3 (n_f = 5 below
    m_t = 172.7 GeV, n_f = 6 above).
  - (U) unified: alpha_D^-1(M_U) = 24.3 (the MSSM unified value; listed as a recalled textbook number, DEPARTURE if
    used), M_U = 2e16 only.
- Dark running: 1-loop, b_0 = 11 N_D / 3 - 2 n_f / 3, Lambda_D = M_U exp(-2 pi alpha_D^-1(M_U) / b_0).
- QCD calibration in the same prescription: Lambda_QCD^(1-loop, n_f = 3) from alpha_s(M_Z) = 0.1180 with quark
  thresholds m_b = 4.18, m_c = 1.27 GeV; C_p = m_p / Lambda_QCD^(3).
- Dark baryon mass: m_X = (N_D / 3) C_p Lambda_D (large-N baryon scaling). Second, printed beside: m_X = C_p Lambda_D.
- Spin label: a dark baryon is a boson only for even N_D; spin 0 needs n_f >= 2 (N_D = 2: the flavour-antisymmetric
  diquark; N_D = 4: the spin-0 tetraquark-baryon). Members are tagged SPIN0-ALLOWED or not; the primary count uses all
  members, the spin-0 subset is printed beside.
- Transfer ratio c_T (n_X / n_b), computed (not recalled) by a chemical-equilibrium solver of the SM plus X:
  species Q, u, d, L, e, H (3 generations, massless), X complex scalar; Yukawa equilibrium, hypercharge zero, the EW
  sphaleron 3 mu_Q + mu_L = 0; operators O_B: X <-> u d d (X carries B) and O_L: X <-> L H (X carries L); transfer
  decoupling while sphalerons are on; plus the candidate c_T = 1. Alphabet c_T in {1, c(O_B), c(O_L)}.
- Predicted share of a member: R = c_T m_X / m_p.
- Theory error per member (printed beside, not in the primary count): alpha_s(M_Z) +- 0.0009 propagated, and the
  1-loop vs 2-loop difference in the dark running (2-loop b_1 = 34 N^2/3 - (10/3) N n_f - ((N^2-1)/N) n_f).

### 1b. Mirror / twin route

A Z2 copy of the SM with Higgs vev v' = r v, r in {1, 2, 3, 4, 5, 7, 10}; alpha_3' = alpha_3 above m_t' = r m_t;
twin quark thresholds at r m_q; 1-loop. m_p' = (m_p - 0.045) Lambda'/Lambda + 0.045 r (sigma term 45 MeV scaled with
the quark masses). c_T in the same alphabet. Prints that the twin baryon is a fermion (not the spin-0 X).

### 1c. Words and the look-elsewhere null (K2)

- Lands: |R_member - R_P| <= sigma_P (Planck 1 sigma). With the theory error added in quadrature: printed beside.
- Nulls, same size as the alphabet, 1e5 draws, fixed seed 20261209:
  - N1: log10 R drawn uniform over the members' own [min, max] of log10 R.
  - N2: the target moved, log-uniform in [1, 100]: the fraction of targets hit by at least as many members as R_P.
  - p = P(null hits >= member hits) (N1); N2 printed beside.
- **FORCED**: at least one member lands, the alphabet beats N1 at p < 0.01, and the landing member has zero fitted
  constants (M_U, N_D, n_f, c_T all from the alphabet). **NUMEROLOGY**: a member lands but p >= 0.01, or the landing
  member's theory error exceeds 10 x sigma_P. **NO**: no member lands.
- The same word is given for the mirror route and for the combined alphabet.

### 1d. K1 (planted)

- K1a: an exact mirror (N_D = 3, the same thresholds) returns m_X / m_p = 1 to 1e-12.
- K1b: a planted model with a known ratio (N_D = 4, n_f = 2, M_U = 2e16, c_T = 2) evaluated by an independent closed
  form; the alphabet code must return the same R to 1e-10.
- K1c: the equilibrium solver returns the textbook SM B = (28/79)(B - L) with X decoupled.

## 2. Q2: does X stay smooth inside galaxies?

Rule 6 (adopted 2026-11-29): in a slow system the cold component IS the law's own halo inside R_3. X can be that only
if it behaves as a field obeying the law's layout, not as particles that make their own halos.

Criteria at galaxy densities (rho = 0.01 and 0.1 Msun/pc^3; sigma_v = 30, 100, 200 km/s), computed:
- de Broglie wavelength h / (m_X v) vs the kpc scale; Jeans length of a field of mass m_X.
- Occupation number n lambda_dB^3 (coherence needs >> 1); the largest mass that condenses, m_c = (rho h^3 / v^3)^(1/4).
- Fine-grained phase-space bound: the primordial occupation of X after kinetic decoupling at T_kd in {1 MeV, 1 GeV}
  (Liouville: coarse-graining can only lower it).
- Self-interaction: a dark baryon's geometric cross-section ~ 4 pi / Lambda_D^2 at the member nearest 5 GeV; sigma/m
  vs the Bullet / halo-shape line 1 cm^2/g (recalled order of magnitude, a DEPARTURE if it decides a word).
- **SMOOTH**: occupation >> 1 and the condensate window contains m_X at every row. **WINDOW TOO NARROW**: some rows
  only. **CLUMPS**: none.

If CLUMPS: grade G10a with X halos added (the PD1 faithful grade, QX8 loader, KLP2 statistic as SOC1 imports it,
Upsilon refit over the grid). Per galaxy M_X,200 = 5.41 x M_b(Upsilon) (the floor: the charge its region brought,
detected baryons only), NFW with Dutton & Maccio (2014) c(M) at z = 0 (log10 c = 0.905 - 0.101 log10(M / 1e12 h^-1),
h = 0.674; recalled, DEPARTURE), and a uniform sphere out to r_200 as the generous floor. Two readings, both printed:
(i) faithful: the law sources on all mass, g = nu(g_N,tot / a0) g_N,tot with g_N,tot = g_bar + g_X;
(ii) X outside the law: g = law(g_bar) + g_X. Report rms, mean, massive rms/mean against KLP2's line, and the
double-count offset (mean of log g_obs - log g_pred).

## 3. Q3: the 17-gate card for form B + X, both footings, never pooled

Words come from the record's form B card (FRZ1 CLOSURE_SHEET / RVL1 REC "form B") except where X changes the input.
- G0 (via G0b): Q1's word: FORCED -> PASSES for G0b; otherwise FAILS (5.41 renamed to m_X FITTED).
- G7 as written ("no dark-matter particle"): FAILS if Q2 says CLUMPS or WINDOW TOO NARROW; neutral tally drops G0,
  G2, G7, G15 (RVL1's convention).
- G10 (via G10c): X adds mass, so G10c cannot improve: carried FAILS; the HUD and AGC 114905 offsets with X added are
  printed. G10a printed as computed in Q2.
- G12 (DR4 Milky Way curve): if X clumps, the MW gets an X halo of >= 5.41 x M_b; the record's grader is not rerun
  here, so NOT GRADED, with the X halo's Newtonian v at 8 and 20 kpc printed beside.
- G11a, G13a: X clusters as a collisionless component, so the cold share is moved, not created: JLS1's (e2) family.
  JLS1's harness is live (heavy); CHQ1 does not rerun it. Word NOT GRADED here; handed to JLS1 as a shape proposal
  (NFW of the region's share) in the hand-over note.
- G1, G3, G4, G5, G9: X couples by gravity only, local density ~0.4 GeV/cm^3; carried, with the solar-system mass of
  X inside 50 AU printed.
- G8 (health): X is a canonical scalar with positive kinetic term: carried.
- G14 (CMB): X is cold dust from BBN on with the same share: carried; N_eff from the transfer sector computed (the
  operator decouples before BBN; any light dark state left over is listed).
- G2, G6, G15, G16: carried.
- Side checks (information, not gates): direct detection at 5 GeV (which couplings must vanish; whether a loop of the
  transfer operator reintroduces one: O_B gives a nucleon coupling at one loop, estimated in units of the operator
  scale); collider bounds on the transfer operator are a literature lookup (listed, stop for Carl's GO).
- K0: X with zero clustering (layout = rule 6's) returns form B's card exactly.
- MUTATE: rerun Q1 with alpha_s(M_Z) = 0.1180 x 1.1 and Q2's G10a with M_X x 10: the words must be able to move.

## 4. Compute, disk, memory

Seconds of CPU; peak RSS < 4 GB (SPARC loader only). Every stage checks free disk first and waits while < 15 GB,
resuming above 20 GB (no swap condition); SIGTERM exits cleanly (each stage writes its JSON atomically). No git gc,
git maintenance untouched.

## 5. By-hand guess (before any number)

- Q1: **NUMEROLOGY or NO**. Lambda_D is exponential in alpha^-1/b_0: the alphabet spans ~20 decades in m_X, so a
  1 sigma window of 0.005 dex is hit by chance or not at all, and alpha_s's own error moves each member by ~5 %, ten
  times the window. Mirror: m_p'/m_p grows like r^0.2-0.3, so 5.36 needs r far above 10: NO.
- Q2: **CLUMPS**. At 5 GeV the occupation number at galaxy densities is ~1e-30 and condensation needs m <~ 1 eV.
- G10a with X halos: FAILS on both footings, double count +0.2 to +0.5 dex.
- Card as written: G0 FAILS, G7 FAILS, G12 likely FAILS (graded NOT GRADED here): 8/5/2 + 2 NOT GRADED, or worse;
  form B + X does not beat form B.
