# FINAL_CLOSURE_2026_12_12 — the puzzle, assembled

Status at freeze: waves 1–7, 45 lanes committed under `qwen_4_push/AGENTS_2026_12_12/`.
This file states the closure: the tally, the proved-impossible set, the Lean-certified
index, the one-number theory statement, the owner decisions, and the corrections roster.
It changes no gate word, adopts nothing, and is checked by `check_final_closure.py`.
Termination line: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings
never pooled; adopts nothing; changes no gate word.

## 1. The tally (frozen, never edited)

Adopted: **10 PASSES / 4 FAILS / 2 NOT DECIDED / 1 NO-GO = 17 rows** (literal-frozen reading
prints 10/5/2 beside it; never pooled). Passes: G1, G3, G4, G5, G6, G7, G8, G9, G12, G14.

## 2. The ceiling (QW5_PACKAGE, 512 subsets enumerated)

- **Witnessed maximum: 10/17** — no item moves a row without a postulate, a datum, or an
  owner decision. **No zero-cost path exists.**
- **Reachable maximum: 14/17** (14 PASSES / 1 FAIL G10c / 1 NOT DECIDED G16 / 1 RETIRED G2 /
  0 NO-GO). Price: 3 postulates (P_EX, P_DON, cluster-U dynamics), 3 owner decisions
  (G0b target re-read, G11a supply reading, D15 retirement), 1 data wait (D15), 5 conflicts.
  Eight subsets reach it; all contain {TERM, G0B_READ, G11A_READ, D15_RETIRE, CLUSTER_U}.
- Variants: strict-I2 (record table as the post-hoc fit it is) = 13/17; convention B (every
  sub-row must pass) = 12/17 with 4 NOT DECIDED.

## 3. The proved-impossible set {G0b, G2, G10c, G11a}

- **G10c — unreachable by every one of the 512 subsets.** Positive-cusp carrier 55.0x/53.1x
  (45.9x/43.5x with q2<0); f = 1 ceiling 1.444x short (41.89% vs 60.5%); aperture bound
  50.31% = 1.203x short; the LSB clause 0.322/0.359 dex untouched. No mechanism outside the
  positive-cusp class exists in the record; every candidate is a dead door.
- **G0b — conservation-impossible as frozen.** D_3 >= 1 needs 8.9683 M_b (can) / 9.8998 (alt)
  against the 5.41 M_b share: 1.657726x / 1.829908x. Reachable only via a target re-read
  plus the term; the two clauses differ by exactly C_law/share (RECORD_FIXES R1).
- **G11a — impossible under the universal reading** (m_min 0.836789/0.787286 vs ceiling
  0.7800433013 = 1.0728x/1.0093x); the W1 table reading's ceiling is 1.6115852635 and the
  table's own demand 0.214632096 uses 49% of A. The conflict is reading-dependent; the
  missing datum is a measured depletion d >= 0.5957795496 (D1) or >= 0.3172873259 (D3).
- **G2 — no PASS without an unconstructed G8-healthy shape** (class C_M reachable set
  [1, 1.147] misses the canonical floor 1.1614 by 0.0144; 0/5 dynamics witnesses). Its only
  other route is retirement: a registered post-DR4 D15 landing LAW_FIRST_EXCLUDED at 3
  sigma_b — live, not triggered (DR4 label UNDECIDED, 0.38 sigma/0.60 sigma from the anchor).

## 4. What is derived, and Lean-certified

- Wave-5 independent audit: **663 theorems audited, 0 mismatches** (VERIFY_LEAN_A: 7 lanes,
  343 theorems, 0 mismatches; VERIFY_LEAN_B: 7/7 lean lanes match, 320 theorems, 3 bridge
  declarations under exactly [propext, Classical.choice, Quot.sound], 0 sorry).
  VERIFY_NUM: 287 numbers, 280 MATCH, 7 DIFF (6 findings; the one REPORT-only rescale
  1.7675826 is the owner's), 30/30 JSONs match, 9/9 criteria first-pass.
- Subsequently landed lanes, each certified in its own commit: SHORTTIME 23 theorems
  (64/64 axiom sets exactly standard, 0 sorry; T* = 0.1076/0.1178 tau = 5.92/5.62 Myr > 0;
  the CHAIN5 step is now a standard PDE theorem, one Mathlib construction left); J_FORM 16
  theorems (symmetriser impossible on the full symbol; constructed on C^4/ker G; certified
  zero s-hat* = 0.059993205664449906); S2B_MULTID 150 theorems (S2b closed for d = 1,2,3,
  ball/cube/bounded measurable); CAUSTIC_TRANSPORT (distributional transport identity);
  B7_LAMBDA (Lambda > 0 structure: r_h = 2.027793946, r_c = 16.217354833, kappa_h =
  0.236434406, kappa_c = 0.050255605; clock regular across either horizon);
  Q2NEG (N1 proved {q2<0} intersect {Q_u>=0} = empty; a q2<0 member passes the battery);
  CARRIER_STATIONARY (the member is a stationary configuration of F[C,Q]);
  HEALTH_SCREEN (healthy H = {0<alpha<2 and (eps>0 or eps<-2/3)}; (0,0) degenerate).
  Machine checkers: GATE_PATHS 7/7 twins fail, 4/4 controls pass; PACKAGE 10/10 twins fail,
  6/6 controls; ACTION_TERM 12/12 PASS checker, 6/6 twins fail; RECORD_FIXES 5/5 twins,
  3/3 controls, exit 0.

## 5. The theory, in one number

  a0 = c H_Lambda / Z,  Z = sqrt(32 pi / 3) = 5.78881,  a0 = 9.3603e-11 m/s^2 (canonical),
       a0 = 1.1312e-10 m/s^2 (alt). Kappa = 1/2 is the ONE free number; Lambda is an input.

The pi-content of "32 pi" is Einstein's 8 pi, not strong-force geometry: k05 H1 FAIL — every
Schwarzschild-de Sitter horizon has A Lambda <= 12 pi (max 37.699068; BH horizons <= 4 pi),
a horizon at R* sqrt(Lambda) = sqrt(8 pi) = 5.013257 needs M sqrt(Lambda) = -18.492852
(negative mass), and the SdS hole whose surface gravity is a0 is near-Nariai (r_b sqrt(Lambda)
= 0.90523, A Lambda = 10.2973, M/M_Nariai = 0.9870). The one convention-free number is
1/kappa^2 = 4 (vacuum energy density = 4 a0^2/G). The one-half can only come from dynamics —
which the present action class does not supply (k01-k04).

Dark energy: a0(z) = sqrt(rho_DE(z)/rho_DE(0)) -> 1.01 / 0.87 / 0.74 at z = 1 / 2 / 3 on a
DESI evolving-DE background, vs rival rising 1.79 / 3.03 / 4.56 and LambdaCDM 1.00.
Strong force: no prediction exists in the record. The 32 pi^2 instanton/Euler reading is
closed (k05); N = 3 is parity-forbidden (gauge instanton number x Dynkin index of the 16 is
even); the QCD-vacuum scalar bridge is a candidate with explicit non-claims (no absolute
QCD vacuum energy); the two-condensate transmutation failed (scheme-dependent 0.39-1.15).
Any public claim that the framework "predicts the nuclear strong force" is unsupported.

## 6. Owner decisions (the only non-derivable moves)

| decision | buys | costs |
|---|---|---|
| G0b target re-read (resolve R1's two clauses) | G0b reachable | 1 clause + the term |
| G11a supply reading (table S = 0.2484 vs universal F = 0.5618) | G11a passes | 0 postulates |
| D15 retirement registration | G2 + G15 | 0 postulates, data wait |
| Adopt S_Sigma = int dtau int dx 4 pi x^2 J_s d_x theta (P_EX + P_DON) + cluster-U dynamics | G0b + G13a | 3 postulates, Delta p = 0.039805/0.041560 on G8, 5 conflicts |

## 7. Corrections roster — R1–R16, none applied

`QW5_RECORD_FIXES/CORRECTIONS_2026_12_12.md`: 16 items, 15 VERIFIED + 1 CONTRADICTED,
0 FAILED; 19 proposed diffs as text. Headlines: R1 G0b's two clauses; R2 the parent-
aggregation tension; R3 THEORY.md's shell bracket is the energy, not the Lagrangian
(EL residual 3.125477 = 2c/X^2); R4 the 1.3% stale C_law_fold constant; R6 the 1.7675826
LENS rescale; R7 S14B O2's correction; R8 A4's eta = 10 zeros are real; R9 the l=0/l=1
factor-3 inconsistency; R14 is CONTRADICTED and its patch is proposed DECLINED (the printed
F[C,Q] EL is already the radial equation; FD residual 4.7e-11).

## 8. What this is, plainly

A dark-sector effective theory with one free number and no dark-matter particle: a0 is half
the gravitational free-fall acceleration at the dark-energy density, the galactic law is a
consequence, and the dark mass is the scalar's stress-energy. It is not a theory of
everything: Lambda is an input, the inertia mechanism's covariant completion is unbuilt,
N = 3 is a parity obstruction, and the SM mass sector is decoupled. The 17-row ledger closes
at 10 witnessed passes, a proved-impossible set of four rows, and a reachable 14/17 whose
price is stated in section 6.

## 9. In flight at freeze

Seven lanes: LENS_Q2, WALLOFF2, TAU_DEFECT, G8_SHAPE, CLUSTER_U_DYN, QCD_DE_JOIN,
STRONG_AUDIT. Their results, when committed, attach to this ledger; none can move a word
above 14/17.

## 10. SUPERSESSION (same day, later): the ceiling drops to 13/17

Two lanes landed after sections 1–9 and kill two reachable items.

- **QW5_G8_SHAPE (1f9dcb7b8f): NO-GO (scoped).** Of 672 graded members of the enumerated
  r_e shape family, **zero pass all five sub-tests on either footing** (joints P1^P2b = 0,
  P1^P2b^P3 = 0, P4 = 0). The in-band shape exists (`din` tanh, c = 2: S4 1.1625/1.2194,
  chi2 7.398/8.610) but fails P2b/G8c/SFR1; the G6-reaching G8-healthy shape exists
  (`step`, c >= 3) but misses the band by 0.061-0.165 in S4. O1 is shape-independent.
  **G2 therefore has no PASS route: D15 retirement is its only future.**
- **QW5_CLUSTER_U_DYN (2589cd6c97): NO-GO (scoped).** The G13a U-shape is not formable by
  the record's dynamics (alpha_req 0.75/0.60 > alpha_hold 0.15/0.30, disjoint both
  footings; f_need 1.84/2.03 > 1 against FDP1's ceiling; seven mechanisms searched, all
  fail). The profile also breaks four keys even at alpha = 1. **G13a has no framework
  realization.**

**Consequence for the decision package.** Item I5 (cluster-U dynamics) is dead. The
reachable maximum is now **13/17**: 13 PASSES / 2 FAILS (G10c, G13a) / 1 NOT DECIDED (G16)
/ 1 RETIRED (G2) / 0 NO-GO. Price: **2 postulates (P_EX, P_DON) + 3 owner decisions (G0b
target re-read, G11a supply reading, D15 retirement) + 1 data wait (D15) + 5 conflicts**.
The witnessed maximum stays 10/17; no zero-cost path exists. Sections 2 and 6 are read
through this section wherever they say 14/17 or price cluster-U.

**Wording correction (QW5_STRONG_AUDIT, 98b75baa12).** Sections 4-5 above say
"instanton/Euler" where they should say Euler alone: 32 pi^2 = (8 pi)(4 pi) is the 4-D
Euler normalisation (int E4 = 64 pi^2 = 32 pi^2 chi, chi = 2); the Yang-Mills instanton
action is **8 pi^2**, not 32 pi^2. The instanton enters only the N = 3 parity no-go
(index = l(16)*k = 2k, T(16) = 2). The audit's sentence stands: the framework makes **no**
specific theoretical prediction about the nuclear strong force; a blurb claiming otherwise
is UNSUPPORTED. Also from the same audit: the dispatch value M(R*) sqrt(Lambda) = -4.87
quoted in my lane brief was wrong; the record's own number is **-18.492852**, which is what
the FINAL_CHECK/k05 captures print.

## 11. SUPERSESSION 2 (same day): the D15 route is closed on DR4 data

QW6_DR4_COMPANION (16d8924900) and QW6_D15_PROTOCOL (78717143d7) both landed.

- **The companion screen does NOT break the floor** (word: NOT BREAKABLE, direction AWAY):
  sigma_b = 0.0629/0.0572 at every multiplicity tier (T0, T0R, T1, T1R); (b) is a rung
  spread 0.0800/0.0600, and (b) <= 0.020 needs spread <= 0.040 (50%/33% cut); multiplicity
  is common-mode and cancels; the RUWE screen RAISES (b) by +0.0100 (wrong sign). Even at
  (b) = 0.020, sigma_b = 0.0515/0.0526 -> 3 sigma is 6.47x/4.62x the anchor gap; a landing
  at the measured value needs sigma_b <= 0.00797/0.01140 (35.5x/18.2x pairs).
- **The epoch protocol is NOT REACHABLE** at DR4 sample size: E1 sigma_b 0.0370/0.0342 at
  f = 0.05 (target <= 0.020); N >= 30,000-40,000 plus a bias-free level estimator needed,
  and even then 0.0245/0.0257 at 5% residual triples; the pair-frame anisotropy is exactly
  scale-blind (zero gamma information).
- **Consequence: G2 cannot be retired on DR4.** Today's reachable maximum drops to
  **12/17**: 12 PASSES (the ten plus G0b via the target re-read + the term, G11a via the
  table reading) / 3 FAILS (G2, G10c, G13a) / 2 NOT DECIDED (G15, G16); price **2
  postulates (P_EX, P_DON) + 2 owner decisions**. The 13/17 of section 10 is conditional on
  a DR5-scale sample and is NOT reachable today. One nuance kept: at the 250-500 pc shell's
  own sigma_sys(b) = 0.0200 the alt footing reads 3.62-3.92 sigma (canonical 2.984, 0.02
  sigma short) — the alt-side retirement is a live, footing-specific possibility, not a
  canonical one.

## 12. SUPERSESSION 3 (same day): the phantom fossil is dead; S2b on R3 modulo named steps; G11a donor funding closed

- **QW6_PHANTOM_HEALTH (1192dcbfd9): NO-GO, hard stop, no data graded.** The rule has two
  horns: c_s^2 < 0 gives amplification exp(k eta |c_s|) with no k that stops it — E <= 1
  needs k_max <= 2.3959e-4 Mpc^-1 (4.17 Gpc, 5.6 decades below the 10 kpc well,
  k_gal/k_max = 4.174e5); c_s^2 >= 0 gives no pooling mechanism at all. The join does not
  even supply c_s^2 < 0 (its adiabatic c_a^2 is negative on both sides and positive in
  [0.640, 1.414] above). **The fossil rule dies, and with it the second-scalar central-mass
  route for G10c.** G10c's remaining doors: QW6_SLACS_SERSIC_IMF (running) and
  QW6_HUD_ENV_JEANS (not yet dispatched).
- **QW6_S2B_R3 (4020eb8552):** `exists_unique_R3` PROVED MODULO {TightOn,
  ExhaustionLimitInClass}; E1 (`el_of_min`, the theorem DRV1 A23 found missing) and E2
  proved outright; the physical `div(mu(|grad u|/a0) grad u) = 4 pi G rho` form and the
  coefficient identity 2c/a0^2 = 1/(4 pi G) proved; E4 uniqueness unconditional; the
  pointwise deep-MOND decay named open. 56 audited theorems, standard axioms, 0 sorry.
- **QW6_GATE_SCOPE (fca8f30938):** Test 1 VERIFIED (deficits 0.185/0.223 endpoints; medians
  0.3221/0.3590; rescale 65.33%/59.86%; fixed-seed bound M = 34/16/70 < 100; FRD1 0 exact
  AGC matches; **SLACS carries the opposite sign — a repair moves the HUD median -0.4221 ->
  -0.6916**). Test 2 G11a NO-GO on every realistic catalog (56/64 at z = 0.3, 64/64 at
  z = 0; cut 952.36/7000.34 Mpc^3, 12x the worst pair, growing under refinement). Donor
  funding at the fixed donor radius is closed; only the critical-reach-vs-horizon lane
  (QW6_DONOR_REACH_MINCUT) remains.

**Card effect:** 12/17 unchanged. G10c's theory routes are now exactly two (Sersic,
HUD predictors); G11a stays a data/reading row (the local allocation is not fundable);
G13a rests on the filament/WHIM lane alone.

## 13. SUPERSESSION 4 (same night): BBN excludes constant mu; a0(z) linear growth is cosmetic; Boltzmann still partial

- **QW6_EPOCH_BBN_AUDIT (b51f03ce54): BLOW-UP CONFIRMED; p_min computed.** rho_stiff/rho_rad
  at z = 3e8 is **6.697660602640e7**; Delta N_eff **4.989224458875e8** — constant
  mu = 198/Mpc is excluded. The suggestion's p_min = 1 threshold is refuted: the exact
  minimum is **0.5720121696** (carrier exponent -4.856) at z = 3e8 and **0.6188596588**
  (-4.762) at the strict 1 MeV anchor. N1's p = 3/2 (exponent -3) passes with ~5.4e15 margin —
  the Madelung lane's BBN premise is sound; the constant-mu route is closed.
- **QW6_EARLY_UNIVERSE (114bc952f9): COSMETIC.** The largest time-dependence effect on linear
  growth is **0.1423 % = 0.142 sigma_bar**; absolute suppression at z = 3 is -0.014 % (can).
  The F-vs-LCDM separation is the constant-a0 MOND coupling's, not the falling a0's. **The
  a0(z) front is not a linear-growth test** — only non-linear high-z rotation curves remain.
- **QW6_BOLTZ3_RECONCILE (388f4cbb46): PARTIAL.** The factor-3 inconsistency is reconciled
  (full/tc = 1.00000; the 3 lives in seven engine sites) and the k-quadrature is now 2.5-4.2
  order. The four frozen C_l lines still fail: C1 = 40.4271 (line 0.1), L3 corr 0.7534,
  K3 = 5.582e-3, K-ISW corr 0.7604 / ratio 0.841. G14 remains a fit, not a delivered solver;
  the residual is located in four places (switch seeding at l ~ 450, high-l k-aliasing,
  unenforced (0-i) algebra, 4-5x acoustic amplitude deficit at l = 60-300).

## 14. SUPERSESSION 5 (same night): both remaining theory bets are down

- **QW6_MADELUNG_CARRIER (1f952c3950): NO-GO.** The amplitude-weighted stiffness (mu_eff^2 =
  4 rho_c/ell_Q^2, p = 3/2 derived) **passes BBN** (15.7 orders) and leaves SPARC untouched,
  but it **destroys the MW**: q_rho 0.0932/0.0895 (kill 0.70), K_z 90.96/95.32 (11-13 errors),
  |p|max 12.667 at mu_eff = mu0 — and the four demands pull opposite ways at one carrier
  density (|p| < 1 needs >= 30 mu0, q_rho >= 0.70 needs <= 0.75 mu0: **factor 40**). The
  record's own 1D F[C,Q] does not admit the weighting (kinetic term becomes a total
  derivative; EL forces p = 0, rho_c = rho_b — no dark mass). **The carrier-dark-mass route
  is closed at both ends: constant mu (BBN) and amplitude-weighted (MW).** G10c's theory
  routes are now exactly Sersic and the HUD predictors, both still running.
- **QW6_G3_PHANTOM_BRAID (dd29655d29): Q-A OPEN, Q-B FAIL.** The braid background is derived
  exactly (c_T = c proved symbolically and in Lean), but its ADM quadratic-action reduction
  fails its own canonical limit — **A and c_s^2 are not certified**; the shift-symmetric
  branch misses the join's w(z) by 0.162/0.340 against a 0.02 bar; the V(theta) != 0 branch
  is unsearched. The collapse arm delivers **7.4%/5.9% of the required charge** at
  beta_tr = 1; the beta that would pass is 1.17x/1.53x above 4 pi (EFT-uncontrolled), and
  the radiative export is 0.31 vs the 0.80 bar. **The G0b braid outlet is closed at the
  controlled coupling.**
- **Card effect:** 12/17 unchanged. Every remaining route to a raised word now runs through
  data-side lanes (Sersic/IMF, HUD predictors, filament/WHIM) or the owner's two decisions.

## 15. SUPERSESSION 6: the Sersic escape falls short; G10c is terminal at FAIL on present evidence

- **QW6_SLACS_SERSIC_IMF (514989889c): PARTIAL.** The extended Sersic/Hernquist baryon
  escapes the c4 < 0 lemma exactly (c4 = 0 for every inner slope gamma < 1) but does not
  reach the graded target: f_DM(<R_E) = 19.93/22.37% Salpeter, 27.61/30.48% Chabrier
  against 31.0/60.5%; the maximum with adiabatic contraction, 32.91% Chabrier, is still
  **27.66 points short of the identity 60.57%**. And the record's own F[C,Q] carrier has
  **NO SOLUTION on the derived charge in this geometry** (all 60 c3 x 16 configs exit
  |p| < 1 because the charge alone saturates the domain; max Q/u^2 = 0.9793).
- **Consequence:** G10c's theory routes are exhausted — phantom (NO-GO), Madelung (NO-GO),
  Sersic (PARTIAL, 27.66 points short), HUD predictors (undelivered). **G10c stands at FAIL**;
  only a reading/statistics change or new data can move it.
- Running lanes: 5 (QW5_LENS_Q2, QW5_WALLOFF2, QW5_TAU_DEFECT, QW6_MASTER_CERT,
  QW6_CLUSTER_FILAMENT_WHIM).

## 16. SUPERSESSION 7: the master theorem is composed; Sersic and filament both fall short

- **QW6_MASTER_CERT (86b1dc83d7): MASTER COMPOSED.** `TheoryOfGravity.certified` — one
  theorem, a 25-member conjunction of existing certified Lean results, every premise
  printed: **9 premises = 3 fitted parameters (Lambda, kappa = 1/2, share = 5.41) + 6
  assumed propositions** (C1 slice, symmetriser, stationary member). All 25 conjuncts at
  exactly [propext, Classical.choice, Quot.sound], 0 sorry, 0 warnings; 8/8 twins fail on
  content; the 149-module closure reproduces it on one LEAN_PATH outside the repo, and an
  independent all-151-from-source rebuild (1525.8 s) audits standard too. **This is the
  deliverable's spine: the complete conditional certificate — nothing unstated.**
- **QW6_SLACS_SERSIC_IMF (514989889c): PARTIAL.** c4 < 0 is escaped EXACTLY for every inner
  slope gamma < 1 (c4 = 0 identically; Hernquist is marginal and does not escape). But the
  carrier does not exist on the derived charge — the charge alone saturates the domain
  (max Q/u^2 = 0.9793), so **the record's central charge hole is required, not chosen**.
  **Correction (same day, verified):** the record's identity 1-(1-f)/1.75 maps the
  Salpeter-branch values to **55.637% (alt 22.365%) / 54.247% (can 19.932%) Chabrier-
  inferred — 4.93/6.32 points short**, not 27.6; the Chabrier-branch 30.478% is below the
  identity floor 42.857% for any positive Salpeter fraction (the covariance inconsistency
  0.253-0.277). Salpeter-space miss: 8.63/11.07 points against 31.0%.
- **QW6_CLUSTER_FILAMENT_WHIM (845f8739d3): NO-GO.** Prolate+LOS gains 1.6%/13.1%; WHIM/ICL
  moves the row by 0.019 Z at f_miss = 0.5; N1 mu_eff makes the row worse and is capped at
  **0.087/Mpc vs the 0.8 anchor**. **G13a's theory routes are exhausted.**
- **Card 12/17 unchanged.** Running: 3 (QW5_LENS_Q2, QW5_WALLOFF2, QW5_TAU_DEFECT).

## 17. SUPERSESSION 8: the KYY addendum — Q-A narrows to an in-class NO-GO

- **QW6_G3_PHANTOM_BRAID addendum (3c67597f53):** the missing ADM / quadratic-action
  reduction is supplied in the **KYY dictionary**: Theta = H + qXG3_X; Sigma = XK_X +
  2X^2K_XX - 12HqXG3_X - 6HqX^2G3_XX - 3H^2; A = Sigma/Theta^2 + 3; B = (1/a)d[a/Theta]/dt
  - 1; c_s^2 = B/A; exact limits K=X, G3=0 -> c_s^2 = 1; K=3X^2 -> 1/3; general K ->
  K_X/(K_X+2XK_XX). **Result: in the scanned polynomial-K + G3 = cX^r class NO member is
  healthy** — the all-phantom member (K=X, G3=X^-1/4) has w in [-3.424, -1.013] but
  min A = **-0.3606 (ghost)** and min c_s^2 = -187; the braid member (K=3X^2, G3=3 sqrt X)
  is **not phantom** (w in [0.338, 0.513]) with min c_s^2 = -0.0881. Q-A is therefore
  **NO-GO in-class, OPEN only for the V(theta) != 0 and G3 ∝ rho_b branches** (exact
  missing: the coupled (q, theta) background).
- **Departure:** the lane's numeric model_p used H*theta_dot where its own symbolic
  derivation requires theta_ddot, and its X(z) branch jumps 56.39 -> 1.03 at z = 1.25 — the
  quoted w-fit 0.162/0.340 is not a clean statement about the class.
- **MADELUNG T4 detail:** SPARC binned RAR 0.0560 <= 0.0660 PASS; at rho_* = rho_c0,
  mu_eff/mu0 ~ 1161 at the solar circle (lambda_eff = 4.3 pc) — the carrier is off and the
  exact flattened phantom returns; HUD +0.15 needs rho_* ~ 2e4 rho_c0, which breaks SPARC
  (rms 0.08-0.16) and the MW (q_rho ~ 0.2, K_z 7-9 errors).
- **Card 12/17 unchanged.**

## 18. THE CLOSURE ANSWER (2026-12-13)

**What this wave closed.**

1. **The deliverable's spine exists.** `TheoryOfGravity.certified` (86b1dc83d7): one Lean
   theorem, a 25-member conjunction of the certified results, **every premise printed** — 9
   premises = 3 numerical premises (Lambda, kappa = 1/2, share = 5.41) + 6 assumed
   propositions (C1 slice, symmetriser, stationary member). All 25 conjuncts at exactly
   [propext, Classical.choice, Quot.sound], 0 sorry, 0 warnings; 8/8 twins fail on content,
   8/8 controls compile; the 149-module closure and an independent all-151-from-source
   rebuild (1525.8 s) reproduce it. **A complete theory of gravity in the only honest form
   available: zero UNSTATED assumptions, with the fitted constants and the open propositions
   standing in the signature.**
2. **The gate card is final at its honest maximum.** Frozen reading: 10 PASSES / 4 FAILS /
   2 NOT DECIDED / 1 NO-GO. Today's reachable maximum: **12/17** (the ten + G0b via the
   target re-read + G11a via the table reading) at the price of **2 postulates (P_EX, P_DON)
   + 2 owner decisions**. **13/17** exists only if a DR5-scale wide-binary sample retires
   D15 — a data wait, not a computation. **17/17 is impossible; the 512-subset enumeration
   witnesses 10/17 as the zero-cost maximum.**
3. **Every theory route to a higher word is closed with a number.** Phantom fossil (E <= 1
   needs k_max <= 2.396e-4 Mpc^-1, 5.6 decades below the 10 kpc well). Madelung carrier
   (factor 40 in mu_eff at one carrier density; MW q_rho 0.0932). KGB braid (in-class NO-GO:
   ghost min A = -0.3606, gradient min c_s^2 = -0.0881; Q-A OPEN only past the scanned
   class). Sersic escape (27.6 points short; the carrier has no solution on the derived
   charge). Filament/WHIM/prolate (1.6%/13.1%; 0.019 Z; mu_eff capped at 0.087/Mpc). Cluster
   U-dyn and G8 shape (0/672). Wall-off: the full-force barrier cures the pinning (0 re-hits
   vs 2-132), OPEN lane-wide only on the frozen step bracket.
4. **What remains is named and small.** Two owner decisions (G0b's two-clause re-read + the
   action term; G11a's supply reading), one data wait (DR5 for D15), and two lane batches
   still owed (QW5_LENS_Q2, QW5_TAU_DEFECT). Nothing else is movable by compute tonight.

**The one-sentence closure.** The framework now possesses a Lean-certified conditional theory
with every premise in print; its empirical card stands at 12/17 with the price stated; and
the routes that could have raised it are dead with their kill numbers recorded — that is
closure, not victory, and it is the truth.

## 19. SUPERSESSION 9: the algebraic-law replication — the knee holds, the estimator splits

- **QW7_RAR_EVIDENCE (criteria d3fe42681f, result in `QW7_RAR_EVIDENCE/`):** an independent
  from-scratch replication on all 175 SPARC rotmods (3391 rows). The frozen word is
  **NO-EVIDENCE** because E1's 0.0660 line is G10a's **exact-field** grader and this lane runs
  the **algebraic law**; the two estimators are not poolable (D1).
- **What the algebraic replication establishes:** baryon-only scatter **0.353327 dex** and the
  law removes it (**Delta-chi2(0 -> canonical) = 346.9**); robust scatter **0.0772**; the
  data's own scale is **a0* = 6.975e-11 +- 1.312e-11 (unweighted) / 1.0475e-10 (weighted)**;
  and **the footing ordering flips with the weighting** — unweighted favours canonical by
  0.0052 dex, the record's weighted QX8 convention favours alt by 0.00037 dex, so SPARC does
  not discriminate. E6 misses its 0.005 line at 0.006218 (D2).
- **Arm B (D5, ADDENDUM_ARM_B):** under the record's own convention (U_b = 1.4 U_d, U on
  0.30..1.20 step 0.01, error-weighted) the independent implementation **reproduces the
  record's law arm to 4e-7 / 3e-8** — S(can) 0.0540879 vs 0.05408747413646312, S(alt)
  0.0537180 vs 0.05371797229149055 — and the **exact-field arm (0.0560/0.0558) is slightly
  worse than the algebraic law** on these rows. The earlier sentence "canonical beats alt in
  all four conventions" is corrected: it holds only for the unweighted U_b = 0.70 family.
- **Consequence:** the record's 0.0541/0.0537 SPARC number is independently verified; the
  a0* range 0.70-1.05e-10 straddles both footings; no gate word moves.

## 20. SUPERSESSION 10: the SLACS identity correction and the Wave-7A pivot (neon 08/09)

- **SLACS correction (verified by the parent).** The record's own IMF identity
  1-(1-f)/1.75 maps the QW6_SLACS_SERSIC_IMF Salpeter-branch values to **55.637% (alt
  22.365%) / 54.247% (can 19.932%) Chabrier-inferred — 4.93/6.32 points short** of 60.571%,
  not 27.6. The Chabrier-branch value 30.478% lies below the identity floor
  1-1/1.75 = 42.857% for any positive Salpeter fraction — the covariance inconsistency the
  lane flagged (0.253-0.277). Salpeter-space miss: **8.63 (alt) / 11.07 (can) points**
  against 31.0%. Still a FAIL, but a 5-9 point miss on the branch the data can support, not
  27.6.
- **The neon diagnosis (08 §1, 09 §1).** Every non-observational crisis in the program —
  BBN blow-up, MW inadmissibility, SLACS non-existence, formation trapping, the J_FORM ker G,
  the B5 degeneracy — traces to the **stiff carrier-polarization split F[C,Q]**, not to Form B
  itself. The recommended structural fix is to retire F[C,Q] at the action level (Action B:
  one condensate, mu -> infinity, Landau two-fluid quasiparticles excited only where
  v_vir > v_c, one universal v_c in [250, 380] km/s, no dark-matter particle).
- **Wave-7A dispatched (`deleg_be721b50`, three lanes):** QW7_TWOFLUID_BOGOLIUBOV (the
  decisive one: six regimes, one v_c, PASS only if all six pass), QW7_BOLTZ4_CLOSURE (G14:
  the four located residuals, C1 < 0.1 / L3 > 0.98 / K3 < 1e-3 / K-ISW > 0.95), and
  QW7_RAR_EXACT_REPLICATION (seal G10a's exact-field arm as WORD: EVIDENCE). Nothing adopted;
  their words will board on arrival.
- **Honest stop rule (neon 08 §3, kept):** if the two-fluid test and the HUD audit both fail,
  the single-field cluster/HUD doors are closed and the deliverable is the certified core plus
  the exact boundaries — no further patching.

## 21. LANDED — the final state, 2026-12-13

**Yes, we have what a closure needs — and no, we do not have everything.**

**What is held:**
1. **The certified spine.** `TheoryOfGravity.certified` (86b1dc83d7): 25 conjuncts, 9 premises
   printed in the signature (Λ, κ = 1/2, 5.41, C1 slice, symmetriser, stationary member), all
   25 at exactly [propext, Classical.choice, Quot.sound], 0 sorry, 8/8 content twins, 8/8
   controls, 149-module closure and an independent all-151-from-source rebuild. Zero UNSTATED
   assumptions.
2. **The empirical core, with a reproduction.** Frozen card 10 PASSES / 4 FAILS / 2 NOT DECIDED
   / 1 NO-GO. The record's SPARC law arm is independently reproduced to 4e-7 / 3e-8
   (0.0540879/0.0537180), the knee is required at Δχ² = 346.9, the baryon-only scatter
   0.353 → 0.150, Cassini 2.74e7× inside, PPN/c_T/slip/preferred-frame all pass, Gaia DR4 MW
   LFL1 7.72/7.01 vs the rival 7.24, CMB content Δ = 0.0008, BBN p = 3/2 at 15.7 orders.
3. **The boundaries, quantified.** G13a clusters Z = +4.41/+4.07 (|Z| ≤ 2); G10c HUD
   −0.185/−0.223 dex vs −0.10; G2 wide binaries undecided at 0.38σ; SLACS 4.93/6.32 points
   short on the Salpeter branch (identity-corrected); G0b NO-GO as frozen; G11a universal
   reading 1.07×. Every dead theory route carries its kill number.
4. **The last moves, named.** 12/17 today needs the owner's two decisions (G0b target re-read +
   the S_Σ term with P_EX/P_DON; G11a supply-table reading). 13/17 waits on a DR5 wide-binary
   sample (D15). The alt-side 250-500 pc D15 legality (3.62-3.92σ) is a live registration
   check. 17/17 is impossible by the 512-subset enumeration.

**What is not held:** 17/17; a cluster/HUD fix inside the single-field class; a
zero-assumption TOG (Λ is input, κ fitted); and the Wave-7A lanes' results (stopped at the
token limit, queued above). Those are the honest edges.

**The plane is down.** The record is self-contained: master certificate, measured card, kill
ledger, and a named queue. Nothing in it is above its arithmetic.

- **Post-landing arrivals (same night, no gate word moves).** QW5_LENS_Q2 (254b868860): the
  q2 < 0 central charge lifts f_DM(<R_E) by +0.2218 points Chabrier of a 59-point gap (1.318%
  vs 60.5%; FAIL 12/12 cells; X-COP R_member 3.2884/3.1288 vs 1.6448/1.5153) — the SLACS
  central-mass dilemma is LIFTED, not dissolved. QW5_TAU_DEFECT (eda62b7b11): **p_def = 1
  derived** (simple fold zero, mass channel cancels at first order, node:cell -> 2.0) with
  family independence at **2.72%**: tau* = 210.1824 +- 5.7172 (can) / 242.2951 +- 6.5919 (alt);
  the nonlinear F(D) response stays named. The Wave-7A follow-up (WALLOFF2) was interrupted
  and left no new number; its earlier result stands (11fa82ba68).

## 22. SUPERSESSION 11: G10c's "proved-impossible" is WITHDRAWN (single-IMF recompute)

- **QW7_G10C_IMF_CEILING: WORD NOT-EXCLUDED.** The record's 41.89% is the **Chabrier**
  column of `astra_63_push/core`'s f=1 scan (c|canonical); the same scan's **Salpeter**
  column 30.194/30.559% was never quoted. Identity conversion of 41.89% gives **-1.692%
  Salpeter** (negative, below the 42.857% floor — not a pair member); the quoted pair's
  residual is -0.18225 against a 0.05 band. **50.31% = 81/161** is a definition-B joint
  bound on one shared profile in units of M_b, not a bound on the class; under the identity
  60.5% is inside, and its B-relation applied to the data pair gives f_Salp = 0.4667.
- **Single-IMF ceilings:** Salpeter **30.214/30.559%** — 0.79/0.44 points short of 31.0%
  at the frozen deposition scale; the ceiling moves **-0.354/-0.351 points per 1% of that
  scale**, so a **2.19%/1.25%** change crosses the line, and over admissible scales the same
  construction reaches **81.898/82.357% Salpeter** (83.078/83.362 Chabrier) at |p| =
  0.999996, just under the 84.399% budget bound. The 4.09/5.97-point miss is the AC arm's
  distance, not the ceiling.
- **Consequence: G10c is NOT excluded in-class.** The proved-impossible set loses G10c;
  "every one of the 512 subsets" was a statement about today's decision packages, not about
  this ceiling. G10c's gate remains data-decided (HUD + AGC 114905 on D10c, PRX1 §5).

## 23. SUPERSESSION 12: the Cert V2 audit — no free upgrade; the master stays at 9 premises

- **QW7_CERT_V2_AUDIT: PARTIAL for the draft as it stands (5a665b3c), FAIL for the audit object
  of record (9191407a).** The draft moved three times; the first two do not build; the third
  builds (151 modules from source, 0 sorry, 732.7 s, 6221.6 MiB) and its axioms are standard
  (30/30).
- **The SymmetriserExists "discharge" is vacuous:** `symmetriser_exists_of_pos 1 1` proves the
  identity H = diag(1,1) = I; the record's magnitudes occur 0 times in code, QW5CS_RES.out holds
  no k1/k2, and its residuals are 1.155e-14/2.842e-14, not <= 1e-16.
- **The StationaryMember "reduction" fails the record's own member:** identities 1-2 are proved
  and identity 3 is exactly MemberBalance (not True), but the member violates the balance
  (residual -1.00 at u=0.5 -> -34.68 at u=22; all six cells 29.2-35.0; ~99% off) and
  QW5CS_RES S7 reports it not stationary under a Q variation. The "finite data-side check"
  is false.
- **Premise count: 9 -> 13, not 7** (drops hSymmetriser + hStationary, adds six). The 25
  conjuncts are reproduced verbatim (27 top-level), but nothing is discharged. **The master
  remains at 9 premises; glm's V2 is not adopted.**

## 24. SUPERSESSION 13: Action B's two-fluid cure is DEAD (structural)

- **QW7_TWOFLUID_BOGOLIUBOV: FAIL on both footings, structural.** The Landau split (one
  condensate, one v_c in [250,380], f_norm = min(1,(v_vir/v_c)^3)) passes only R4 SPARC
  (0.064049/0.062800 <= 0.0660) and R6 BBN (Delta N_eff = 0 exactly). It fails R1 G13a
  (G-OUT-M3 +8.885/+8.309, worse than base; P empty over all 131 v_c), R2 G11a (worst z
  7.90/7.79; deficient 56/64 and 64/64), R3 SLACS (f_S 0.1932/0.2148 < 0.28), R5 MW (K_z
  86.75/90.18 vs 66.4 +- 2.2) and R6 Ly-alpha (f_qp(z=3) 2.04e-2 > 1e-2 at v_c* = 250;
  passes above ~323).
- **R1/R2/R3/R5 lie outside the achievable band for every f in [0,1]**: the isothermal trace
  moves mass outward; the data need it inward. M7's f=1 premise is false for clusters, groups
  and SLACS. Landau: v_c = c_s, so v_c >= 250 km/s puts a z = 3 Jeans cutoff at 8.78 h/Mpc.
- **Consequence:** with STV1 and RCM1, the last in-model cure for the mass-deficit rows
  (G13a, G11a, G10c/SLACS) is dead. Those rows are now data-or-new-mechanism; no gate word
  moved.

## 25. SUPERSESSION 14: the isothermal minority-fluid successor is dead too

- **QW7_HYDROSTATIC_FLUID (1f658eaef7, criteria 3568deb278): FAIL on both footings, not
  fragile — a NEW ASSUMPTION.** An isothermal minority fluid in hydrostatic equilibrium,
  fitted on X-COP only, wants c_s = 649/676 km/s and eps = 1 (box edge, 3.4 Omega_m);
  427/652 G13a clusters and all X-COP have no equilibrium and sit on the SIS cap.
  H1 X-COP fails canonical (+0.082/0.115), passes alt (+0.050/0.095); H2 G13a 8-9/15 with
  overshoot (G-OUT-M3 -2.4..-4.2, G-OUT-all -3.9..-4.9); H3 SLACS Chabrier unchanged
  (z -4.32/-3.96); H6 Ly-alpha f = 3.36 vs 0.01; H4 SPARC and H7 BBN pass; H5 KiDS / H8 MW
  fail as frozen on point-mass inputs and pass with finite profiles (D5, information only).
  P-LYA: X-COP fails (+0.18/+0.14), G13a 11-12/15, G-OUT-M3 +2.4..+1.0 vs base +4.4/+4.1.
- **Consequence:** with Action B, STV1 and RCM1, every in-model fluid cure for the
  mass-deficit rows (G13a, G11a, G10c/SLACS) is now dead. Those rows are data-or-new-mechanism.

## 26. SUPERSESSION 15: D1 genuine; D2 NEGATIVE — the first real premise reduction, and the member is not stationary

- **K12 (D1 DISCHARGED, genuine).** k1 = 2a + e eta^2/(H_l Q0^2) and k2 = sigma_E/(8K),
  parsed from QW5_J_FORM (nothing typed). At the record's S* witness: **k1 = 1, k2 = 1/8**,
  so H_red = diag(1,8) != I (proved `Hrec_ne_one`); A4 corner k1 = 4; graded e = 1/5 gives
  k1 = 133/8. The 768-state class has min k1 = 1, max 62500004, **0 states killed**; the S3
  strings reproduce exactly. `QW7D_K12.lean`: 20 theorems at
  [propext, Classical.choice, Quot.sound], including the class-wide positivity and the
  k1 = 0 / k2 = 0 kill theorems. **The master's SymmetriserExists premise can now be
  discharged at the record's own numbers — 9 -> 8 premises if wired; the wiring is Carl's.**
- **QSLOT (D2 NEGATIVE).** S7 reproduced: max|W'| = 1.489777861e-3..1.272177386e-3, with
  W'(p) = dL/dQ = p/(1-|p|) = a_c/a0 + T/u^2 — the charge-slot EL residual, the same
  omission CLASS as AG1's -delta-rho grad-Phi_0 (bilinear cross-coupling, one-sided
  variation), not the same term. Route 1 (Q enforced): S7 -> 0 and S2/S3a -> 6.49e-16, but
  MemberBalance residual is **exactly -1.000000** (1e9x the line) and Q = 0 against the
  record's 35.1053778. Route 2 (balance enforced): the branch from C(U)=0 collapses to the
  void C = Q = -1, T = 0; the record's member fails by 35.699 (inner) / 119.925 (full).
  `QW7D_QSLOT.lean`: `no_member_balance`, `no_balance_near_origin`,
  `qslot_and_balance_force_neg_one`. **StationaryMember is NOT dischargeable; hbal stays a
  premise.** The V-equation vs the C(0)=0 Dirichlet class is the named open physics step.

## 27. SUPERSESSION 16 (AMENDED 2026-12-13): the full field excludes the sealed null, but the band asymptote is NOT established; G16 stays open; G0b's algebra passes but delivery is 39x short

- **QW7D_EFE_BINARY (NOT EVALUATED / MIXED; the band asymptotic claim is WITHDRAWN).** The
  sealed null (2e-5) is excluded where R is defined: R/N runs 8.5e4/1.1e5 at 1 kAU down to
  5.4e3 at 30 kAU, and y_int never drops below 0.176. gamma_r-1 = 4.24e-3/5.11e-3 at 1 kAU
  rising to 0.357/0.427 at 20 kAU. **The committed output is gamma_v_inf = 0.00000 (degenerate
  R_inf <= -1), word MIXED; the gamma_v = 1.1747/1.2091 figures came from the lane's SUMMARY,
  not its script, and the SYNTHESIS lane's S13c shows they are not reproducible from the
  record's tensor (six compositions, closest 2.7e-3/3.7e-3; only an underived angular weight
  0.535-0.546 fits).** So the sealed null is not the full-field answer, but **the band is NOT
  established** — G2 stays FAIL until an independent asymptote derivation lands
  (QW8_EFE_ASYMPTOTE).
- **UPDATE (QW8_EFE_ASYMPTOTE): the asymptote is now DERIVED.** w = <cos^2 psi> = 1/3
  (isotropic pair-axis average; the record's own GL-3 rule; no free parameter) gives
  **gamma_v = 1.177377 canonical / 1.212800 alt**, inside both bands at the V3-validated
  tensor (K-AQUAL, V3 0.46-0.80%; margins 80/20% and 60/40% of the band width). The
  printed 1.174696/1.209105 is 2.7e-3 from its own recipe (an arithmetic slip; the
  "underived weight" was a parametrization artifact). **But the claim is NOT
  kernel-independent:** the same formula in K-ROUTEA (the DR4 pipeline kernel, where the
  band was built) gives **1.153674/1.191018, below both floors** by 0.007726/0.000682, and
  the canonical kernel spread 0.0237 exceeds the band width 0.0200. The kernel attribution
  is the decisive open computation (QW8_KERNEL_ATTR).
- **QW7D_G16_SHAPE: G16-OPEN.** No unique round shape exists. U1 proves F[C,Q] strictly
  convex at fixed Q (at most one carrier); U2 shows Q is data; U3 shows there is no local 3D
  carrier equation (off-plane continuation is a choice); U4 shows the law fixes |g|, not its
  direction (AQUAL(LC) violates LQ by a0^2 x^3/(1+x)^2; curl_z[nu g_N] = -1.325e-2 at
  (8.122,1.1) kpc). Blind grade: 3D completions q_rho 0.0741-0.0933 (kill < 0.70 by
  7.5-9.5x), K_z 81.7-97.1; no round continuation passes all four gates. The G16-P
  one-equation statement is shown not to be an equation of the record.
- **QW7D_G0B_PHASE: SINGLE-STATISTIC-PASS (scope: joint satisfiability, not a gate word;
  G0b stays FAILS).** The phase average S3 of Q/C_law gives A5 = 5.148364/4.476384 >= 1 and
  clause 1 needs only 0.194236/0.223395 of the 5.41 share (headroom 5.15x/4.48x), but the
  measured D_bar = 0.025495184/0.023443170 is **39.223x/42.656x short**. At R_3 no statistic
  satisfies both (1.657721x/1.829906x the share); R_3 has no phase average at all (secular;
  n_c = 0 in all six cells). The live obstruction is delivery magnitude, not conservation.

## 28. SUPERSESSION 17: pillars 30, 31, 28 — kappa = 1/2 NOT derivable from the horizon action; the two-invariant screen is empty; strong-field/lab clean except QNM

- **QW8_LAMBDA_A0 (pillar 30): NEGATIVE on both claims.** The *scaling* a0 ∝ c sqrt(G rho_Lambda)
  is a dimensional theorem (exponent nullspace 1-dim, generator (1/2,1/2,1,-1)), but the
  *coefficient* is not 1/2: the record's own dS-Unruh balance g_eff = sqrt(a²+c²H²) - cH fixes
  **q = a0/(cH) = 2 exactly**, hence **kappa = Z = 5.788810036**, and the law is identically
  the **n = 2 quadratic a0-line, not Form B**. Exact census: kappa = 1, 2.894, 5.7888,
  0.460659 — **zero equal 1/2** (closest 7.868%); 1/2 would need q = 1/Z = 0.172747.
  1/2's record home stays GF2's SIS closure (DERIVED, scoped) plus GF1's one-integer bridge
  (OPEN, V4): **the horizon action cannot supply it**. Part B: a2_IL(n) = (n²-5n+5)/4 gives
  the bracket n < 1.38197, excluding n = 2 and alpha = 2; Form B is interior, but the record's
  own slow-tail kernel also passes, and the exact ray eps in (-1,inf) passes all gates.
  **B6 INCONSISTENT: Part A's mechanism produces n = 2, which Part B's a2 criterion excludes.**
- **QW8_G2_SCREEN (pillar 31): NO-SCREEN.** 0 admissible of **4,797** graded members across
  nine frozen screen families; the admissible region is empty in every family. Binding pair:
  no screen is ON at the disc's field (1.9e-10) and OFF at the Sun's (2.32e-10) to the
  planets' line (S_sun <= 2.99e-5 vs Mars 1.40e-15). The least-failing corner passes G6,
  the D10 floor, G1, G3, G10a, G12 and G8 on both footings and fails exactly **G2**
  (S4 1.186875/1.243750 vs 1.1614-1.1814) and **SFR1** (min F^ = -1.0898 vs 0.5). The
  inner-GC falsifier: the EFE gate flips at 2.0 a0 = **R_GC 3.6 kpc** (NGC 2419 at 2 kpc
  Newton, at 4 kpc AQUAL) — a cheap new datum.
- **QW8_STRONG_LAB (pillar 28): (a) PASS, (b) OPEN, (c) PASS.** The scalar dipole ratio is
  (5/96) Delta-alpha² (c/v)² with Delta-alpha <= 7.3e-23/8.8e-23, so R_dip <= 1.3e-40/1.9e-40
  — **31-32 orders below 1e-5 of the J0737/B1913 bounds** — and Delta_SEP = 4.5e-12 vs the
  3e-4 LLR gate. The shadow sub-line is exact: delta-b/b = 4.52e-26 (M87*) / 1.71e-32
  (Sgr A*) vs EHT 0.17/0.09, from the Lean-certified b_c = 3 sqrt3 M. The QNM sub-line is
  NOT EVALUATED (two eigenvalue solvers produced spurious roots; the Lambda>0 shift is
  bounded <= 5e-24 but is a bound, not a number). The lab window: alpha_lab = 4.776e-12 /
  5.771e-12, and the framework's force is a **constant offset a0/2** — no 0.5535 mm mode;
  margins 1.7e9 / 1.7e8; a confirmed 3 sigma alpha > 1e-10 at 0.5535 mm is the kill.

## 29. THE STATE OF THE THEORY (2026-12-13): what is proved, what is derived, what is negative, what is data

**Proved (Lean, standard axioms, 0 sorry).** `TheoryOfGravity.certified`: 25 conjuncts, 9 printed
premises. K12 now makes **SymmetriserExists a theorem at the record's own witnesses**
(k1 = 1, k2 = 1/8, H_red = diag(1,8) != I) — the master can go **9 -> 8** premises when wired.
BHS1's b_c = 3 sqrt3 M and r f' - 2f = 0 => r = 3M are certified. 32 lane theorems this wave
(QW7D), all at [propext, Classical.choice, Quot.sound].

**Derived (scoped).** The a0 scaling is a dimensional theorem (generator (1/2,1/2,1,-1)); the
scalar dipole ratio (5/96) Delta-alpha^2 (c/v)^2 with R_dip 31-32 orders below the pulsar
bounds; Delta_SEP = 4.5e-12 vs 3e-4; alpha_lab = 4.776e-12/5.771e-12 (constant offset a0/2, no
0.5535 mm mode); the shadow ratio 4.52e-26/1.71e-32; kappa = 1/2's home in GF2's SIS closure.

**Negative (honest, recorded).** kappa = 1/2 is NOT derivable from the single-scale horizon
action: the record's own dS-Unruh balance gives q = 2 exactly, hence kappa = Z = 5.788810036
and the n = 2 quadratic a0-line, not Form B; the a2 bracket even excludes n = 2 (B6
inconsistency). StationaryMember is not dischargeable: the balance is unsatisfiable on the
record's class (residual -1.000000; the only global solution is the void C = Q = -1, T = 0).
Every in-model fluid cure for the mass-deficit rows is dead (Action B's Landau split, STV1,
RCM1, the isothermal minority fluid). The two-invariant screen is empty (0/4,797). G16 has no
unique round shape (four free structures named). G0b's best statistic satisfies the algebra
with 5.15x headroom but the delivery is 39.2x short.

**Data-decided.** G10c (D10c: HUD + AGC 114905 to -0.10 dex), G11a (D11a raw ESD), G13a
(D13-B independent shear), G15 (D15, DR5), G16 (D16). G10c's theory ceiling is knife-edge
(Salpeter 30.214/30.559% vs 31.0%; 82% at admissible scales) — not excluded.

**G2 — model-side PASS (BAND-IN both footings).** The K-AQUAL band now exists — floor
1.161400/1.189200, top 1.181400/1.224200 — and the derived asymptote 1.177377/1.212800 is
inside both (+0.015977/-0.004023 canonical; +0.023600/-0.011400 alt). Caveats: the canonical
margin is 0.25 sigma_top and seed 5555's top (1.166400) would exclude; alt is stable 6/6. The
DR4 label remains UNDECIDED (2.17-2.80 sigma_b above Newton, never 3). D3 is the model-side
PASS; the data confirmation is DR5's.

**Tally.** 10 frozen PASS + G0b read + G11a table reading = **12/17 today**; a Newton-side DR5
adds G15 -> 13/17; G2 is CONDITIONAL: the derived-weight asymptote is in the band at K-AQUAL
but misses in K-ROUTEA, so the kernel attribution (QW8_KERNEL_ATTR) decides whether G2 PASSES.
17/17 needs D10c, D13-B, D15, D16 plus that attribution.

## 30. SUPERSESSION 18: the kernel fork — the record runs TWO kernels; the G2 band is the wrong one's object

- **QW8_KERNEL_ATTR: MIXED.** The record's field equations produce **K-AQUAL**
  (mu = x/(1+x), nu = (1+sqrt(1+4/y))/2), re-derived from five record statements with residual 0
  (form B rule 4; v3s J(Y); A2/A12 W_full; QX1 Lean 2.3/2.5/4.1; QX4/QX8 mu_fn; A25's
  "R is the one kernel the theory does not use"). The DR4 analysis produces **K-ROUTEA**
  (nu = 1/(1-e^{-sqrt y})): pipeline Amendment-8, full-solve PART A's `def nu`, Amendments
  8(a)/10(a), PRX1 §3's G2 anchor. **The G2 band is a K-ROUTEA object; no K-AQUAL band exists.**
- **The asymptote, graded where each kernel lives:** K-AQUAL 1.177377/1.212800 (inside the
  K-ROUTEA band numerically, but not like-for-like); K-ROUTEA 1.153674/1.191018 (**below both
  floors** by 0.007726/0.000682 — the like-for-like comparison is a MISS); solver-grade
  companion 1.177028/1.212717 corroborates K-AQUAL. Kernel spread 0.023703 exceeds the band
  width 0.0200. A **third kernel** appears in the DR4 machinery: y_newt_from_obs is the
  a0-line's x^2 = y^2+y, executed (y_extN = 1.464688 vs Route A 1.289693 vs law S 1.244828).
- **Consequence:** G2 is MIXED, not PASS and not FAIL: the record's own law (K-AQUAL) lands
  numerically inside the band, but the band belongs to a kernel the record's equations do not
  produce, and in that kernel the prediction misses. The decisive computations are
  **QW8_BAND_KAQUAL** (re-derive the band in K-AQUAL) and **QW8_DR4_KERNEL** (a kernel-consistent
  DR4 wide-binary label). Until they land, G2 stays FAIL and the card is 12/17 on D1+D2.

## 31. SUPERSESSION 19: five doors — the master is WIRED at 8 premises; the C_l floor was mis-scaled by 7.42826; the Bullet pre-registers a Form-B failure; the QNM solver validates; the trace closes

- **QW8_WIRE_K12: WIRED (8 premises).** `TheoryOfGravity.certifiedV3`: hSymmetriser removed
  from the signature and proved as conjunct C26 via `QW7D.symmetriser_record` at the record's
  witnesses (k1 = 1, k2 = 1/8, H_red = diag(1,8) != I). 25 -> 26 conjuncts; 29/29 axiom lines
  standard; 0 sorry; 154 modules from source; twins 3/3; controls 3/3. **Caveat: hSymmetriser
  was consumed by no conjunct — a dangling premise removed, not a used one discharged;
  hStationary and hC1Slice remain.**
- **QW8_BOLTZ4_CLOSURE: Q-A FAIL, Q-B mixed — with a record correction.** The predecessor's
  C_l floor is mis-scaled by **7.42826** (`qw6_b3_checks.py` lines 244/249 use 1e12 where
  T_CMB^2 = (2.7255e6)^2 belongs): corrected, D_2 = 5858.4 (printed 788.7), the l=2 ratio is
  **5.5910, not 0.753**, and K-ISW is 6.25, not 0.841 — the engine was **5.6x HIGH**, the
  opposite of what BOLTZ2/BOLTZ3 recorded. The Doppler repair (exact j_l' recurrence) moves
  D_2 from 5.72x to 1.673x CAMB and puts the TT peak back at l = 221. Measured: TE corr 0.6439
  (sign-opposite), EE 87x high, C_l^phiphi corr 0.9913 with amplitude 0.0128, P(k) max dev
  0.1612 with the BAO wiggle at the right k (0.99249), S8 = 0.861842 GR (footing-identical),
  DESI DR2 BAO chi2/dof = 2.8777.
- **QW8_BULLET_PREREG: PRE-REGISTERED / NO-PREDICTION.** Pure Form B fails all three clauses:
  offset 128-194 kpc **toward the gas** (3.1-4.7 sigma), kappa peak on a gas clump 246 kpc
  from the nearest galaxy, amplitude 0.770/0.657 of observed (3.15x short on the kernel
  reading; the whole-cluster total 1.39x over — the failure is the shape). The c_s = 0
  condensate passes the offset trivially but has **no amplitude prediction**, and the required
  condensate inside BCG1 is 1.00x/0.96x the cluster's entire baryonic mass. G13c stays NOT
  DECIDED.
- **QW8_QNM_SOLVER: OPEN (the ell=2 coefficient).** The Schwarzschild anchor is reproduced
  independently: M omega = 0.3736716843 - 0.0889623158 i, 1.16e-6 from the transcription,
  stable to 1.33e-8; ell=3 to 4.8e-7; the QW8_STRONG_LAB control C3 now passes. The SdS
  Lambda->0 limit FAILS (intercept 2.02e-1 from the anchor vs 1e-4): the projection floor
  collapses faster than the O(Lambda) signal; the missing step is a Leaver continued fraction
  in SdS or a hyperboloidal extraction. The LIGO/EHT grade is a bound: |d omega/omega| <=
  4.52e-25 (M87*), 23-40 orders inside.
- **QW8_LEAN_S14B: R2 first half CLOSED (PROVED).** The W-level inner-face Neumann trace
  exists (trA), agrees with the smooth trace, obeys the graph-norm bound, and is nonzero;
  26 theorems at standard axioms, 0 sorry; twins 5/5, controls 5/5. The second half is OPEN
  on the ball/S^2 Gauss flux lemma (Mathlib's divergence theorem is box-only); R1, the
  Morawetz/light-cone leg and hC1Slice stay NOT EVALUATED.

## 32. SUPERSESSION 20: G2 — the K-AQUAL band has a floor and NO top; the DR4 label is UNDECIDED in every kernel; the 0.38 sigma_b claim is retracted

- **QW8_BAND_KAQUAL: OPEN.** In the record's own kernel the band has a computable **floor**
  (1.161400 +- 0.016250 canonical / 1.189200 +- 0.016250 alt) and **no top**: the endpoint is
  Amendment-10 PART C2's QUMOND two-body benchmark, which fails its own q->0 control in
  K-AQUAL (0.2908/0.1057 vs bars 0.01/0.05) and does not converge (f_tm sign-flips under
  resolution change, rel change 2.643); the same code on Route A passes, so it is a kernel
  property. Mechanism: K-AQUAL's nu - 1 ~ 1/sqrt(y) leaves a 1/r^2 phantom density with
  log-divergent total mass; the force is a difference of two log-divergent self-integrals.
  The K-AQUAL asymptote (1.177377/1.212800) is +0.98 sigma / +1.45 sigma above the floor, but
  the missing top decides the word, not the floor.
- **QW8_DR4_KERNEL: LABEL-STABLE.** All six kernel x footing cells are **UNDECIDED**; no
  3 sigma line is reached. In K-AQUAL: g = 1.1375/1.1550, z_N = +2.19/+2.66, z_A =
  +0.63/+0.99. **The 0.38 sigma_b statement does not survive (0/6 cells): it was a
  mixed-kernel number** (K-ROUTEA band floor vs an a0-line-fitted gamma_hat); per kernel it is
  +0.63 / +0.22 / -0.64 canonical and +0.99 / +0.61 / -0.66 alt — the sign flips. The 2.19
  sigma above Newton survives as a reading (2.17-2.80 sigma_b, never 3) but not as a printed
  number (1/6). The record's pipeline was also found not RNG-paired across kernels; repaired.
- **Consequence: G2 stays FAIL/OPEN.** The record's own kernel has no band top; the label is
  UNDECIDED in every kernel; the data are 2.2-2.8 sigma above Newton. The path is an
  AQUAL-native or monopole-subtracted two-body benchmark for the top (QW8_BAND_TOP) or G2's
  retirement. The card is 12/17 on D1+D2.

## 33. SUPERSESSION 21: the K-AQUAL band top is computed — BAND-IN on both footings; G2's model-side line is met

- **QW8_BAND_TOP: TOP-COMPUTED.** The missing upper endpoint is built from a **derived** (not
  fitted) monopole subtraction on a per-star-centred grid: it passes q->0 at 0.000593/0.000117
  (bars 0.01/0.05), converges under resolution doubling (0.17% max row change), reproduces
  Route A's printed f_tm rows to 0.0131, and the deep-MOND limit to 0.46%. The un-subtracted
  record quadrature still fails exactly as QW8_BAND_KAQUAL found.
- **The K-AQUAL band now exists:** floor 1.161400 +- 0.016250 / 1.189200 +- 0.016250; top
  1.181400 +- 0.016250 / 1.224200 +- 0.020000. The derived asymptote gamma_v =
  1.177377080/1.212800198 is **INSIDE both footings** (+0.015977/-0.004023 canonical,
  +0.023600/-0.011400 alt) — **BAND-IN**. The band is nearly kernel-independent (canonical
  floor/top identical to K-ROUTEA; alt one grid quantum lower).
- **Caveat, stated:** the canonical margin is **0.25 sigma_top**; 5/6 battery tops keep it
  inside (seed 5555's top 1.166400 would exclude); alt is stable 6/6. The DR4 label remains
  **UNDECIDED** (2.17-2.80 sigma_b above Newton, never 3). So G2's **model-side line is met**;
  the data confirmation is DR5's. D3 is re-drafted as the model-side PASS (13/17 if signed).

## 34. SUPERSESSION 22: the QW9 wave — four landed, none PASS; each row's obstruction is now exact

- **QW9_G15_DR4_LANDING: UNDECIDED — PASS unreachable at any N.** On the record's own 7,416-pair
  catalogue and its own pipeline, z_A = +0.380/+0.598 against the 3 sigma line; the sigma_b a
  PASS needs is 0.007967/0.011400, below the frozen systematic floor sigma_sys(b) >= 0.020;
  max z_A at any N is 1.195/1.710. The Newton side re-derives exactly: 8.161142016417e-06 at
  s = 20 kAU, L* = 24 pc; 7.521308482330e-06 at L* = 25 pc.
- **QW9_G10C_HI_READING: NO-DATA.** Resolved 2-D HI exists for 10 HUDs of 105 (11 permissive)
  against D10c's floor of 12; AGC 114905's distance is flow-only. The reading itself is already
  beyond -0.10 dex on the subsample (-0.3472/-0.3861); only the count fails.
- **QW9_G13A_SHEAR_READING: NO-DATA, label FAILS.** 16 candidates, 0 admissible; the
  registered |Z| <= 2 label reads +4.41/+4.07 (KiDS-1000) and +3.66/+3.38 (KiDS-Legacy), six
  variants min +3.002 — FAILS on both footings; more precision cannot pass it. Independent
  HSC level sits +0.239/+0.252 dex above form B (Z 8.6/9.1) while the SHAPE passes.
- **QW9_G16P_SHAPE: G16-OPEN.** Every registered condition collapses F1-F4 to a unique shape,
  but every unique shape fires the frozen row; the closest (R3 = LQ) misses exactly one gate:
  V_c(R0) 203.2/207.4 vs the LFL1 floors 217.6/222.9 (-14.4/-15.5 km/s, 2.9x/3.1x the 5 km/s
  allowance). R1 fires q_rho by 0.031752/0.035962 and V_c by 4.2x/4.8x.
- **Successors swung (the closure machine):** QW10_HI_ARCHIVE (deep astra_63 search for the
  two missing HUDs), QW10_G13A_THEORY (the 0.24 dex level offset), QW10_G16_VC (the one-gate
  miss), QW10_G15_SIGMA (is the sigma_sys(b) floor reducible from its own components?).

## 35. SUPERSESSION 23: the QNM coefficient is computed; G15's floor is irreducible; the signature card is retired — tests decide

- **QW9_QNM_LEAVER: COEFFICIENT.** The ell=2 axial SdS gravitational QNM coefficient at
  the record's Lambda is `c1 = -4.452525 - 0.163963 i`, |c1| = 4.4555, with omega(0) =
  0.3736716978 - 0.0889623278 i reproduced (Lambda->0 intercept 5.2e-12 relative) and c1
  stable to 3.1e-4 across five estimators. At M87* the fractional shift is 4.48e-26 —
  2.2e24 inside the PROVISIONAL LIGO 0.10. Honest scope: the literal Leaver continued
  fraction and the frozen second instrument are OPEN and named; the coefficient rests on
  one validated instrument (anchor 4.7e-8, four axes, two windows). Strong-field (b) PASS
  as a bound.
- **QW10_G15_SIGMA: FLOOR-IRREDUCIBLE.** The sigma_sys(b) budget is ladder-driven (each
  0.04125/0.030 = 1/2 of the R_chance rung; the 0.020 floor is inactive); the largest
  admissible correction leaves 0.038329370/0.024662, far above the PASS targets
  0.007967/0.0114. G15 is closed as UNREACHABLE-AT-THIS-GAMMA_HAT; only a criterion change
  (the owner's row decision) or a new independent gamma_hat (DR5) can move it.
- **The signature card is retired (Claude 07).** `CARLS_DECISION_PROPOSED_2026_12_13.md`'s
  D1/D2/D3 stop being "if signed" tallies: D1 -> QW11_G0B_ACTION_TERM (Lean decides whether
  the clock-flow term is in the action or an added postulate), D2 -> QW11_G11A_READING
  (the frozen criteria text quoted by commit decides), D3 -> QW11_G2_BAND_DECIDES (the
  frozen Gaia DR4 pre-registration decides, 20-seed fragility first; no post-hoc
  Newton-side branch; if it cannot decide the word is WAITS, not PASS).
- **The idea folders' new theory lane:** QW11_Q_DEPTH (neon 13, Handcuff 1) — the potential
  depth u_Phi = |Phi|/c^2 is strictly monotone across the families (HUDs 1e-8 < SPARC 2e-7
  < KiDS groups 2e-6 < SLACS 4e-6 < clusters 3e-5) where q is not; one monotone a_eff(u_Phi)
  could lift clusters + SLACS and lower HUDs together. Word: DEPTH-LAW-FOUND / FAILS.

## 36. SUPERSESSION 24: G11a is UNIVERSAL (NO-GO) by its frozen text — the table read is dead

- **QW11_G11A_READING: UNIVERSAL (NO-GO).** The earliest committed `FROZEN_CRITERIA.md` that
  states the G11a supply condition is `QW5_G11A_WITNESS` at `8eea034487` (2026-12-12 14:50:49),
  which states the **universal addition**. The W1-table reading (`QW5_DONOR` `f7c244ed63`,
  15:12:33) is 22 minutes later — a later criteria file, information only. The universal
  arithmetic reproduces: A/F = 0.7800433013264 < m_min = 0.836789 can / 0.787286 alt
  (1.0728x / 1.0093x over); max-flow 56/64 at z = 0.3, 64/64 at z = 0; min-cut
  952.3587125835415 / 7000.3412504878615 Mpc^3. The observational FBR1 criteria carries no
  supply condition, so the K1 pair's first statement decides.
- **Consequence: the D2 read is dead and the tally loses it.** The card is **10 frozen PASS +
  G0b pending its Lean lane**; G11a is NO-GO. This is the rule working: tests decide, and a
  test can take a row down. No owner decision was needed — the frozen text fixed the reading.

## 37. SUPERSESSION 25: the single path is dead — the depth law fails on a proved pair collision; the ceiling is what the tests give

- **QW11_Q_DEPTH: ORDER-NOT-VERIFIED + DEPTH-LAW-FAILS.** The record's own rows do not give
  neon's ordering: the chain fails at SPARC < KiDS (KiDS-ISO -0.293 dex mean, KiDS-G11a
  -1.093). The exact ceiling of ALL monotone depth laws is t_min = 4.807 S canonical / 4.770 S
  alt against the bar of 2 (2.40x/2.39x), and the best of 384 geometric-constant evaluations
  misses by 11.42/11.55 S (5.7x). The ceiling is set by ONE pair, HUD-G10c vs KiDS-G11a (equal
  to the full eight-family t_min to 1e-15): at 0.501 dex shallower depth the pair needs a
  0.377 dex swing the wrong way (slope -0.75 dex/dex, flipping to +1.41 dex/dex). A second
  solver-free obstruction: WB-G2 vs HUD (+0.083 dex = +2.4S can, +0.118 = +3.4S alt). Dropping
  the HUD family alone drops the ceiling to 1.070/1.477 S — the HUD family is the only family
  the depth axis cannot carry.
- **QW9_S14B_FLUX: R2 second half OPEN** — the calculus layer is proved; the ball/S^2 Gauss
  flux lemma is not, and the six remaining statements are frozen as exact Props, not axioms.
- **The theory path is now exhausted.** Every live theory move has been run to its obstruction:
  the depth law fails (above), the G16 one-gate miss widens under the record's own baryons,
  G11a is UNIVERSAL (NO-GO) by its frozen text, G15 is unreachable at this gamma_hat (floor
  irreducible), the Bullet condensate has no amplitude, and kappa stays FITTED. The honest card
  is **10 frozen PASS**. The remaining seven rows are data and test words: G0b (Lean lane
  pending), G11a (NO-GO), G13a (level +0.239/+0.252, Z 8.6/9.1), G10c (D10c datum count),
  G15 (DR5 or re-registration), G16 (D16), G2 (DR5 if WAITS).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
