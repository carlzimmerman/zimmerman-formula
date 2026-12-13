# MASTER_CARD_2026_12_12 — the theory, as certified

This is the maximum certifiable object of the record at `qwen_4_push` wave 2026-12-12.
It is a **conditional certificate**, not a zero-assumption theory: every premise is printed
as a theorem hypothesis or as a row in column B, and every fitted constant sits in its own
line with its exact premise. No unstated assumption remains. Machine check:
`python3 check_master_card.py` (verifies every column-A audit capture and count).

Termination line: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings
never pooled; adopts nothing; changes no gate word.

## Column A — PROVED (Lean 4.34.0-rc2 / Mathlib 85e3a25e006c, axioms exactly
[propext, Classical.choice, Quot.sound], 0 sorry, twins fail on content, controls compile)

| what it certifies | lane | namespace | theorems | capture |
|---|---|---|---|---|
| S2b: unique minimiser on every bounded measurable domain (d=1,2,3; ball/cube) | QW5_S2B_MULTID | QW5.S2bMulti | 150 | qwmd_axioms.out |
| S2b weak space (floor -> five statements, factored form) | QW5_S2B_BUILD | QW5 | 80 | qw5_s2b_axioms.out |
| WeakSeqCompact + ExistsUniqueMin closure | QW5_S2B_CLOSE | QW5.S2bBuild | 83 | qw5_s2b_close_axioms.out |
| WSEQ assembly (Banach-Alaoglu at Mathlib WeakDual) | QW5_WSEQ | QW5.S2bClose | 35 | qw5wseq_axioms.out |
| Form B's exact flux: K.c/K.a0^2 * (|p-q|^3/(K.a0+|p-q|)) <= <Df p - Df q, p - q> | record S2b/FormB.lean | Spine4.S2b | 4 (probed) | FINAL_CHECK_2026_12_12.md |
| Lambda > 0: two roots, kappas, conformal factors; clock regular | QW5_B7_LAMBDA | QW5B7L | 82 | qw5b7_axioms.out |
| Moving clock: index-one DAE, one double characteristic speed, Green operator, T* = 0.1076/0.1178 tau | QW5_SHORTTIME | QW5Chain5 | 23 | qw5st_axioms.out |
| CHAIN5 implication + frozen H1-H6 bridge | QW5_CHAIN5 / MOVING_BRIDGE | Astra63.Bridge / Unheld | 3 + 5 | qw5c5_axioms.out, qw5_bridge_axioms.out |
| Slip: c = 0 at first order; erad closed; rho_nonneg; slip removes lensing mass | QW5_R5_SLIP | QW5R5 | 13 | qw5r5_axioms.out |
| Caustic transport: distributional d_t mu + d_r(v mu) = 0 | QW5_CAUSTIC_TRANSPORT | QW5.CausticTransport | 30 | qw5_ct_axioms.out |
| Moving-surface law with flux term; z_inequality_flux | QW5_CERT_MOTION | QW5CertMotion | 13 | qw5cm_axioms.out |
| Health screen: H = {0<alpha<2 and (eps>0 or eps<-2/3)}; (0,0) degenerate | QW5_HEALTH_SCREEN | QW5HS | 53 | qw5hs_axioms.out |
| P-elimination: the frozen implication | QW5_P_ELIM | QW5PE | 21 | qw5pe_axioms.out |
| S14b trace: O1 closed; C1-C10 proved; inner-face Neumann term | QW5_S14B_TRACE | QW5.S14bT | 101 | qw5_s14bt_axioms.out |
| S14b energy/decay: Morawetz, no growing mode | QW5_ELV1_FINISH | QW5EF | 30 | qw5ef_axioms.out |
| Formation normalisation is TRANSPORT (selects no amount) | QW5_FORMATION_NORM | QW5FormationNorm | 6 | norm_axioms.out |
| Carrier dynamics held family NO-GO | QW5_CARRIER_DYN | QW5CarrierDyn | 9 | qw5_axioms.out |
| Carrier non-held annulus solved | QW5_CARRIER_NONHELD | QW5CarrierNonheld | 10 | qw5nh_axioms.out |
| J-form: symmetriser impossible on the full symbol; constructed on C^4/ker G | QW5_J_FORM | QW5JF | 16 | qw5jf_axioms.out |
| J derive: the boundary-form machinery | QW5_J_DERIVE | QW5J | 23 | qw5j_axioms.out |
| Phantom health: the cut-off gate | QW6_PHANTOM_HEALTH | QW6 | 17 | qw6_axioms.out |

Independent audits covering 663 theorems at 0 mismatches: VERIFY_LEAN_A (7 lanes, 343
theorems, 0 mismatches), VERIFY_LEAN_B (7/7 lean lanes match, 320 theorems, 3 bridge
declarations), VERIFY_NUM (287 numbers, 280 MATCH, 7 DIFF; 30/30 JSONs; 9/9 criteria
first-pass). Fresh two-file run: FINAL_CHECK_2026_12_12.md (S2B 150 + B7 82 + FormB flux,
all `[propext, Classical.choice, Quot.sound]`). Claim audit (not Lean): QW5_STRONG_AUDIT
(98b75baa12) — 29 strong-force claims: 9 DERIVED, 4 PROVED NO-GO, 8 CANDIDATE-WITH-NON-CLAIMS,
4 CLOSED, 4 FAILED; honest sentence: **no strong-force prediction exists**.

## Column B — POSTULATED or FITTED (each with its exact premise; nothing hidden)

| item | status | exact premise / why it is not derived |
|---|---|---|
| Lambda | INPUT | the value enters with the gauge construction's internal curvature (DESITTER_GAUGE_MOND_SCALE 4.1); Eq. (1) ties a0 to Lambda, it does not predict Lambda |
| kappa = 1/2 | FITTED | the one free O(1) number (DESITTER_GAUGE_MOND_SCALE 3.3); k01-k04 proved no action in the present class fixes it; k05 H1 closed the horizon reading (max A Lambda = 12 pi; M(R*)sqrt(Lambda) = -18.493) |
| share 5.41 | FITTED | FORMATION_NORM: the normalisation is transport, selects no amount |
| L* = 25 pc | FITTED | TWO_LENGTH: no record-fixed mechanism spans the 641x pair; L* stays the long length, not derived |
| P_EX, P_DON | POSTULATED | QW5_ACTION_TERM: the existing action carries zero charge flux (conservation lemma); the minimal term S_Sigma = int dtau int dx 4 pi x^2 J_s d_x theta, selected by the clock's shift symmetry, needs these two postulates |
| rule 6 / P14 / P16 | ADOPTED | record-level adopted statements, printed, never re-fit |
| g_ext values | FIXED | the record's two committed values straddle SFA1's length (6.84313 / 7.07401 kAU), never pooled |

## Column C — DATA (the fork that decides; no theory move can open these)

| row | datum needed | standing today |
|---|---|---|
| G10c | SLACS central dark fraction 60.5% Chabrier / 31.0% Salpeter, X-COP R500 deficit, HUD deficits 0.185/0.223 dex | proved unreachable by all 512 subsets (55x; f=1 ceiling 1.444x; aperture 1.203x); the phantom-health gate is the one theory bet |
| G13a | cluster outer shear within |Z| <= 2 | no framework realization (CLUSTER_U_DYN: alpha_req 0.75/0.60 > alpha_hold 0.15/0.30; f_need > 1 vs FDP1) |
| G2 | a registered post-DR4 D15 landing LAW_FIRST_EXCLUDED at 3 sigma_b | DR4 label UNDECIDED (0.38/0.60 sigma from anchor); sigma_b floor 0.0412 being attacked by DR4_COMPANION + D15_PROTOCOL |
| G15 | the registered post-DR4 sample separating the readings | pending |
| G16 | D16 disc-shape data plus a blind pass | pending; QW6_G16_AXI2D computes the existing law's 2D prediction with zero new parameters |
| G11a | a measured depletion d >= 0.5957795496 (D1) / 0.3172873259 (D3) | absent from the record; the table reading's ceiling is 1.6115852635 |
| G0b | the owner's clause decision (D_3 >= 1 vs delivered >= 5.41 M_b, ratio 1.657726x/1.829908x) | routed; not a derivation |

## The honest sentence

A theory of gravity with **zero assumptions** does not exist in this record and is not
reachable by any lane in any suggestion folder: Lambda is an input and kappa is fitted, and
no proposed route (k01-k05, L40, the second-scalar class, the DE join) derives either. What
is delivered instead is the thing that can be certified: **a theory with zero *unstated*
assumptions** — the conditional certificate above, every premise printed, every fitted
constant in its own row, every deciding datum named, and the proved column machine-checked
at exactly [propext, Classical.choice, Quot.sound] with 0 sorry.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
