# another_kappa_attempt

Lane `deepseek_push/another_kappa_attempt` (2026-12-16). Information only; adopts nothing;
changes no gate word; **kappa = 1/2, 5.41, L\* FITTED**; footings never pooled.

**Headline (as pre-registered): `CONDITIONAL-NEW-PRINCIPLE, OBSTRUCTION CERTIFIED, kappa = 1/2
still FITTED`.**

- FROZEN_CRITERIA.md (commit `4f0d5f963a`, alone) pre-registers ONE new class not on the closed
  list (horizon geometry, action zero-mode, channel count, formation/fold/capacity, GF one-integer):
  the **statistical-moment class P-G** — the vacuum acceleration field is an isotropic 3D Gaussian
  (max-entropy) whose mean magnitude is the de Sitter thermal acceleration a_T = k_B T_dS c/hbar,
  and whose rms a0 is the MOND scale. Exact landing: a0 = a_T sqrt(3 pi/8) = (1/2)c sqrt(G rho)
  exactly, i.e. kappa = 1/2 with no chosen constant. Only d = 3 spatial dimensions lands on 1/2
  among d-dimensional Gaussians (d=1 0.5774, d=2 0.5198, d=3 0.5, d=4 0.4901, ...).
- New obstruction G4: no rational count N has N sqrt(8 pi/3) = 1/2 (would make pi rational);
  more generally N = alpha pi^m with alpha algebraic forces m = -1/2, alpha = sqrt(6)/8, i.e.
  N = sqrt(3/(32 pi)) = sqrt(6)/(8 sqrt(pi)). Every successful algebraic-factor derivation must
  carry a 1/sqrt(pi).
- Honest status: P-G is a named statistical principle, NOT derived from the v3s action. The lane
  does not claim kappa is derived. kappa = 1/2 stays FITTED.
- Script `kappa3_checks.py`: 15/15 checks PASS (exit 0); `KAPPA3_MUTATE=1`: 14/15, C6b fails as
  declared (exit 1). Lean: `AnotherKappa.lean` (12 theorems, zero sorry, axioms subset
  {propext, Classical.choice, Quot.sound}); installed as the lake library `AnotherKappa`.

Files:
- `FROZEN_CRITERIA.md` — charter (committed alone before any script, Lean file or number).
- `RESULT.md` — the note: answer first, exact tables, why new, status, falsifiers, Lean list.
- `kappa3_checks.py`, `kappa3_checks.out`, `kappa3_checks_MUTATE.out`, `kappa3_results.json`,
  `kappa3_results_MUTATE.json` — the checks and outputs (C1–C11).
- `AnotherKappa.lean` — canonical Lean certificate source.
- `build.sh` — reproduction (python normal + MUTATE, lake build, axioms, sorry check).

Follow-up (`FOLLOWUP.md`, `FROZEN_CRITERIA_FOLLOWUP.md`, `kappa4_pg_uniformity.py`): the literal
classical single-draw reading of P-G is excluded by the record's SPARC RAR scatter (predicted
0.104975 dex vs observed total 0.056047 dex; W1 `SINGLE-DRAW-EXCLUDED`; sample-averaged
refinement 0.075831 dex still above observed total); it survives only as an ensemble/quantum
statement (or N_cells >= 3.5, ell_c/R <= 0.30 for a <=30% contribution). Rival max-entropy-at-
fixed-mean principle P-ME gives kappa_ME = 0.531923 != 1/2 exactly (W2 `ME-NOT-HALF`), so 1/2 is
selected by the Gaussian (fixed-variance) premise, not by a_T alone. Flux weighting v^p maps
chi_3 to chi_{3+p}; only p = 0 hits 1/2 (W3 `ONLY-P0`). kappa = 1/2 still FITTED. Lean for the
rival inequality: `AnotherKappaFollowup.lean` (2 theorems, `laplace_rival_not_half`, axioms
`{propext, Classical.choice, Quot.sound}`).

K5 thermal-vector derivation (`K5_DERIVATION.md`, `FROZEN_CRITERIA_THERMAL.md`,
`kappa5_thermal_derivation.py`, `ThermalKappa.lean`): the user asked for kappa to be **derived**,
not left conditional. New structure TVP (stated in full, no adjustable number): the vacuum
acceleration field is a 3-component canonical degree of freedom in the de Sitter Gibbs state at
T_dS = hbar H/(2 pi k_B); its one-point law is the max-entropy law at fixed mean energy (the
Gaussian is now DERIVED, not posited -- sympy Euler-Lagrange + finite Gibbs/KL; Lean
`maxent_finset`, `maxent_finset_eq`, `kl_nonneg`, `kl_eq_zero_iff`); mean magnitude = a_T =
c k_B T_dS/hbar; MOND scale = rms. Result: a0 = a_T sqrt(3 pi/8) = (1/2) c sqrt(G rho)
exactly, kappa = 1/2 with 0 free numerical constants (all from d=3, GH 2pi, Einstein 8pi,
Friedmann 3). Script 20/20 PASS exit 0; MUTATE d=2 14/20 exit 1 (V4 landing fails);
`ThermalKappa` lake build exit 0, 8 theorems, axioms [propext, Classical.choice, Quot.sound],
sorryAx 0. Verdict: **DERIVED-IN-TV COMPLETION**; **CONDITIONAL for frozen v3s** (k01 K2,
CFG891 N_half=0 stand; kappa = 1/2 stays FITTED there). Rivals: fixed-mean P-ME 0.531923 is not
a stationary thermal law; Unruh 2 pi reading gives kappa = pi; only d=3 hits 1/2; |Delta z| =
0.853 between 0.5 and 0.5319 at the record's combined kappa -- not decided today. Open step: J_x
cubic/quartic are O(1) at the rms (2/3, 1/2); nonlinear one-point law not computed. Adopts
nothing; changes no gate word; footings never pooled.

K6 closure theorem (`K6_CLOSURE.md`, `FROZEN_CRITERIA_K6.md`, `kappa6_closure.py`,
`ClosureKappa.lean`): mathematical closure of the derivation question. (i) Among isotropic
max-entropy energies |A|^p in d dimensions with integer d,p in 1..6, ONLY (d,p)=(3,2) [3 spatial
dimensions + quadratic energy = Gaussian] gives kappa=1/2 exactly (near misses d=2,p=4 0.500476,
d=3,p=1 0.531923, d=4,p=2 0.490070, d=1,p=2 0.577350). (ii) For the 3D Gaussian, ONLY the
dictionary (a_T=mean magnitude, a0=rms) hits 1/2; exact alternatives are different numbers
(rms-time sqrt(2/(3pi))=0.460659; mode-time 1/sqrt(pi)=0.564190; component-time sqrt(2/pi)=
0.797885; swapped 4/(3pi)=0.424413); equality forces pi=8/3,4,8 (irrational_pi; Lean
ClosureKappa 3 theorems, build exit 0, axioms standard, sorryAx 0). The dictionary is
irreducible: both moments scale with sigma and the frozen v3s action has no T_dS/a_T.
(iii) Mechanisms closed: log-branch monodromy n=S_dS/16~2e121 (dense grid); Euler identity
a0^2 V4/G=kappa^2 S_dS (rewriting; 1/2 <-> S_dS/4); six-conversion horizon menu pi-parity.
Verdict: CLASSIFICATION-UNIQUE (3,2), DICTIONARY-UNIQUE IRREDUCIBLE, MECHANISMS-CLOSED;
kappa=1/2 is a theorem of the Thermal-Vector Completion (K5) and UNDERIVABLE in frozen v3s
(modulus; k01 K2, CFG891 N_half=0, KPE1/D4F1/SGL1); kappa=1/2 FITTED in v3s; adopts nothing;
changes no gate word; footings never pooled.

K7 TVP dictionary derivation + TVP completion (`K7_DICTIONARY.md`,
`FROZEN_CRITERIA_K7.md`, `kappa7_dictionary.py`, `DictionaryKappa.lean`,
`OWNER_DECISION_2026-12-16_TVP_COMPLETION.md`): owner direction 2026-12-16 ("okay do it then";
"i want it derived bro"). The last missing input TVP-3 is DERIVED from the degree of the two
relations that define the scales: de Sitter temperature is Unruh-linear in acceleration
magnitude (degree 1) -> first moment a_T = M1 = mean = sqrt(8/pi) sigma; the vacuum relation
a0^2 = G rho c^2/4 and the a0-line LHS are quadratic (degree 2) -> second moment a0 = M2 = rms =
sqrt3 sigma. Then a0/a_T = sqrt(3pi/8), kappa = (M2/M1) kappa_PT = 1/2 exactly, zero free numbers.
Degree-selection table (q_T,q_v) in {1,2}^2: (1,1)/(2,2) kappa_PT=0.460659; (1,2) 1/2;
(2,1) 4/(3pi)=0.424413; only (1,2) hits. Script 11/11 PASS exit 0; MUTATE ((2,1) rms-as-thermal)
9/11 exit 1, D2/D3 fail as declared. Lean DictionaryKappa 3 theorems (kappa_dictionary_landing,
kappa_PT_ne_half, degree_selection_only_one_two), build exit 0, axioms standard, sorryAx 0.
TVP-1 (3-component canonical acceleration field, quadratic energy, de Sitter Gibbs state at T_dS)
is the completion's one structural postulate; TVP-2 Gaussian is K5 max-entropy; TVP-3 dictionary
is derived here. GATE: TVP COMPLETION: kappa = 1/2 DERIVED (adopted by owner decision). Frozen
v3s: kappa = 1/2 FITTED unchanged; no v3s equation or gate word moves; footings never pooled.

K8 robustness audit (`K8_ROBUSTNESS.md`, `FROZEN_CRITERIA_K8.md`, `kappa8_robustness.py`,
`RobustKappa.lean`): owner direction "keep going.. make it more robust". Info only relative to
frozen v3s: TVP COMPLETION kappa=1/2 DERIVED unchanged; v3s kappa=1/2 FITTED unchanged.
R1 exact microphysical invariance: 3D Gaussian ratio sqrt(3pi/8) independent of sigma and of
quantum coth; 5 stiffness/T/coth sets kappa=0.5 to 1e-15. R2 a_T=alpha cH/(2pi) -> kappa=alpha/2,
equality iff alpha=1 (Lean kappa_alpha, kappa_alpha_half_iff); empirical alpha=1.060292+-0.074850
z +0.806. R3 d=1..6 only d=3 exact; dkappa/dd(3)=-0.0132403. R4 anisotropy exact angular
quadrature: kappa(0)=1/2, symmetric derivative 0, c2 0.3167 sym / 0.2365 trace-fixed; CMB
epsilon 1e-5 shift <=3.2e-11. R5 noncentral chi3 coherent mean/EFE: total-rms kappa even in mu,
derivative 0, shifts -4.36/-154.6/-1807 ppm at 0.2/0.5/1.0 sigma; central-rms reading separate
and NOT the dictionary. R6 non-Gaussianity: generalized p dkappa/dp(2)=-0.0151862, p=2.1/1.9
0.4985583/0.5016039, p=4 0.4854918, p=1 0.5319230; quartic anharmonic dkappa/deps(0)=-1/2
exact -> exact 1/2 requires quadratic free energy (TVP-1). R7 finite-sample bias b=-0.0780434/N
(relative -7.1903%/N), MC 100/1000/10000 within 4 se; single-draw W1 excluded. R8 Lean
RobustKappa 3 theorems, build exit 0, axioms standard, sorryAx 0 (kappa_d1_ne_half 1/sqrt3 !=
1/2). R9 gates unchanged; footings never pooled.
