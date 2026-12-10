# DSC1: sweep of the DeepSeek folder for clues to form B's first-principles chain

Lane DSC1, 2026-12-10. Carl's decision (2026-12-10). Information only: adopts nothing, changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled. The cold component is cold dark energy.
Reading and judging only: no solver, no sweep, no Lean, no network. Every DeepSeek statement is read as a claim to check.

Read in full: `closure_2026_12_10/FPC1_first_principles_chain/CHAIN.md` with addenda A1 and A2. Swept under
`deepseek_push/`: FINAL_CHAIN_2026_12_10, LANDING_2026_12_10, SHARE_CHAIN_2026_12_10, OWN_THEORY_2026_12_10,
BREAKTHROUGH_CONDITIONS_2026_12_09, AGENTS_2026_12_10/FINAL_THEORY_2026_12_09, the WAVE10-16 briefs, the register
(CANDIDATE_LAWS_REGISTER), BREAK_PROPOSAL (observing plan, no chain content), and the REPORT/RESULT of CHAIN1,
CHAIN_CLOSE, CHARGE_SYM, CHARGE_DUST, DERIVE_LEAN (+ ATTEMPTS), G0B_DERIVE2, G0B_FIXED, G0B_HORIZON, G14_MAP, GAP1,
JOINTS, LAW_REGRADE, LEAN2, MECH_AUDIT, MECH_SYNTH, MULTICOMB, MUT2, SPINE3, SPREAD1, TWOKEY, VORTEX, plus
AGENTS_2026_12_09/KAPPA_VERDICT_2026_12_09. G0B_DERIVE, G10C_ACTION and G11A_FIX hold no report (one probe script each);
G10C_ACTION's probe is a HUD/SPARC key-gap table with no chain content.
Paths below are under `deepseek_push/` unless they start with `closure_` or `kappa_closure`.

Chain items: (1) the vacuum postulate / kappa; (2) the share X = 5.41; (3) L*; (4) rules 5 and 6 (P15, P16);
(C) the cited or postulated steps (P7 -> P1, the clock sector's zero FRW stress, P9's conservation, the PN clock).

## Clue table

| # | claim (formula) | file:line | item | status | settled by |
|---|---|---|---|---|---|
| 1 | Critical sphere: g(R_H) = (4 pi/3) G rho R_H = cH/2; a0 := g(R_H)/sqrt(8 pi/3) gives kappa = 1/2, "forced, not a chosen constant" | AGENTS_2026_12_10/LEAN2/RESULT.md:49-54, 103-122; LANDING_2026_12_10.md:151-177 | (1) | DUPLICATE. g(R_H) = cH/2 holds for any critical sphere; the 1/2 enters through the divisor sqrt(8 pi/3), which LEAN2 itself lists as H-footing, "a definitional choice" (line 113, 121). Equivalent to FPC1's vacuum postulate. | FPC1 `T4_iff`, `T7a_kappa_free`; CHAIN_CLOSE note (e9aa05216f): a second reading of the same 1/2; KME1 (5 of 538 mutants give 1/2, all premise A) |
| 2 | Tangherlini form a0 = c^2/(2 R*), R* = c/sqrt(G rho) = 2.894 L_dS; no SdS horizon there (R* sqrt(Lambda) = sqrt(8 pi) > sqrt 3, A Lambda = 32 pi^2 > 12 pi, M < 0) | AGENTS_2026_12_10/DERIVE_LEAN/ATTEMPTS.md:57-81 | (1) | DUPLICATE. R* is exactly FPC1's vacuum length L (G rho L = c^2/L, c^2 = 2 a0 L). The no-horizon certificate already stands. It shows the vacuum postulate cannot be read as a horizon. | `kappa_closure/k05_is_32pi_special.out`:41-46 |
| 3 | Coefficient-free horizon value kappa = sqrt(2/(3 pi)) = 0.4607 < 1/2 | LEAN2/RESULT.md:60-61 | (1) | DUPLICATE. Data-degenerate with 1/2 through the H0 tension; separating them needs a0 to 2.8 % against a 9.5 % floor. | `kappa_closure/README.md` k03 |
| 4 | kappa = gamma = 1/(1 + eps), eps = 3 Pbar/rho (slip sector); kappa = 1/2 needs gamma = 1/2 | AGENTS_2026_12_09/KAPPA_VERDICT_2026_12_09.md:16-25; DERIVE_LEAN/ATTEMPTS.md:32-55 | (1) | ALREADY VERIFIED. A sharpened no-go for every channel-count route: gamma = 1/2 is 2.2e4 times Cassini's bound. It derives nothing. | DeepSeek parent re-run; carried into the record as CLN1 fact `kv_slip`; KVR1 (no independent rule gives 1/2) |
| 5 | Two-channel count kappa = 1/N, N = 2 (chi^2 1.62 against BTFR 0.465 +- 0.076 and distance-free 0.551 +- 0.043) | DERIVE_LEAN/ATTEMPTS.md:16-30 | (1) | ALREADY REFUTED. The same lane's stress formula gives eps = 0, so kappa = 1 (6.14 / 8.40 sigma). NUMEROLOGY-LEVEL beside it: an integer fit to two measurements of 9-16 % width. | Row 4; KVR1; register A19 ("channel count basis-dependent") |
| 6 | The charge sector cannot set a0: K cancels from K(rho_b + N) = K rho_b + b - c, and W_Q(g^2/a0^2) is invariant under (g, a0) -> (lambda g, lambda a0) | DERIVE_LEAN/ATTEMPTS.md:83-104; DERIVE_LEAN/REPORT.md:102-104 | (1), (2) | DUPLICATE. A clean certificate, but the record already has it (J -> J + C symmetry: no equation of the action ties a0 to Lambda). | `kappa_closure/README.md` k01; FPC1 `T7a`; KAV1 |
| 7 | Share chain X = 16/3 = (4/3)/kappa^2 = Z^2/(2 pi); "G0b candidate PASSES" | SHARE_CHAIN_2026_12_10.md:18-24, 40-47; FINAL_CHAIN_2026_12_10.md:33-41 | (2) | ALREADY REFUTED. In form B's tied cosmology the CMB costs 16/3 Delta chi2 +21 / +25. The tie has no mechanism (the share is an initial condition on a flat direction), and the look-elsewhere p is 0.82. DeepSeek's JOINTS J4 reproduces +21.145. | XKP1 RESULT.md:10-25; JOINTS/REPORT.md:12, 133 |
| 8 | 16/3 x (1 + 2 alpha) = 5.41117 | AGENTS_2026_12_10/G0B_HORIZON/REPORT.md:3-16; GAP1/REPORT.md:139-141 | (2) | NUMEROLOGY-LEVEL. Target window +-0.05 %. DeepSeek's own count: 3 hits at c <= 4 (p 0.065), 67 at c <= 6 (p 0.021), and 17/pi also hits. It misses the CMB's 5.4070 by 0.077 %. Wrong sign for a one-loop correction. | G0B_HORIZON (DeepSeek); XKP1 look-elsewhere |
| 9 | Invariant a0^2 S = c^4 Lambda/(6 pi) = (c H_Lam)^2/(2 pi), exact iff S = 4/(3 kappa^2) | AGENTS_2026_12_10/JOINTS/REPORT.md:48-79 | (2) | DUPLICATE. XKP1's hypothesis H rewritten as an identity; no mechanism. | XKP1 |
| 10 | Horizon normalisation: share = x^2 lambda with x = mu_K/H = 1.72 and lambda = 5.41/1.72^2 | AGENTS_2026_12_10/SPINE3/RESULT.md:43-48, 61; OWN_THEORY_2026_12_10.md:31, 85-88 | (2) | RESTATES THE FIT: lambda is chosen so that x = 1.72 returns 541/100, and SPINE3 labels H-HORIZON-COEFF "a prediction, not a derivation". The 1.72 is also mislabeled (see contradictions). | SPINE3 itself; RPS1 and LSM1 M1 (mu_K bounds) |
| 11 | Horizon count: the volume cancels; N_q/N_b = 5.41 forces m_q = 0.99943 m_p; rank 1 | SPINE3/RESULT.md:38-41; DERIVE_LEAN/ATTEMPTS.md:121-142 | (2) | DUPLICATE (consistent): Lean certificates that counting cannot fix X. | FPC1 `T7b_X_Lstar_free`; Carl's decision (2026-12-10) reading 5.41 as free |
| 12 | CMB "fixed point" 5.4070; rank 2 in 3 unknowns (curve beta M = 5.4070 M_Pl); 5.41 - 5.4070 = 3/1000 is a rounding; free-H0 share 5.2137 +- 0.058 | AGENTS_2026_12_10/G0B_FIXED/REPORT.md:3-10, 36-46, 201-221 | (2) | DUPLICATE. The 5.41 on the CMB side exists only once h is tied to a0 at kappa = 1/2. The two fitted constants are coupled through the data, not through the action. The attractor branch is ATT1's closed class. | CSA1; XKP1 (H0 freed: +2.7); ATT1 |
| 13 | Clock flow delivers 1-7 % (2-12 % seeded) of rule 6's charge; the n = rho_ph identification has residual -0.663 inside R_3; the needed charge per baryon varies 16-33x along one halo history | AGENTS_2026_12_10/G0B_DERIVE2/REPORT.md:3-15 | (2), (4) | DUPLICATE. | ZBS2, ZBS3, OCS1; `CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md` (G0b NO-GO (PROVEN)) |
| 14 | Share observable fork: O1, the direct Planck ratio 5.3643 +- 0.0646, holds 16/3 at 0.48 sigma; O2, the acoustic inversion 5.4070 +- 0.0062; "16/3 PERMITTED" | AGENTS_2026_12_10/G14_MAP/REPORT.md:3-5, 125; FINAL_CHAIN_2026_12_10.md:64-71, 83-112 | (2) | ALREADY REFUTED as a route to the share. O1 is a ratio fitted inside LCDM. In form B's own cosmology the likelihood wants 5.41 (row 7). This is a G14 criterion question, not a derivation. | XKP1 |
| 15 | ACT DR6 + Planck joint share 5.2747 +- 0.0395, favouring 16/3 | FINAL_CHAIN_2026_12_10.md:118-126 | (2) | NUMEROLOGY-LEVEL and UNSOURCED. The densities are quoted from "the note", with no committed file. Same LCDM-fit objection as row 14. | XKP1 |
| 16 | Body screen l = sqrt(G M_b/a0) (0.0614 pc at 2.5 Msun) | OWN_THEORY_2026_12_10.md:55-61; LANDING_2026_12_10.md:67-68 | (3) | ALREADY REFUTED. It is the wide-binary body length, not form B's L*. | SPREAD1 (0/86; LANDING:115-128); BST1 rows c1 and c5; HFX1 |
| 17 | L* = sigma^2/a0 (24 pc at 8.33 km/s) | CANDIDATE_LAWS_REGISTER.md:711, 774 | (3) | ALREADY REFUTED as a free-medium stiffness (the register's own D8 erratum: sigma_c <= 1.70 / 0.845 km/s). Otherwise it trades L* for sigma. | `doors_push_2026_10_22/D8_Lstar_value`; LSM1 M3 (TRADES A CONSTANT) |
| 18 | Inner screen anomaly a_P = G M/L*^2; M_crit = 3.87e5 Msun | CANDIDATE_LAWS_REGISTER.md:697 | (3) | DUPLICATE. This is the screen's inner value, not L*. | FPC1 A2 `gx_inner_value`; SKY1 |
| 19 | L* window 24-90 pc from LITTLE THINGS cores (R_core 53 pc at L* = 24 pc) | CANDIDATE_LAWS_REGISTER.md:692 | (3) | A measurement bound, not a derivation. L* stays FITTED. | G6 (L* >= 21.7 / 22.9 pc); LSM1 |
| 20 | Static weak limit of action (A): div[mu grad Phi] + mu_K^2 Phi = 4 pi G rho_b. The sign is Helmholtz (indefinite). At P9 (mu_K = 1e9/Mpc, 1/mu_K = 206 AU), mu_K r = 1e6 at 1 kpc, "not a small perturbation of the law" | AGENTS_2026_12_10/JOINTS/REPORT.md:81-131 | (C) P7 -> P1 | VERIFIED IN PART. The sign matches DRV1 `SPINE.md`:40, PNX1 RESULT.md:37-38 (Helmholtz, not PPN form) and FPC1 A2 (a mass term has the wrong sign for a screen). The size matches FBR1 at P9 (the -mu_K^2 (phi + C)/K term "not evaluated"). Its consequence for the chain is UNTESTED: Lead 1. | FBR1 `DEPARTURES.md`:21, 36; `G0B_AT_P9.md` result 2; RPS1 (mu_K window empty); HLT1 (rho_tau carries the term) |
| 21 | Khronon charge conservation d_t N + div(xi_x N) = 0: the jet-algebra residual is a non-zero x-total-derivative, the function-level residual is 0 | SPINE3/RESULT.md:26-34, 68-82 | (C) P9 | VERIFIED at function level (sympy), OPEN in Lean. CHAIN_CLOSE names it the second missing link. Lead 2. | ZBS2; CHAIN_CLOSE REPORT.md:20-22 |
| 22 | Card 11/4/2: G13a PASSES (exact shell +1.812 / +1.802, A = 0.39 / 0.35 feasible); CHAIN1's "maximum feasible card 11/4/2" | LANDING_2026_12_10.md:5-23, 84-113; FINAL_CHAIN_2026_12_10.md:43-53 | none (gate card) | ALREADY REFUTED. The shell omits -C/3 r1^3; correct +2.005 / +1.950; A_max 0.175. CHAIN1's ceiling inherits the error. | VG13 RESULT.md:8-30 |
| 23 | The hyperbola closure g^2 - g_N^2 = a0 g_N is a different law from g^2/(a0 + g) = g_N | DERIVE_LEAN/REPORT.md:91-95 | law form | DUPLICATE (consistent). The cap principle selects muB, i.e. the QUMOND form. | FPC1 `T1_cap_iff_law`, `T2_mu_forced`; LAW_REGRADE |
| 24 | Lensing depends on (Phi, Psi) only through Phi + Psi; lensing/dynamical = (1 + slip)/2 | LEAN2/RESULT.md:64-80 | (C) P12 | DUPLICATE (standard). | FPC1 A1 `null_slowness` |

Rules 5 and 6 (P15, P16): the sweep found nothing beyond row 13. DeepSeek's files treat both as rules that are not
solutions of the action (G0B_DERIVE2/REPORT.md:380).

## Untested leads (two survive the strictness rule; no third does)

**Lead 1: P7 -> P1 at P9, the mu_K^2 term (rows 20, 12).** CHAIN_CLOSE names P7 -> P1 as the exact missing link: the
static weak limit of action (A) reaching the AQUAL class with mu = muB. At the adopted stiffness P9 that limit carries
+mu_K^2 Phi, or equivalently the background term -mu_K^2 (phi + C)/K inside HLT1's rho_tau, with mu_K r of order 1e6
on galaxy scales. FBR1 left this term unevaluated.
- Kill test, using only what is on disk:
  - Take the record's SPARC rotation-curve rows, the record's choice of the clock constant C (HLT1 / FBR1), and JOINTS
    `j3_audit.py`'s exact functional.
  - Evaluate R = |mu_K^2 (Phi + C)| / |div(mu grad Phi)| at every graded radius (0.5-30 kpc) at P9, on each footing
    separately.
- PASS for the chain: R <= 1e-3 at every graded radius on both footings. Either C absorbs the term or rho_tau vanishes
  in galaxies. The Lean target then reads "AQUAL with muB plus a remainder <= R".
- FAIL: R >= 0.1 at any graded radius. Then (A) at P9 does not reduce to the AQUAL class in galaxies, and P7 -> P1
  holds only in the mu_K -> 0 sector, which conflicts with BBN and the CMB (RPS1). The cap principle and the AQUAL class
  stay independent postulates and are not a consequence of the action.
- Prior: FAIL is the likelier outcome. FBR1's G0B_AT_P9 result 2 (one stiffness cannot keep the cold component on the
  web and out of galaxies) and J3's size both point that way. Either outcome sharpens the chain's missing link; neither
  derives a constant.

**Lead 2: SPINE3 F1, the khronon charge's conservation, in function algebra (row 21).**
- Kill test:
  - Library on disk: `fable_independent_2026/lean_2026` (Mathlib, `SPINE3/Carrier.lean`).
  - Carry ZBS2's explicit composite psi = Phi - xi_t - xi_x^2/2 as a function, not a jet.
  - Prove 2 (d_t N + d_x(xi_x N)) + EL_xi = 0 pointwise for C^3 fields with `HasDerivAt`, first in 1+1, then in 3+1.
- PASS: the proof compiles with 0 sorryAx and axioms {propext, Classical.choice, Quot.sound}, and a wrong-sign-flux
  mutant exits 1. The khronon part of P9's conservation then moves from cited to proved.
- FAIL: a non-zero function-level residual. That would contradict ZBS2's sympy check and SPINE3's `probe_flux_choice.py`.
- Prior: PASS is very likely. It closes the record's second missing link. It leaves the clock sector's zero FRW stress
  cited (QX17B) and touches none of items (1)-(4).

No clue makes kappa, X or L* the output of a calculation. Rows 7, 8, 10, 12, 14 and 15 are number matches or
restatements of the fit. Rows 1-6 and 11 are certificates the record already holds.

## Where DeepSeek's files contradict the record

1. **The 11/4/2 card and G13a PASSES.**
   - DeepSeek: LANDING_2026_12_10.md:5-23 (called "the one gate-word change of this session"), FINAL_CHAIN_2026_12_10.md:43-53, LANDING:84-113 (CHAIN1).
   - Record: VG13 RESULT.md:8-30 (the shell bug, +2.005 / +1.950, A infeasible). The record card is 10 / 4 / 2 / 1 NO-GO
     (`CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md`:24-28). No DeepSeek file moves a gate word.
2. **kappa "MACHINE-CERTIFIED", "forced as (4 pi/3)(3/(8 pi)), not a chosen constant".**
   - DeepSeek: LANDING_2026_12_10.md:151, 171-177; FINAL_CHAIN_2026_12_10.md:25-32; LEAN2/RESULT.md:110-111.
   - Record: FPC1 CHAIN.md:84-86 (the vacuum postulate is exactly equivalent to kappa = 1/2), KFP1 T6, KME1.
   - LEAN2's own line 113 (H-footing) is the definition that carries the 1/2.
   - DeepSeek's FINAL_THEORY_2026_12_09.md:3 and DERIVE_LEAN/REPORT.md:74-78 call kappa FITTED, so the folder
     contradicts itself.
3. **16/3 as forced by kappa = 1/2, and "G0b candidate PASSES".**
   - DeepSeek: SHARE_CHAIN_2026_12_10.md:40-47; LANDING_2026_12_10.md:49-53, 69-71; FINAL_CHAIN_2026_12_10.md:33-41.
   - Record: XKP1 RESULT.md:10-25 (INCONSISTENT; no relation X = f(kappa) follows from the action); G0b NO-GO
     (PROVEN) by Carl's decision (2026-12-10).
   - DeepSeek's own G0B_HORIZON/REPORT.md:3-6 and DERIVE_LEAN/ATTEMPTS.md:164-165 call 16/3 "the FITTED kappa restated".
4. **"Its two numbers have first-principles origins".**
   - DeepSeek: FINAL_CHAIN_2026_12_10.md:72-79; LANDING_2026_12_10.md:68-71.
   - Record: FPC1 CHAIN.md:82-93 ("What is not derived", items i-iii).
5. **mu_K/H = 1.72.**
   - DeepSeek: OWN_THEORY_2026_12_10.md:24, 31 takes MUT2's 0.4/Mpc as mu_K. MUT2/REPORT.md:37 defines it as the
     chameleon's mass m.
   - OWN_THEORY quotes H as 0.232/Mpc, but H0/c = 2.25e-4/Mpc. With the record's H0, m/H is about 1.8e3 (H0) or 2.2e3
     (H_Lam), not 1.72.
   - A khronon mu_K of 0.4/Mpc would also sit far below the BBN floor of 8.89e6/Mpc (RPS1; LSM1 M1).
   - SPINE3 F4 (RESULT.md:43-48) inherits the 1.72.

## Does the sweep change the chain's "not derived" list?

**No.**
- (1) The vacuum postulate is still a postulate, equivalent to kappa = 1/2. DeepSeek's sphere, Tangherlini, GHY and
  channel-count routes are all on record already, either as restatements of it or as no-gos.
- (2) X = 5.41 stays a measured initial condition. The 16/3 tie and the 2-alpha correction are refuted or
  numerology-level. The horizon-count certificates agree with `T7b_X_Lstar_free`.
- (3) L* stays a measured coupling. DeepSeek's body-screen length is a different, refuted object.
- (4) Rules 5 and 6 received nothing new.

Two cited steps have concrete, runnable tests: P7 -> P1 at P9 (Lead 1) and the khronon conservation in Lean (Lead 2).
At most they would sharpen or close those links. kappa = 1/2, 5.41 and L* stay FITTED.


## ERRATUM 2026-12-10 (forward, append-only): the tilt sign of the C5 clock composite

Carl's decision (2026-12-10): `closure_2026_12_10/CARLS_DECISION_2026-12-10_ZBS2_TILT_SIGN_ERRATUM.md`. Nothing above is edited.

Lead 2 of this sweep (row 21 and the kill test) quotes ZBS2's composite psi = Phi - xi_t - xi_x^2/2; the C5 composite is psi = -ln Q = Phi - xi_t + |grad xi|^2/2 (QX17's Q with tau = t + xi; FPC1 A6 Part A),
not Phi - xi_t - |grad xi|^2/2. The tilt term of ZBS2's own criteria, -(1/2) Pi |grad xi|^2, was folded into psi with
the wrong sign in `zbs2_q1.py` (line 67 and the 3+1 `psi3`). With the corrected composite the khronon charge moves with
v = -grad xi (the leaf normal), its conservation law reads d_t N + div(-grad xi N) = 0, and a positive charge falls into
wells (Jeans scale mu_K). With the slipped composite a positive charge would repel itself. Form B's own reductions
(FLH1, JSS1, SMF1: theta_t + theta_x^2/2 + Phi) already carry the correct sign, and every dust dispersion on the
record is the attractive one. Source: `closure_2026_12_10/FPC1_first_principles_chain/RESULT_A6.md`, `FPC1_A6.lean`
(`dust_euler`, `xi_conservation_covariant`, `jeans_iff_sq_plus`). No graded number found depends on the sign. Changes
no gate word; kappa = 1/2, 5.41 and L* stay FITTED.

What stands here: the lead (prove the charge's conservation at function level) was run as FPC1 A4 and corrected by FPC1 A6. What changes: read the composite in this file's Lead 2 as the corrected one.


## ADDENDUM 2026-12-10b (append-only): the other stream's lanes after the first sweep

Carl's decision (2026-12-10). Read-only pass over `deepseek_push/` commits and files dated after this sweep's first
pass (HORIZON_JOIN, DIAL1, MUK_CENSUS, ONESHOT, G10C_ENV, BH_CHAIN, and STIFF1 as it stood on disk, not yet committed).
Numbers are quoted from those files; none is recomputed here. Information only; adopts nothing; changes no gate word;
kappa = 1/2, 5.41 and L* stay FITTED. Nothing above is edited.

| # | lane | what it says | status against the record | use for the chain |
|---|---|---|---|---|
| 25 | HORIZON_JOIN | NO JOIN: the vacuum postulate's length c/sqrt(G rho) equals the horizon lane's R* by shared Friedmann algebra; the horizon's own coefficient-free count gives kappa = 0.460659, not 1/2 | agrees with the record (0.4607; BST1, MCM1) | none: the vacuum postulate stays a premise, equivalent to kappa = 1/2 (FPC1 `T4_iff`) |
| 26 | DIAL1 | PASSES: the share locked at 16/3 fits the CMB at Delta chi2 +0.409 if a0 moves +1.217 % (its two dials compose into one factor on a0); at the record's a0 the same lock costs +21.145 | consistent with XKP1 (the tie is INCONSISTENT at the record's a0); the pass is bought by refitting a0, which the lane says itself | none as a derivation: with the a0-H0 tie the pair (kappa, X) lies on one curve; (1/2, 5.41) and (about 0.506, 16/3) are both on it; neither value is forced |
| 27 | MUK_CENSUS | 43 mass-scale rows; "1.72" traced to a chameleon mass over a stale H; proposes mu_K = 1.72 H0/c = 3.8669e-4 per Mpc as "the clock's mass" and says FPC1 A5's size claim is false there | A5's Lean pair and its three size rows are recomputed by that lane and STAND; the proposed value is the small-stiffness horn: the lane's own row reads "not cold by z 3400", and the record's floors are 8.89e6 per Mpc (BBN) and 17 per Mpc (forest). A5 itself gives the small ratio at 0.063 per Mpc (`L4_KiDS_ratio`) | none: choosing a small mu_K restates the one-stiffness problem from the galaxy side; it does not make rule 6 a limit of the adopted point |
| 28 | STIFF1 (on disk, uncommitted) | OPEN; names a "missing term" mu_0^2 (rho_b/rho_*)^p psi^2 with p >= 1.5311, from a band "mu_eff >= 198 per Mpc at rho_b = 1e-21 kg/m^3 and <= 1.00 per Mpc at 1e-24" | ERRATUM CANDIDATE for that lane (not applied; it is another stream's file): the record's floors are cosmological (forest, lensing web, BBN: FLH1 FROZEN_CRITERIA.md lines 52-53 and RPS1's gates) and its ceiling is for galaxy hosts (FLH1 line 54, 0.063 per Mpc); the band puts the floor on galaxies. A term anchored at 198 per Mpc at galaxy density leaves the cold term on inside galaxies, where FPC1 A5 proves the law needs it absent. Not audited line by line | none as stated. A density key in the record's direction is graded by OSP1 (function of the cold density) and is not on record for the baryon density |
| 29 | ONESHOT | the other stream's version with a cold sector and a threshold speed v* marked DATUM: NOT ALL-PASS, no row gained | the threshold is not derived (the lane says so) | none |
| 30 | BH_CHAIN | integrates BHS1 / BHR1: stealth Schwarzschild-de Sitter hole; no mark on the relations; one tension row (King balance) | agrees with BHS1 / BHR1 | done in Lean as FPC1 A8 (`closed_chain_bh`), with the falling / held branch theorems |
| 31 | G10C_ENV | NO: the faint gas-rich galaxies' deficit is not environmental at fixed mass | data row, outside the chain | none |

Net: no new lane makes kappa, the share or L* an output, and none supplies rule 6's condition. Two points carry
forward: the pair (kappa, X) is one curve under the a0-H0 tie (row 26), and the held / falling branch structure of
the clock (row 30, FPC1 A8).
