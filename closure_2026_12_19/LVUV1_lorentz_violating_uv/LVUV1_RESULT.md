# LVUV1 result: a Lorentz-violating (Hořava z = 3) UV extension of the CONE1 window

**Word: LVUV1-NO-OBSTRUCTION-FOUND** (6/6 checks; Part P NOT EVALUABLE, Part S NOT EVALUABLE, both frozen before computation).

Criteria: `FROZEN_CRITERIA.md` (commit 1fdc4f9ea5), addendum `CHARTER_ADDENDUM_A1.md` (674107c53e), both committed before any number.
Script: `lvuv1_uv.py`; graded output `lvuv1_uv.out`, `lvuv1_results.json` (exit 0).
Frozen v3s kappa = 1/2 FITTED. Law, a0 and kappa untouched; no gate word moves; footings never pooled.

## What was asked

CNG1 and CNG2 show a MOND-type law cannot be realised by Lorentz-invariant scalars that also meet the Adams et al. (2006) positivity condition. Carl's frozen theory is not Lorentz invariant: it has a khronon (preferred frame), and CONE1 found a healthy subluminal window (beta = 1e-3, eta = 1.25 gamma_L, gamma_F = gamma_L, mu_K = 0, L* = 24 pc). LVUV1 asks whether that window extends to a healthy, power-counting renormalisable Hořava-type UV without contradicting the bounds on Lorentz violation in matter.

## Checks

| Check | Result | Number |
|---|---|---|
| H1 map onto healthy Hořava (BPS) IR variables | PASS | M_P^2 = 1/(2K), lambda = 1 + beta, xi = 1, alpha = 0; residual 0 |
| H2 z = 3 power counting | PASS | dims h = 0, N = 0, N_i = 2, P = 0; no irrelevant operator; every sector (metric, lapse, P) has a dimension-6 spatial kinetic term |
| H3a CONE1 front speeds at k << Lambda | PASS | max relative deviation 6.4e-13; no mode-count mismatch |
| H3b static change at 1 AU, 1 kpc, 24 pc | PASS | at most 1.3e-62 against bounds (r Lambda)^-2 >= 1.6e-48 (Lambda at the lab lower end) |
| H4 health, 90 points (2 footings x u in {0, 0.1, 0.5, 0.9, 0.999} x theta in {0, pi/4, pi/2} x 3 Lambda), k from 2.4e-9/L* to 100 Lambda | PASS | 0 bad (point, k) at every Lambda; 6 modes everywhere; no ghost, gradient instability or omega = 0 root |
| R2 Lambda_HL window meets the H4-healthy values | PASS | window [5.11e-3 eV, 2.42e16 eV] at abs(dc) < 1e-23 (18.7 decades); all 3 tested Lambda inside |

H3c (reported as fact, not graded): the UV is superluminal. At k = 100 Lambda, omega^2/k^2 = 1e8 at every Lambda, as z = 3 dispersion requires (omega^2 ~ k^6/Lambda^4). There is no finite maximal speed in the UV.

## The sixth mode

The BPS lapse operator (+(1/4 Lambda^4)(Delta d_i n)^2) releases the lapse constraint and adds a heavy sixth mode, omega^2 ~ 2 Lambda^4/(eta k^4) at k << Lambda. The exact Minkowski scalar-block check (rational parameters, Lambda L* = 1e30) gives:

- BPS sign: every root has positive Krein sign at kL* = 1e-5, 1e3, 1e12, 1e27, 1e30, 1e32 (heavy root omega^2/k^2 from 3.2e150 down to 8e7). Healthy.
- Flipped sign (information only): the heavy root is a tachyon at every k below about Lambda (omega^2/k^2 = -3.2e150 at kL* = 1e-5).
- No lapse operator (pre-run study, information only): 5 modes, all healthy.

So the sign Hořava gravity requires for alpha > 0 is the one that keeps this window healthy.

## Part P: NOT EVALUABLE (addendum A1)

Boost-free positivity bounds do not apply. Grall and Melville (arXiv:2102.05683) need a linear free dispersion and a finite UV maximal speed; Creminelli, Janssen and Senatore (arXiv:2207.14224) need a Lorentz-invariant conformal UV. A z = 3 Hořava UV has neither (H3c). A UV with c_max = 1 would instead fail Grall–Melville for the 0.8 front-speed modes, so this route is either inapplicable or not open, and nothing is claimed from it.

## Part R: window

Pospelov and Shang (arXiv:1010.5249, eq. 5): Lorentz violation leaks to matter as dc ~ Lambda_HL^2/(pi^2 M_pl^2), with reduced M_pl = 2.435e18 GeV. Upper end at abs(dc) < 1e-23: Lambda_HL = 2.42e16 eV (2.4e7 GeV); at 1e-20 (information): 7.65e17 eV. Lower end: Lambda_HL >= hbar c/38.6 um = 5.11e-3 eV (Lee et al., arXiv:2002.11761); order-of-scale only, since a z = 3 correction is not a Yukawa term.

## Part S: NOT EVALUABLE

No derivation of khronometric or Hořava IR gravity from a 3+1 string compactification was found. Janiszewski and Karch (arXiv:1211.0010, 1211.0005) obtain Hořava gravity as the holographic dual of non-relativistic field theories; Griffin, Hořava and Melby-Thompson (arXiv:1211.4872) likewise for Lifshitz-type theories. Spontaneous Lorentz breaking in string field theory exists (Kostelecký and Samuel, PRD 39, 683, 1989). LVUV1 says nothing for or against string theory.

## Mutations (each writes `_MUTATE_` outputs, exit 1)

| Mutation | Registered bite | Outcome |
|---|---|---|
| M1 eta -> -eta | H4 | FAILS as registered: 132 bad (point, k) at every Lambda; exact BPS Krein check also false |
| M2 drop the P-sector z = 3 operators | H2 (or H4) | FAILS as registered: H2 finds P without a dimension-6 spatial kinetic term |
| M3 unsuppressed dimension-4 coupling to matter, dc = 1/(16 pi^2) | R2 | FAILS as registered: window empty |

## Lean

`LorentzViolatingUV.lean`: 8 theorems (P_dimension, shift_dimension, all_power_counting_renormalisable, uv_speed_unbounded, flipped_sign_tachyon, transmission_bound, window_nonempty, conditional_window); build exit 0; axioms standard only (`LorentzViolatingUV_axioms.out`). False twin `LorentzViolatingUV_MUTATE.lean` fails on exactly its 3 false claims (a dimension-8 operator in the list, UV speed <= 1 for all k, transmission bound without its premise), exit 1.

## Caveats

- Power counting is not renormalisability. Projectable Hořava gravity is proven renormalisable (Barvinsky et al., arXiv:1512.02250); the non-projectable class used here is not.
- Quadratic order only. Loops of the non-analytic W(u) (the abs(P)^3 term) are not addressed; power counting cannot see the kink at P = 0.
- Cherenkov emission is CHER1's question, not LVUV1's. CHER1 finds the subluminal window excluded unless the new modes' matter coupling is cut off below about a TeV; LVUV1 does not change that.
- The Lambda lower end is order-of-scale.
- The result is "no obstruction found" on a grid, not a proof of existence.

## Disclosures (in order)

1. Pre-run smoke tests (scratch, not graded) showed spurious ghost flags at low k: the 10-field Krein form was numerically unresolved when entries spanned over 100 orders. The exact scalar-block check contradicted them. Fixed before the graded run by a sign-preserving diagonal congruence, dps 700, trim 1e-600, null threshold 1e-200 (commit message of the script).
2. First graded run crashed (mpmath polyroots NoConvergence at u0 = 0, kL* = 1e12, exactly repeated roots). Retries with larger budgets were added; a solve that still fails counts as not healthy (f1b2b1685e).
3. Second graded run completed the full grid (same H4, H3a, H3b numbers as reported here) and crashed in the H4x cross-check: complex Hermitian entries were converted as real. Fixed to complex conversion, tested on a 6-point scratch grid (792c821017).
4. No operator, threshold, grid or verdict word changed at any step. The graded numbers above are from the third run; mutations were rerun with it.

## References (checked)

Adams et al., hep-th/0602178; Blas, Pujolàs, Sibiryakov, arXiv:0909.3525 (PRL 104, 181302) and 1007.3503 (JHEP 04 (2011) 018); Barvinsky et al., arXiv:1512.02250 (PRD 93, 064022); Pospelov and Shang, arXiv:1010.5249 (PRD 85, 105001); Collins et al., gr-qc/0403053 (PRL 93, 191301); Lee et al., arXiv:2002.11761 (PRL 124, 101101); Grall and Melville, arXiv:2102.05683; Creminelli, Janssen, Senatore, arXiv:2207.14224; Janiszewski and Karch, arXiv:1211.0010, 1211.0005; Griffin, Hořava, Melby-Thompson, arXiv:1211.4872; Kostelecký and Samuel, PRD 39, 683 (1989).
