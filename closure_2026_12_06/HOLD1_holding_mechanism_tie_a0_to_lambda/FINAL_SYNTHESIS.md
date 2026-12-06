# HOLD1 FINAL SYNTHESIS: a holding mechanism that ties a0 to Lambda

> kappa = 1/2 is FITTED and stays FITTED. 5.41 FITTED. Footings never pooled (canonical a0 = 9.3603e-11 m/s^2 against
> rho_DE; alt a0 = 1.1312e-10 m/s^2 against rho_crit). Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating
> field component, never a particle. This lane adopts nothing and changes no gate word.

Owner, verbatim (2026-12-06, about 13:50 UTC): "keep pushing for a breakthrough to derive kappa to 1/2"; asked whether
to spend the next lane on a holding mechanism that ties a0 to Lambda, at low odds, or hold it for the RV read:
"Spend the lane".

**Lane word (frozen meaning, FROZEN_CRITERIA.md section 2): NONE: KAPPA STAYS FITTED.** Four candidates are KILLED; two
(H2, H4) are CONDITIONAL on premise A by name, which the record already holds (KFP1 T6, KDL1 C5) and which by the
frozen rule does not lift the word. Nothing reached PROMISING.

## 1. The candidates

| id | statement | result | status |
|---|---|---|---|
| S1 (check) | step 1: kappa needs c | the only O(1) mass-free group with a0 is a0/(c sqrt(G rho)); L* and 1/mu_K would need 3e8 and 8e12 | HOLDS |
| S2 (check) | step 2: c meets a0 only at the horizon | a law-regime speed reaches c only beyond c^2/a0 = 5.79 horizon radii (both footings); v/c <= 0.416 inside | HOLDS |
| H1 | the rules over-determine one quantity | rule 6's amount = rule 5's at r_200 is E1 + E2 at v_200 = v* (identity); third-caustic matching is S_lambda-covariant; kappa = 224.2 v*/c (can), 185.5 v*/c (alt) | KILLED: NEWTONIAN; TRADE (v*) |
| H2 | the law emerges from a one-scale clock sector | analytic sectors give g^4, never the law; non-analytic ones give a0 = sqrt(S)/(3 c3); natural units 5.013, 2.894, 3.545, 1 | CONDITIONAL on premise A; else MENU + TRADE (c3) |
| H3 | the held/free clock junction | the action's junction set (stress-free skin only) joins a held clock to the free-fall clock only where A = 0; r_0 exists for every a0; (H r_0/c)^2 <= 4e-7 | KILLED: NEWTONIAN; TRADE with an added stress (KDL1 C7 / K497) |
| H4 | the vacuum as a localised source (G, not 4 pi G) | G multiplies a density only for sources localised in >= 2 directions; rational kappa needs per-steradian count AND G-length together, then 1/3 or 2/3 | CONDITIONAL on premise A; else MENU (sqrt(2 pi/3), 2.894); K810 / K843 |
| H5 (own) | the largest held system, at speed c | a0 = c H (2.894) or 2 c H (5.789) for every natural matching | KILLED: MENU; LEDGER DUPLICATE (K171, K191, K324, K457, K461, K203, K361) |
| H6 (own) | dust stiffness holds the cold component | k_J -> mu_K, a0-free and density-free; mu_K = n a0/c^2 is 1e-7 of the early-dust line | KILLED: BLIND; TRADE (I4); FAILS (early dust) |

Scripts: `scripts/verify_s_steps.py`, `verify_h1_rules.py` ... `verify_h6_stiffness_hold.py`, sharing
`hold1_common.py`; each has `.out` (all PASS, exit 0) and `_MUTATE.out` (at least two FAIL, exit 1). Script faults
fixed before grading are recorded in the ledger (H3: two sympy simplification faults; H4: one `nsimplify` fault).

## 2. The coordinating session's three-step argument, checked

1. **"kappa needs c" survives and is sharpened (S1).** Beyond CFG893's S_lambda covariance of the c-free cold-energy
   system: the rule set itself (H1, H3) is S_lambda-covariant, and the theory's two other lengths (L* = 25 pc, 1/mu_K
   at P9) cannot carry the vacuum to a0 at O(1) (they would need coefficients 3.1e8 and 7.8e12). Only c can.
2. **"c meets a0 and Lambda only at the horizon" survives in a quantitative form (S2).** In the law regime
   (|g| <= a0) every holding or orbital speed obeys v^2 <= a0 r, so v = c needs r >= c^2/a0 = (sqrt(8 pi/3)/kappa) c/H
   = 5.79 c/H_Lambda (canonical) and 5.79 c/H0 (alt). The scale where the law and c meet at O(1) lies outside the de
   Sitter static patch; at galaxy radii v^2/c^2 <= (r H/c)/5.79 ~ 1e-6. A mechanism could still carry c through a
   channel that is not a holding speed (a light-cone or clock-mode condition); this lane did not exclude that in
   general (section 4).
3. **"a derivation is downstream of G0" is consistent with what was found (H3, from the record for the rest).** The
   action's own junction set cannot hold a held clock against the free-fall exterior anywhere except at A = 0, so a
   held halo with a law-regime edge needs a surface or bulk stress the action does not supply: the G0 gap seen from the
   junction side. Taken from RTS1 section 6 and JCL1 section 9 otherwise; not re-derived.

## 3. The single most informative result

The structure of the negative is one sentence: **every mechanism tested either lives at galaxy scale and is c-free
(H1, H3, H6), or carries c and lives at the horizon, where its natural members have odd pi-weight and land on the
Milgrom decoys (H5, and H4's sphere rows), or carries c and the vacuum in the G unit only because premise A was put in
(H2, H4).** H4 makes the pi bookkeeping physical: the 4 pi of K cancels against the Green's function only for a source
localised in at least two directions, and the vacuum is uniform, so it enters through K (or through Friedmann's
8 pi/3 when its length is a de Sitter length). A rational kappa then needs two choices together, the per-steradian
count and the G-length c/sqrt(G rho_DE), and even then the natural members give 1/3 and 2/3; the 1/2 is a third
input. H2 adds that a one-scale clock sector cannot produce the law's form at all unless a term non-analytic in A^2
(|A|^3) is put in, and the coefficient of that term is exactly where kappa lives.

## 4. Where this could still break (open gaps)

1. A c-carrying condition that is not a holding speed: a characteristic (light-cone or clock-mode) condition of a
   field whose own scale is local (not the horizon). S2 covers kinematic speeds only. Argued, not shown, that a field
   with a Lambda-set scale acts at galaxy radii only through (r sqrt(Lambda))^n corrections.
2. A stressed junction layer from outside the action whose stress is fixed (not free). H3 shows the action's skin
   cannot hold the junction; a fixed added stress would be a new term, and K497 says sigma = (4/3) a0 / G is what it
   would need.
3. H2's shapes are three per class; a shape with a transcendental c3 could land anywhere (a fit, not a selection).
4. H1 used the rules as stated (isolated, spherical, point baryons); environment-dependent rules were not written.

## 5. What a mechanism would have to do

For a0 = (1/2) c sqrt(G rho_DE) to come out of a holding mechanism, it must:
1. contain c at O(1) through an equation, not through L*, 1/mu_K or a mass (S1 shown here; CFG893 from the record);
2. break S_lambda: no relation among Newtonian accelerations, masses and densities can fix it (H1, H3 shown here);
3. reach c either at r ~ c^2/a0 = 5.79 horizon radii, or through a non-kinematic c-channel (S2 shown here; the second branch argued, not shown);
4. take the vacuum through G, i.e. as a source localised in >= 2 directions with a pi-free (per-steradian) measure (H4 shown here; KDL1 C5 from the record);
5. measure distance in the G-length c/sqrt(G rho_DE), not a de Sitter length, so that Friedmann's 8 pi/3 does not enter (H4, H5 shown here);
6. supply the factor 1/2 (q = 1/4) from an equation: inside the G class natural members give 1/3, 2/3 (H4) and 1 (H2; K154 from the record) (shown here);
7. generate the law's non-analytic |A|^3 term rather than assume it, with its coefficient fixed (H2 shown here);
8. leave no free tension, radius or shape number at the held/free junction, and supply the stress the action's skin cannot (H3 shown here; KDL1 C7, K497 from the record);
9. be a solution of the field equations that holds the static halo, i.e. complete G0 (from the record: RTS1 section 6, JCL1 section 9);
10. fix kappa against rho_DE (a coefficient), not rho_crit (from the record: KDL1 C5 corollary).

## 6. Observational bearing (record only, nothing new)

Any mechanism of the kind specified in section 5 ties a0 to Lambda, so a0 is constant in time (AZT1) and the
canonical footing is the one it predicts. The record's estimate (STR1) is that telling 1/2 from its nearest decoys
needs a0 to about 2.8 %.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
