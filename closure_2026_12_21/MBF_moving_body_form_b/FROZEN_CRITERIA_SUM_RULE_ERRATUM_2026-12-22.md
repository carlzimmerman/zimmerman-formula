# Erratum to the sum-rule addendum, 2026-12-22 (committed alone)

This note corrects a units slip in `FROZEN_CRITERIA_SUM_RULE_ADDENDUM.md` (local 78611373ba), section S2(a). The
addendum itself is not edited.

## The slip

**The record's wide-binary statistic.** The DR4 values on record are velocity boosts (H5a: 1.1375 +- 0.0475
canonical, 1.1575 +- 0.0487 alt). `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md` lines 55-57 say:
- the observable is gamma_v, "the deep-regime velocity-boost asymptote";
- the gravity boost G_eff / G_N is the square of gamma_v.

**What the addendum did.** S2(a) took the smallest CONSISTENT values (1.0425 canonical, 1.0601 alt), which are
gamma_v values. It called them the boost B and scaled the stars' speed by B^(-1/2). In the sum rule, B is the gravity
boost G_eff / G.

**The correct identification:**
- B = gamma_v^2: 1.0868 canonical (1.0425^2) and 1.1238 alt (1.0601^2);
- the stars' speed factor is B^(-1/2) = 1 / gamma_v.

The literal line therefore understates the drop in speed by about a factor 2.

## How it is handled

**Both readings are reported.**
- **Literal line:** the door word under the frozen line as written, scaling by 1.0425^(-1/2) and 1.0601^(-1/2).
- **Corrected identification:** the same scorer, scaling by 1 / 1.0425 and 1 / 1.0601. It is flagged POST HOC.

**Why it is post hoc.** The lead found the slip only after the coordinating session sent an independent comparison run
of the G12 scorer at speed factor 1 / gamma_v. The lane has not been given those numbers. This erratum moves no line:
the scorer, its gap line of -9 and the door words are unchanged.

**The other values of B.** The same identification applies to the B values the lane computes from charge shares:
- 1 + Q_EFE / M_b and 1 / mu_e are gravity boosts;
- their speed factor is B^(-1/2), as written.

**R0.** The scorer is run as the record runs it, with its own R0 handling.
- If the scorer or its inputs carry a set of R0 values, the gap at each R0 is printed as information.
- If the word differs across that set, this is stated plainly.
- No new word is added here.

**Standing conditions.** Information only, and only for mu_K = 0. No gate word moves, and the footings are never
pooled.
