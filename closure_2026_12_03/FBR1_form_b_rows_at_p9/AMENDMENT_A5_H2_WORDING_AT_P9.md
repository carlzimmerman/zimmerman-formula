# FBR1 AMENDMENT A5: G8b (H2) at P9 read by the frozen wording, with no change of wording

- Committed ALONE, before the note it governs.
- The lead's candidate 2 (2026-12-03, about 15:00 UTC): quote the frozen H2 criterion, apply it to the Jeans branch
  found in D2, and give the word it yields. If the criterion does not cover the case, say so and put the question to
  the owner.
- Adopts nothing.

## The rule

1. **Quote.** H2 is ARA2's row: ARA3's G8 says "as ARA2 rows H1-H3" (ARA3 `FROZEN_CRITERIA.md` line 46).
2. **Apply its words term by term** to the PN quadratic action of form B's v3s pair, at mu_K = 1e9 per Mpc. The
   Lagrangian is V3X's `L2s`, verified in `fbr1_h2_ladder.py` lines 168-173.
3. **Classify each mu_K-dependent term:**
   - a gradient (principal) term, which H2 covers;
   - a mass / potential term with no gradients, which H2 does not cover.
4. **The word:**
   - STEP 1 MET AT P9 if every gradient term keeps a positive coefficient and the constraint stays strictly convex.
   - FAILS if a gradient coefficient turns negative.
   - The Jeans branch is reported as NOT COVERED BY H2'S WORDING and goes to the owner as a question.
   - G8b's second step (the Pi^6 blend's non-radial test) stays open in every case.
