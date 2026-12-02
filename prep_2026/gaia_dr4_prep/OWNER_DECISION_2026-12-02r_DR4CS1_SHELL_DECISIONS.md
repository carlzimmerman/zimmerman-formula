# Owner decision, 2026-12-02 (about 23:55 UTC): the four DR4CS1 shell decisions

Written by a side session of the second lead session ("Gaia DR4 launch with Opus 5.5") on the owner's answers in that
side session's chat, and committed alone. It edits no frozen file. It approves no fetch: the GO line for the shell's
data is a separate approval, recorded in `dr4_push_2026_11_05/DP3_release_day/OWNER_APPROVAL_DR4.md` only after the
owner gives it in words. kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour
the framework.

## State when the decision was taken

The registered DR4 wide-binary test on 7,416 pairs within 250 pc is complete: gamma-hat 1.1375 (sigma_fit 0.0475, total
0.0629) canonical and 1.1575 (0.0487, total 0.0572) alt; label UNDECIDED on both footings; R 1.1033 +- 0.1590 UNDECIDED.
Post hoc lanes (DR4HC1, DR4BT1, DR4PMA1, VET1) showed that the level of the excess tracks astrometric quality; the
cleanest RUWE third reads 1.065 +- 0.065 / 1.0775 +- 0.059. The draft
`closure_2026_12_03/DR4CS1_clean_sample_preregistration_DRAFT/PREREGISTRATION_DRAFT.md` (commit f27c844393) proposes a new
sample with no pairs in common with the first: 250 <= d < D_out. No star or pair beyond 250 pc has been scored by
anyone. A leak audit is still to come.

## What the owner was shown (four questions, each with the draft's recommendation marked)

1. Outer limit: 500 pc (about 18,200 pairs under the registered cuts, upper bound; 1.137 would stand about 3.4 sigma from
   Newton in gamma-hat; fetch about 130-240 GB read, 5-15 h), 400 pc (about 10,100; 2.8 sigma), or 350 pc (about 6,500;
   2.3 sigma).
2. Primary sample: "R primary, C1 + C2 secondary" (R = registered cuts only; the question is whether 1.1375 / 1.1575
   replicates in new pairs; C1 and C2 get their own pre-set words but never override R's word) or "C1 primary, C2
   secondary, R shown" (the draft's original recommendation).
3. Whether the 250 pc cleanest-RUWE-third value (gamma 1.065 / 1.078) may be printed beside the shell's result, labelled
   post hoc and never used in a word.
4. The sigma_sys recipe: both the registered (b) and the proposed (b'), with the word UNDECIDED wherever the two give
   different words; or the registered (b) only.

## The owner's answers (verbatim, the option labels he selected)

1. **"500 pc (Recommended)"**
2. **"R primary, C1+C2 second (Rec.)"**
3. **"Yes, labelled post hoc (Rec.)"**
4. **"Both; UNDECIDED if they differ"**

## What is decided

1. D_out = 500 pc. The shell is 250 <= d < 500 pc, d the builder's distance (1000/p1 + 1000/p2)/2.
2. The primary question is replication on the R sample (registered cuts only, distance cut moved to the shell): does
   gamma-hat come back at the 250 pc value of its footing (1.1375 canonical, 1.1575 alt)? C1 (R + RUWE field quantile +
   not over-luminous) and C2 (C1 + quiet DR3-to-DR4 motion + VET1 R1 vetoes) are registered secondaries with their own
   words; neither can change the R sample's word.
3. The 250 pc cleanest-third values may be printed beside the result, labelled post hoc, never pooled and never in a
   word.
4. Every word is computed with sigma_sys recipe (b) and with (b'); where the two words differ, the printed word is
   UNDECIDED (sigma_sys recipe).
5. Not asked, so the draft's recommendations stand and are written into the frozen criteria: O5, the sharp-kernel row H3
   is absent unless a kernel file is committed before the criteria; O6, no 10-15 deg latitude add-on; O7, the DR4 epoch
   astrometry companion screen is drafted beside this registration as its own pre-registration. The owner may change any
   of these before the criteria are committed.
