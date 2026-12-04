# FBL1 departures (after FROZEN_CRITERIA.md, origin aaecc4c695 / local 397fd9f527)

- D1. Section 4's independent review was not run by the kit's builder at first (the builder may not start subagents).
  Before the first commit the builder ran (a) a mechanical check that every decimal printed in the PDF appears verbatim
  in the cited lanes' RESULT.md files or the P9 decision file (all found) and (b) its own sentence-by-sentence read,
  which changed three sentences (the RTG13 provisional-quote caveat, OSK1's T1 caveat, and the summary sentence: only
  OSK1 was carried to the clusters). The independent review was then run by the coordinating session: see D3.
- D2. The metadata's cluster range is printed exactly (Z 2.15-2.69), not rounded to "about 2.2-2.7": 2.15 does not
  round to 2.2 at one decimal in the audit's arithmetic.
- D3. Independent review (an Opus reader given the PDF, the tex and the lane RESULT.md files, not the kit's
  conclusions), relayed by the coordinating session, which spot-checked findings 1-3. All 16 findings applied; each
  number they needed is read from the lane files by FBL1_sources.py:
  1. Banner: only OSK1 is POST HOC by its own statement; CRL1 is "not blind".
  2. Banner and section 5: RTG13 fixed its SHIFT / WIDEN readings and its strict / generous carrier sets after its
     criteria were committed (its D1); every variant reads FAILS.
  3. Section 5 and summary item 2: in the secondary, widened reading the easiest cell's h 0.686 value is just BELOW the
     line (canonical 1.996, alt 1.96, RTG13 section 4); the row fails only through h 0.672, by 0.03-0.06 in Z. The draft
     had said "sits on the line".
  4. Section 2: the model is stacked over the record's reconstruction of B21's isolated sample (181,477 lenses against
     B21's 259,383), not B21's own list (ISO1 section 2).
  5. OSK1's cluster and budget words marked information only; the budget given per transfer (TA / TB).
  6. "1.3-2.7 Mpc over-predicted" held at the central corner only (FAVOURABLE +0.140, short; FBR1).
  7. "Concentrated toward the lens, rising further out" reworded (extends further out than form B's layout beyond R_3,
     falls more steeply than a smooth sheet), summary item 4, section 6 and the metadata.
  8. A Terms paragraph in section 1 (a0 law, form B, cold dark energy, kappa and 5.41, R_3, turnaround, mu_K, P9,
     footings, the three corners), checked against KRR1's corner definitions, OSK1's R_3 wording and KFP1's a0 formula.
  9. Section 5: G13a was not recomputed at P9 (FBR1: rule 6 keeps clusters on row 20's reference layout); alt is read
     from the same grader run and agrees with canonical to about 0.004 in Z (OTA1 as quoted in RTG13 section 1).
  10. "Every named measurement assumption that has a stated uncertainty"; the assumptions RTG13 left out are named.
  11. p values split: FAVOURABLE 3.6e-18 / 1.1e-18 and CENTRAL 2.6e-20 / 9.3e-20 (ISO1's table; the reviewer said
      FBR1, but these p values are in ISO1's regrade table, which is the current harness).
  12. "No corner of the current harness passes".
  13. Commit table: the hashes are origin's; the RESULT files cite local twins (0649e68bee, 2a444a7cdc, 518643e0df,
      49eed76502, 4c737d7896), now read by git; FBR1 A2 (origin ecc9afbbd8, local 93731f679c) and ISO1 A1 (origin
      9ea3aafc6a, local 8cad028f43) listed.
  14. CRL1: five departures from an independent review after the first run, repaired and rerun; no word changed.
  15. OSK1's m-hat range marked nominal, from an inadequate fit.
  16. Subtitle: "a Red Team of the Cluster Measurement Assumptions".
  Four Lean theorems were added for the new statements (39 in all).
- D4. The forbidden-string list (section 3) is applied case-insensitively; the archive is checked for home paths only
  (the lane files quote other lanes' words and may name LCDM).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
