# Addendum 2, final draft: check of the numbers

2026-12-23, 08:51 EST. Script: `recheck4.py` (run it; it prints). Pairs: canonical / alt. Paths are relative to `closure_2026_12_22`. The outputs of this folder were remade at 08:46, KWH3's `kwh3_outer.out` at 08:48; those versions were read.

**In short: no number copied from an output is wrong. Two sentences are false as written with both skies' light (M1, M2), and three do not agree with other parts of the page (M3 to M5).**

## Mismatches

| | sentence in the page | page | file | where |
|---|---|---|---|---|
| **M1** | Answer 3: "What light and clusters like best (5 per Mpc) fails in the Bullet Cluster". Stands right behind 4.6 / 4.5, the sum with both skies. Section 5, end: "what lone galaxies see. Their best setting, 5 per Mpc" | 5 per Mpc | True with KiDS only (light, clusters, rotation 4.16 / 4.55 at theta 0.5; 4.03 / 3.91 over all theta). With both skies they are least at **7 per Mpc**: 5.30 / 5.19 against 5.79 / 5.88 at 5 (theta 0.5 to 0.95, in squares). Light alone is then least at 3.5 (3.26 / 3.36, theta 0.95), at theta 0.5 at 8 (3.56 / 3.75), not at 5 (4.02 / 4.25) | `KWH2_light_on_a_second_sky/kwh2_sum.out`, "by setting"; `recheck4.py` |
| **M2** | Section 7: "without the rings beyond 400 kpc it only strains them" ("every setting") | below 5 at every setting | Weakest row is 5 or more at 8 of 17 (canonical) and 9 of 17 (alt) settings of the table, up to 6.39 / 6.52. True at theta 0.5 only (3.56 to 4.71 / 3.75 to 4.98) | the same table; `kwh2_light_real.out` 36 to 38 |
| **M3** | Answer 2: the light on a second sky "would carry the same word without those pairs" | no pairs needed | Only for the soft clock. Line 1 still takes one stiffness of 2 per Mpc from lone pairs, as sections 1 and 7 say. With no lost galaxy in the sky canonical reads NOT CLOSED with both skies too | `kwh2_line1.out`; page, sections 1 and 7 |
| **M4** | Top: "from 5 a candidate is shut". Answer 3: "strained up to the line, not excluded" for 5.2 / 5.0; answer 4: "the other stands at the line" | strained | Canonical 5.24: the output prints "would read shut"; alt 4.97 "strained". Blind the same. Also canonical 5.08 with stiffness and switch paid for, and 5.03 for starts up to 300 kpc | `KWH3_clusters_by_light/kwh3_outer.out`, "sum (iii), light to R500"; `KWH3B_blind_clusters_by_light/RESULT.md` |
| **M5** | Section 1, table, last column, rows TNG300 main and Simba: "closed as far as the data go, both"; last row: "alt closed". Section 5, line 1: "closed as far as the data go with both" | closed | By KTP1's grade, way B. By the way in the brackets of the same table (4.72 / 4.86, 4.61 / 4.77, alt 4.48) the output prints NOT CLOSED, ONE NAMED WINDOW on both footings. Section 1's text says so in general; table and section 5 do not | `kwh2_line1.out`, second word after "both skies" |

## Small, names and ranges

- **S1.** Table head "KTP1's grade (a second way)": the bracket is LHL1's indirect way (`W2_indirect`), not a second way of KTP1. KTP1's own second way (way A) is 5.95 / 6.14, 5.28 / 5.44, 5.32 / 5.49, 4.98 / 5.14, 4.87 / 5.02, 4.58 / 4.74 (`TNG1_second_gas_simulation/tng1_words.json`).
- **S2.** "KTP1's own grade reads 4.8 to 6.1": 4.8 is not in the page's table (least 5.12 there). It is KTP1's own recount at Simba's speed, 4.81 (`KTP1_known_truth_pairs/RESULT.md`), or way A, 4.87. So KTP1's grade itself can fall below 5.
- **S3.** "LHL1's shorter way 4.5 to 5.0 where they are fast": the table's fast rows give 4.61 to 4.86. 4.5 comes from LHL2's file and addendum 1 (4.53 / 4.69), which start from another number (5.87 / 6.07).
- **S4.** Not in the page: KWH3's `RESULT.md` prints 5.91 / 5.61 and 4.83 / 4.69 for the sum with the start speed; its output of 08:48 has 5.86 / 5.49 and 4.83 / 4.68. The page quotes neither.

## Found right

- **Plain errors recomputed:** 8.0 / 9.7; 4.2 / 4.3 and 4.7 / 4.8; 4.6 / 4.5 and 5.08 / 4.95; 5.2 / 5.0 (six numbers); 5.1 / 4.9; 5.2 / 4.8; 4.8 / 4.7 with pairs. The 34 settings of KWH2's table come back within 0.01.
- **Answer:** 5.7 / 5.6 in squares, 4.6 / 4.5, 5.2 / 5.0, 6.3 to 8 per Mpc.
- **Section 1:** all six rows, scores and words (apart from M5); 36,415; p 0.64; 3.0 (3.01 least); 3.8 to 4.3 / 4.0 to 4.5 and 1.6 to 3.5 / 2.6 to 4.1; 2.9 with company of 1; 1.8 to 2.6 / 2.7 to 3.3; the weights; 0.54 and 0.49; shapes n = 1 to 3 with and without pairs.
- **Section 2:** the whole table, 5.5 / 5.9, 4.6 / 5.1, 6.1 / 6.6.
- **Section 3:** the whole table; every reading of the Bullet; start speeds (37 passes, 3,562 to 6,764, second slowest 4,194; spreads 500, 1,000, 2,000); Milky Way, also to 273 kpc; clusters (0.3, cores, outer masses); KWH3 and its blind program; KWH2 and its blind program; no light, unseen matter; groups; theta 0.4, 0.25, 0.1; pairs in four skies; 1,600 skies; 7 to 18 of 100.
- **Section 4:** 5.9, 5.7, 34.6; 0.25 to 0.69 Mpc; 18 / 22 (18.5 / 22.4).
- **Section 5:** the words of the four lines against `addendum2_lines.out`; 65 and 80 per cent; 0.94 +- 0.04; 15 per cent; 3,700 to 4,400 km/s at 6.3 (3,660 to 4,432); 7 per Mpc at 2,700 from 450 kpc; 1.17 and 5.9.
- **Sections 6 and 7:** 0.03; 0.22 / 0.34; 4 to 6 times; 5.75 with all rings.
- **Section 8:** every number and every word. The words in capitals are the lanes' own: NO POWER (KWH2, KWH2B), NOT EVALUABLE (TCL3), CANNOT TELL, FRAGILE (LHL2, CXC4), OPEN (SCM1), STRAINED (KWH3's frozen page), WINDOW and SHUT, FRAGILE (CXC3), SHUT at 5 per Mpc (CXC4).
- **Figure:** its printed least values (4.2 at 6.3, 4.3 at 7; 4.6 and 4.5 at 7) agree with the outputs; points compared by eye only. Its blue line is KiDS only and says so.

## Not traced to an output

- "300 to 2,100 less" for streams that cross: only in CXC4's review (M3 there) and the earlier check, by energy from one control. The page says so.
- What amendment A2 and the rule's three grounds say was taken from `review3/READER.md` and addendum 1, not read again. HSF1 and HSF1B: from addendum 1.
- @TIME@ and @TCL4WORD@ are open.

Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled
