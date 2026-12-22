# Independent check of the SHO40 and SHO39 results (2026-12-21)

**Verdict: the frozen words are right. Three plain-language claims must change before publication, because stored bad news is missing or a proof is overstated.** The tables match the outputs apart from the slips below.
Read only, nothing refitted. Checked by another agent of the same model, not by a person. "39" and "40" are the two RESULT.md files.

| # | severity | statement | what the stored outputs say |
|---|---|---|---|
| 1 | **high** | 39: "What is firm: clean SPARC discs follow the round relation" | True for the test as registered, not firm. The controls A13 asked for are not quoted. Gas pull free (`open/final_*.out`): A = +0.39 +- 0.25 on A and B (own sizes +0.62 +- 0.17); on B +0.64 +- 0.37, action ahead by 5. Sharp curves alone (`open/beside_*.out`): +0.88 +- 0.35, action ahead by 13, 17 of 43 galaxies prefer round. Without three galaxies: +0.18 +- 0.18. Set X: +0.49 +- 0.42, level |
| 2 | **high** | 39, section 5: the preference "rests on few galaxies inside" | Inside there is none. Up to 65 degrees A = +0.59 +- 0.30, action ahead by 5; above 65, +1.31 +- 0.37, ahead by 61 (`final_AB.out`) |
| 3 | **high** | 39, R6: "Proved in Lean: in any linear relaxing potential the flat part never settles more slowly" | Proved for two classes only: laws with no preferred place or direction (equal rates at one wavelength), and diffusion with radius-dependent conductivities (a bound for equal radial profiles). Linear laws with terms that feed multipoles are not covered (R6 note), and are missing from "Not covered". SWING_SUMMARY.md line 87 has the same fault |
| 4 | medium | 40: "The test could tell them apart; ... neither is literally the truth" | Only inside the simulations, whose scatter is 10 to 15. The real error on -3.1 is 31, so -28 and +39 are both within 1.4 errors. Say: undecided |
| 5 | medium | 40: the real numbers "fall between the two rules and match neither" | Not the third column: +33 is inside the tipped cloud's range (+21 to +37) and above both means |
| 6 | medium | 40: set B, second noise, -9.1, no remark | By the letter of T1 this is LOSES, so the lane word would be FAILS. The set X row says so, this row does not |
| 7 | medium | 39, E1: "round-like outside a razor-thin Kuzmin disc is forced (Lean)" | The forced field is the action-like one, below the round relation at every radius (E1, section 2). Lean covers the steps, not existence, uniqueness or the thin-layer limit |
| 8 | medium | 39, E7: "the only local round medium is the action's own" | The reverse: none is round around a disc. The only stress that works is the action's, and its field is flattened. Argued by hand, not reviewed |
| 9 | medium | 39, R6: "a 2 kpc length scores +41" | +41.1 is at 1.4 kpc, the best of seven lengths. At 2 kpc it is +35.6 |
| 10 | medium | 39, R1: "ten of ten versions, +17 to +35, 1.8 to 2.1 errors" | a0 free only. Canonical +20.4 = 1.5 errors, and +7.3 = 0.7 with the second noise model |
| 11 | medium | 39: "Fair chance level about 1.5 per cent" | Arithmetic right (random signs 0.5 per cent, times 3), for the lead's fit alone. It covers chance, not shared systematic errors: with all effects pushed one way, 48 per cent of simulated pairs reach the gain (R2) |
| 12 | medium | 39, R4: "The pull toward the plane improves" | Best of nine baryon variants. Only the heaviest passes; on the two lighter groups the rule is excluded and the action is nearer in 11 of 12 cases |
| 13 | medium | 39: G10a only | G10a holds. But G10b sees the difference: the exact field tilts +0.170 on canonical (line 0.15, unresolved; standing word NOT DECIDED) against +0.020 for the law |
| 14 | low | 39: "QX8: ... line 0.0660" | QX8's own line was 0.110. 0.0660 is the later gate line. Both are met |
| 15 | low | 39: gain "two to three times" the rule's own | 2.6 on A, 3.6 on B, 2.1 on X; 4.4 on B with SHO40's copies |
| 16 | low | 39, H1: "the viewing angle is not the reason" | Not shown. NOT CONFIRMED at +0.72 +- 0.48 does not exclude it |
| 17 | low | 39, E2: "108 forms, all miss" | 108 were built; only some were scored on galaxies |
| 18 | low | 39, E4: "misses" | Leaves out its lead: a round cloud with a fitted density cap, +46.7 on set A, no equation |
| 19 | low | 39: B "opened once"; words "must equal this file" | Opened twice, for four rules (DEPARTURES 8). `s39_words.py` compares with a list typed into it and never reads RESULT.md |
| 20 | low | 39: tipped cloud "+54", "best rule on set A" | +51.3 as tested in SHO40. R7 says best among rules without a disc length |
| 21 | low | 40: second-fit row has no errors; belts leave "21, 62 and 74 per cent"; "nearly everywhere" | Errors: B -1.3 / -0.5, X -2.1 / -1.3. The percentages are right but in no output file. "Nearly everywhere" is not stored; six galaxies are listed |

## Confirmed
- **SHO40 words**, by the letter: T1 LEVEL, T2 FITS, NOT A THEORY (FRAGILE), T3 NOT REPEATED, T4 UNDECIDED, lane HOLDS, FRAGILE.
- **SHO39 words**, by the letter: H1 to H5, part 1 on A, B and both, and the three finalists all equal the file.
- **Order.** 187f32acee (22:57:07) precedes the first set B file (mass tables, 22:57:13; simulated copies 22:57:20; real speeds later); 05904e98f7 (22:02:37) precedes `open/` (22:03:19 on). Each was committed alone and is unchanged since.
- **Recomputed from the stored parts.** Tipped over settling / over round: B -3.1 / +29.7, X -9.4 / +9.8, new -31.2 / -30.3. Settling over round on the 126 galaxies: +53.1 = 2.9 errors (+34.0 without three), 83 gain; canonical +45.1, alt +54.0.
- 2,319 rows, 444 equation names, nine theorems in R3, and failing twins for the Lean files of R3, R6 and E1.
