# OCL1, second program: report
No number of the first program was seen, apart from those printed in the criteria. Information only.

**Answer.** Small clusters (267, 15,351 stars) move about half way, in log speed, between Newton and the law. A = 0.50 +- 0.12 (canonical), 0.48 +- 0.12 (alt). That is 3.8 and 3.9 total errors below 0.95.

| | canonical | alt |
|---|---|---|
| Word 1, the claim | RULED OUT, FRAGILE | RULED OUT, FRAGILE |
| Word 2, the table | PARTLY (slope 0.192 +- 0.017; the line is 0.2) | same |
| Word 3, Newton | SOMETHING EXTRA, OF ORDINARY SIZE, on the line | same |

Word 3 is a knife edge: it needs A below 0.5, canonical prints 0.500, and most of my variants give 0.53 to 0.56 (CANNOT TELL).
Error parts, canonical / alt: drawn again 0.056 / 0.055, mass 0.055 / 0.055, size 0.040 / 0.041, errors 0.033 / 0.034, doubles recipe 0.048 / 0.049, layout 0.057 / 0.058 (my addition to the criteria's list).

**Method.** Width from the characteristic function of differences between pairs of stars: errors come out star by star, the bulk speed drops out, a stray star counts as one star. Bulk motion fitted robustly in space, with the members' RVs where there are 3 or more (62 small clusters have fewer). One share of doubles for all clusters, from simulated orbits over 34 months with a RUWE cut. Speeds from a King layout cut at the tidal radius; Plummer and Hernquist beside it.

**Made-up clusters (run before the reading).** Law 0.93 to 1.09, Newton -0.13 to -0.08 (the layout differs), Newton + 0.2 km/s 0.31 to 0.33. After those runs I put a floor on one internal scale so that noisy RV samples do not crash; new mocks made with the floor (`s_more`) agree.

**Starred rows, canonical / alt.** All clusters 0.49 / 0.47; older than 100 Myr 0.37 / 0.35; nearer than 500 pc 0.59 / 0.57; beyond 0.46 / 0.44; quarter of the mass 0.84 / 0.82 (this alone makes it FRAGILE); membership above 0.5 0.53 / 0.51; errors below 0.1 0.48 / 0.47; fainter than G 14 0.45 / 0.43. Unstarred: younger than 30 Myr 0.84 / 0.81; no doubles 0.89 / 0.86; more than 250 stars 0.36 / 0.35. All rows are in `s_read_rows*.out`.
Canonical: 198 of 267 clusters are each 3 errors too slow for the law, 7 too fast. The law would need 0.08 of the listed mass.

**Shape and dropped stars.** 2.88 +- 0.05, far above 2.30. Sharp cuts of law clusters give 2.20 to 2.42, so a sharp cut is excluded. But the check is partly blind: a SOFT cut (fast stars less likely to be listed) keeps the heap round and reads 2.51 to 2.64 with A 0.53 to 0.83. The real 2.88 is above these too, but the line 2.30 does not guard against them. It takes a third to a half of the stars lost.

**Slopes, MENDED AFTER THE READING, at the first writer's prompt.** The first fit started the size slope at exactly 0 and never moved; its "0.001 +- 0.001" in `s_read_main.out` (kept) is not a reading, and the mass slope 0.277 beside it is replaced. Mended, three starts (`s_slope.out`): mass 0.26 +- 0.05 (law 0.25, Newton 0.50), size -0.58 +- 0.11 (law 0, Newton -0.50). Made-up Newton returns 0.47 to 0.50 and -0.40 to -0.45; law 0.25 to 0.27 and -0.04 to -0.06; Newton + 0.2 km/s 0.18 and -0.21. So mass looks like the law and size like Newton: neither fits both. An earlier mend of my own (`s_more_slope.out`) gives 0.26 and -0.58.

**Along the line of sight.** The criteria do not give the cuts behind 24 clusters and 388 stars, so I tried four samples; none matches, and I had not written down beforehand which one decides.
- All sizes, e_RV below 1.0: 34 clusters, 1,251 stars, along 0.48 +- 0.21, across 0.22 +- 0.08, gap 1.2 errors (alt 1.3). Below 0.7 and 0.5: gaps of 0.3 or less.
- Small only, e_RV below 1.5: 20 clusters, 326 stars, along 1.36 +- 0.25, across 0.46 +- 0.10, gap 3.4 errors (both footings). **Taken by the letter, this sample would turn word 1 into CANNOT TELL.**
- Weight of that looser sample, from 15 made-up samples per case (`s_rvweight.out`): little. True 0.5 reads 0.82 (0.90 if RV errors are 1.3 times those quoted), true 1.0 reads 1.08, and the readings scatter by 0.2 to 0.3, more than the error quoted. It cannot separate 0.5 from 1. But none of the 45 reached 1.36, so it is odd and not explained away.
- The 34-cluster sample can tell: true 1.0 never read below 0.95. But it is mostly large clusters and leans on the doubles: 0.90 with a fixed share of 0.3, 1.46 with none.

**Strongest attack.** FOR the claim: the doubles. The fit wants 55 per cent; with none, A is 0.89, which would earn FOLLOW THE LAW. That fit is hugely worse, though, and a reading of the middle star with no doubles taken out at all gives only 0.59 +- 0.02 / 0.57 +- 0.02 (made-up law 1.03, Newton + 0.2 km/s 0.42). It includes doubles, which only add speed. So saving the claim needs softly dropped stars, or masses about four times too high. AGAINST it: old clusters, the more settled ones, are slower still (0.37); the young ones (0.84) may be coming apart.
**Fair to the authors?** Table speeds are 1.17 to 1.38 times the law at every distance to 3 kpc, so their agreement is really in the table. In our clusters the table's speeds are twice my widths: errors, doubles and strays are left in.
**The lines.** 0.95 is fair for my tool. 2.30 is right for sharp cuts only.
