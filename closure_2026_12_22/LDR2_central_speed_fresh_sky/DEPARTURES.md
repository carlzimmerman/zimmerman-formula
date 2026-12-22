# LDR2 departures

Before any companion speed of the fresh sky was read:
- **D1, the moved hosts.** The frozen shift of 2500 km/s is too small for the fast class: real companions of the hosts, up to 1500 km/s off, then lie at the edge of the window, and the flat floor is no longer flat (share -0.43 +- 0.08, a failure as worded). With 6000 km/s, as in LDR1, no real companion can be inside the window. That is the number used.

After the fresh speeds were read:
- **D2, a one-sided word.** Word A calls the slow class KEEP THE LAW whenever its need is safely below 1.5 times what it holds. It has no lower side. The measured value, 0.50, lies 5 sigma BELOW the law. The word stands as frozen, but it must not be quoted without that number: the slow class does not follow the law, its companions move too slowly for it.
- **D3, a badly set row.** "Central speeds with errors below 7 per cent" was frozen without looking at the errors. They are 8 to 25 per cent, so the row keeps 17, 20 and 66 pairs and reads NOT CONFIRMED. It counts as frozen and makes the word FRAGILE. The better half of the sample (errors below 12.5 per cent) was run in its place, marked POST HOC.
- **D4, word D.** Its fit is poor (chi-square 77 for 7) and one cell sat on the floor of the grid. `ldr2_cells.py` repeats it with the grid opened downwards. Star mass does matter there (2.4 sigma beside the class), and no simple form fits. "MASS ADDS NOTHING SEEN" stands as the frozen word and should not be relied on.
- **D5, simulated halos at SDSS depth.** The frozen comparison used LDR1's fair sample, built for DESI, 1.73 mag deeper. `ldr2_sim.py` rebuilds it for SDSS. Both are printed; they agree within about 10 per cent.
- **D6, loneliness.** The blind repeat of LDR1 found that the lone rule decides that lane's words. `ldr2_lone.py` and `ldr2_simlone.py` then tightened the rule on the DESI sample and on the simulation. Post hoc; no word.
- **D7, close pairs.** SDSS measures only about a third of pairs closer than 55 arcsec. This lane does not correct for it; the second program does. The word is the same.
- **D8, the sky area.** The simulated halos of `ldr2_sim.py`, `ldr2_halos.py`, `ldr2_simlone.py` and `ldr2_lonesize.py` used WFI2's sky area, 3833 square degrees, which is too large. LDR1's addendum A4 runs them again at 2,650 and 3,000 (`LDR1_weighed_ladder/ldr1_a4.out`). The tables in RESULT.md carry the corrected numbers. `ldr2.out`, `ldr2_simlone.out` and `ldr2_lonesize.out` keep the old ones for simulated halos. No frozen word rests on them.
