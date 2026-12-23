# OPR12 A1, blind second program: do the clock's pair scores rest on the simulation's lost halos?

2026-12-23. Written from AMENDMENT_A1.md only, which states rough shares, the "half the speed" figure and rough scores; those were known here. Nothing else of the lane, of OPR11 or of WGH2 was read. Halos here are cold dark energy.

**Answer: partly. Orphans carry about 0.7 to 3 points of the scores, and near the lines that is enough to turn a word. The clock that is loose everywhere (stiffness 0) stays ruled out unless every orphan pair is thrown away. Stiffness 2 is strained in every sky on canonical; on alt it is ruled out only in ASIS. KWH1's clock at its best setting on canonical reads STRAINED in the sky as it is and OPEN in FAST, OUT and HALF; on alt it opens only in OUT.**

**Orphans.** Flag 8: all have made-up ids, all are satellites. No description of the flags is on disk, so the meaning is read off the data. 9 per cent of the galaxies. Pairs with one, inner ring outward: 0.36, 0.15, 0.05, 0.03 (12 seeds); true pairs seen from random sides 0.34, 0.15, 0.05, 0.02. In 99 per cent of those inside 500 kpc the partner is the orphan's own host.

**Speed against surviving satellites at the same place:** 0.54 to 0.60 inside 0.3 of the host's radius for hosts above 10^12.5, 0.6 to 0.7 further out in heavy hosts, above 1 in the outer parts of light hosts; 0.71 over all. WFI15's table, opened afterwards, agrees.

**Beyond no slow fall, weakest row** (5 ruled out, 3 strained), ASIS / FAST / OUT / HALF / STRIP:

| clock | canonical | alt |
|---|---|---|
| one stiffness 0 | 6.22 / 5.40 / 4.48 / 5.52 / 5.82 | 6.48 / 5.54 / 4.59 / 5.76 / 6.01 |
| one stiffness 2 | 4.92 / 4.11 / 3.02 / 4.18 / 4.84 | 5.16 / 4.09 / 3.15 / 4.38 / 4.82 |
| one stiffness 3.5 | 4.12 / 3.23 / 2.23 / 3.38 / 3.91 | 4.28 / 3.29 / 2.15 / 3.50 / 4.07 |
| KWH1, best T with light | 3.54 / 2.46 / 0.73 / 2.62 / 3.23 | 4.17 / 3.14 / 1.87 / 3.35 / 3.78 |
| the same with clusters | 5.46 / 4.83 / 4.22 / 4.92 / 5.27 | 5.61 / 5.16 / 4.60 / 5.27 / 5.51 |

Raw scores and every stiffness: `b7_score.out`. No clock at all: worst row 2.15 or less in every sky.

**Checks.** DESI over sky equals WGH1's stored ratios exactly. WGH1's main rows come back to 0.05. **KWH1's pair scores come back to 0.10 except canonical at 3.5 and 5, off by +0.23 and +0.18: outside the asked 0.15.** The cause is in the record: its one step of 0.004 Gyr is too long for close passages. With MGP1's own run at a quarter of the step the row "push half a Gyr late" moves to mine (`b10_steps.out`, shown for one stiffness 3.5). The long step flatters the clock by up to 0.2.

**A fault of mine, repaired.** The first pass read DESI's uncorrected star masses; the check against WGH1 caught it. The choice of HALF was written then (`CHOICE_BEFORE_SCORES.txt`), before any score; scores of ASIS, OUT and HALF from the wrong table were seen before the repair. The choice was not changed.

**Which sky is right?**
- Number: by the same rules DESI's two inner rings ask for 0.69 +- 0.25 of the orphans' pairs. If the outer rings, where DESI has 1.23 times the sky's pairs, set the level, they ask for about none. WFI5's fainter companions ask for 0.31. DESI also loses close pairs to its fibres, which pushes the wanted share up.
- Slowness: their halos were about a quarter of the host's mass; friction sinks such a halo in 3 to 5 Gyr (formula from memory), so slow ones must exist. Survivors that lost most of their mass are as slow or slower at 0.15 to 0.75 of the radius in hosts of 10^12.5 to 10^13, but not in the centre and not in heavy hosts. Giving orphans that speed (STRIP) takes off only 0.1 to 0.5 at most settings.
- Shape: DESI's speeds in the inner rings have a less sharp middle than ASIS (0.270 +- 0.045 against 0.207; 0.245 +- 0.023 against 0.218). Hint only.

Judgement, not a measurement: the truth lies between ASIS and HALF. OUT is wrong by construction, FAST probably too fast. Between those two KWH1's clock on canonical sits on the line of 3: **cannot tell**.

**How this count flatters the clock.** OUT and FAST drop or speed up the simulation's slow close satellites while DESI keeps its real slow ones; the ratio then falls inward (0.84 in OUT) just as a clock would make it. The weight .876 was not measured again (halo masses alone would give 0.90 in OUT; 0.0 to 0.4 in the score, lower). All skies share one simulated volume. Without ring 1 the sky as it is gives KWH1's clock at 5 only 2.8 / 2.9.

**Not done:** light and clusters scored again without orphans; orphans as third galaxies removed; the weight remeasured; OPR11's clock.

Order: b1, b2, run_sims.sh, b4, b2b, b5 and STRIP's sky (run_all.sh), run_desi.sh, b7, b8, b9, b10.

Termination line: OPR12 A1 blind; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled
