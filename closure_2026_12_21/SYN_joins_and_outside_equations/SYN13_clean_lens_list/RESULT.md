# SYN13 result

**Part A: LEAK DOES NOT MATTER, canonical and alt. Part B: WORD HOLDS, canonical and alt.** Nobody has repeated the deciding numbers yet, so neither word counts until someone who has not read this code does. Information only.

## In plain words

About a quarter of the galaxies in the KiDS catalogue have an empty star-mass entry, and our record dropped them when it chose "isolated" lenses and when it counted neighbours. That is a real mistake. It does not change the lensing row
G11a. Removing the lenses with a missed neighbour does the same to the signal as removing equally many lenses whose "neighbour" lies 100 Mpc in front or behind. Putting the missing galaxies back into the model moves it by at most 2 per cent.

**This clears the empty entries only, not isolation.** The rule looks 10 Mpc along the line of sight, while these distances are uncertain by about 75 Mpc for one galaxy and 107 for a pair. It catches only about 7 per cent of true
neighbours, empty entry or not. The evidence on isolation itself is the stricter lists f20 and f30, and CFG519's count that 22 per cent of these lenses are satellites.

## Part A, our own stack (0.5 to 1.1 Mpc, log10 data / model, dex)

| catalogue, footing | all 181,477 | clean 138,618 | sham 138,314 | **D = clean - sham** |
|---|---|---|---|---|
| DR4.1 canonical | +0.113 | +0.118 | +0.101 | **+0.018 +- 0.022** |
| DR4.1 alt | +0.132 | +0.138 | +0.119 | **+0.019 +- 0.022** |
| Legacy canonical | +0.073 | +0.059 | +0.045 | **+0.014 +- 0.017** |
| Legacy alt | +0.091 | +0.078 | +0.064 | **+0.014 +- 0.017** |

- Every D is 0.8 to 0.9 errors. At two errors D could still be about +0.06 (DR4.1) or +0.05 (Legacy). The sign is positive: cleaning does not shrink the excess.
- At 1.3 to 2.7 Mpc clean and sham both drop by 0.12 to 0.13 dex against all lenses, and by the same amount (difference 0.005 or less, error 0.04). So the drop comes from thinning by chance neighbours, not from the leak.
- Not deciding, but not hidden: on DR4.1 the inner groups differ by about 2 errors (0.08 to 0.13 Mpc -0.038 +- 0.019; 0.28 to 0.45 Mpc +0.041 +- 0.018). Legacy does not repeat it (-0.007 +- 0.013, +0.019 +- 0.014).

## Part B, the graded row (Brouwer et al.'s 48 points, line 73.68)

| | canonical, stored -> recounted | alt, stored -> recounted |
|---|---|---|
| **form B** | **199.1 -> 200.9** | **195.8 -> 197.9** |
| law alone | 127.0 -> 131.3 | 95.1 -> 100.8 |
| form B, 0.5 to 1.1 Mpc | +0.185 -> +0.183 | +0.181 -> +0.180 |
| form B, 1.3 to 2.7 Mpc | +0.273 -> +0.265 | +0.272 -> +0.264 |

- Largest shift in any of the five groups: -0.008 dex, at 1.3 to 2.7 Mpc, on both footings. The three inner groups move by 0.0014 or less. Variants c, m and p all stay FAILS (recounted chi2 200.9 to 204.0 and 197.9 to 200.9).
- The excess of neighbour baryons per lens rises from 2.8e10 to 5.2e10 Msun. All of the added part rests on MASS_BEST; galaxies above log M* 11.5 are 1 per cent of it, and leaving them out gives 201.1 / 198.1.
- **Window.** The stored counts take 230 Mpc in front and behind, real minus background. That holds about 97 per cent of true pairs at the scatter above, so it is wide enough. At 460 Mpc: 207.6 / 204.5, another -0.018 dex at 1.3 to 2.7 Mpc.
- RAW11's rows with new counts (canonical / alt): all lenses, DR4.1 58.8 -> 60.1 / 63.4 -> 64.7, Legacy 67.8 -> 67.2 / 71.0 -> 70.5, still FAIL. f20 still passes except **Legacy canonical, which turns from PASS to FAIL** (1.3 to 2.7 Mpc
  goes from -1.8 to -2.2 sigma).
- Graders: ISO1's `iso1_g11a.py` for form B; the law alone from `NWT4_density_band/nwt4_g11a.py`, the current script that returns 127.0 / 95.1.

## Which lanes stand

- G11a's present grade (ISO1's counts) and what reuses it (DCS1, HSX3, NWT4, NWT7, NWT27 to NWT29, SYN1): the neighbour fault moves form B by about 2 in chi2 and the law alone by 4 to 6. Their other models were not rerun.
- 119 folders name `lr_lenses.npz` in a script. Stacks at 0.5 to 1.1 Mpc on the full list stand to about 0.05 dex. Those that split it by colour, mass or host (such as CFG96, CFG109, CFG446, CFG485) were not tested here.
- **Not cleared: lanes on the 40,667 "host-free" lenses** (LTP1, SLS1, HFG1, KLG1, RAW11's frozen model). 57 per cent of them have an empty-entry galaxy that breaks the host-free rule; 48 per cent would by chance, so roughly one in
  six is a real miss. Refilled counts move that row by up to -0.19 dex at 1.3 to 2.7 Mpc on Brouwer's points (319 -> 461 / 317 -> 461) and by -0.03 dex on our stack (all four RAW11 HF230 rows still FAIL). HFG1 and KLG1 need their own rerun.

## Did Brouwer et al. have the same fault? (PROVISIONAL, read once on the ar5iv page)

Probably not. Section 3.3 and its footnote 10 say they used the best-fit mass, MASS_BEST, which is not empty for these galaxies. The part I read (the first 100,000 of 242,000 characters) says nothing about galaxies without a mass.

## Checks

Old pool returns both stored neighbour files exactly. Stored grades return to 1e-6 (form B), 0.002 (law alone) and 1e-15 dex (RAW11, eight rows). GAP1's mask recomputed: 42,859, none different; the sham removes 43,163. MASS_BEST less
MASS_MED: median +0.008, 16 to 84 per cent -0.022 to +0.039. Empty-entry galaxies at random places, eight seeds: mean shift at most 0.001 dex, chi2 200.1 +- 0.5 / 196.8 +- 0.5. Both MUTATE runs exit 1; masses times 30 alone does not
flip Part B's one-sided word (DEPARTURES D2).

## What would make it wrong

- MASS_BEST could be wrong for exactly the galaxies whose MASS_MED is empty; it can only be checked on the others.
- The sham assumes chance neighbours at 100 Mpc are like those at 10. With a pair scatter near 107 Mpc the sham also removes some lenses with real neighbours, which weakens the contrast. A second sham at 150 to 160 Mpc gives D +0.029 +- 0.020
  (DR4.1) and -0.003 +- 0.015 (Legacy), canonical.
- The empty-entry galaxies were also never used as lenses. They are heavier than the rest, and this lane did not add them.
- DR4.1 and Legacy share most of their sky, so they are not two independent tests. Part B reuses the record's own counting and grading code.

SYN13; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
