# galaxy_spin_1000: a thousand ideas for one puzzle

**The puzzle.** At equal ordinary mass (stars + gas), discs with more gas turn slower: about 13 per cent in speed for each tenfold rise of gas over stars, 3.3 errors, fragile ([GSH1](../closure_2026_12_22/GSH1_gas_share_of_equal_discs/RESULT.md)). **Corrected 2026-12-24 ([LWT1](../closure_2026_12_24/LWT1_line_width_reading/RESULT.md)): that number came from line widths, and the way they were read adds about 0.055 dex to it. Read as lines, 2 to 13 per cent is left, depending on how stray discs and mass errors are treated, and widths no longer break the law. The lag at the measured edges and in the companions stays.** The law on ordinary matter alone says they should turn alike. The effect sits at the disc's edge, not inside, and small companions far out show it as well ([CGS1](../closure_2026_12_24/CGS1_companions_by_gas_share/RESULT.md)).

**What this is.** [IDEAS.md](IDEAS.md) holds 1,000 ideas in 20 families of 50. **They are ideas, not results, and none is a solution.** Families 1 to 8, 11, 14, 15, 17 and 18 are mostly possible causes. Families 9, 10, 12 and 13 are ways the trend could be a reading error. Families 16, 19 and 20 are witnesses, proofs and tests that would tell causes apart. They were written in one sitting by one AI session and not judged by a second one. They were set against this project's own lanes, by memory of the record and spot searches, **not against the published literature**: many surely have relatives in print. "New" here means "not run here as far as we know".

| state in the list | meaning | how many |
|---|---|---|
| now | data or tools for a first check should be at hand or public | 513 |
| calculate | needs a calculation first | 224 |
| new data | needs data we do not have | 70 |
| leans dead | a lane, a known limit or a rough estimate already speaks against it; kept so that nobody repeats it | 147 |
| run | tested in a lane since the list was written | 46 |

States are quick judgements, not votes.

## The thought that sorts them
For a given layout of ordinary matter, and with enough cold charge, there is only one resting state. So if the trend is real there are three ways out:

1. **The charge is not at rest** (families 1, 2, 4, 18).
2. **It runs short** (family 3). SNS1 shows that this helps far out and not at the edge.
3. **The masses or speeds are read wrong** (families 9, 10, 12, 13). SWJ1 makes star masses in step with gas share unlikely.

Any motion or pressure in the charge takes part of its weight, so it needs less mass to stand, and it pulls less. At the edge, where the law makes most of the pull, a small motion makes a large loss; inside it hardly shows. That is where the trend sits. **Then the law is an upper limit, and gas-rich discs fall short of it because their charge still moves.** [ULM1](../closure_2026_12_24/ULM1_law_as_upper_limit/RESULT.md) has since looked for the one-sided misses this implies and found no sign of them.

## The front-runner, sized (`front_runner.py`, no vote)
**Tested since, and it loses: [DSP1](../closure_2026_12_24/DSP1_does_the_miss_follow_spin/RESULT.md), SPIN DOES NOT CARRY IT, two programs.** At one mass and one gas share, discs with more spin are not slower at the edge. A charge that turns in step with gas share for some other reason is not touched. The sizing below is kept as it was.

Let the charge turn slowly at a part b of the disc's own speed, in step with gas share (119 SPARC discs, canonical / alt):

| | needed or seen | if the turning grows outward up to the edge |
|---|---|---|
| b at the edge, gas-poor and gas-rich third | | 0.17 and 0.36 / 0.16 and 0.34 |
| slope at the edge | -0.055 / -0.058 | set to match |
| **edge less inside** | about **-0.071** | **-0.051 / -0.053, not fitted** |
| longer discs miss more, beside gas share | expected if spin is the cause | seen at 2 errors: -0.075 +- 0.037 |

**Against it, all open:**
- **Tested since ([ULM1](../closure_2026_12_24/ULM1_law_as_upper_limit/RESULT.md)):** losses that differ from disc to disc as widely as spins squared do not fit the cleaner view. The turning would have to follow gas share closely.
- The strength was set by hand to match the edge.
- The turning must fade beyond the edge, or speeds at 100 kpc come out far too low.
- A calm fluid may be unable to turn this way at all without threads or broken charge (idea 921). *Since tested ([TRN1](../closure_2026_12_25/TRN1_can_calm_charge_turn/RESULT.md)): one stream cannot, a settled halo can.*
- Nobody has shown what would spin it. *TRN1: the gas cannot, it owns too little turning. No drive with a name is left.*
- The size hint is weak, and in line widths and companions disc size did not beat gas share (CAR1).

## Where to start
| order | ideas | question | why first |
|---|---|---|---|
| 1, **run** | 934, 935, 946, 1000 | Is the law an upper limit: do misses fall to one side, and scatter more in gas-rich discs? | **[ULM1](../closure_2026_12_24/ULM1_law_as_upper_limit/RESULT.md), 2026-12-24: CANNOT TELL by its rules, leaning no.** With tilt cancelled the misses are even and scatter does not grow with gas share |
| 2, **run** | 514, 511 | Compare rings at equal pull. Does the trend go away? | **[EQP1](../closure_2026_12_24/EQP1_rings_at_equal_pull/RESULT.md), 2026-12-24: GOES AWAY by its rule, FRAGILE, but the rule asked too little.** The trend by place in the disc stays, so a new curve in pull does not mend the law. Its lead, that rings further out are slow in all discs, was tested on 82 never-read discs in **[RGO1](../closure_2026_12_24/RGO1_rings_further_out/RESULT.md): NOT SHOWN**, two programs. The smallest discs do not do it. Above 10^9 suns gas share does nothing beside distance outward; line widths and companions do not agree (CAR1) |
| 3, **run** | 551, 562, 563, 564 | Do line widths or tilts make the trend by the way they are read? | **[LWT1](../closure_2026_12_24/LWT1_line_width_reading/RESULT.md), 2026-12-24: NOT REPEATED, the two programs got different words.** Both agree that the reading adds about 0.055 to the slope (the law itself asks for narrower lines in gas-rich discs, because stars lie close in and gas far out), that tilts and blur do not make the trend, and that widths then do not break the law. How much is left, -0.01 to -0.06, is open. Edges and companions stay |
| 4, **run** | 1, 2, 42, 949 (932 in part) | Does the missing pull follow spin, and with which run in radius? | **[DSP1](../closure_2026_12_24/DSP1_does_the_miss_follow_spin/RESULT.md), 2026-12-24: SPIN DOES NOT CARRY IT**, both footings, two programs. Beside gas share the spin slope is +0.09 / +0.08, where a turning charge asks for about -0.17; beside spin the gas slope grows. So gas share is no shadow of disc size or spin at the edge. Open doubt: the 231 discs with star images cannot tell alone |
| 5, **run** | 921, 864, 248 (3, 47, 48 beside them) | Can calm charge turn at all, and what would drive it? | **[TRN1](../closure_2026_12_25/TRN1_can_calm_charge_turn/RESULT.md), 2026-12-26: IT CAN TURN, BUT NOTHING KNOWN TURNS IT ENOUGH**, both footings, two programs, FRAGILE. One stream cannot start to whirl; many streams that meet can. The gas at the edge owns a fifth to a sixth of the turning needed, whatever force passes it on, and calm charge has no speed of sound. The usual halo spin costs about 2 per cent of the speed at most; twice as much in every halo would make the trend, but only in step with disc spin, which DSP1 refuses |
| 6, **run** | 151, 152, 155, 182, 191 to 193 | Has the charge not yet answered to late gas? | **[LTG1](../closure_2026_12_24/LTG1_late_gas/RESULT.md), 2026-12-24: NO LATE GAS SEEN**, both footings, two programs. On paper it can make the trend with nothing fitted, but then discs with younger stars must be slower at the edge than they are, by about 3 errors. A small part stays open, and gas that left no trace in the stars. (This row used to say star ages of 888 discs are on disk; those are star masses.) |
| 7, **run** | 726, 840, 876 | Does the theory's own settling rate leave gas-rich edges unsettled? | **[SRT1](../closure_2026_12_25/SRT1_does_the_charge_settle_in_time/RESULT.md), 2026-12-25: IT DOES NOT**, both footings. Edges settle in about 0.4 billion years; what is left makes one hundredth of the trend. A rate 7 to 10 times slower could make it on paper, but then, at equal mass and gas share, discs whose edges settle later must be slower. They are not (+0.005 / +0.002 where -0.08 is wanted), two programs |
| 8, **run** | 756, 776 | Mask every big neighbour's companions; compare host by host with line widths | **[NCZ1](../closure_2026_12_25/NCZ1_are_the_neighbours_companions_counted/RESULT.md), 2026-12-25: NOT REPEATED.** The first program says the neighbours do not make the companions' trend (2 +- 11 per cent of it), the blind second one cannot tell, both footings, both FRAGILE. Both agree that the neighbours' own companions, taken narrowly, do not make most of it, and are about as common round gas-poor as round gas-rich hosts. The trend still leans on hosts near big galaxies, for a reason not found. Host by host with widths: **[LOV1](../closure_2026_12_25/LOV1_do_faster_discs_have_faster_companions/RESULT.md), CANNOT TELL** |
| 9, **run** | 234, 235, 236 (229, 230, 233 on paper) | Do exploding stars break calm charge, so that star-rich discs pull more? | **[EXS1](../closure_2026_12_25/EXS1_do_star_explosions_break_the_charge/RESULT.md), 2026-12-25: THEY DO NOT EXPLAIN IT**, both footings, two programs. The theory as written gives none; a new touch would have broken all charge in the hot young universe. Left free, broken charge lifts the inside of a disc as much as its edge, and the best amount leaves the trend whole. No one amount serves companions, bent light and discs together (that part fragile). So cold weight that goes with star mass, on top of the law, is out |
| 10, **run** | 441, 442 | Are outer stars heavier for their light? | **[OSW1](../closure_2026_12_24/OSW1_outer_stars_weighed/RESULT.md), 2026-12-25: THEY DO NOT MAKE THE TREND** with the law as it stands, both footings, two programs. Outer stars would have to weigh 3.5 to 16 times more, and star-rich edges would have to turn a fifth faster than the law says. They sit on it; gas-rich edges are the ones that lag, by 8 to 11 per cent. Not cleanly out if the law is less than half as strong, or if star-rich discs alone have such stars |
| 11, **run** | 905 to 908 | Which kind of scale does the run with mass and radius point to: length, time, density or speed? | **[WKS1](../closure_2026_12_25/WKS1_which_kind_of_scale/RESULT.md), 2026-12-25: NOT REPEATED as a word** (first program: a scale of the place or of the galaxy; blind second: of the galaxy; both FRAGILE, both footings). Both refuse the plain pull and one weight for all: gas that pulls less would need a scale of its own, near 60 km/s, 10 kpc, 100 million years or 2 x 10^9 suns, and a0 is not it. The smallest discs decide it: the trend is missing there. Ordinary halos by star mass do as well with nothing to adjust |
| 12, **run** | 961, 962 | Do the diffuse gas-rich discs lie on the same line? | **[DFE1](../closure_2026_12_25/DFE1_do_diffuse_galaxies_lie_on_the_line/RESULT.md), 2026-12-25: NOT REPEATED.** The first program says two puzzles, the blind second one cannot tell, both footings, both FRAGILE. Both agree that ordinary galaxies with as much gas read only 5 to 14 per cent slow where the listed diffuse ones read about a third slow, and that galaxies as diffuse but on no list turn near the law. Spread of stars alone slows nobody. Open: whether the list holds many discs seen face-on; only hydrogen maps can tell |

**All twelve rows are run (2026-12-26). None of them gives a cause that stands.** What is left is in the list itself, at the bottom of each result, and in new data.

**New data, first try: [SMD1](../closure_2026_12_26/SMD1_the_lag_in_small_discs/RESULT.md), 2026-12-26.** 95 discs that no gas-share lane had read. **The trend is there again**, -0.06 to -0.08 dex per tenfold gas over stars, two programs, both footings, FRAGILE (about 2 to 2.8 errors; corrected the same day, since one of the 95 had been read before; the nearest WALLABY discs stand too far in the table, which makes them look slow, and what that does to the trend is still to be read). In the 64 small ones the two programs differ by a hair, so they carry no word; both find them slower. After the fact, the slow ones are the gas-richest quarter, and the rest sit on the law or just above it. So chance is less likely than before, and the next thing to look at is that quarter: a finer beam and independent tilts.

**A warning on numbers.** With a thousand ideas and one trend of about 3 errors, several will fit by luck. A fit to the trend alone is therefore no evidence. An idea counts only if its rules are fixed first and it gets something right that it was not built for: the inside, the companions, bent light, or discs nobody has used.

## Lanes named in the list
[GSH1](../closure_2026_12_22/GSH1_gas_share_of_equal_discs/RESULT.md) (the trend), [CGS1](../closure_2026_12_24/CGS1_companions_by_gas_share/RESULT.md) (companions), [SWI2](../closure_2026_12_23/SWI2_star_discs_from_images/RESULT.md) (edges on images), [SWI3](../closure_2026_12_23/SWI3_edge_rings_from_gas_maps/RESULT.md) (edges on gas maps), [OPC1](../closure_2026_12_23/OPC1_optical_discs_in_crowds/RESULT.md) (discs in crowds), [GWP14](../closure_2026_12_23/GWP14_drag_and_breaking/RESULT.md) (law of meetings), [GWP18](../closure_2026_12_24/GWP18_late_growth_and_gas_share/RESULT.md) (late growth and gas share), [CIG1](../closure_2026_12_23/CIG1_light_a0_by_colour/RESULT.md) (light by colour), [CIG2](../closure_2026_12_24/CIG2_light_on_weighed_stars/RESULT.md) (light on weighed stars), [MWF1](../closure_2026_12_24/MWF1_milky_way_with_free_ordinary_matter/RESULT.md) (the Milky Way), [RFS1](../closure_2026_12_23/RFS1_speed_through_the_cosmos/RESULT.md) (speed through the universe), [GPN1](../closure_2026_12_24/GPN1_gas_puzzle_many_ways/RESULT.md) (the eleven of today: SNS1, UGS1, FSA1, SWJ1, DGT1, HTG1, CAR1, WOG1, LPG1, LBG1, CSL1). Others are on [the lanes page](../closure_2026_12_22/ALL_LANES_2026-12-23.md).

Files: `ideas/` (sources, one file per family), `build.py` (checks and writes IDEAS.md), `front_runner.py` and `.out`.

Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled. Cold dark energy, never a particle.
