# SMD2, second program: notes

WALLABY's distances mended by another hand (`smd2b.py`), then SMD1's blind second program (`smd1b.py`, imported, not edited) read on the mended table. The first program, its table maker, its contest of frames and its readings were not opened. While checking a file of my own I saw the names of files in a work folder shared with the first program; I opened none of them.

## The reading (`smd2b_run.out`, `smd2b.json`)

| question | footing | discs | slope as read | slope less what the law reads | error | errors from the law | errors from the lag | word |
|---|---|---|---|---|---|---|---|---|
| Q1 | canonical | 67 | -0.073 | -0.080 | 0.029 | -2.8 | -1.5 | LAG SHOWS, FRAGILE |
| Q1 | alt | 67 | -0.073 | -0.082 | 0.029 | -2.9 | -1.5 | LAG SHOWS, FRAGILE |
| **Q2** | canonical | 93 | -0.075 | -0.067 | 0.024 | -2.8 | -1.1 | **LAG SHOWS, FRAGILE** |
| **Q2** | alt | 93 | -0.076 | -0.068 | 0.025 | -2.7 | -1.1 | **LAG SHOWS**, not fragile as run, but see below |
| J, not fresh | canonical | 217 | -0.054 | -0.056 | 0.015 | -3.7 | -1.1 | LAG SHOWS, FRAGILE |
| J, not fresh | alt | 217 | -0.055 | -0.057 | 0.014 | -3.9 | -1.2 | LAG SHOWS, FRAGILE |

**Ways that change the word.**
- Q1, both footings: without WALLABY, and without the group LKT (LITTLE THINGS and two small sets): CANNOT TELL. Canonical only: stars 0.15 lighter, STEEPER THAN THE LAG.
- Q2 canonical: without LKT, CANNOT TELL. Q2 alt: none.
- J, both footings: without SPARC, and stars 0.15 lighter: STEEPER THAN THE LAG. That still counts as a lag seen.
- None of the five new ways of distance changes a word. No way reads LAG ABSENT.

**Q2 alt should be treated as fragile too.** Without LKT it read 2.04 errors below the law, just over the line. With six other sets of random numbers it read CANNOT TELL six times (1.87 to 1.99). The main word held in all six, on both footings (`smd2b_doubt.out`, after the fact, not counted).

**What moved the slope** (canonical, as read). Q1: -0.097 before, -0.089 for the same discs mended, -0.073 with the new cuts. Q2: -0.087 before, -0.077 once UGCA 320 is out, -0.076 for the same discs mended, -0.075 with the new cuts. So in Q2 leaving out UGCA 320 did more than the mending; in Q1 the discs that came in and went out did more.

**Below 10^9 suns** (22 discs, not counted): -0.028 +- 0.069, CANNOT TELL. The small discs alone show nothing.

## The distances (`smd2b_dist.out`, `smd2b_compare.out`)
Worked out and written down before the first table was opened. All 109 discs (53 and 56): the same in speed and distance to 0.0001 dex, but for UGCA 320. The listed distance times 70 agrees with the line's frequency to 3.4 km/s. Measured distances: KK 176 at 7.11 Mpc; in the ring store J123138+035620 at 14.65 and J123917-003149 at 8.67.

Three differences:
1. **UGCA 320.** The table gives it a measured 6.03 Mpc. Cosmicflows-4's table 2 has no entry for it. It is left out, so nothing changes.
2. **J132050-232904.** Its speed is above 2,000 km/s from the Sun and below it in the Local Group's frame. The rules do not say which counts. I gave it an error of 0.28, the table 0.14.
3. **The infall way.** The paper gives a galaxy inside a cluster's cone the cluster's own speed. The table does not, so eight ring-store discs near Virgo get distances such as 2.3 Mpc (J122710+071549, 5 degrees from its centre) or 29 Mpc; mine lie near 16. This touches only that one way of J. In set W the two agree to 0.04 dex.

## Is the Local Group's frame the best? (`smd2b_judges.out`)
**Yes for groups, no for galaxies one by one.** Root mean square miss below 2,000 km/s, in dex, each frame with its own H:

| judges within 20 degrees | Sun | Local Group | microwave background | infall |
|---|---|---|---|---|
| 73 groups | 0.140 | **0.125** | 0.170 | 0.150 |
| 212 galaxies one by one | 0.181 | 0.187 | **0.168** | 0.214 |
| 43 groups, red giants alone, H as from all groups | 0.157 | **0.135** | 0.199 | 0.174 |
| the same, own H | 0.100 | 0.132 | **0.089** | 0.185 |
| 34 groups, without red giants | **0.097** | 0.104 | 0.112 | 0.111 |
| 39 groups north of -10 degrees | 0.152 | **0.151** | 0.153 | 0.184 |
| 34 groups south of -10 degrees | 0.129 | **0.085** | 0.194 | 0.101 |

Groups drawn again 4,000 times: the Local Group is least in 96 of 100. My H for it is 68.3, the rules' is 68.4. One by one, many judges are members of clusters, whose own motions swamp the frame, so groups are the better test. For red giants alone, the Sun and the microwave background win only with an H of 109 and 157, which no one would use. The gain is in the south; in the north the frames tie. I did not build the 2M++ streams again, so I did not test them.

## My choices
- Mending by scaling, before the cuts: masses by D^2; lengths and squared speeds by D. Worked out from the gas profile at the new distance instead, the pull is the same to 0.00001 dex.
- The infall and 2M++ ways keep the measured distances and the errors of the main table. The 2M++ distances are the first table's column D_map150, not mine.
- Main line 1,000 made-up skies, counted ways 400. J has 21 counted ways, not 18, as it has three more groups to leave out.

## Checks before any real speed was read (`smd2b_check.out`)
- 67, 93 and 217 discs, as the rules say, without forcing.
- Speeds of the law at the mended distances read 0.0000. The same speeds on SMD1's distances read -0.003 in Q1, -0.001 in Q2, +0.001 in J: the wrong distances alone make almost no lag.
- A lag of -0.045 put in by hand reads -0.028 (Q1), -0.049 (Q2), -0.037 (J).

## Doubts
- The words rest on a few groups. Q1 and Q2 lean on LKT, and Q1 on WALLABY.
- This is the same set of discs read again, not fresh evidence. SMD1b's doubts stand: gas motions, tilts from blurred maps, and Q1 errors that may be too small.

Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
