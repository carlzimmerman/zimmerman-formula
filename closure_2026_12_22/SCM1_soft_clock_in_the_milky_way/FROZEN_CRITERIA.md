# SCM1 frozen criteria: can the clock that is soft where it is held be the Milky Way's halo out to 80 kpc?

2026-12-23, about 07:15 EST. Committed alone, before its program and before any halo of this clock was computed for the Milky Way. On Carl's request to go on with the closing.
Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are graded apart, never pooled. Cold dark energy, never a particle. No download.

## 0. Why, and what is known already (not blind)

The closing page (CLR1) has two candidates for an equation that makes form B's cold halos. The second, a clock that is soft where a galaxy holds it and stiff where matter falls (KWH1), stands without lone pairs at 4.1 / 4.2 errors: strained, not shut. It is kindest at 6.3 to 8 per Mpc.

Its halo has a gap. Beyond the core no charge can rest; KWH1 found the pull there at 0.4 to 0.6 of the law's, between about 40 and 100 kpc. **In our own Galaxy that range is measured.** DESI DR2 gives the mass inside 20 to 80 kpc from halo stars; lane MWM1 graded form B's law against it. No lane has asked this clock.

**Known to me:** MWM1's table (measured 3.59, 4.59, 5.33, 6.34 in 1e11 Msun inside 40, 50, 60, 80 kpc; the law with the census of ordinary matter 3.01, 3.68, 4.35, 5.69 canonical and 3.27, 4.01, 4.75, 6.22 alt). CLF3's cores: 53 to 80 kpc for 1e11 Msun at settings I do not remember exactly. By hand, a core that ends at 45 to 60 kpc holds 3.3 to 4.4 inside 80 kpc, where 6.3 is measured. So I expect the clock to fail here. **Not computed:** any halo of this clock for the Milky Way, any chi-square, any word.

## 1. Data

- **Mass:** MWM1's 13 radii, 20 to 80 kpc in steps of 5: D = mean of the logarithms of the four NIMBLE curves (two methods, RR Lyrae and blue horizontal-branch stars; no halo shape assumed), s_D = Table 4's error (mean of up and down), s_s = scatter of the four curves. Read from MWM1's stored files, unchanged.
- **Ordinary matter:** MWM1's census (stars 5.49e10 and cold gas, 6.66e10 Msun inside 80 kpc), with its profile.

## 2. Halos

- KWH1's solver, unchanged (`kwh1_lib.py`, `kwh1_halo.c`): core at rest, gap, shell, outside, round a point mass. Its law is form B's, g^2/(a0+g).
- Settings: theta 0.95, 0.8, 0.5, 0.4, 0.25; mu 3.5, 5, 6.3, 7, 8, 10, 16 per Mpc.
- For each setting every halo that exists with a total charge X up to 150 times the ordinary matter; cores that end at 1, 0.9, 0.8, 0.65 and 0.5 of the soft part's radius.
- The ordinary matter is no point: at each radius the solver's mass is multiplied by the ratio of the law's mass for the census inside r to that for the census inside 80 kpc.

## 3. Count

For a setting, chi-square = the least over all its halos and over three free numbers:
- y, the ordinary matter against the census: ln y = 0 +- 0.10;
- c, one factor on all measured masses: 0 +- 0.10 (slope of the orbits, flattening, the Large Cloud);
- t, a factor that grows evenly in ln r from 0 at 30 kpc to its full size at 80 kpc: 0 +- 0.15 (the paper says of the Large Cloud "up to 20 per cent").

Errors of the 13 points: s_i^2 = s_D^2 + s_s^2, alike over a factor of two in radius: covariance s_i s_j exp(-|ln(r_i/r_j)|/ln 2). All in natural logarithms.

**Reference** = the least chi-square among: the law without any edge, an ordinary halo (NFW, mass and concentration free, no law) and all settings. **S = root of (chi-square less reference).**

## 4. Words, per footing

- A setting is SHUT from S = 5, OPEN below 3, else STRAINED.
- **The lane's word** is asked of the settings that the Bullet lets through in some pass (CXC4): 6.3, 7, 8 and 10 per Mpc at every theta. **SHUT** if all are SHUT, **OPEN** if one is OPEN, else **STRAINED**.
- **FRAGILE** if a row turns the word: RR Lyrae only; horizontal-branch stars only; measured masses times 0.80 from 50 kpc on (MWM1's "Large Cloud at its maximum"); the independent survey's 4.78e11 at 82 kpc (LAMOST, SDSS, DESI; uncorrected) in place of all points beyond 60 kpc; ordinary matter as the rotation curve wants it (MWM1's second case); hot gas added (MWM1's B8); t +- 0.25; c +- 0.20; 40 to 80 kpc only; X up to 60 only.

## 5. What it does to the closing page

- It is a test without a lone pair, without a simulated sky of galaxies, without a lens and without a cluster. **Whatever comes out, S enters line 4 of the closing page in squares, as a fifth number** beside light, clusters, rotation curves and the Bullet. In plain errors five numbers are then paid for.
- If the least of that sum is 5 plain errors or more on a footing, candidate 2 counts as shut there on line 4; if not, as strained or open. Line 4 stays a line made after the fact, and which line counts stays Carl's decision.
- If this lane reads OPEN, that is written as plainly: our own Galaxy does not mind the gap.

## 6. Checks before the word

(a) Without an edge the program gives MWM1's line back within 2 per cent at all 13 radii (MWM1 uses a slightly different form of the law). (b) CLF3's edges come back through this path (KWH1's check b). (c) Planted: a clock's own halo (6.3 per Mpc, theta 0.5) as data gives S below 1 at its own setting. (d) Power, printed: the S of each setting if the measured masses were exactly the law's. (e) Sabotage: the clock's halo planted as data must not read SHUT, separate output, exit 1.

**A blind second program,** written from this page and the equations in KWH1's and CXC4's criteria, with its own solver. If the words differ, the milder one counts. Then a hostile reader.

## 7. What it cannot say

- Cold matter that is not at rest, falling through the gap, is in no count of this clock (KWH1 has none either). The program prints how much of it would have to be there.
- One galaxy. It has a heavy companion at 50 kpc, and halo stars may not be settled; that is what c and t are for.
- Ordinary halos fit the same masses. Nothing here is evidence for form B.

Expected, written now: SHUT 0.45, STRAINED 0.4, OPEN 0.15; FRAGILE 0.6. The sum of line 4 at 5 plain errors or more: 0.5.

Termination line: SCM1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
