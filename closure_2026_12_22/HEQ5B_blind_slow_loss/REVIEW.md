# HEQ5B: review of HEQ5 by the second reader

2026-12-23. Blind words first (`BLIND_WORDS.md`, sha256 in `BLIND_WORDS.sha256`), then the lane folder; RESULT.md as it stood with three gaps (@REVIEW1@, @INNER@, @REVIEW2@). Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy, never a particle. Step 2 numbers: `step2.py`, `step2.out`.

## Verdict: CONFIRMED WITH CORRECTIONS

The frozen word WINDOW comes out again on both footings, with other programs. But the window is 2 to 4 Gyr at most, not 0.5 to 4. And it holds only if something other than this clock's push keeps the Bullet's halos from sinking. That second point must be in the headline.

## Words side by side

| | lane, canonical / alt | blind, canonical / alt |
|---|---|---|
| T_F | 4 / 4 | 4 / 4 |
| T_B as frozen | 0.5 / 0.5 | 1 / 1 |
| T_B, finer cells | 2 | 2 |
| T_B, mass and lag read where the Bullet's gas is | 4 (same with finer cells) | 4 |
| Word | WINDOW, width 8 | WINDOW, width 4 |
| all of the page's checks against it at once | 2 to 4 / about 2 | about 2 / about 2 |

### Side F, runs of 12 on the law, 1e9 / 1e10 / 1e11
| tau | lane canonical | blind canonical | lane alt | blind alt |
|---|---|---|---|---|
| 0.5, 1, 2 | 12 in all | 12 in all | 12 in all | 12 in all |
| 4 | 12 / 12 / 11 | 12 / 12 / 11 | 12 / 12 / 12 | 12 / 12 / 11 |
| 8 (1e10) | 11 | 12 | 12 | 12 |
| 16 (1e10) | 3 | 2 | 3 | 3 |
| 4, j = 0.2 (1e10) | 10 | 9 | 8 | 8 |

Medians at R/2 and R agree within 0.01 dex. No cell differs by more than one run, which is the noise of crossing shells. Both programs arrived at the same V, a straight line through the neighbours, without knowing of each other: the plain mean slows a single stream.

### Side B, chi2 at 2,700 km/s, page's rule
| tau | b, kpc | lane | lane, finer | blind | blind, finer |
|---|---|---|---|---|---|
| 0.25 | 0 / 300 | 108 / 91 | | 135 / 129 | |
| 0.5 | 0 / 300 | 12.7 / 10.5 | 6.5 / 42.9 | 21.7 / 48.4 | 13.0 / 44.1 |
| 1 | 0 / 300 | 3.7 / 5.1 | 3.3 / 18.8 | 5.0 / 13.4 | 4.3 / 16.6 |
| 2 | 0 / 300 | 2.5 / 4.5 | 2.3 / 12.3 | 3.7 / 7.1 | - / 6.4 |
| 4 | 0 / 300 | 2.1 / 4.0 | 1.9 / 9.6 | 3.0 / 6.0 | |
| none | 0 / 300 | 1.7 / 3.7 | 1.5 / 8.1 | 2.4 / 4.8 | - / 4.5 |

**Cause of the gap at tau 0.5 and 1.** Not the loss: the lens peaks lag alike (112 and 154 kpc in the lane's finer run, 121 and 167 here at tau 0.5). It is the gas. On the lane's 40 kpc cells the two gas peaks at 300 kpc melt into one in the middle, 350 kpc from each galaxy, which is farther than measured (209 and 194). That lowers both parts of the score. With finer cells, or with gas as particles, there are two peaks near 200 to 260 kpc and tau 0.5 reads SHUT. So T_B = 0.5 is an effect of coarse gas. The blind 13.4 at tau 1 has the same weakness and becomes 16.6.

## (a) Is WINDOW built in? Is side B too kind?

- **Partly built in.** Overlap lasts about 0.2 to 0.3 Gyr, a halo has 10. Any fixed time between the two will pass both. The run only finds the edges.
- **The largest kindness is the inner motion.** The rule in section 2 of the criteria slows every body toward the common motion of its place. Side F uses it. Side B does not: it slows only halo against halo, "its place is taken by the push". **This clock's push cannot take its place in the scene.** Its flux stays below 1, so cold mass inside r stays below a0 r^2/G. The halos put in stand at 1.7 / 1.4 (main) and 1.1 / 0.9 (small) times that ceiling at 100 kpc, 3.7 / 3.0 and 2.4 / 2.0 times at 300 kpc (canonical / alt). TCL1 says the same of real clusters. So under the stated rule such a halo is held by its own motion and loses it in a few tau.
- **What the plain rule does** (no push in my program; none could hold them): from the start of the run, 0.4 Gyr before they meet, the halos sink together. At 300 kpc no tau of 0.5 to 4 passes (tau 4: 30.4, CANNOT TELL; 0.5 to 2: the gas no longer lags by 100 kpc). Head on 1 to 4 read WINDOW only because an excess of mass is not counted; counted both ways 135 to 264, SHUT. By the page's rule for T_B that is none: **NO WINDOW**. If the inner motion dies only where the two halos overlap, tau 1 passes (3.2 and 10.1) and 0.5 does not: so the damage is done before and outside the collision, by the halo's age, which is worse and not better for a cluster 5 Gyr old.
- **Only a shortfall counts.** Under the page's own rule this matters little: both ways changes tau 1 to 4 by at most 1.3.
- **Reading at the real gas place.** From the lane's own stored scenes: tau 1 22.4 and 28.3, tau 2 9.9 and 18.3 (finer 8.2 and 17.0), tau 4 7.3 and 14.1. T_B = 4. This reading is harsh: even without loss it gives 12.1. Joined with j = 0.2 (T_F = 2) it would leave NO WINDOW.
- **Start with the halos touching:** harmless for the page's rule, which acts only in overlap. **Halos of 0.5 Mpc:** chosen because they fit without loss; larger ones overlap longer and fit worse from the start.
- **Published work on record here:** Harvey et al. 2015, 72 pieces in 30 systems: the invisible mass lags its galaxies by -0.04 +- 0.07 of the gas's lag, so below about 0.10 at two errors; contested by Wittman et al. 2018 (looser by about 4 times). Randall et al. 2008 for the Bullet, about 1 cm^2/g. The loss adds to the lens lag, over the gas lag: 0.05 to 0.10 at tau 1, 0.03 to 0.06 at tau 2. So tau 1 sits at that limit and tau 2 inside it. Those systems are mostly slower than the Bullet and overlap longer; at half the speed tau 2 would sit near the limit as well (by hand, not computed).

## (b) Is side F too kind?

- **The sideways loss carries the whole result.** With loss on the radial motion only, 0 of 12 runs are on the law at tau 1, 2, 4 and 8, on both footings; the halo ends 0.17 dex low at R/2. The page does not say so.
- That loss assumes that sideways directions are random at every place. A common turning is common motion and would never be lost. Spin of real halos is small, so this costs little, but it is an assumption.
- Loss from the first turn, not the first passage: 9 and 6 of 12 at tau 4. More loss makes R worse, since charge piles up there and rings ABOVE the law. With tau 4 only 2 to 4 of 12 meet 10 per cent at every radius out to R; the page's stricter line stops at R/2.
- Round, no lumps: not tested by either program.

## (c) What else would it break?

- **Companions: the page's table must be redone.** It fills each companion with charge out to its tidal radius. For 1e6 Msun at 100 kpc that is 1.7e11 Msun of cold charge, 170,000 times its ordinary matter. With the lane's own supply of 20 to 60 times, time to lose 1/e of the speed, over tau, at 100 kpc (canonical): 1e6: 170 to 300; 1e8: 18 to 32; 3e9: 4.3 to 6.8. **Worked case:** 1e8 at 100 kpc with 60: edge 8.8 kpc, 18 tau, so 37 Gyr at tau 2 and nothing is seen. A companion of 3e9: 9 to 14 Gyr at tau 2. So it is NOT "alike for 1e6 to 3e9": heavy ones are braked and light ones are not, as in ordinary halos. This is milder than the page says, and a poorer test.
- **Cold halos of companions:** they stay; the dense inner part is hardly touched.
- **Cluster halos at rest:** the worst case, see (a). They lose their motion in a few tau and this clock cannot hold them.
- **Halos out of round:** a shape held by motion dies in a few tau; what the push alone allows is not computed.
- **Discs:** SHD1's misfit is 58 / 59 at 2 Gyr and 51 / 52 at 3.5, against 34 for halos that never settle: against this window, FRAGILE. The window's tau is close to that return time but not the same quantity.

## (d) The energy, and one number for all places

- Energy lost over the supernovae's: 0.4 to 0.6 (1e9), 1.2 to 2.0 (1e10), 3.6 to 5.9 (1e11) here; the lane's medians agree in kind. Nothing says where it goes. In the Bullet itself it would be some 3 to 7e63 erg within about 0.25 Gyr at tau 4 to 2 (by hand), also without a trace.
- **One time for all places is not natural.** Streams that lose motion by meeting lose it faster where it is dense and fast. If tau is 4 Gyr for a galaxy of 1e10, then in the Bullet it would be about 3 Gyr if the loss goes with density, and 0.05 Gyr if it goes with density times speed: SHUT. Only a loss blind to speed, or weaker at high speed, leaves a window. That is a useful condition on any equation.

## Numbered corrections

1. **Title and words:** "for a loss time of 0.5 to 4 billion years as frozen; on finer cells only from about 2" should become "about 2 to 4 billion years". The frozen 0.5 is an effect of coarse gas; two programs give 2 on finer cells.
2. **Add to the headline:** WINDOW holds only if the halos of the two clusters are held up by something other than their own motion, and this clock's push cannot do that (1.7 to 3.7 times its ceiling in the main halo from 100 to 300 kpc, canonical). With the rule as written in section 2 used on side B, no tau up to 4 passes at 300 kpc.
3. Fill @INNER@ with that. "In the theory the push would hold the halo up" is wrong for these halos.
4. "Gives a halo that ... survives the Bullet Cluster" and "I know of no other set of rules that does all three": the halo that survives was put in by hand and is not this clock's halo. Take it back or say so.
5. Companions: redo with a real supply; drop "for companions of 1e6 to 3e9 Msun alike" and "ordinary halos brake heavy ones only" as a contrast.
6. Say that without loss of the sideways motion nothing forms (0 of 12).
7. "2 to 4 Gyr" for canonical with all checks: j = 0.2 gives 10 of 12, exactly on the line; 9 in the second program. Say "about 2" for both footings, NARROW.
8. Print the reading at the Bullet's own gas place: T_B = 4.
9. Known answer 3 was asked only of shells in the smooth part. With 5 per cent for the line, a ball with an edge turns up to 2.3 per cent late near it; 1 per cent cures it. The words do not move (0.005 dex).
10. `comes_to_rest` holds for a common motion of zero and a well that does not change; add the first to the comment.
11. Say that one tau blind to density and speed is itself an assumption that decides the word.

## My own shortcomings

600,000 bodies and 32,000 gas particles. T_B = 1 in my blind words was marginal. The plain rule was run without any push; I argue from the ceiling, not from a run, that the push could not save it. The first runs of the "only where both are present" rule failed by a division by zero, were mended and made anew before the words. The known answers and two trial runs at tau 1 and 2 were seen before the voting window of V was fixed (`PLAN.md`). Runs took longer than the 20 minutes asked for.

## What may be claimed

For one round computed galaxy and one computed scene: a single hand-made loss time of about 2 to 4 billion years lets the threshold clock's halo come to rest on the law and does not yet pull the Bullet's mass off its galaxies, provided the clusters' halos are held up by something this clock does not supply.

HEQ5B; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
