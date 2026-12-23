# Review of the count without lone pairs

**Verdict: SOUND WITH CHANGES.** The arithmetic is right: with the same files every number comes back. Candidate 1 is shut. For candidate 2 the sentence as proposed says too much in three places: the "best place" differs by footing, "not open at any setting" hangs on how clusters are counted, and both numbers in it are out of date on alt.

After the fact, no vote. Own programs: `recount.py` (all but the raw rotation curves), `rotation_own.py`, `compare.py`; outputs beside them. The first full run of `recount.py` came before I opened the window, own-clock and start programs; the parts "borrowed", "gap", "choices", "where the gas lies" and candidate 1 were added after. For the rotation curves I had to read `addendum2_rotation.py` first; my code follows its choices, with my own integration of the halos. Pairs of numbers are canonical / alt, never pooled. "Plain errors" pays for one number per test. Simulation runs were still landing; the state read is in the first lines of `recount.out`.

## 1. The count

| least value over all settings, X (plain errors) | canonical | alt |
|---|---|---|
| light, clusters, rotation curves, no Bullet | 4.03 (3.3), theta 0.4, 5 per Mpc | 3.91 (3.2), the same place |
| with the Bullet, clusters as KWH1 counts them | **5.46 (4.55)**, theta 0.4, 8 per Mpc | **5.11 (4.18)**, theta 0.5, 8 per Mpc |
| the same, common cluster error 0.3 | 4.58 (3.6) | 4.35 (3.3) |
| the same, clusters by the core only | 4.02 (**2.99**) | 3.98 (**2.94**) |
| with the start speed, clusters as KWH1 | 6.51 (5.7) | 6.04 (**5.2**) |
| with the start speed, common error 0.3 | 5.79 (4.9) | 5.40 (4.5) |
| with the start speed, core only | 5.36 (4.4) | 5.11 (4.2) |

The canonical best place, theta 0.4 at 8 per Mpc, was never run in the Bullet. It borrows theta 0.5's reading. With own runs only, canonical is 5.55 (4.65) at theta 0.5.

**Candidate 1**, all three tests, least X: 8.5 / 10.2 (plain 8.0 / 9.8) at a halo of 0.5 Mpc. With starts up to 300 kpc off it is worse. Clusters and heavy galaxies alone: 5.5 / 5.9 (plain 5.1 / 5.5). At the halo size they prefer (about 0.7 to 0.9 Mpc) the Bullet stands at 12 errors or more. Shut in every way tried here.

## 2. Differences above 0.05

- **Against `addendum2_window.out` as it stands now (06:42): none.** 1,216 numbers compared (`compare_printed.out`).
- **Against the file as it stood at 06:26, from which the proposed sentence was taken:** several, all from runs that landed later.
  - Alt, 8 per Mpc: the Bullet falls from 2.3 to 0.64 (600 kpc off, from above, misfit 3.2), the best place from 5.55 (4.6) to 5.11 (4.2).
  - The same with the start speed: 4.5 falls to 3.3, the sum from 6.77 (6.0) to 6.04 (5.2).
  - 10 per Mpc with the start speed: 4.1 / 4.3 falls to 3.6 / 3.6; sums fall by 0.2 to 0.5.
  - Canonical, theta 0.25 at 6.3 per Mpc: 14.0 falls to 12.5. No word changes.
  - **So "about 4.6" and "5.7 to 6.0" no longer hold on alt.**
- **Candidate 1:** the table of 06:26 agrees at halos of 0.35 and 0.5 Mpc to 0.1 in the joint number for the Bullet's part and the clusters. Heavy galaxies differ by up to 0.3 (18.2 against 18.5 at 0.35 Mpc, 3.75 against 3.6 at 0.7, 2.07 against 1.9 at 1 Mpc), clusters by up to 0.2 (5.5 against 5.7 at 1 Mpc), because I set the stiffness of a halo size by a simple scaling. No word hangs on it.
- **Rotation curves from the raw data, own integration:** the voting number (the kinder of two ways) agrees at 5, 8 and 10 per Mpc to 0.05 for theta 0.5, and at 5 and 8 for theta 0.4. One difference: theta 0.5, 7 per Mpc, alt, 0.41 here against 0.53. In the other way (the halo light asks for), which does not vote: 0.19 against 0.06 (alt, 5 per Mpc, theta 0.5), 2.70 against 2.77 and 2.87 against 2.94 (theta 0.4, 8 per Mpc). No sum moves by more than 0.02.
- **Bound for the fall:** units and formula are right; readings common to both give the same speeds to 20 km/s, except theta 0.8 at 8 per Mpc in the blind program (2,551 here, 2,618 there; the blind program's own halo is lighter). It moves the total by 0.3 in chi-square, 0.02 errors.

## 3. The attack

1. **Something falls below 3.** Clusters by the core only give 2.99 / 2.94 plain errors at 8 per Mpc. If light is measured against ordinary halos alone, not against the best clock of KWH1's list, it is 2.8 / 2.6 (theta 0.5). With the start speed nothing falls below 3 at the spread of 1,000 km/s. So "not open at any setting" is true for clusters as KWH1 counts them, and only for those (or with the start).
2. **It also rises above 5.** With light's main row in place of the weakest of seven, the best place reads 5.1 / 4.9. Read as X, the scale of KWH1's and OFC2's frozen lines, it is 5.5 / 5.1: shut. Theta and stiffness were chosen after looking, so the fair number of free numbers is 2 and not 4: 5.1 / 4.7. "Just short of shut" is a choice of scale. The page must say which, and why it is not the frozen one.
3. **Adding in squares** is fair as a summary: the four data sets are different objects and instruments. Three cautions. The parts are not all Gaussian (a one-sided mass misfit; a root of a chi-square difference). The clusters' common error of 0.2 is assumed, not measured, and it carries half the sum. And all tests share the law, a0 and one stiffness: a wrong law would hit all at once. I see no shared data.
4. **The light score** is the kindest of seven rows, against the best of 21 clocks and ordinary halos. The first is lenient, the second harsh by about 0.3 to 0.5. They partly cancel. The main row is 4.45 / 4.46 at 8 per Mpc, against 3.83 / 3.52 used. Usable as one number if both are said. In one mass bin the best fit sits at the upper wall of the allowed star mass (3.0).
5. **"By the core only" throws away a real measurement.** At 8 per Mpc the clock ends near 0.33 Mpc, and most of a cluster's measured mass lies outside. If it is loose cold dark energy, it falls in, and nothing at the edge stops it: the core would not stay as counted. It must then also be there in the Bullet and round lone galaxies. A row beside the count, not the count. Used consistently (loose mass outside, start speed with three times the mass), it reads 4.3 / 3.8: strained.
6. **The kindest of all passes is too kind as a headline.** The low misfits at 8 per Mpc (3.0 / 3.2) start 600 kpc off and pass at 527 kpc; the published orbits start 150 to 256 kpc off. In those runs the gas lies 96 and 118 kpc off the line, on opposite sides; it is seen 65 and 47 kpc off, on the same side. With starts up to 300 kpc the Bullet gives 2.1 / 2.3 and the sum 5.8 / 5.6 (plain 4.9 / 4.6). At 10 per Mpc canonical the misfit 0.2 belongs to a run at 4,976 km/s, where the list ends at 4,977. **Not kind enough** in another way: only two views and a few speeds were run, and at 6.3 per Mpc no start wider than 300 kpc has been read yet, though form B's own clock of nearly that size (0.5 Mpc) gets through at 600.
7. **7 per Mpc, and 6.3 at wide passes, are not in yet.** Light, clusters and rotation curves give 5.05 / 5.01 there. If the Bullet lets it through, the best place moves there: 4.1 / 4.1 plain errors, by the core only 3.1 / 3.3. At 6.3 with wide starts it would be as low as 3.7 / 3.8 if the Bullet let it through. **Do not print "best place" before those runs are read.**
8. **The start speed** is sensible but soft. Three times the mass outside the clock's edge lifts the fall from about 2,600 to 3,300 km/s and lowers the best place to 5.5 / 4.9. A spread of 2,000 km/s gives 4.8 / 4.4, of 500 km/s 7.4 / 6.3. A start 20 Mpc out does not count: that fall takes about 18 billion years, from 10 Mpc about 8, and the universe was then about 10 old. The bound is generous, the spread is a guess. Never as the first number.
9. **What decides?** At the best place light and clusters carry 97 per cent or more of the squares, about half each; the Bullet adds 1 or 2. Neither alone reaches 4. It is a sum of strained tests, no clean exclusion. The Bullet does its work elsewhere: it removes 3.5 to 6.3 per Mpc (5.5 errors or more, most above 12).

**What a careful outsider would say:** candidate 1 shut; candidate 2 strained, close to shut, after the fact; not shut, and not open unless the outskirts of clusters are set aside.

## 4. The wording I would allow

> Counted after the fact and without one lone pair of galaxies, form B's own clock is shut. The clock that is soft where it is held is strained, not shut: what light and clusters like (up to 6.3 per Mpc; there wide passes are still to be read) is shut by the Bullet, and what gets past the Bullet (8 per Mpc and stiffer) is strained by light and clusters. Its best place so far, 8 per Mpc, stands at about 4.6 / 4.2 plain errors (canonical / alt; 5 is shut), by root of summed squares 5.5 / 5.1. This takes the kindest pass there is, wider than the published ones. If only the cores of clusters are counted and their outskirts are set aside, it falls to 3.0 / 2.9, on the line of open. If the halves of the Bullet may not start much faster than a fall brings them, it rises to about 5.7 / 5.2; that leans on an assumed spread of 1,000 km/s.

Leave out "not open at any setting", "just short of shut" and one number for both footings. Add the results at 7 per Mpc and at 6.3 with wide starts.

review; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled
