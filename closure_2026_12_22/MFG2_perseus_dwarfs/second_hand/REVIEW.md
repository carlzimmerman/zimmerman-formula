# MFG2, second hand: review of the main lane

2026-12-22. Written after `BLIND_RESULT.md` was committed (fdfb04d8c2) and the main lane's files were opened. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

**Confirmed: the 59 galaxies do not decide between the law on stars alone (L) and a movable cold halo (H). All four pictures survive. H and the stiff field (S) are ahead of L and of E in both programs.
Not confirmed: "H PREFERRED" over L on alt, "E STRAINED", "E against H: H PREFERRED", and the sentence that L would give this result in at most 0.5 / 2.5 per cent. They come from taking the published radii at face value.
Not agreed: L against S. The main lane says CANNOT TELL, my reading says S PREFERRED.**

## Number by number (negative: the second world is ahead; canonical / alt)

| pair | main lane | mine at face value (C) | mine with the paper's fit copied (Bc) | word I stand behind |
|---|---|---|---|---|
| L against H | -5.8 / -6.4 | -3.5 / -3.9 | -6.8 / -8.1 | CANNOT TELL, both footings; H ahead everywhere |
| L against S | -3.4 / -4.1 | -7.0 / -6.6 | -13.2 / -13.9 | the two programs differ: no joint word; S ahead everywhere |
| E against H | -11.2 / -10.9 | -1.9 / -1.6 | -8.1 / -8.9 | no joint word; H ahead everywhere |
| E against S | -8.8 / -8.6 | -5.4 / -4.3 | -14.5 / -14.7 | S PREFERRED, FRAGILE |
| H against S | +2.3 / +2.3 | -3.4 / -2.7 | -6.4 / -5.8 | no word (LOW POWER in both) |

| world alone | main lane | mine | word I stand behind |
|---|---|---|---|
| L | HOLDS (p 0.18 / 0.12), FRAGILE | HOLDS | HOLDS |
| E | STRAINED (p 0.024 / 0.020) | HOLDS | HOLDS; it still needs starts no cluster could keep (the tidal row) |
| H, S | HOLD | HOLD | HOLD |

My numbers here use a finer search than in `BLIND_RESULT.md`; see "My own error".

## The main fault: how a radius is imitated

The main lane's imitation gives back what went in: clusters at 3 sizes come out at 3.0 sizes. The published single radii do not behave so. From 3e7 to 1e9 Msun the paper's stacks run from 1.22 to 3.53 kpc, the medians of its single galaxies only from 1.34 to 1.84.
My copy of the paper's three steps, with a background and few clusters, does the same: 3 sizes come out near 0.9, and wide or fully sunk systems often get no radius at all.

I made samples with that noise and that choice of galaxies and gave them to the main lane's own program (`exchange2.py`, 100 a case; `final2.py`, 40 to 50 a case):

- **L true: H is ahead by 6 or more in 0.48 to 0.68 of the samples**, median 5.7 to 7.7. As far out as the real result: 0.47 to 0.65, not 0.005 / 0.025.
- **E true: E looks as bad as the real one in 0.78 to 0.88 of the samples** by the lane's own test. H is ahead of E by 6 or more in 0.64 to 0.75. So E's strain and its loss to H are what the measurement does to a true E.
- **S true or H true: the same leads.** The statistic leans to H and S whatever is true. The real D is not unusual for any of the four worlds.

My reading C has the same fault (L true: S ahead by 9 at the median). Reading Bc does not: L true gives a lead of 6 for S in 0.00 to 0.04 of the samples, and none of the 280 with L true reached the real value; S true reached it in 0.00 to 0.22, H true in 0.00 to 0.12.
**Its own weak spot:** the real radii scatter by 0.51, my copy gives 0.56 to 0.68. With the copy's spread cut to 0.65, which fits, L against S is -10.0 / -9.5 and L against H -6.4 / -8.1.
If the published radii are quiet because of something in the fit I did not copy, this lead means nothing.

## Smaller points

- **"Five galaxies carry it" says less than it seems.** The five are picked because they weigh most. In made-up samples where S or H is true and L is behind by 4 or more, the five heaviest hold 5.7 of 7.0 and 4.7 of 5.2. A real lead of this size would look the same. The list also differs between programs:
  for L against S, 0787, 0526 and 0911 are in both lists at face value; with the fit copied they are 0858, 0504 and 0968, 1 to 1.6 each. The sentence "every preference hangs on five galaxies" should be softened.
- **Sunk clusters as one source or many** explains H against S: with many, the main lane gives -4.1 / -4.0, as I do (-4.1 / -3.4 with my radii in its program). The same choice moves L against H from -5.8 to -0.5. The page says this; I confirm it. It is one more reason for CANNOT TELL on alt.
- **Orbits agree.** For starts of 1.5 to 3 sizes the half-number radii after 10 billion years differ by up to 30 per cent for L (light galaxies) and by less than 10 for H and S. My radii put into the main lane's comparison (many sources) give L-S -5.5, L-H -1.5 against its own -4.6, -0.5 (canonical). E differs more: E-S -6.3 against -11.0, E-H -2.3 against -6.9.
  I did not find out why; E's numbers are the least certain in both.
- **A cut the page does not name:** the paper keeps only radii with errors under 2 kpc. That removes wide systems and adds to the squeeze.
- The table has 78 radii, the page says 77. All 59 used are right, value for value.
- The lane's D12 (one variation applied to all worlds) was put right and changes no main word. I read `mfg2_words.py` and found no other slip; its search is finer than mine was. Its row for stronger halo friction (form B's action) has the same lean and should carry the same warning.

## My own error

My search grid was too coarse for reading C: up to 15 in -2 ln L. The C column of `BLIND_RESULT.md` (-13.3 / -15.8 and so on) is wrong; the right one is above (`refine2.txt`). B and Bc moved by at most 4, away from L and E. No word of mine rested on C, except that it made "in every reading" sound stronger: at face value E against S is below 6.
With the finer search L against H in B and Bc is -5.6 to -6.9 canonical, -7.3 to -8.5 alt. I keep CANNOT TELL: it lies on the line, moves from -0.5 to -12.7 over the variations, and the choice of one source or many can remove it.

## What I would write on the page

1. L against H: CANNOT TELL on both footings. Put next to the alt word: "not confirmed by the second hand; with the paper's noise and squeeze copied, L gives H such a lead in about half of all samples".
2. E: HOLDS or STRAINED depends on how the radius is imitated; take the strain off the headline.
3. Drop the 0.5 / 2.5 per cent sentence, or say that it holds only if the published radii are unbiased.
4. L against S: no joint word. The second hand prefers S by 10 to 14, conditional on its copy of the fit.
5. The test that would settle it: the positions of the single clusters, fitted once more.

Programs of this step: `exchange2.py`, `refine2.py`, `final2.py`, `carriers2.py`; outputs beside them. They read the main lane's program and table and change neither.
