# MFG1, blind second program: result

2026-12-22. Written and committed before any word, output or README of the main program was opened. Graded with the programs committed at fa27cac0e1, unchanged; the ten forecast grids match the hashes committed at 6c4071651c.
Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

**In short: none of the three worlds fails. The stiff field (S) fits best on both footings, but only if clusters start as close in as the stars or closer (its best start size is the lowest allowed), and its lead
drops below the line in some variations. L and H cannot be told apart. L is short of clusters in the middle.**

## Words

76 of the 86 clusters lie beyond 0.15 half-light radii and enter the main comparison; 10 lie inside, in 10 galaxies.

| | canonical | alt |
|---|---|---|
| L, law on stars alone | HOLDS (p 0.23) | HOLDS (p 0.22), FRAGILE |
| H, halo that can move | HOLDS (p 0.25) | HOLDS (p 0.37) |
| S, stiff field | HOLDS (p 0.36) | HOLDS (p 0.34) |
| L against H | CANNOT TELL (L by 2.6; 69 per cent of redraws), FRAGILE | CANNOT TELL (L by 2.4; 66), FRAGILE |
| L against S | S LEANS (S by 10.3; 94), FRAGILE | S LEANS (S by 10.8; 94), FRAGILE |
| H against S | S PREFERRED (S by 12.9; 97), FRAGILE | S PREFERRED (S by 13.2; 96), FRAGILE |
| Middle, L | STRAINED (23 needed, 10 seen, p 0.009), FRAGILE | STRAINED (23 needed, 10 seen, p 0.012), FRAGILE |
| Middle, H (galaxies) | FINE (9 needed, 10 seen), FRAGILE | FINE (11 needed, 10 seen), FRAGILE |
| Middle, S (galaxies) | FINE (7 needed, 10 seen) | FINE (7 needed, 10 seen) |

L against S sits on the line between LEANS and PREFERRED: 95 per cent of redraws are asked for, 94 are found.

## Best start size and stray share

| | start, canonical | strays | start, alt | strays |
|---|---|---|---|---|
| L | 3, inside the range | 0.05, inside | 3, inside | 0.10, inside |
| H | 3, inside (2 is as good) | 0, LOWER EDGE | 2, inside (3 is as good) | 0.15, inside |
| S | 1, LOWER EDGE | 0.30, inside | 1, LOWER EDGE | 0.30, inside |

The stray share is hardly fixed by the data in L and H (less than 0.4 in -2 ln L between 0 and 0.2). The best start of S sits at the edge, so a start below 1, which the criteria do not allow, might fit
better still; not tested. S also takes three in ten faint clusters as strays; without strays its best start is 1.5 and it leads L by 7.5 and H by 10.0 (canonical).

## Variations that change a word

- **L against S:** PREFERRED for S with friction x 1.5, Sersic 1.1, radii / 1.25; CANNOT TELL with lonely galaxies only (S by 2.4; 34 clusters beyond 0.15 are left) and Georgiev's only (5.4; 64 left); on canonical also with Sersic 0.6 (5.9).
- **H against S:** falls to LEANS with friction x 0.67, no strays, radii x 1.25, without UGCA 86; to CANNOT TELL with lonely galaxies only (3.8) and Georgiev's only (4.7).
- **L against H:** L PREFERRED with Sersic 0.6 (by 8.4 and 8.3).
- **Middle, L:** NEEDS MORE with radii / 1.25 and with Georgiev's only; FINE with Sersic 0.6, on canonical also with lonely galaxies only, on alt with friction x 0.67. **Middle, H:** STRAINED with radii / 1.25.
- **L on alt:** STRAINED with radii / 1.25 (p 0.048).
- **My own brackets, no word:** full stalling makes L PREFERRED over H (by 8.9 and 8.6), L against S CANNOT TELL (S by 4.7 and 5.1) and the middle of L FINE. Without stalling S is PREFERRED over L. So the words on L hang on how
  clusters behave in the innermost part, where my rule is a judgement.
- Starts shrinking as mass^-0.2 (information): same order of the worlds; the middle of L gets worse (p 0.003 on both; on alt just under the line, NEEDS MORE).

## Checks

- **Clusters that end at the very middle stay in the forecast** and are blurred by the centring error: 0.6749 of them are seen inside 0.15, exact 0.6753 (checked and committed before the distances were opened, 12fa308d11). Nothing
  was mended, so there is one version. Had they been lost, S would lead L by 9.0 and H by 9.0, and L and H would be level (canonical).
- **Planted error on the real distances, masses shuffled between the clusters (20 times):** L gets worse in 95 per cent of shuffles (by 5.7 on average), H in 65 per cent (2.2), S in 65 per cent (0.9). It is caught for L only. S leads at
  least as much with wrong masses, so its lead does not come from how the distances depend on cluster mass. Heavy clusters do sit closer in: median 0.77, 0.66 and 0.40 from light to heavy.
- The lead of S over L is spread over many galaxies (none gives more than 2.5) and sits in clusters above 1.5e5 Msun. Over H one small galaxy, KK 221, gives 5.2 of 13.2 on alt; there my friction is not safe (PLAN.md).
- No cluster lies where the assumed centred camera field covers less than a tenth of the circle.

## What it means

- Made-up samples said beforehand that L and H are told apart in about a tenth of the cases, and H and S in about half: CANNOT TELL between L and H was the likely outcome.
- The lead of S is a statement about two things together, slow sinking and a compact start. If old clusters are born more spread out than the stars, S loses the lead: at start 3 its fit is 13.9 and 14.6 worse, below that of L and H.
- Not a failure of L, not a confirmation of S.

## Files

`bsp_words_canonical.out`, `bsp_words_alt.out` (all rows), `bsp_after.py` with `bsp_after_*.out` (written after the distances were opened, carries no word), `bsp_middle_check.py` and `.out`.
