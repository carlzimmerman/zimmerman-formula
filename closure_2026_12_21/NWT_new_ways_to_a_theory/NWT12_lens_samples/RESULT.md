**NWT12: SEVERAL NEEDED (canonical) / SEVERAL NEEDED (alt), fragile. Reviewed: `../NWT12R_blind_review/REVIEW.md` (c065eb29a3),
CONFIRMED WITH CORRECTIONS, folded in below. It brings trouble for form B: its good fit to the spectroscopic sample (LIP1's 1.00)
rested on a mass shift that belongs to KiDS masses, not DESI's.**

## Read this first (corrected after the review)

| data / form B, 0.5-1.1 Mpc, Li et al.'s 1-Mpc sample | canonical | alt |
|---|---|---|
| LIP1 as published | 1.004 +- 0.089 | 0.994 +- 0.088 |
| **corrected (review): DESI masses on GAMA's scale, early types +0.15 dex** | **1.20 +- 0.11** | **1.19 +- 0.11** |
| range from the mass scale alone, early +0.15 kept | 1.12 to 1.32 | 1.11 to 1.31 |
| without the early-type +0.15 | 1.45 +- 0.13 | 1.44 +- 0.13 |
| this lane, constant 0.067 dex (superseded) | 1.12 +- 0.10 | 1.11 +- 0.10 |
| this lane, offset taken by mass bin (`nwt12_posthoc.out`; was left out here) | 1.21 +- 0.11 | 1.20 +- 0.11 |

- **Our 0.067 dex was measured on the wrong galaxies:** KiDS's own isolated lenses. On LIP1's lenses DESI minus KiDS is 0.157 dex.
  Matched straight to GAMA, the total shift should be -0.010 +- 0.003 instead of LIP1's +0.095 (0.067 implied +0.028).
- **The ratio rests on the early-type +0.15 dex, which is assumed, not measured.** It is not counted twice (DESI masses are Chabrier).
- **LIP1's word stays SPLIT on both footings** at the corrected scale, but its absolute chi-square now fails: about 50 / 39 on 15 (p about
  2e-5 / 1e-3), from 27.0 / 19.7. SPLIT is not safe over the whole range: in the review's `blind_ratio.out` the 1.32 / 1.31 end reads
  FAILS on both, and dropping the early +0.15 reads FAILS on canonical.
- **The repaired mass is an error fixed, not an optional cause.** With it always on, CUT + LEAK is not the smallest set, and other pairs
  carry without CUT. What survives: **no single cause carries**, with or without the repair.
- **SEVERAL NEEDED follows from the frozen rule but is weak evidence.** Random gaps of this size and shape earn it 58 to 86 per cent of the time
  (canonical, 200 draws per case): thirteen switches are flexible.

# NWT12 RESULT: why two isolated-lens samples disagree

Criteria: `CANDIDATES.md` (2a90d07312, alone, before any new number). Scripts before the graded run: 24ce36a3a6. Changes:
`DEPARTURES.md`. Information only: adopts nothing, moves no gate word; G11a stays FAILS. kappa = 1/2, 5.41 and L* FITTED. Footings
never pooled. Cold dark energy is a gravitating field component.

## In plain words

Two teams measured how light bends around lonely galaxies. Form B predicts too little bending beyond 0.5 Mpc for one sample
(KiDS) and about the right amount for the other (Li et al.). We gave both the same treatment and changed one difference at a time.
No single difference explains the gap; more than one is needed, and the data do not say which. Along the way an error turned up:
the lens masses used for Li et al.'s galaxies had been shifted by an amount meant for KiDS masses. With that repaired, form B
predicts too little bending for Li et al.'s galaxies too, by about 20 per cent against about 50 per cent for KiDS. So the samples
move closer partly because the good fit gets worse.

## The disagreement on one footing

D = log10(data / model, KiDS) - log10(data / model, Li et al.), same model code, radii and estimator, no neighbour term.

| | 0.5-1.1 Mpc | 1.3-2.7 Mpc | T on 5 groups |
|---|---|---|---|
| form B canonical | +0.185 (4.2 sigma) | +0.312 (5.2 sigma) | 52.6 |
| form B alt | +0.185 (4.2 sigma) | +0.313 (5.2 sigma) | 52.7 |
| LCDM line L3 | +0.566 (12.8 sigma) | +0.586 (9.6 sigma) | 326.1 |

## Each cause alone

Graded run, not redone: the MASS row uses 0.067, too small for these lenses (see top).
T is the disagreement (15.1 is the p 0.01 line). chi2 K is KiDS (line 73.68 on 48), chi2 S is Li et al. on 15. Canonical / alt.

| cause (size) | T form B | T LCDM | chi2 K form B | chi2 K LCDM | chi2 S form B |
|---|---|---|---|---|---|
| none | 52.6 / 52.7 | 326 | 197.3 / 193.6 | 358.5 | 27.0 / 19.7 |
| LEAK, photo-z isolation (+0.725 +- 0.200 Msun/pc^2 at 0.5-1.1 Mpc) | **13.9 / 13.9** | 105 | 76.3 / 79.1 | 221.7 | same |
| CUT, 2-Mpc instead of 1-Mpc veto | **25.2 / 24.4** | 293 | same | same | 31.7 / 28.7 |
| MASS, one mass scale (0.067 dex) | 38.4 / 38.2 | 196 | same | same | 37.6 / 27.9 |
| ZRANGE, lens redshift (0.047 / 0.046 dex) | 43.2 / 43.5 | 300 | 177.4 / 174.4 | 339.4 | same |
| COV, wider KiDS errors (not the gate's) | 45.7 / 45.8 | 261 | 115.5 / 116.3 | 223.4 | same |
| MIX, mass range | 47.6 / 47.8 | 324 | same | same | same |
| SHEAR (0.018 dex) | 47.6 / 47.6 | 302 | 180.9 / 180.7 | 366.6 | same |
| ZERR (0.010 dex) | 48.7 / 48.8 | 317 | 190.7 / 187.0 | 352.7 | same |
| WEIGHT (D_l^-0.16) | 48.8 / 48.8 | 301 | same | same | 29.0 / 20.9 |
| NB, neighbour term | 49.7 / 49.8 | - | 199.1 / 195.8 | - | same |
| HOT, 0.5 M* of hot gas | 49.9 / 50.1 | - | 129.2 / 146.7 | - | 48.4 / 52.4 |
| SAT, 14 % satellites | 53.4 / 53.4 | 276 | 209.8 / 206.4 | 410.8 | same |
| RADII, bin averages | 53.8 / 54.0 | 329 | 204.8 / 200.2 | 355.8 | 27.6 / 20.0 |

- **LEAK is the largest lever.** Alone it leaves 1.3-2.7 Mpc off by 2.8 sigma, so it does not carry. Of the fall in KiDS's chi2
  from 197 to 76, part is only the added error: the shift alone gives 97.0 / 100.1.
- **It is contested.** For: KSY1's ladder (-0.179 +- 0.026 dex around host-free lenses). Against: LSI1's twin on KiDS shear excludes
  this size at 2.5 sigma, and KSI1's matched lenses, also isolated by photo-z, show no gap (3 sigma). Its size comes from
  Li et al.'s published redshift-injection test, outside form B and the KiDS profile, so it is not tuned to the gap; but it is not
  independent of sample S (same team, shear and sky), and that correlation is not modelled.
- LEAK and MASS help LCDM as well, by a similar or larger step. CUT helps form B at 0.5-1.1 Mpc but not LCDM.

## The sets

6,130 allowed sets of two or more were tried per footing. With the mass error left in, the smallest that carries is CUT + LEAK
(0.5-1.1 Mpc -0.003 / -0.002; 1.3-2.7 Mpc +0.046, 0.7 sigma; p 0.066 / 0.088). That p is the best of 77 allowed pairs, not a
significance. **Do not quote CUT + LEAK as the cause.** With the mass repaired first, LEAK + COV and MIX + LEAK carry in its place (p 0.01 to 0.05, at
0.067 or 0.105 dex); on alt at 0.105 CUT + COV also does (p 0.012). 1,351 / 1,460 of 6,143 combinations carry, but they share switches, so
that count is no support either.

No set carries for LCDM's L3 (1,524 tried): REAL CONFLICT there. L3 has no isolation veto on
sample S, so this is not a fair exclusion. With the stored veto mocks the 0.5-1.1 Mpc gap is +0.342 and +0.273, and with LEAK
+0.186 and +0.117 (post hoc).

After CUT + LEAK neither sample is fitted: KiDS has 76.3 / 79.1 and still fails at 1.3-2.7 Mpc (+0.171); Li et al.'s 2-Mpc sample reads
1.16 +- 0.11 / 1.15 +- 0.10 at 0.5-1.1 Mpc and 1.33 +- 0.14 at 1.3-2.7 Mpc, still on LIP1's faulty masses. Some larger carrying sets (43 / 45) take KiDS
under 73.68; the smallest use LEAK, the wider covariance and both closing-direction brackets, which the gate does not allow. None is a pass.

## Red team (post hoc, `nwt12_posthoc.py`; sets no word)

1. **LIP1's mass shift belongs to KiDS, not to DESI.** The +0.095 dex was measured for KiDS masses against GAMA. This lane replaced it using
   0.067 dex from KiDS's isolated lenses; the right size on LIP1's lenses is at the top. The offset has the same sign in all eight mass bins
   of the full match, but not the same size: it runs from -0.04 to -0.24 and is about twice as large on LIP1's veto lenses as on
   KiDS's own, so isolation does matter to it. By mass bin: 1.21 / 1.20, chi2 47.9 / 37.5. Constant 0.067: 1.12 / 1.11, chi2 37.6 / 27.9.
   On the 2-Mpc sample the review's direct GAMA shift gives 1.37 +- 0.13 / 1.36 +- 0.12.
2. **Without LEAK, and with the gate's covariance, the samples can still be reconciled**, at a price: at least four switches (CUT +
   MASS + MIX with ZRANGE or ZERR), p 0.011 to 0.021. All measured corrections except LEAK together also carry (p 0.012 / 0.016). They do
   it by moving Li et al. up: 1.32 +- 0.12 / 1.31 +- 0.12 at 0.5-1.1 Mpc, chi2 50.8 / 46.1 on 15. Then **both samples read above form B**.
   This holds at 0.067. At 0.105 canonical needs six switches (p 0.010, on the line) and alt five (p 0.011), and the measured corrections
   alone do not carry on either footing (none of 16): there the honest reading is close to REAL CONFLICT. The frozen word is not changed.
3. **Fragile.** CUT + LEAK needs LEAK's error bar: with the shift alone p is 0.003 / 0.007. Adding LEAK to all the other measured
   corrections overshoots (p 0.001 / 0.002). At 0.15-0.25 Mpc the samples stay 2.7 to 3.3 sigma apart in these sets.
4. **Smaller points checked by the review.** DESI's QUIESCENT flag is stricter than the u - r > 2 rule behind the +0.15 (52 against 62 % of
   the same lenses); the looser rule lowers the ratio by 0.02. Gas is recomputed after the shift here and scaled with it in LIP1, 0.02
   in the ratio; nothing of size is counted twice. The DESI masses are nominally stated for h = 1 and were never converted (+0.310 dex). The GAMA
   match shows the unconverted numbers already sit on GAMA's h = 0.7 scale, so they must not be converted; if they were, 0.83 / 0.82.

## Who inherits this (none edited)

LIP4 (its word would become NOT SEPARATED on both footings), LIP3 (FRAGILE), LIP2, LSI1, README's G11a paragraph, WIN1, DR4_OVERLOOKED_REVIEW, PRX1 A3, CARLS_DECISION G11A, NWT9, NWT9R, AMENDMENT_NWT8_17_A1, RHOC2, and notes in deepseek_push and astra_63_push: lines and sizes in `../NWT12R_blind_review/REVIEW.md`.

## What would refute it

- **CUT:** spectroscopic lenses cleared to 3 Mpc at a tenth of the lens mass. Data / form B at 0.5-1.1 Mpc should exceed the 1-Mpc sample's by
  about 16 per cent on the same masses; no rise, with a 0.05 error, refutes it. (Reworded after the review, D13.)
- **LEAK:** blur the spectroscopic redshifts to KiDS quality, apply the KiDS rule itself, same shear. The 0.5-1.1 Mpc signal must rise by
  about 0.7 Msun/pc^2; no rise refutes it.
- **MASS:** Li et al.'s own lens masses, which are not published. The GAMA match rests on two small fields.

## Controls

ISO1's chi2, GPC1's wider covariance, LIP1's amplitudes (1e-13), LIP2's line L3 (3e-4), the lens count (265,669) and a planted 0.1 dex
all reproduced. WEIGHT's exponent, set on the 1-Mpc sample, predicts the 2-Mpc sample's published redshift (0.2156 against 0.2144).
MUTATE: planted agreement reads NO CONFLICT and a planted larger conflict reads REAL CONFLICT, on both footings, exit 1 each.
Lean: `NWT12.lean` 31 theorems, exit 0; the twin fails on all 31. It certifies the word rule on printed numbers, not the data.

## Not done

Sample S by lens mass (not published); the KiDS-Legacy stack; B21's rule itself run on Li et al.'s lenses; a veto mock for the KiDS
sample; the correlation between LEAK's profile and sample S. The graded run was not redone
with the corrected mass shift; the corrected numbers are the review's.

Expected beforehand: SEVERAL NEEDED 0.55, with LEAK the largest lever at 0.5-1.1 Mpc. Both held. Not expected: how much of
the agreement comes from sample S moving away from form B.
