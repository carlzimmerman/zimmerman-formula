**NWT12: SEVERAL NEEDED (canonical) / SEVERAL NEEDED (alt), fragile, UNREVIEWED. It brings trouble for form B: its good fit to the
spectroscopic sample (LIP1) weakens once the lens masses are put on the KiDS scale and the isolation is made stricter.**

# NWT12 RESULT: why two isolated-lens samples disagree

Criteria: `CANDIDATES.md` (2a90d07312, alone, before any new number). Scripts before the graded run: 24ce36a3a6. Changes:
`DEPARTURES.md`. Information only: adopts nothing, moves no gate word; G11a stays FAILS. kappa = 1/2, 5.41 and L* FITTED. Footings
never pooled. Cold dark energy is a gravitating field component.

## In plain words

Two teams measured how light bends around lonely galaxies. Form B predicts too little bending beyond 0.5 Mpc for one sample
(KiDS) and about the right amount for the other (Li et al.). We gave both the same treatment and changed one difference at a time.
No single difference explains the gap. The smallest set that does has two: KiDS decides which galaxies are lonely from blurry
distances, which lets in crowded ones; and KiDS clears a wider area than Li et al. do. The second point cuts against form B:
when Li et al. clear a wider area, their galaxies also bend more light than form B says. The samples agree partly because the
good one gets worse, not only because the bad one gets better.

## The disagreement on one footing

D = log10(data / model, KiDS) - log10(data / model, Li et al.), same model code, radii and estimator, no neighbour term.

| | 0.5-1.1 Mpc | 1.3-2.7 Mpc | T on 5 groups |
|---|---|---|---|
| form B canonical | +0.185 (4.2 sigma) | +0.312 (5.2 sigma) | 52.6 |
| form B alt | +0.185 (4.2 sigma) | +0.313 (5.2 sigma) | 52.7 |
| LCDM line L3 | +0.566 (12.8 sigma) | +0.586 (9.6 sigma) | 326.1 |

## Each cause alone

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
  this size at 2.5 sigma, and KSI1's matched lenses, also isolated by photo-z, show no gap (3 sigma). It overlaps in sky and
  shear with sample S; that correlation is not modelled.
- LEAK and MASS help LCDM as well, by a similar or larger step. CUT helps form B at 0.5-1.1 Mpc but not LCDM.

## The sets

6,130 allowed sets were tried per footing. The smallest that carries is unique: **CUT + LEAK** (0.5-1.1 Mpc -0.003 / -0.002; 1.3-2.7 Mpc
+0.046, 0.7 sigma; p 0.066 / 0.088). No set carries for LCDM's L3 (1,524 tried): REAL CONFLICT there. L3 has no isolation veto on
sample S, so this is not a fair exclusion. With the stored veto mocks the 0.5-1.1 Mpc gap is +0.342 and +0.273, and with LEAK
+0.186 and +0.117 (post hoc).

After CUT + LEAK neither sample is fitted: KiDS has 76.3 / 79.1 and still fails at 1.3-2.7 Mpc (+0.171); Li et al.'s 2-Mpc sample reads
1.16 +- 0.11 / 1.15 +- 0.10 at 0.5-1.1 Mpc and 1.33 +- 0.14 at 1.3-2.7 Mpc. Some larger carrying sets (43 / 45) take KiDS
under 73.68; the smallest use LEAK, the wider covariance and both closing-direction brackets, which the gate does not allow. None is a pass.

## Red team (post hoc, `nwt12_posthoc.py`; sets no word)

1. **LIP1's mass shift belongs to KiDS, not to DESI.** The +0.095 dex was measured for KiDS masses against GAMA. DESI masses already sit higher
   than KiDS's, so LIP1's lenses are about 0.067 dex too heavy. The offset has the same sign in all eight mass bins of the full
   catalogue match (-0.04 to -0.24), so isolation or the mass cut does not make it. Corrected, Li et al.'s data / form B at 0.5-1.1 Mpc is
   **1.12 +- 0.10 / 1.11 +- 0.10**, not 1.004 / 0.994, and chi2 rises from 27.0 / 19.7 to 37.6 / 27.9 (p 0.001 / 0.02).
2. **Without LEAK, and with the gate's covariance, the samples can still be reconciled**, at a price: at least four switches (CUT +
   MASS + MIX with ZRANGE or ZERR), p 0.011 to 0.021. All measured corrections except LEAK together also carry (p 0.012 / 0.016). They do
   it by moving Li et al. up: 1.32 +- 0.12 / 1.31 +- 0.12 at 0.5-1.1 Mpc, chi2 50.8 / 46.1 on 15. Then **both samples read above form B**.
3. **Fragile.** CUT + LEAK needs LEAK's error bar: with the shift alone p is 0.003 / 0.007. Adding LEAK to all the other measured
   corrections overshoots (p 0.001 / 0.002). At 0.15-0.25 Mpc the samples stay 2.7 to 3.3 sigma apart in these sets.

## What would refute it

- **CUT:** spectroscopic lenses cleared to 3 Mpc at a tenth of the lens mass. Data / form B at 0.5-1.1 Mpc should be 1.15 or more; a value
  near 1.0 with a 0.05 error refutes it.
- **LEAK:** blur the spectroscopic redshifts to KiDS quality, apply the KiDS rule itself, same shear. The 0.5-1.1 Mpc signal must rise by
  about 0.7 Msun/pc^2; no rise refutes it.
- **MASS:** Li et al.'s own lens masses, which are not published.

## Controls

ISO1's chi2, GPC1's wider covariance, LIP1's amplitudes (1e-13), LIP2's line L3 (3e-4), the lens count (265,669) and a planted 0.1 dex
all reproduced. WEIGHT's exponent, set on the 1-Mpc sample, predicts the 2-Mpc sample's published redshift (0.2156 against 0.2144).
MUTATE: planted agreement reads NO CONFLICT and a planted larger conflict reads REAL CONFLICT, on both footings, exit 1 each.
Lean: `NWT12.lean` 31 theorems, exit 0; the twin fails on all 31. It certifies the word rule on printed numbers, not the data.

## Not done

Sample S by lens mass (not published); the KiDS-Legacy stack; B21's rule itself run on Li et al.'s lenses; a veto mock for the KiDS
sample; the correlation between LEAK's profile and sample S; an independent blind review.

Expected beforehand: SEVERAL NEEDED 0.55, with LEAK the largest lever at 0.5-1.1 Mpc. Both held. Not expected: how much of
the agreement comes from sample S moving away from form B.
