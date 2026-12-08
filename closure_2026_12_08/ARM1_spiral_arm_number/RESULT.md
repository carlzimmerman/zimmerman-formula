# ARM1 RESULT: spiral arm number under the law vs a dark halo

- Criteria `ARM1_CRITERIA.md`, committed alone first (243e2b0e0c). Script `arm1.py`, log `run_arm1.txt`, numbers
  `arm1.json`. On-disk data only: SPARC mass models and S4G arm classes (Buta+2015). kappa = 1/2 FITTED. Footings never
  pooled. **Adopts nothing.**
- Process note: the first parse of SPARC's table read no rows (the names are right-justified); fixed to a whitespace
  split before the run (175 galaxies read). Nothing was graded before the fix; the MUTATE run (K1, K2 only) ran before it.

## Word: **UNPOWERED** (both footings)

Swing amplification at 2.2 R_disk on the 34 galaxies passing the cuts (Q <= 2, inclination 30-80 deg, an S4G arm class).
Before any class was read, the two theories put only **17.6 %** (canonical) and **23.5 %** (alt) of galaxies in a
different arm-number bin (line 30 %). The law lowers the predicted arm number (median 6.16 -> 4.84 canonical, 4.70
alt; median y 0.57 / 0.47) but not by enough to move most galaxies across a bin. The coarse classes (grand design
vs multi-armed) cannot split the two predictions.

**Plainly:** the law predicts fewer, stronger arms than a dark halo does, about 20 to 25 % fewer at 2.2 disc scale
lengths in these spirals. The S4G classes are too coarse to tell the difference. Counted arms would be needed.

## Information (classes read after the word; never a word)

| footing | X | law hits | halo hits | D | median log(m/m_mid) law / halo |
|---|---|---|---|---|---|
| canonical | 1.0 | 7/23 | 7/23 | +0.000 | +0.259 / +0.363 |
| canonical | 1.5 | 13/23 | 10/23 | +0.130 | +0.083 / +0.186 |
| canonical | 2.0 | 11/23 | 14/23 | -0.130 | -0.042 / +0.062 |
| alt | 1.5 | 14/23 | 10/23 | +0.174 | +0.075 / +0.186 |

(radial-wave bracket; the across-g bracket and all rows are in `run_arm1.txt`.)
- The halo prediction overshoots the observed classes (median log ratio +0.06 to +0.36), as Hart+2018 found with
  counted arms; the law's sits closer to zero at X 1 and 1.5. The choice of X moves the hits as much as the theory does.
- Ordering: grand-design galaxies get fewer predicted arms than multi-armed ones under both (G 3.97 / 2.99, M 5.36 /
  4.80, halo / law).
- Flocculent galaxies (11, information): halo median 13.0 arms, law 6.0.

## Controls
K1 analytic exponential disc: 0.0 relative error (line 1e-3) PASS. K2 nu(1+L) vs finite difference 6.95e-11 (1e-6),
deep limit 5.0e-5 (0.01) PASS. K3 23 G+M galaxies (line 15) PASS. MUTATE ((1 - L)): K2 0.98 / 2.0 FAIL as required,
exit 1. Lean: `ARM1.lean` exit 0, `ARM1_MUTATE.lean` (canonical claimed powered) exit 1.

## What would power it
Counted arm numbers (Savchenko+2020 `Narms`, VizieR J/MNRAS/493/390; Galaxy Zoo 2 arm-number votes) on galaxies with
mass models, or the m = 2 amplitude against the predicted m. SPARC's overlap with those is small (estimated 10 to 20
for Savchenko; not counted). Needs a download, so it is the owner's call.

## Not covered (as frozen)
Gas in the disc's response; counted arms; dispersion beyond X; bars; Upsilon other than 0.5; galaxies without a class.
