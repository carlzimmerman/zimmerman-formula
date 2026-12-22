# CFF1 RESULT: NO FUNCTION OF THE BARYONS PASSES. No rule of the form "cold share = some function of the baryons a cluster holds" fits all cluster samples

Criteria: `FROZEN_CRITERIA.md` (commit 019b748252, alone, before any script), `ADDENDUM_A1.md` (commit 6d6fac1c73, before any run of it).
Departures: `DEPARTURES.md`. Not blind: every sample's reading was known. kappa = 1/2, 5.41 and L* are FITTED. The footings agree to
0.002 in Z on this path and are never pooled. Cold dark energy is a gravitating field component, never a particle. **Adopts nothing and
moves no gate word.**

## What was tested
Form B gives a cluster 5.41 times the baryons it still holds. Many repairs have been tried one shape at a time. This lane tests all of them
at once: the share becomes 5.41 x lambda(x), with x the log of the baryon mass inside the fair-share radius, and lambda any function on 13
nodes from 10^12.2 to 10^14.6 M_sun. t\* is the smallest possible largest |score| over every line of every sample. A rule that passes
everything has t\* <= 2. Inputs: measured stars, catalogue gas, KiDS-Legacy shear, both h.

## Words
| layout of the extra share | class A: any function | class C: only adds, never rises with mass | word |
|---|---|---|---|
| **same shape, scaled (frozen)** | **2.25** | **3.27** | **NO FUNCTION OF THE BARYONS PASSES** (not fragile: 2.10, 2.29, 3.11, 2.53 under the four sweeps) |
| halo of a richer cluster (addendum) | 1.95 | 3.04 | by the letter LAYOUT 2 OPENS A FUNCTION **[FRAGILE]** |

All four numbers are through the real graders, not the fast evaluator.

**Why the 1.95 is not a rescue.**
- Every frozen sweep closes it: KiDS-1000 2.16, calibrated gas 2.13, deep-eFEDS gas 2.82, coarser nodes 2.53.
- It breaks the scatter half of the record's X-COP line (0.164 against 0.10 dex), which the frozen table left out. With that line in, the
  real graders give 2.10.
- The function is a zigzag with 13 free numbers: lambda goes 0.03, 3.74, 0.00 across 0.4 dex in mass. No mechanism does that.
- The class a mechanism could give (a cluster lost baryons, light ones more) fails at 3.0 or worse in both layouts and every sweep.

Unchanged record, for scale: largest score 7.09.

## Where the conflict sits
Constant lambda each sample asks for by itself (canonical, h 0.672):

| sample | lg baryons | lambda | gas from | lensing from |
|---|---|---|---|---|
| LoCuSS | 14.23 | 0.94 +- 0.04 | XMM | Subaru, pointed |
| CCCP | 14.23 | 0.94 +- 0.05 | Chandra / XMM | CFHT, pointed |
| CLASH | 14.41 | 0.90 +- 0.06 | Chandra | Subaru / HST, pointed |
| X-COP | 14.21 | 0.98 +- 0.06 | XMM | hydrostatic |
| SPT | 14.02 | 0.96 +- 0.12 | Chandra | HST, pointed |
| XXL | 13.27 | 0.93 +- 0.12 | XMM | HSC |
| KiDS heavy / middle / light | 13.75 / 13.34 / 12.78 | 1.20 +- 0.11 / 1.45 +- 0.41 / 1.57 +- 1.17 | eROSITA | KiDS-Legacy |
| HSC | 13.68 | 1.50 +- 0.11 | eROSITA | HSC |
| eFEDS 2e14 / 5e13 | 13.30 / 12.62 | 2.11 +0.43 -0.34 / 2.92 +1.10 -0.74 | eROSITA | HSC |

- Six samples with gas from other telescopes ask for 0.90 to 0.98. Every eROSITA sample asks for more.
- Two pairs disagree at the same baryon mass, where no function can separate them: eFEDS against XXL (3.2 sigma) and HSC against KiDS heavy
  (2.0 sigma).
- Leaving out KiDS alone (1.63) or HSC alone (1.52) opens class A. Class C needs two samples gone: KiDS + XXL, or HSC + eFEDS.
- One number per sample: the record gives chi-square 70.9 for 12, one constant 70.7, the best falling line 31.5 (p 5e-4).

## What this closes, and what it does not
- **Closed:** every rule that sets the cold share from the baryons a cluster holds, at any strength and shape, including a share read off
  cluster counts (that is a class C function).
- **Not closed:** a rule that needs a second quantity, and the possibility that the samples are not on one lensing scale. The HSC against
  KiDS disagreement is of that second kind and is taken up in the next lane.

## Checks
- KA1: lambda = 1 reproduces every stored grade (0.0000 in Z for KiDS, 0.00000 dex elsewhere). PASS.
- KA2: solutions re-run through the real graders and re-solved. Final disagreement 0.008 and 0.041 (layout 1, A and C), 0.023 and 0.028
  (layout 2), against 0.10. PASS after 2 / 1 / 3 / 1 rounds.
- KP planted function: t\* 0.000. PASS. MUTATE (XXL moved 0.5 dex): t\* 5.64. BITES.
- Optimiser: 40 starts in four batches give 2.200 each time.

Files: `cff1.out` (solve), `cff1_starts.out`, `cff1_rest.out` (first check, asks, pairs), `cff1_rounds.out` (re-solve rounds), `cff1_rms.out` (full X-COP line), `cff1_sweep2.out`,
`cache/` (KiDS and X-COP cells per job), `sol/` (solutions).
