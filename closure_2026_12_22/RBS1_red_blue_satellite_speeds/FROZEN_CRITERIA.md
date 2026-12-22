# RBS1 FROZEN CRITERIA: do the companions of lone red galaxies move faster than those of lone blue ones of the same star mass?

2026-12-22. Committed alone, before any script of this lane and before any velocity difference was printed, binned or fitted. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) graded separately, never pooled. "Cold" always means cold dark energy.

## Question
In light bending, red KiDS galaxies of log star mass 10.9 to 11.3 need about 4.2 / 3.6 times their stars under the law, blue ones about 0.9 (GAP1, RGX1); the lonelier half of the red ones 2.75 [1.81, 3.99] / 2.40 [1.54, 3.48]. Known baryons do not cover that (HGR1). Is the gap real mass, or something about lensing, photometric redshifts or the KiDS sky?
Speeds of companions answer with another effect, measured redshifts and other sky. By the law a companion's speed depends on the baryons inside alone, so at the same baryons red and blue must agree.

## Not blind to
- Outside the record it is known that red centrals have faster satellites and stronger lensing than blue ones at the same star mass (More et al. 2011, Mandelbaum et al. 2016, Lange et al. 2019, from memory, not reread). Standard cosmology expects a gap. X75 (GAMA, 2,087 pairs, no colour split) found satellites faster than the law; GH1 found the same hosts lighter in lensing and blamed pair weighting and interlopers.
- Seen before freezing: counts only. Lone hosts of log 10.9 to 11.3 have about 6,900 pairs (red) and 1,150 (blue) at 30 to 300 kpc and |dv| < 2500 km/s, z 0.02 to 0.16.

## Data
DESI DR1 BGS group catalogue v1.0 (sha256 fa209a94..., on disk). Used: position, redshift, redshift flag, LOGMSTAR, QUIESCENT, magnitudes, g - r. **Not used:** its groups, halo masses, satellite flags. Measured redshifts only: flag 0 (DESI) or -1 (SDSS). Distances flat 0.3 / 0.7, H0 70. Star masses: LOGMSTAR as it stands (NWT12R: within 0.01 dex of GAMA).

## Hosts and companions
- **Host:** measured redshift, 0.02 < z < 0.16, log star mass 10.9 to 11.3. **Lone:** no measured galaxy brighter than 1 magnitude fainter than the host within 1 Mpc (projected) and 1500 km/s, and no unmeasured target that bright within 300 kpc. Red: QUIESCENT = 1.
- **Pairs:** measured galaxies at least 1 magnitude fainter, 30 to 300 kpc, |dv| < 2000 km/s, dv = c (z - z_host) / (1 + z_host). A galaxy near two hosts goes to the nearer.
- Red hosts are weighted to the blue hosts' distribution in star mass (0.1 dex) and redshift (0.02).

## Measurement
- Each dv is divided by V_h = (G M* a0)^(1/4) of its host. Fit by likelihood: a Gaussian of width s plus a flat floor; the share of the floor is free in each of four rings (30, 75, 130, 200, 300 kpc); one s per colour. **Every host counts once** (its pairs share its weight). DESI errors (10 km/s each) are ignored.
- **Speeds to baryons:** isotropic companions with the number slope gamma measured from the same fit (ring counts less floor, power law), in the field law(b) of a point mass N M*; s_law(N, gamma) by the Jeans equation, averaged over the pairs' own R. N solves s = s_law. **X = N_red / N_blue**, each with its own gamma; if the two gammas agree within 2 sigma, one common gamma from both.
- Errors: 1000 bootstrap draws of hosts (gamma refitted each time).

## Words, per footing
Line: lone red galaxies hold at most 2.3 star masses (stars 1, hot gas 0.9 with 40 per cent more, HGR1; no companions counted), blue ones at least 1.15 (stars and cold gas). So known baryons allow X up to **2.0**.
- **GAP CONFIRMED BY SPEEDS:** the 2-sigma lower end of X is above 2.0.
- **NO SUCH GAP:** the 2-sigma upper end is below 2.0. Add "NONE AT ALL" if 1 is inside the 2-sigma range, else "A SMALLER ONE".
- **NOT SETTLED** otherwise.
- **FRAGILE** if a stress row marked (w) changes the word. **NOT EVALUABLE** if a known answer or a twin fails.
- **Level, second word (red):** ABOVE WHAT THEY HOLD if N_red - 2 sigma > 2.3 in every row of the level envelope (beta 0, +-0.3; gamma +-0.2; the two-body force of the law at the pairs' mean mass ratio, on and off); WITHIN if N_red + 2 sigma < 2.3 in every row; else NOT SETTLED.

## Known answers and twins (first; no real speed read)
- KA1 mocks: real hosts and pair places, dv drawn from the model (X = 1, true floor): s comes back within 1 per cent on average over 200 mocks, and the errors cover 60 to 76 per cent. KA2 the Jeans code gives V / sqrt(gamma) for a flat speed to 0.5 per cent. KA3 hosts moved by +6000 km/s in redshift: the Gaussian's share is zero within 3 errors.
- **Twin G:** mocks with N_red = 3.3 N_blue must read GAP CONFIRMED in at least 80 per cent; **twin T:** mocks with X = 1 must read NO SUCH GAP in at least 80 per cent. The shares are printed; if one is below 80 the word it belongs to is marked WEAK TEST.
- After unsealing: colour labels shuffled within the mass and redshift cells (200 draws) give the spread of X when colour means nothing; the real X is placed in it.

## Stress rows (w = can make the word FRAGILE)
Pair weighting (w); window 1000 and 3000 km/s (w); floor shape taken from the ring 500 to 1000 kpc of the same hosts (w); 30 to 200 and 75 to 300 kpc (w); isolation 1.5 magnitudes, or by star mass 0.5 dex (w); g - r > 0.85 in place of the spectrum (w); z below 0.1 and above (w); red star masses +0.15 dex, blue -0.2 dex, GAP1's scale (red -0.055, blue -0.10) (w); hosts of 10.6 to 10.9; a difference in beta of 0.3 between the colours.

## Reported, no word
s in each ring for both colours beside the law's own (how flat it should be); N of both colours; X for hosts that are only the brightest within 1 Mpc; X and N in halves of large-scale crowding (measured galaxies brighter than -19.5, h = 1 magnitudes, at 1 to 4 Mpc and 1000 km/s, over the same count at 5 to 15 Mpc), which uses no companion inside 1 Mpc.

## What may be said
- CONFIRMED: at the same star mass, lone red galaxies hold more mass than their known baryons give under the law, seen in motions as well as in light; form B has no answer for it on record; standard cosmology expects a gap of this kind, so it speaks for the other side.
- NO SUCH GAP: motions do not repeat the lensing gap; the lensing gap may be an effect of lensing, star masses or sample. Not: "the law is right".

**Second program:** an agent that sees this file and the catalogue, none of this lane's code or numbers, repeats X, N and s by ring.

**Expected, written now:** CONFIRMED 0.5, NOT SETTLED 0.3, A SMALLER ONE 0.15, NONE AT ALL 0.05. N_blue between 1 and 2.

Termination line: RBS1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
