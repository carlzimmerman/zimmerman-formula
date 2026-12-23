# CNL1 blind second program: plan

2026-12-22. Committed alone, before any companion speed on the sky was sorted by rung by this program. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10) are graded apart, never pooled. "Cold" means cold dark energy, never a particle.

## What this program has seen
Read: FROZEN_CRITERIA.md of this lane, the shared catalogue reader (wfi7_lib.py `cat`), the simulation selection (wfi7_sim.py). Not read: any program, .out, .json or .npz the first program wrote, except the three inputs named to it (hosts_all, zpix, lgx1 hosts). The criteria page itself gives numbers this program is therefore not blind to: pairs per rung, the first program's planted ratios (1.1, 0.9, 0.95, 0.9, 0.9, 0.7), the slope 2.0 of simulated halos, and the odds given beforehand.

## Hosts and rungs (as frozen)
hosts_all, redshift 0.03 to 0.17, class 2 = 11.2 to 11.7, class 1 = 10.9 to 11.2. Every host within 3 arcsec of an lgx1 host with cl 0, 1 or 2 is dropped before any speed is formed. Depth L(z): the star mass at which half the galaxies are brighter than r 19.5, own fit from star mass and r of the catalogue. N = measured catalogue galaxies at 30 to 300 kpc, within 1000 km/s, at least 0.15 dex lighter, above L(z of the host). A host graded rung 0 must have redshift above 0.16 or L(z) above its star mass less 1.0. Matter 0.3, H0 70, proper kpc, v = c (z2 - z1)/(1 + z1).
Fresh arm: zpix redshifts, one entry per object (3 arcsec), none within 3 arcsec of a catalogue galaxy. Catalogue arm: the counted companions; the rung of a pair is the number of the OTHER counted companions.

## Main estimator: a softly clipped second moment, no likelihood
1. Law: g = gN/2 + sqrt(gN^2/4 + a0 gN), all mass at the centre. Own Jeans integration, isotropic, companions' density nu ~ 1/(r (r + rs)^2), gives the width seen along the line of sight, S(R; M, rs).
2. rs is fitted to the companions' own counts in rings of 30 to 500 kpc (background off), in three groups of rungs (0-1, 2 to 4, 5 and more) for each class and arm, and again in every draw of hosts.
3. For a trial need n every pair gets u = v / S(R; n x host star mass, rs) and weight w = exp(-u^2 / 2k^2), k = 2, inside 1500 km/s. For a normal spread of width 1 the weighted mean of u^2 is k^2/(1+k^2). The need is the n where sum w (u^2 - k^2/(1+k^2)), less the same sum for a flat background, is zero (largest root).
4. Background: pairs of the same hosts at 1500 to 3000 km/s, each standing for a flat density over the speeds really covered (zpix ends at z 0.175, so some hosts have one side only).
5. Errors: hosts drawn again 300 times; half the 16 to 84 range of ln need; 0.05 added in quadrature.
6. The plain width in km/s of a rung: the same moment with one free width for all pairs.
Second estimator, a check only: in four rings (30-75, 75-130, 130-200, 200-300 kpc) a binned Poisson fit of a normal spread plus a flat floor within 1500 km/s, one free width per ring; each width turned into a need with the same Jeans table; the four averaged by their errors.

## Simulation, before the sky
UniverseMachine z 0.19, lone hosts of sim_2720 (three lines of sight), each given the redshift of a sky host of like star mass, hence its depth. Star masses of the other galaxies: own abundance matching of the simulated rank to DESI's number per volume. 0.804 of them measured. Fresh companions: from L - 0.35 to L (r 19.5 to about 20.2) plus the unmeasured ones above L.
- Ordinary halos: as they are.
- Law planted: every bound companion (upid = host id) gets a speed drawn from the law's own Jeans solution at its true place, on the matter its host holds; neighbours keep the box's motions; the host recoils.
The ratio (need found / matter planted) per rung is the bias. Choices still open are the background (1500 to 3000; 1000 to 1500; hosts moved by 6000 km/s) and k (1.5, 2, 3). The main choice stands unless another has a clearly smaller mean |ln ratio| over class 2 rungs 1 to 5-7 in the planted world (by 0.05 or more). Any change is written in an addendum and committed before the sky.

## What a rung holds
H and G by the page's formulas. Companions' stars: counted companions' star mass, background off (hosts' wings), divided by 0.804 for those without a redshift. Hot gas is an INPUT FILE (gas_input.json); until the measured gas is given the placeholders are 0.5, 1.1, 1.2, 1.5, 2.0, 2.5 (upper ends 0.9, 1.5, 1.8, 2.3, 3.0, 4.0). Words 1 and 3 rest on them. The gas that would be needed is given beside.

## Words
As frozen, per footing, fresh arm. Readings where the page leaves room: word 1 divides the need by the planted ratio only when that is above 1. Word 2: chi-square in ln need, law = H x planted ratio with a level of width 0.1, halos = this program's own simulated ladder x 0.8 with a level of width 0.3 and 0.10 added per rung to the halos' side only (also tried on both sides); degrees of freedom = number of rungs. Word 3: weighted straight line through the 12 points, raw needs; also with the planted ratios taken off.

## Rows that may break it
50 to 300 kpc; 30 to 200 kpc; window 1000 km/s; each host once; red; blue; redshift below / above 0.10; north / south halves split at the median declination, and by right ascension; other backgrounds; k 1.5 and 3; second estimator; rs times 0.7 and 1.4; beta 0.3 and -0.3 are left to the first program unless time allows. Rungs under 60 pairs are dropped in a row.
Termination line: CNL1 blind; information only; changes no gate word.
