# PRH1: do halos have pressure? Frozen criteria

Written 2026-12-23, before the light signal of any host was printed or fitted.
Seen so far: counts of hosts and companions, the errors of the light (from the cross signal only), and the full method on two simulated universes. **Not seen:** the light signal round the sky's hosts, the spread of the companions' speeds, S.

Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. No footing enters. "Cold" means cold dark energy, never a particle.

## The question

Things that move slowly feel the density of a halo plus three times its pressure. Light feels the density plus one and a half times its pressure. So the same halo weighed both ways gives

    S = pull on companions / pull on light = (1 + 3w) / (1 + 1.5w),   w = (2/3)(S - 1)/(2 - S)

with w = (p_r + 2 p_t) / (3 rho c^2), averaged over the halo between about 40 kpc and its edge. Cold matter: w = 0. Dark energy that keeps its push inside a halo: w = -1 times its share.
Form B and ordinary cold dark matter both say S = 1. A slip between the two potentials of a changed gravity gives the same signature; this test cannot tell the two apart.
Known limits: a few single rich clusters (Faber and Visser 2006; Serra and Dominguez Romero 2011; Sartoris and others 2014). Our search found none for groups or single galaxies.
A static body of finite size must balance pressure inside with tension further out (Laue), so a non-zero w would be a statement about the inside, not about the whole.

## Data

- Hosts: DESI DR1 BGS catalogue, log star mass 10.6 or more, redshift 0.05 to 0.32, measured redshift, nobody as heavy (less 0.1 dex) within 1.5 Mpc and 2,000 km/s; left out if an unmeasured galaxy about as bright lies within 500 kpc. Classes: 10.6, 10.9, 11.2, 11.5, 11.8, 12.6.
- Companions: measured redshift, above 9.5, 10.0, 10.3, 10.6, 10.8 in the redshift shells 0.05, 0.09, 0.15, 0.20, 0.26, 0.32.
- Light: KiDS-Legacy and DECADE shapes, sources more than 0.3 behind the host, random points taken off.
- Hosts are weighted by their companions less chance ones on both sides, so light and motion see the same halos.

## Method (`prh1_fit.py`)

NFW halo plus the host's stars fitted to the light from 70 kpc to 1.42 RC (RC = 280, 380, 560, 880, 1300 kpc by class; concentration free around the usual relation by 0.15 dex). Isotropic Jeans equation with the companions' own number profile gives the spread of speeds that light asks for in five rings from 40 kpc to RC. The speeds are fitted by that spread times sqrt(S), a lognormal mixture and a flat floor in each ring.

**Zero point S0.** The same program on two simulated universes where S = 1 by construction: UniverseMachine and TNG300 (centres moving as their cores do). S0 = geometric mean of the two, class by class. S' = S_sky / S0.
From `forecast_um.out` and `forecast_tng.out`: S0 = 1.357/1.139, 1.437/1.185, 1.387/1.187, 1.339/1.189, 1.111/1.374. So companions look 20 to 40 per cent "too fast" even where nothing is wrong: centres swing, some hosts are not true centres, and neighbours fall in.

**Errors.**
- By class: jackknife over the sky's 40 patches (light and speeds together) and the boxes' own error (jackknife, times sqrt 3, the two boxes averaged).
- Common to all classes: half the difference of the two boxes in ln S (weighted mean over the classes); 0.05 for shape calibration and source distances; root mean square of the shifts of the joint ln S' when the boxes are built with star-mass noise 0.20 dex, halos cut at 1.3 or 2.0 R200, half of UniverseMachine's lost galaxies taken away.
- Joint: classes weighted by their own errors, the common error added after. E = total error of w.

Expected before reading: ln S' good to about 0.04 (chance) and 0.10 to 0.12 (common), E about 0.08.

## Words for the joint w

| word | rule |
|---|---|
| PRESSURE SEEN | abs(w) at least 3 E, same sign on KiDS and on DECADE alone |
| HINT OF PRESSURE | abs(w) 2 to 3 E |
| NO PRESSURE SEEN | abs(w) below 2 E and E at most 0.10 |
| CANNOT TELL | anything else |

Second word, on the slope of ln S' against log halo mass (light's own mass), errors by class only plus the scatter of the box differences: TREND at 3 errors, else NO TREND. If the slope is TREND, the joint word is reported but the class by class table leads.

FRAGILE if the word changes in any of these, done alike on sky and boxes: light from 100 kpc; light only out to RC; concentration free by 0.30 dex; speeds only inside 0.7 RC; sources 0.2 behind the host; light corrected for the surplus of sources round hosts; UniverseMachine alone as zero point; TNG300 alone; class 11.2 to 11.5 left out; sky halved at redshift 0.15 (both halves reported).

## Checks, all fixed now

1. Cross signal: chi-square of 40 numbers (five classes, rings 2 to 9) with p above 0.01.
2. Random points: tangential signal round them below a third of the error in every ring used.
3. The NFW fit of the sky's light: p above 0.001 in every class.
4. KiDS and DECADE: joint ln S' differ by less than 2.5 errors.
5. Planted 0.7 comes back within 0.05 in classes 11.2 to 11.5 and 11.5 to 11.8 (done: 0.69 to 0.71).
6. Companions per host on the sky against the boxes: reported, with the star masses of the host (no line; a gap of more than a factor 1.5 is named).

If 1, 2 or 3 fails the word is CANNOT TELL. If 4 fails the word is FRAGILE.

A second program is written blind by another worker from this page, with its own code for stacking, light fit, Jeans step and speeds. It may use the files of hosts, companions and shear sums. AGREES if its joint ln S' is within 0.12 of ours and gives the same word.

## Not claimed whatever comes out

- NO PRESSURE SEEN does not choose between form B and ordinary cold dark matter: both predict it.
- The early universe already holds the average pressure of the dark share near zero much more tightly; this is a statement about halos today.
- S0 rests on simulated satellites. If real satellites are braked or kicked otherwise, S' moves with them.
- My guess before reading: about 2 per cent that pressure is seen and stays.
