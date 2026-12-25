# HBM4 brief for the second writer

You write your own program from this page and the data package. Question: how strong is the pull at the edge of gas-rich ultra-diffuse galaxies, against the pull the law gives for their ordinary matter?

## 1. Stay blind
Read only this folder and `_external_data/hbm4/`. Do not open, list by content, or search: `closure_2026_12_24/HBM1*`, `HBM2*`, `HBM3*`; `_external_data/hbm1`, `hbm2`, `hbm3`; any lane page or note about gas-rich ultra-diffuse galaxies; `ALL_LANES*`; the memory folder; other sessions' transcripts. Never print commit subjects (`git log`, `git show`), except of your own folder. No network. First write `START_NOTE.md`: what your starting context already showed about this measurement, word for word. If it held a number or a word of the first program, stop and report. If you see one later, write it down and say so.
You will know from the literature that such galaxies are reported to turn slowly. That is allowed; write it in the note. Do not tune to it.

## 2. The law and constants
g = gN nu(gN/a0), nu(y) = 1/2 + sqrt(1/4 + 1/y), gN = G Mb / R^2 (point mass). a0: canonical 9.3603e-11, alt 1.1312e-10 m/s^2. G 6.674e-11, Msun 1.989e30 kg, kpc 3.0857e19 m. The two footings are never pooled.

## 3. Data (`_external_data/hbm4/package/`)
- `A.csv`, 99 galaxies: `ra`, `dec` (deg), `cz` (km/s, heliocentric), `S` (Jy km/s), `W50` (km/s), `q` (star axis ratio), `ah_arcsec` (half-light radius along the long axis), `fr` (r flux, nanomaggies), `ebv`.
- `C.csv`, 44 galaxies: `cz`, `W50`, `eW50`, `q`, `D_Mpc`, `logMHI`, `logMstar`, `Re_kpc` (half-light radius).
- `spectra/<id>.csv`: velocity (km/s, heliocentric), flux (mJy). Four spectra have gaps (empty flux): mask them.
- `gas_profile.csv`: x (radius over the half-mass radius of the gas), w (share of the mass at x, sums to 1), slope X = -dlnSigma/dlnR at x.

Masses and radii. A: D = V_cmb / 70 Mpc, V_cmb = cz + 369.82 km/s x cos(angle to galactic l 264.021, b 48.253); r = 22.5 - 2.5 log10(fr) - 2.165 ebv; L from absolute r with the Sun at 4.65; Mstar = 0.77 L; Mgas = 1.33 x 2.356e5 D^2 S; R = 3 half-light radii. C: S = MHI / (2.356e5 D^2); Mgas = 1.33 MHI; R = 3 Re. Mb = Mstar + Mgas.
Half-mass radius of the gas: r50 = 0.664563806777217 x 0.5 x 10^(0.506 log10 MHI - 3.293) kpc.

## 4. The model
D is the log10 of (pull read / pull of the law at R), one shift for the sample. For galaxy j:
1. **Speed.** The speed at R is V_R = sqrt(g R) x 10^((D + s n)/2), n standard normal. The curve is V(x) = Vflat [1 - exp(-x/rt_j)] with x = r / r50, and Vflat set so that V = V_R at R. Pressure support is taken off the square of Vflat: Vrot^2 = Vflat^2 - k sig_j^2, k = sum(w X); the line is made with Vrot in place of Vflat (floor 1 km/s).
2. **Own turbulence and rise.** sig_j is normal about sig0 with spread ts, cut to 4 to 12 km/s; rt_j normal about rt0 with spread tr, cut to 0.02 to 1.46. Both are averaged over inside each galaxy's likelihood.
3. **Line.** A thin disc of rings with the profile w, line-of-sight speed Vrot(x) cos(phi) sin(i_gas), gaussian turbulence sig_j, the spectrometer's gaussian 11 km/s FWHM, weight 1 + a cos(phi), a normal 0 +- 0.25 cut to +-0.5; centre free and flat within 40 km/s of cz; flux flat and positive; a straight baseline free. All averaged over. Fit window: 250 km/s each side of cz.
4. **Noise.** The channel noise, measured by you from line-free channels (more than 300 km/s from cz, outliers cut), with its correlation between channels: measure it, one shape for all spectra. In quadrature 3 per cent of the line's mean height, 0.03 x 1000 S / W50 mJy.
5. **Star disc.** cos i flat in 0 to 1, times q(i)^gg, with q(i)^2 = cos^2 i (1 - q0^2) + q0^2. The seen 1 - q is Rice distributed about 1 - q(i) with width e in both components.
6. **Gas disc.** Tilt equal to the star disc's with probability f, else random (cos i flat) on its own.
7. **A source must be found.** Divide each galaxy's likelihood by the model's chance to be found, averaged over everything in 1, 2, 5, 6 but not conditioned on its axis ratio, and multiply by the chance at its own W50. A: chance = Phi(SN(W) - tA), SN(W) = (1000 S / W) sqrt(W / 20) / (rms sqrt(dv / 10)), dv the channel width. C: chance = Phi((log10 S - 0.5 log10 W + 1.207 + dA) / wA). W is the half-peak width of the model line (A: with the spectrometer; C: without).

| parameter | prior |
|---|---|
| D | flat -1.6 to 0.8 |
| s | half-normal 0.2, cut 0.02 to 0.8 |
| f | flat 0 to 1 |
| sig0 | normal 7.5 +- 1.5, cut 4 to 12 |
| rt0 | flat 0.02 to 1.4 |
| ts | half-normal 1, cut 0.3 to 3 |
| tr | half-normal 0.2, cut 0.06 to 0.6 |
| q0 | flat 0.15 to 0.5 |
| gg (A and C each their own) | flat -1 to 3 |
| e (A and C each their own) | flat 0.02 to 0.20 |
| tA | flat 3 to 7 |
| dA | flat -0.2 to 0.8 |
| wA | flat 0.03 to 0.3 |

Fitted: A alone, C alone, A + C (D, s, f, sig0, rt0, ts, tr, q0 shared). Outside errors, in quadrature with the interval's half: calibration 0.034 or your own planted skies' extra scatter if larger, stars 0.0125, gas flux 0.020, Hubble constant 0.018, disc in place of a point mass 0.025. The first three are each sample's own; the last two are common to both.

How you compute it is yours: tables, sampler, quadrature. Write from the page, not from habit; where the page is unclear, choose, and write the choice in `PLAN.md` BEFORE any real fit.

## 5. Controls, before any real D is looked at (no word if one fails)
1. At least 12 planted skies, half at D = 0, half at -0.5, on the real galaxies at their real brightness, lines laid on real line-free noise, nuisances from the priors: mean of (middle - truth) within 0.05; truth inside the 68 per cent interval in 40 to 95 per cent.
2. The main joint fit at two finenesses of your tables or quadrature agrees within 0.03.
3. a0 x 10 moves the joint D by -0.35 to -0.65.
4. Two seeds agree within 0.03.
Controls 2 to 4 need the real data; do them after control 1 has passed. If one fails, repair and write it in `DEPARTURES.md`; keep the failed output.

## 6. Words, one per footing
A and C agree if their middles differ by at most 2 joint errors (fit errors and each sample's own outside errors). **TWO ANSWERS**: they do not. **LOW**: they do, and the joint 95 per cent upper end is below -0.10. **REACHES THE LINE**: they do, and it is at or above -0.10.
**FRAGILE** if a counted row changes the word (A, C and A + C fitted anew): f = 1; q0 = 0.2; q0 = 0.5; no division by the chance to be found; sig0 10 +- 1.5; no pressure support; line error 0; line error 6 per cent.
Beside, no word: A + C without the galaxies of C whose SN at their own W50 is 40 or more.

## 7. The machine and the records
Other runs are live. At most 4 processes at a time, `nice -n 10`, one numerical thread each; watch memory. Runs over two minutes go in the background, are restartable, and write to `_external_data/hbm4/work/` (git-ignored). Keep nothing of value in a temporary folder. Install nothing.
Text files in this folder: `START_NOTE.md`, `PLAN.md` (committed before any real fit), programs, outputs, `DEPARTURES.md`, `RESULT.md` (short, plain, verdict first). Commit only this folder's files by explicit path; do not push; never rewrite history. No home paths, no names of people, no personal details. Commit titles neutral: no word, no number. Never say the data favour the framework.
When done, stop. The lead makes the comparison.
