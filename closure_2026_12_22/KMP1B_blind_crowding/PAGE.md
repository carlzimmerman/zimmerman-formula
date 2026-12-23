# PAGE for the second program: does a disc's reading of a0 go with the number of big galaxies round it?

2026-12-23. Frozen before the second program exists. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Two footings, never pooled: **canonical** a0 = 9.36e-11, **alt** a0 = 1.13e-10 m/s^2.

## 0. Rules of blindness
A first program has answered this question. You are not told its answer, sign or size. **Do not open** anything under `closure_2026_12_22/` except this folder's `PAGE.md` and `given/`; nor `FROZEN_CRITERIA.md` here (it holds the answer); nor git history, any memory folder, `real_research/` or `_external_data/` files other than those named in section 1 (`_external_data/gsh1` and `_external_data/dsc2` are the first program's tables). If you knew or met anything about the answer, say so on the first line of your report. Write your own code; numpy, scipy, pandas only.

## 1. Files (from the top of the repository)
- `_external_data/fashi_dr2_2026_10_18/fashi_dr2.csv`, `fashi_alfalfa.csv` (sources both telescopes list)
- `real_research/data/alfalfa_a100_haynes2018.tsv`, `alfalfa_sdss_durbala2020_t1.tsv`, `alfalfa_sdss_durbala2020_t2.tsv` (after the header: a line of units and a line of dashes)
- `_external_data/dtf1_desi_tf/sga.csv` (Siena atlas: light, shape, some redshifts)
- `real_research/data/2mrs_catalog.csv` (2MRS: K magnitude, cz heliocentric)
- `given/numbers.json`: calibrations and the ids of the calibrating galaxies

## 2. Light, tilt, mass
- Atlas light: `g_mag_sb26`, `r_mag_sb26`, valid between 5 and 25, less 3.214 and 2.165 times `ebv`. f_r = 10^(0.4 (22.5 - r)). Valid colour: g - r from -0.3 to 1.6.
- log Ms = log10(0.5 f_r D^2) + c0 + c1 (g - r - 0.6), D in Mpc, `star_light`.
- Tilt from an axis ratio q: cos^2 i = (q^2 - 0.04) / 0.96, kept within 0 to 1.
- Gas mass Mg = 1.33 M_HI. Ordinary mass mb = log10(Ms + Mg).
- Gas share x = log Mg - log Ms - usual(mb), the polynomial `usual_gas_share` (highest power first) at mb kept within 8.5 to 11.5.

## 3. The two samples
**FASHI.** Atlas partner within 90 arcsec of the radio place; partners whose `z_leda` is known and differs by more than 500 km/s from `v_opt` do not count; of several take the largest `d26`. Another atlas galaxy within 180 arcsec, unless its known redshift differs by more than 1,000 km/s, is a neighbour. Distance `distance`, hydrogen mass `mass`, width `W_50`. Cuts: not in `fashi_alfalfa.csv`; not a calibrator; star mass known; D > 15 Mpc; log M_HI > 7; `snr` >= 15; width error below 10 per cent; atlas tilt 45 to 80; `ebv` < 0.15; no neighbour; mb from 9 to 11.5. (The first program found 8,523.)
**ALFALFA.** The three tables joined on AGC (leading zeros off). Atlas partner: nearest within the larger of 10 arcsec and 0.15 `d26` (arcmin, turned to arcsec) of the optical place, 500 km/s where known. Distance, hydrogen mass and W50 from Haynes. Tilt from SDSS `b/a`. Cuts: HI code 1; SNR sqrt(W50/200) >= 12; D > 15; SDSS tilt 45 to 80 and within 8 deg of the atlas tilt; width error below 20 per cent; atlas star mass known; log M_HI > 7; not a calibrator; mb from 9 to 11.5. (3,525.)

If your counts differ by more than 2 per cent, find out why before going on, and say so.

## 4. Speed, forecast, reading
- log V = log 150 + p0 + p1 log10(W50 / (2 sin i) / 150) + lean x, each telescope with its own p0, p1.
- Ring r = 1.10 R, R = 10^(0.506 log M_HI - 3.293) / 2 kpc. b = G (1.12 Ms + 1.28 Mg) / r. The law: V^2 = (b + sqrt(b^2 + 4 a0 r b)) / 2.
- Errors in mass: star mass 0.12 dex; gas mass the listed error (kept within 0 to 0.3; 0.05 where missing) with 0.05 added in quadrature, ALFALFA 0.06 for all. Move each log mass by error^2 times the slope of ln(number of discs) in that mass, from the sample's own density in the plane of both masses smoothed by about 0.15 dex; then average log V over star masses spread by 0.12 dex round the moved one.
- Miss e = log V - log V_law. S = d log V_law / d log a0, by steps of +-0.1 dex. The reading log10(kappa over its mean) = e / S.
- **Taken out first, on all discs of a sample, by one robust fit of e:** own level and own slope with mass in each 0.25 dex of mb (under 60 discs: level only); x and x^2; tilt and its square; log D, its square and cube; a step at dec 32.375 where both sides are filled. What is left is divided by its robust spread in that mass step and cut at +-3. Then the mean is taken out within each group of like D (ten steps of equal number) and same side of dec 32.375.
- Weight of a disc's reading: (S / spread)^2.

## 5. The number
2MRS galaxies: cz moved to the frame of the microwave background (369.8 km/s toward l 264.02, b 48.25), D = cz / 70, kept from 5 to 140 Mpc, brighter than M_K = -24 (no other correction). N = how many lie within 8 Mpc of the disc (disc at its place and listed distance), **the disc's own entry left out** (within 1 arcmin of the optical place and 300 km/s). n = N over its mean at like distance (a quadratic in D over the discs used, not below 0.1). **y = log10(1 + n).** Discs used: D from 20 to 120 Mpc.

## 6. The main number
**q = the weighted slope of the reading on y**, the terms of section 4 and a common mean reading free to move again. For each telescope, each footing; and both telescopes together, weighted by 1/error^2.
**Error:** redraw whole cubes of 40 Mpc (1,000 times), the same cubes for both telescopes at once; middle value over 8 shifts of the cubes' corner. Beside it 1,000 shuffles of what is left among the discs of one group. The larger counts.

## 7. Controls, before q is looked at
Do these with shuffled or made-up misses only; save their output; only then run the main number.
- **C1.** 200 shuffles as if real: mean q within 0.01 of zero, |z| above 3 in no more than 3.
- **C2 (sabotage).** Slopes of +0.10 and -0.10 planted on shuffled misses, 100 each: come back within 10 per cent; say how often |z| >= 3.
- **C3 (motions).** Made-up skies where the law is exact and the reading the same everywhere: take the listed distances as true, give each disc a speed by the law plus scatter as seen, then disturb its cz by a random motion of 250 sqrt(1 + n) km/s, at most 800, and work out D, masses, ring and N anew. 100 skies: mean q and its error. The same with every disc's cz unmoved.

## 8. Rows
All for each telescope, both together, both footings.
Voting: **r1** one fit of everything on the discs of 20 to 120 Mpc only; **r2** snr >= 30 (ALFALFA's measure >= 24); **r3** tilt 60 to 80; **r4** no step at dec 32.375, groups by D only; **r5** dec and its square out too; **r6** cut at 2.5; **r7** discs beyond 60 Mpc; **r8, r9** ALFALFA with SDSS star masses `logMsM`, `logMsT` (FASHI as in the main run); **r10** colour g - r and its square out too (ALFALFA: g-i); **r11** the most crowded tenth left out; **r12** the disc's own entry counted; **r13** log10(n + half a galaxy over the mean number) for y.
**Placebos p1, p2:** the number counted at the same place on the sky but 25 Mpc nearer / farther (over its own mean there), discs whose shifted distance is 10 to 132 Mpc.
Information: **i1** 20-60, 60-90, 90-120 Mpc; **i2** within 4 and 16 Mpc; **i3** lighter / heavier, gas-poor / gas-rich halves; **i4** the mean reading in six steps of n; **i5 fresh discs:** FASHI with snr 8 to 15, all else the same, which the first program did not use.

## 9. After that: try to break it
Whatever q is, spend a fair effort on what could fake or hide it, marked **after the fact**: hydrogen lost or stripped in crowds, a second galaxy in the beam, distances off near clusters, star light or tilt off with place, the choice of 2MRS limit. Say which is strongest and how big it is, with numbers.

## 10. Hand back, in this folder
Programs `b_*.py` (no absolute paths, no names), outputs `b_*.out` / `b_*.json`, and `REPORT.md`: at most about 80 lines, plain English, first line what you knew beforehand, then counts, controls, main table, rows, attacks, choices the page left open, how sure you are. Commit nothing. Change nothing outside this folder.
