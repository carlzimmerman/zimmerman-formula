# SYN22 blind repeat: tests A, D and B2

2026-12-22. Separate programs (`rp_*`), written from the brief, the frozen criteria and `syn20_lib.py` (only E_n, law, xlaw imported). Nothing else in `SYN22_moving/` was opened.
Information only. kappa = 1/2 is FITTED. Canonical and alt are never pooled.

## Numbers first

**A passes** (G = a0 = 1, ball width 0.2, start 10 apart, one full fall, pass and return)

| masses | closest | sum of forces / largest | energy error / largest kinetic | angular momentum | force change at steps 1e-2, 1e-3, 1e-4 | power of the step (needs 0.3) |
|---|---|---|---|---|---|---|
| 1, 0.5 | 0.196 | 2e-15 | 1e-8 | 1e-10 | 4.2e-2, 4.3e-3, 4.3e-4 | 0.995 |
| 1, 0.1 | 0.195 | 2e-14 | 5e-9 | 1e-10 | 8.5e-3, 8.7e-4, 8.7e-5 | 0.995 |

The lighter ball has its own peak only beyond 0.5255 (mass 0.5) and 0.6708 (mass 0.1) apart; the force passes that place smoothly.
Control: with the shift-of-peak term left out, forces miss zero by 7 and 10 per cent and energy by 26 and 12 per cent, so A2 fails as it must.

**D: the forecast is about 5 to 7 km/s on both footings. Word: FAILS on both.**

| | canonical | alt |
|---|---|---|
| last farthest point | 290 kpc, 2406 Myr ago | 242 kpc, 1965 Myr ago |
| momentum bound mu x (v_now - v_far) | 20.4 toward (75, -49) | 20.9 toward (75, -50) |
| **drift at 40-120 kpc, whole velocity** | **5.1 +- 1.2** toward (-80, -71) | **5.7 +- 1.5** toward (-71, -69) |
| the same by line of sight from the Sun | 6.9 +- 1.2 toward (-55, -76) | 7.4 +- 2.4 toward (-61, -70) |
| 40-50 kpc (whole / line of sight) | 2.2 / 4.8 | 3.2 / 4.9 |
| 50-60 kpc | 4.9 / 6.2 | 6.0 / 9.4 |
| 60-80 kpc | 6.6 / 8.9 | 6.1 / 6.7 |
| 80-120 kpc | 7.5 / 9.2 | 9.3 / 12.8 |
| z against 32 +- 4 (whole / line of sight) | 6.5 / 6.0 | 6.2 / 5.3 |
| z against 24.0 +- 3.8 (whole / line of sight) | 4.8 / 4.3 | 4.5 / 3.7 |

Star noise on the whole-velocity 40-120 number is 0.24 (40,000 stars); single bins are good to about 1 km/s, more by line of sight.
The errors come from the Clouds' mass (25 per cent), the Milky Way's mass (10 per cent), today's speed (24 km/s) and star noise; the side runs carry 0.3 to 1.1 km/s of star noise of their own.

**Why it is lower than the bound.** The bound counts all the speed the disc has gained in two billion years, but halo stars are held by the Milky Way's own field and fall with it, so only what was gained recently, faster than they can follow, is left.
The forecast equals the disc's gain over about the last 150 Myr in size and direction (5.3 toward (-83, -62) canonical; 5.7 toward (-83, -62) alt), and the Clouds pull the stars as well as the disc.

**Control with ordinary gravity and textbook halos: does NOT pass as frozen; it depends on a choice the criteria do not make.**

| control (Clouds 1.5e11, Milky Way 1e12 Msun) | whole velocity | line of sight from the Sun | 80-120 kpc (whole / line of sight) |
|---|---|---|---|
| rigid halos, equal and opposite forces, as test D is frozen | 2.7 +- 1.0 | 4.9 | 8.4 / 16.4 |
| the same, wider Milky Way halo (scale 45 kpc) | 3.4 | 4.1 | 5.2 / 13.3 |
| each centre feels the other's pull at its own centre (a common shortcut; it does not keep momentum) | 21.8 +- 0.7 | 29.5 | 32.4 / 44.5 |

The gate asks for 25 to 60. Only the third row, by line of sight, is inside.
A rigid 1e12 halo reaching hundreds of kpc cannot be pulled as one ball by Clouds that are inside it, so its centre is held back far too much. A real halo bends.
This does not touch the law's own row: there the bodies are a few kpc across, and pulling on the centre or on the whole body is the same. But the control as frozen does not test the program.

## What was done

- **Law.** Round bodies as sums of Gaussians, so the blurred matter, its curvatures and its third derivatives are exact. Every maximum on the joining line is found; the size where the small peak dies is found by bisection and the integral is split there (s = s* - t^2).
  Forces on bodies and on stars are the full variation, with the shift of the peak.
- **Checks** (`rp_check.out`): force equals -dU/dd to 2e-5 or better; two far bodies give the usual weak-limit formula to 4e-4 at distance 300 and 1e-4 at 1000; the star pull averaged over a ball equals the force on that ball to 1e-3; one body gives the point law.
- **D.** RFX1's inventory rebuilt by own code (stars 5.484e10, gas 1.188e10), made round, nine Gaussians, within 3 per cent beyond 1 kpc. Clouds: one ball of 4.07e9 Msun, width 3 kpc (my choice; RFX1 gives no profile). RFX1's place and speed.
  Stars have the speeds that keep an r^-4 density still in the Milky Way's own field (energy inversion), start with the Milky Way's velocity at the farthest point, from 20 to 250 kpc; a run with 10 to 500 kpc gives the same (5.2 / 5.8).
- With the Clouds' mass set to almost zero the drift is 0.05 / 0.18 km/s and the stars keep their density and speeds. Half the time step and more sizes: 5.9 +- 0.2 / 5.9 +- 0.9. The disc's gained velocity equals the bound to 0.01.

## The attack on test D

Changes tried, whole velocity at 40-120 kpc, canonical / alt (z against 32 and 24 stays above 3 and 2 in every row but those marked):

| change | drift | word |
|---|---|---|
| start one turn earlier | 4.0 +- 3.8 / 7.3 +- 1.9 | FAILS |
| start half way in time | 5.5 / 6.1 | FAILS |
| stars at rest with the pair's common centre, not the Milky Way | 3.9 / 5.8 | FAILS |
| stars not settled: speeds x 1.5 | 5.6 / 6.2 | FAILS |
| stars not settled: speeds x 0.5 | 5.4 / 5.7 | FAILS |
| more radial orbits, beta 0.5 (these stars gain 10 per cent in number in the range, so not perfectly settled) | 5.6 / 5.4 | FAILS |
| star density r^-3 / r^-5 | 6.1, 4.7 / 6.4, 4.5 | FAILS |
| Clouds alone 3.2e9 | 4.2 / 4.4 | FAILS |
| Clouds plus Stream 6.73e9 | 8.1 / 8.6 (line of sight 10.3 / 12.7) | FAILS; the nearest to the edge: z against 24 is 2.5 on alt by line of sight, about 2.0 if the error grows with the mass |
| Milky Way mass from the rotation curve | 5.1 / 4.8 | FAILS |
| Milky Way plus hot gas; Clouds twice as wide | 5.4, 5.5 / 5.9, 6.2 | FAILS |
| **stars that do not respond at all (the bound)** | 20.4 / 20.9 | z 1.8 / 1.7: MATCHES |
| **Clouds that carry 2.5e10 Msun** (not this law; shown for size) | 24.8 / 28.0 | MATCHES |
| **scatter between surveys taken as the error** | 5 against 23 +- 7 (toward b = -90 only) | z 2.6 / 2.5: STRAINED |

1. **Strongest objection: the measured number is less certain than 32 +- 4 says, and what is compared is not the same thing.** Five surveys agree on a southward drift but not on its direction: as vectors their mean is (13, -2, -23) km/s with a scatter of (9, 21, 7).
   The primary points to (56, -34); this law points 70 degrees away, close to Chandra's direction (11 to 12 degrees) and 37 to 41 degrees from Li's.
   If the scatter between surveys, not the quoted error, is the true error, the only part all agree on (southward, 23 +- 7) stands against 5 here, z = 2.6 / 2.5, and the word softens from FAILS to STRAINED. It does not become MATCHES.
2. **The control does not calibrate the test** (above). Before FAILS is called final, the control should be run with halos that can bend. The shortcut row (29.5 by line of sight) suggests the star part of the program is sound.
3. **The lowest measurement is not of the same range.** Li's 24.0 is for 50-120 kpc, not 40-120. On 50-120 the forecast is 6.3 / 7.0 and z 4.5 / 4.2: no change.
   Bin by bin z falls to 2.9 / 3.0 (Li, 60-80 kpc) and 2.9 / 2.8 (Yaaqib, 40-50 kpc), but Li at 80-120 kpc (44 +- 5.4) gives 6.6 / 6.2. A choice of range moves z, never below 2.
4. **Whole velocity against line of sight.** The surveys lean on line-of-sight speeds. That number is 1.5 to 2 km/s higher here; it should be the headline. The word does not change.
5. **Settled stars matter most.** The whole gap between 5 and 20 is the stars' response. A rough mixture estimate: about 60 per cent of the stars would have to ignore the Milky Way's pull for z against 24 to drop below 2. That is an estimate, not a run; stars bound to the Milky Way do not behave so.

## Test B2: the small live galaxy (added later the same day, canonical only)

The frozen criteria ask the blind repeat for one of B; the first brief did not. Own program (`rp_B.c`, `rp_Blib.py`, `rp_B2.py`), nothing else in `SYN22_moving/` opened.

**Word: B2 HOLDS on all five items, and with a quarter of the particles too, so not FRAGILE.** 200,000 particles, 3 Gyr, steps of 3 Myr, live and twin from the same start.

| item | limit | live, 200,000 | twin, 200,000 | live, 50,000 | twin, 50,000 |
|---|---|---|---|---|---|
| (i) energy error / kinetic energy, largest | 3e-2 | 2.2e-4 | 3e-5 | 2.5e-3 | 4e-5 |
| (ii) centre of mass, mean drift | 0.59 km/s | 0.007 | 0.002 | 0.007 | 0.003 |
| (ii) densest place, mean drift | 0.59 km/s | 0.024 | 0.008 | 0.019 | 0.014 |
| (iii) end's curve against the law's, 1 to 5 lengths, rms: from the pull | 5 per cent | 0.05 | 0.08 | 0.14 | 0.06 |
| (iii) from the stars' motion, put right for random speeds | 5 per cent | 0.8 | 0.7 | 0.7 | 0.7 |
| (iii) plain mean speed, not put right | 5 per cent | 3.2 | 3.1 | 3.1 | 3.1 |
| (iv) mass in lumps beyond 1 length, end (largest at any look) | 2 per cent | 0.02 (0.06) | 0 | 0.3 (0.6) | 0 |
| (v) thickness at 2 lengths, kpc rms, start to end | growth at most 1.5 x twin's | 0.2709 to 0.2763 | 0.2709 to 0.2760 | 0.2704 to 0.2762 | 0.2704 to 0.2765 |
| (v) growth, live over twin | 1.5 | 1.06 | | 0.94 | |

Speed curve at 1, 2, 3, 4, 5 lengths: 45.3, 58.0, 62.0, 63.0, 62.9 km/s at the start, 45.0, 57.9, 61.9, 63.0, 63.0 at the end. The thickness growth is only 2 per cent in both runs; the end values are means of the last 15 looks (+- 0.0004 kpc, +- 0.001 with 50,000).

**How.** Exponential disc, 1e9 Msun, length 1.5 kpc, cut at 6 lengths, sech^2 height 0.3 kpc (my choice), all stars, no gas. Toomre Q (ordinary G) 1.57, 1.51, 1.66, 2.02 at 1, 2, 3, 4 lengths. Grid 141 x 141 x 41 cells of 0.15 kpc, with coarser grids for larger sizes.
62 sizes from 0.18 kpc to 400 kpc, evenly in ln s (step 0.25). Every maximum at every size is placed exactly (Newton steps on the exact blurred sums), and density, all curvatures and the shift of the maximum enter the potential. Forces are the exact slope of the gridded U. Ordinary gravity uses the same sizes, so it is softened below 0.18 kpc.
The twin keeps the start's extra potential fixed in space; its ordinary gravity is live.

**Checks before the runs** (`rp_Btest.out`): work of the forces against the fall of U: 1.000 (ordinary) and 1.0002 (extra) for a moving lump and for a stretch of a lumpy disc, 0.99 to 1.00 for random pushes; with the shift term left out it is 18 per cent off.
One ball against the one-body law: extra pull within 0.1 per cent beyond 1 kpc and 1.1 per cent inside; round disc against `one_peak`: 0.04 per cent rms. Two balls: within 0.6 per cent at 1 and 1.6 kpc, but 13 per cent too strong at 3 kpc, where the second peak is dying (see the limits).

**A first try was thrown away.** Its coarse grids were too rough: they gave the whole galaxy a small false push (about 0.2 per cent of the pull inside it). The centre moved at up to 5 km/s and by 1.5 Gyr the galaxy had hit the edge of the box, where energy broke too. By the letter that run fails (i) and (ii).
I judged it a program error, not the law, because the law's U does not care where the grid is, and the false push fell from 3.2 to 0.006 (km/s)^2 per kpc (at other places on the grid from 1.6-5.3 to 0.02-0.03) when only the grids were made finer. The record is kept as `rp_B2_live_200k_FIRST_TRY_centre_ran_off.jsonl`. No other setting was changed.

**What the frozen items do not ask.**

- **No bar.** The two-armed wave stays at the noise (0.01 or less with 200,000) at every radius in both runs. The same program does make a strong bar and arms when it should: ordinary gravity alone, Q near 1, gives waves of 0.4 to 0.7 and lumps of up to 17 per cent (side run, 50,000).
- **A slight lopsidedness that the twin does not show.** The one-sided wave between 1 and 3 lengths averages 0.015 to 0.02 live and 0.006 to 0.008 in the twin, and the densest place strays up to 0.08 kpc from the centre of mass (twin 0.04). It does not grow over 3 Gyr, and it is about twice as large with a quarter of the particles, so it looks like particle noise that the law amplifies. The extra pull follows the peak, so it cannot hold the middle in place as the fixed one does.
- **A colder start (Q near 0.7, side run, 50,000) goes lopsided, not barred.** Its one-sided wave reaches about 0.1 in the first 900 Myr and then eases to about 0.05 as the disc warms itself; the two-armed wave stays near 0.02. The densest place strays up to 0.31 kpc from the centre of mass. Lumps stay under 1 per cent. It does not break up.
- **Small clumps at the edge.** All live lumps lie beyond 4 lengths, where there are few particles; the twin has none. A lone particle is its own peak and pulls with the full weak-field law, so few-particle clumps bind. The share falls from 0.3 to 0.02 per cent with four times the particles, so it is mostly particle noise. The number of peaks doubles during the run (329 to 681).

**Limits.** Sizes under 0.18 kpc carry no extra pull and gravity is soft there. A dying peak is switched off smoothly over D of about 0.02, and sizes are sampled, not split at each death as in A. That makes the pull of a strong second peak wrong by up to about 13 per cent at the moment it dies.
It averages out in the energy and there is no such second body in B2, but it would matter for part C. The start is quiet and round, and nothing disturbs the galaxy; B2 says the law does not break a settled small disc by itself. No gas, one start, one seed, canonical only. B1, B3 and C were not done.

## Not done

- Of test B only B2 was repeated, canonical only (added after the first report). B1, B3 and the meeting of two galaxies (C) were not.
- The stated case of A is two balls; three balls, equal masses and a head-on pass were not run.
- No Andromeda or other outside matter. In this law outside matter changes where peaks merge at sizes of hundreds of kpc; stars at 40-120 kpc should feel little of it, but this was not computed.
- The Milky Way is round and rigid, the Clouds one rigid ball that loses no mass. No survey footprint, no Sagittarius stream, no star-by-star errors.
- The published measurements were taken from RFX1's tables, not read again.
- The start one turn earlier (canonical) has star noise of 3.8 km/s and says little beyond "still far below 24".

## Files

`rp_core.c` (build: `cc -O3 -ffast-math -fno-finite-math-only -shared -fPIC -o rp_core.so rp_core.c`), `rp_lib.py`, `rp_mass.py`, `rp_check.py/.out`, `rp_A.py/.out`, `rp_D.py`, `rp_queue.sh`, `parts/*.json` (one per run), `rp_table.py` -> `rp_D.out`, `rp_window.py/.out`.

B2: `rp_B.c` (build: `cc -O3 -ffast-math -shared -fPIC -o rp_B.so rp_B.c`), `rp_Blib.py`, `rp_Btest.py/.out`, `rp_B2.py`, `rp_B2_*.jsonl` (a look every 51 Myr), `rp_Bcurve.py/.out`, `rp_Bgrade.py/.out`, `rp_Bshow.py` -> `rp_B2.out`. Star snapshots were kept outside the repository.
