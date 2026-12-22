# KTG1 FROZEN CRITERIA: two of our Milky Way readings, tried on galaxies whose true pull is known

2026-12-22. Committed alone, before any program and before any star's speed in these catalogues was read. Information only; adopts nothing; no gate word moves.
kappa = 1/2, 5.41 and L* FITTED. Footings canonical / alt never pooled. Cold dark energy is a gravitating component, not a particle.

## 0. Why
Two readings of the Milky Way carry weight in the record, and neither error bar holds anything for arms, warp, or a disc that has not settled:
1. **The outer step.** Speeds beyond 12 kpc against inside 11 kpc stand above form B by +11.1 +- 1.5 (Cepheids) and +10.8 +- 2.7 (giants) km/s on canonical, +10.2 +- 1.5 and +10.4 +- 2.7 on alt (MGR1 section 3).
   No allowed model follows it, halo included. MGR1 says of its own errors that they "hold nothing for structure in the disc".
2. **The pull toward the disc** 1.1 kpc above the Sun, 66.4 +- 2.2 Msun/pc^2 (as K_z over 2 pi G). It fails SYN18's action (80.8 / 86.4) and BLW's plain window law (85.1 / 91.4), and excludes form B's exact-field reading on alt (75.0; canonical 70.8).
arXiv:2612.13932 (ClearPotential Collaboration, 8 December 2026) publishes star catalogues drawn from two simulated galaxies, h277 (calm) and m12i (restless), and its web page adds a third, an exact settled model (agama).
Steady-state star dynamics uses only "stars move in a pull"; it does not ask what makes the pull. So these galaxies test the METHOD on either side of the argument. **They are no evidence for or against form B**, whatever comes out, and the halos in them are not taken as real.

## 1. Known before this freeze
The paper and its web page (h277 "still rings", bending waves about 10 km/s; m12i "hot, warped and lopsided", mean vertical motion up to 20 km/s in its warp; agama settled and round, V_c(R0) = 242 km/s), the column list, file sizes, and the
header lines of m12i's published pull tables. No speed, no density, no V_c of h277 or m12i was looked at. I expect m12i to scatter a lot and h277 a little; that expectation is not a result.

## 2. Data
- Dust-free, error-free views, whole galaxy: random chunks (seed 20261222), 4 of h277, 4 of m12i, 3 of agama. Any chunk is a fair random draw (the authors' statement). Read over the web, needed columns only; nothing of it enters the repository but derived tables.
- True pull of **m12i**: the FIRE-2 public release's own potential tables at the last snapshot (Arora et al.), round-averaged parts `600.bar.axi_4.coef_cylsp_DR` + `600.dark.axi_4.coef_mul_DR`. True V_c^2 = R dPhi/dR in the plane; true K_z = dPhi/dz at 1.1 kpc.
- True pull of **h277**: needs its 2.3 GB snapshot, not fetched. Here h277 is measured against **its own average over all directions**. That sees every error that changes with direction and misses one that is the same all round; m12i measures how large the missed part is there.
- Position and speed from the true columns with the authors' solar position (-8.122, 0, 0.0208) kpc; the solar velocity is fixed by demanding that stars within 1 kpc of the centre stand still on average.
- **Young** stars (stand-in for Cepheids): logTe > 4.0, logg > 3.0, M_G < 1, |z| < 0.5 kpc (or 6 per cent of R). **Old** stars (stand-in for giants): logTe < 3.72, logg < 3.5, M_G < 3, |z| < 1 kpc or |z|/R < tan 6 deg, |v_z| < 100 km/s, v_phi > 0. Both are bright enough to be complete to 26 kpc.

## 3. Test 1, the outer step
Twelve viewing directions 30 degrees apart. In each, stars within 30 degrees, rings of 1 kpc. V^2 = <v_phi^2> - <v_R^2> (1 + dln nu/dlnR + dln<v_R^2>/dlnR), slopes from the same stars and the same window over 7 to 18 kpc (ln nu a parabola in R, ln<v_R^2> a line).
**Step** = mean of (V - V_true) over rings 12 to 16 minus the same over rings 8, 9, 10. s = rms of the twelve steps, bootstrap noise taken off.
**Restlessness** = rms of the mean in-and-out motion in cells of 1 kpc x 20 degrees, 12 to 18 kpc, noise off (NCM1's T3). Milky Way: 9.0 (Cepheids), 4.4 km/s (giants). s_scaled = s x (Milky Way / this galaxy).
Z = 11.1 / sqrt(1.5^2 + s^2) canonical, 10.2 on alt (young); 10.8 and 10.4 with 2.7 (old).
**Word per footing, from the young stars, over four numbers (two galaxies, s and s_scaled):** all Z >= 3: STRUCTURE DOES NOT MAKE THE STEP. All Z < 2: STRUCTURE CAN MAKE THE STEP. Else DEPENDS ON THE GALAXY. The old stars are printed beside it and change no word.
Also printed: how many of the twelve steps reach the measured size with the right sign; the same in windows of 60 degrees each side; how often young and old agree to 3 km/s when the step is large.

## 4. Test 2, the pull toward the disc
Twelve places at R = 8.2 kpc, 30 degrees apart; stars within 1 kpc in R and 15 degrees. All red stars with logg < 3.5, logTe < 3.72, M_G < 3. Heights from the window's own middle plane (median z of stars within 1 kpc).
Each side apart: ln nu a parabola and the spread sigma_z^2 a line in height, 0.5 to 2.0 kpc in bins of 0.1; K_z = -(1/nu) d(nu sigma_z^2)/dz - (1/(R nu)) d(R nu sigma_Rz)/dR at 1.1 kpc, radial slope of the last term from the whole ring. Mean of the two sides.
s_K = rms of K_z / K_true - 1 over the twelve places, bootstrap noise off (h277: against its ring average).
New distance d = (x - 66.4) / sqrt(2.2^2 + (66.4 s_K)^2) for x of section 0. The lanes' line is d >= 3.
**Word per law and footing:** STILL FAILS if d >= 3 with both galaxies' s_K; NO LONGER FAILS if d < 3 with both; else DEPENDS ON THE GALAXY. (No scaling: the Milky Way has no measured counterpart in the record.)
Beside it, no word: a wider window (2 kpc, 30 degrees).

## 5. Checks, each able to fail
- KA1 a disc of my own with known round pull (stars drawn from a settled sheet): K_z back within 3 per cent, V within 2 km/s.
- KA2 agama: rms of the twelve steps at most 2 km/s; V at 8.2 kpc within 4 km/s of 242; rms of K_z over the places at most 4 per cent. A test whose KA2 part fails gives NO WORD.
- KA3 frame: mean velocity at the centre below 5 km/s after the fix, disc turning the same way in all directions.
- KA4 m12i's tables: my derivative of Phi against the tables' own dPhi/dR to 0.5 per cent.
- M1 plant +11 km/s in v_phi beyond 12 kpc: the step rises by 11 +- 1.5. M2 raise v_z by 10 per cent: K_z rises by 21 +- 4 per cent.

## 6. Limits stated in advance
Two galaxies are two, not a population. Neither is the Milky Way. No measuring errors, no dust, no crowding are in the views used, so this is the error from structure alone. The network that draws the stars may smooth fine arms, which would make s too small.
The authors call the files preliminary and ask to be spoken to before use in a paper or talk: nothing here goes into a deposit or a post before that is done.
