# PKW1 notes, written before any number of this lane

2026-12-22. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (1.1312e-10) are never pooled.

## What was opened and what was not
- Opened: section 1 and this lane's own paragraph of `../FROZEN_CRITERIA.md`, printed with the two commands given in the task; the programs of SPD1, QMD1, QX8, QX4 (`aqual.py`), PSR1 (`psr1_field.py`), RKZ2, CFG553, MWB1, LFL1, MGR1, and RKZ2's and MGR1's results.
- Not opened: `../quick_look/`, section 2 of the criteria, anything in the BLW folder, any SYN18 file, and no commit of those folders.
- **Not fully blind.** The title of the commit that froze the criteria (48fb1c0ec4) was in the list of recent commits shown to this session at its start. It says in words that the quick look passes G10a on both footings and G10b on alt only, that a plain window law failed on the pull toward the disc at the Sun, and that m = 3 was picked by hand. No value was seen. The task itself says that m = 3 is the main member.

## Method
1. **The potential.** With L = Lap rho_s and F(rho, L, s) = rho^2 [1 + e(u) w(c)], Phi = -2 pi G Int ds exp(s Lap/2) [ F_rho + Lap F_L ]. The first term is Newton exactly. For the added term F_rho = rho [(2e + u e') w - e c w'], F_L = -(s/3) rho e w'.
2. **e(u).** For e = u^-p a point mass gives an added pull g_N K(p) y^-p with y = g_N/a0; K(p) is one integral over x = r/sqrt(s) from 0 to sqrt(3) with a Kummer function. The wanted added pull is h(y) = g/g_N - 1 with h (1 + h) = 1/y, whose Mellin transform is H(p) = Gamma(1-p) Gamma(2p-1) / (p Gamma(p)) for 1/2 < Re p < 1. Then e(u) is the inverse Mellin transform of H/K. This is a solution, not a fit. If K has a zero in the strip, or H/K does not fall off, that is reported.
   Checks: direct sums over windows for a point mass, g_N/a0 = 1e-5 to 1e3, line 1e-3; a small ball seen by the disc program from outside, and a Gaussian lump against a separate round program inside.
3. **Discs.** Own program. The baryons are QX8's: stellar disc (exponential in height, 0.196 Rd^0.633), gas annuli (sech^2, 0.15 kpc, weights by QX8's own fit), bulge as round shells. QX8's mass arrays hold the upper half only; the full mass is used here and compared with the catalogue. Each part is smoothed with exact Gaussian kernels (Bessel in the plane, error functions in height), so the density and its Laplacian have no finite differences. The second smoothing is applied to the pull itself, at the data radii, in the plane. Windows are summed on an even grid in ln sqrt(s) from well below the disc's thickness to far beyond the galaxy.
   Known answers, on real galaxies: e = 1 with w = 1 must return Newton's pull; e = 1 with w = c (no cut) must return exactly Newton/3.
   Grid error: everything doubled (nodes, windows, and QX8's own grid to 240 x 72) on every 15th galaxy (12 galaxies); line 0.005 dex at 95 per cent of the radii.
4. **Grade.** T = log10[(g_N + added)/law(g_N)] at QX8's five star-mass nodes, g_N from QX8's solver as in QMD1, then SPD1's `grade_set`, LINE_S 0.0660 with median U 0.50 to 0.80 (G10a) and LINE_T 0.15 (G10b). Control first: AQUAL parts and algebraic law through the same grader.
5. **The Sun.** Same program on the census densities of `psr1_field.census_density` (four halo-free rows), K_z(8.122, 1.1 kpc)/(2 pi G) against 66.4 +- 2.2. RKZ2's rule applied to this law's own band over the four rows: distance d of 66.4 from the band in units of 2.2; d >= 3 is a FAIL. This law has one field, so there is no bracket of readings. The z of each row and the number beyond 3 are printed beside it. Newton from the same program is compared with RKZ2's table.
6. **Milky Way curve.** Baryons as in the sealed rows: McMillan's stars times five scales, plus gas. The law's curve takes the place of form B's sealed RM-v curve in the scorers' memory, nothing else changes, and `g12_rule.py`'s votes are taken on the published DR4 measurements, with Brooks et al. (cut 1, as SWP1 voted) included because Carl's decision of 22 December counts it. The word without Brooks is printed beside it.
7. **Word, per footing.** FAILS AT (names) if G10a, the Sun or G12 reads FAILS. Otherwise DISCS AND SUN FIT if G10b also passes, G10a AND SUN ONLY if it does not. NOT DECIDED at G12 is not a fail and is said. If only G12 fails, the word from discs and Sun alone is printed as well.
8. **Mutation.** e(u) times 1 - (1/3)/(1 + u), which is 2/3 at small u. It must break the point-mass check and the SPARC grade must move; the program exits 1.
9. m = 3 is the main member, m = 4 and m = 0 are beside it, all with their own e(u).

Order: this file alone; then e(u) and known answers; then the 175 galaxies; then the Sun and the curve.

## Added during the work (after the known answers for e(u), before any galaxy)
A further folder was put off limits: `closure_2026_12_21/SYN_joins_and_outside_equations/SYN19_blind_repeat_of_PKW/`, its commits, and the git log of its parent folder. Nothing there had been opened or seen, and it stays closed.

## Leak, recorded when it happened
While the galaxy solves were running, and before this lane had looked at any grade or any number at the Sun, a project index loaded into this session by itself. It showed one SYN18 number: 80.8 / 86.4 Msun/pc^2 (canonical / alt) for the pull toward the disc at the Sun, for an action that is described there as the law on each size separately. It also said in words that plain windows fail the Sun and the lenses and that the peaked form with m = 3 passes G10a in a quick look. No number for m = 3 or m = 4 was shown. By then e(u), its checks, `disc.py`, `sparc.py`, `mw.py`, `grade.py` and all lines were written, and the solves had started; any later change to them is listed in DEPARTURES.md. The number may correspond to this lane's m = 0 row, so that row is not blind at the Sun.
The whole folder `closure_2026_12_21/SYN_joins_and_outside_equations/` is now off limits; nothing in it was opened.
