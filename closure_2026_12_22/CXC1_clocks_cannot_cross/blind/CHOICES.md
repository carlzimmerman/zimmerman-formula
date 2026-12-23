# CXC1 blind program: choices written before any voting run

Method: three-dimensional smoothed particle hydrodynamics (SPH), own gravity on a zero-padded mesh, graphics processor, single precision. No other file of this lane was opened.

1. **Lens mass inside 300 kpc** = mass in the cylinder of 300 kpc radius (what a lens map gives), clock and gas together. Main halo gas core 150 kpc, second 100 kpc; MACS: 2.5e14 is the first (150 kpc), 2.6e14 the second.
2. **Gas mass** = 0.17 of the clock's total mass, all inside 1 Mpc, also when the clock ends at 0.5 Mpc.
3. **Balance:** h(r) = Phi(R) - Phi(r) in the common well of clock and gas; solved by iteration. Then each halo is settled on the mesh with friction for 120 steps before the start (removes lattice noise), the pressure constant of each particle kept.
4. **Edges touching:** the outermost edge counts, max(R, 1 Mpc), since the gas reaches 1 Mpc. Distance along x at the start = twice that; b is added sideways (y).
5. **Fall from infinity:** relative speed sqrt(2 G Mtot / D), pointed along x.
6. **Clock:** P = K rho^(1+1/n), K fixed for each particle and for each halo its own. Artificial viscosity alpha 1, beta 2 with a shear switch; the heat is thrown away in the voting runs. Gas: gamma 5/3, shock heat kept, no cooling. Clock and gas feel each other only through gravity.
7. **Particles:** about 65,500 for both clocks and 32,800 for the gas in both; 45 neighbours; smoothing length = half the kernel's reach. Mesh 192^3 (padded to 384^3). Resolution is printed for each run.
8. **Galaxy** = test body at the centre of its halo, moved by the mesh pull.
9. **Maps:** looked at along z (orbit in the sky plane). Mass map and X-ray map (integral of rho^2 sqrt(T)) both smoothed by a Gaussian of sigma 50 kpc, pixels 10 kpc, peaks by parabola. Every local maximum above a tenth of the highest counts, in BOTH maps.
10. **Times:** a snapshot every 10 Myr. Passage = first closest approach of the galaxies. A run goes on until 1.5 Gyr after it or until the galaxies are 1.5 Mpc apart. All snapshots with 500 to 1000 kpc and both s >= 100 kpc count, also on the way back; the value of the first outbound stretch alone is given beside it. A run with no such snapshot gives no f and is said so.
11. **Control:** a twin is graded by the same statistic as a voting run (kindest mean f); its f and s at 720 kpc are printed too. A failed twin makes its own shape NOT EVALUABLE; for a shape without its own twin the nearest shape's twin stands in (0.5 uses n = 1; 1.5 needs both).
12. **Footings:** G times 1.15 or 1.18 everywhere, the halos standing in balance under the raised pull with the same masses. Remark made beforehand: this is an exact change of the clock's time unit, so f can change only by rounding and snapshot times.
13. **Sabotage:** the clock's pressure set to zero at the start of the collision; and a twin graded as a clock.
14. **FRAGILE:** if (a) to (d), as far as done, changes a shape's word. R = 0.35 belongs to (a).
15. **Twins:** speeds from the stated law; bodies drawn in opposite pairs so that the halo has no net motion.

**about 20:09, still before any voting run of this program:** AMENDMENT_A1.md was read and is followed. The control is judged on twins n = 1, R = 0.5 and n = 3, R = 0.5; the broad twin n = 1, R = 1.0 is printed without a vote. Beside the voted map a map smoothed by 100 kpc is read. Twins get 1,000,000 bodies in all.
Changes for speed (the machine is shared): mesh 160^3 (padded to 320^3); the pull is renewed every third step and held between; neighbour lists every third step with 10 per cent margin; 64,000 clock and 32,000 gas particles; before the passage a snapshot every 50 Myr, after it every 10 Myr.

**20:36:** first voting runs started (none before).

**20:48:** for n = 3 the smoothing length of the clock is kept at 15 kpc or more (the core of an R = 0.5 halo has a scale of about 70 kpc and the mesh cell is under 30 kpc); without this a run takes four times as many steps. No n = 3 run had started its collision. Settled halos are stored and used again.

**about 20:59, amendments A2 and A3 read and followed from here on.** A3 names some f values of the other program (n = 1: 0.95 to 1.05; with heavy galaxies 0.72 and 0.06; and so on), so from here on this program is not blind to those. Before that it had made: n = 1, R = 0.5, b = 300 without galaxy mass (smallest f 0.912, in partial/), and parts of n = 1, R = 1.0 and n = 3, R = 0.5 (broken off; in the latter the galaxies had come back to 339 kpc at most when it stopped). These are made anew with the second measure; n = 3 is left out as asked.
- **Galaxy mass:** a point on the mesh, so softened by about one cell (30 kpc); the halo is set up in balance with it (softening 30 kpc in the balance) and settled with it pinned at the centre. The frozen mass rule is kept by its letter: clock plus gas show the lens mass, the galaxy comes on top.
- **Second measure:** the galaxy enters the lens map as a point before the 50 kpc smoothing. Mean over a disc of 100 kpc radius in the smoothed map at the galaxy, minus the same at the X-ray peak nearest to that galaxy (the peak used for s). First halo = main (+0.31), second = small one (+0.18). Kinder unit = smaller chi2, taken for both halves together.
- **Same moment:** the harsher word at each snapshot, then the kindest snapshot. The snapshot shown is the one closest to WINDOW.
- **Not finite:** the shared graphics processor now and then returns an array of NaN; the program checks every third step, goes back to the last good state and repeats. The number of repeats is stored.

**about 21:12, a defect of this program found and mended.** The search for the smoothing length could run away for a single lone particle and then spoil a run (that, and not the graphics processor, was the "not finite" above). It now follows the mass inside the kernel, which always has a root. The two twins and n = 1, R = 0.5, b = 300 without galaxy mass ended before the repair without a non-finite step and are kept.

**about 21:22, CXC2_bullet_scene (frozen page and its amendment A1) read; its scene is done next by this program** (`cxc_run_scene.py`, `scene.py`, results in `runs_scene/`). Choices, before any such run:
- The start speed is a multiple of the free-fall speed, sought by the secant rule until the distance grows at 2,700 km/s within 5 per cent when it first passes 721 kpc after the closest passage (looked at every step). No scene if the galaxies turn back earlier.
- Gas peak of a galaxy = the X-ray peak nearest to it; f = lens peak distance over gas peak distance for each half; measured 0 +- 0.195 each. A gas lag below 100 kpc in either half = no scene.
- One mass unit for both halves, the kinder. Galaxies of 1.5e12 Msun are points softened by the mesh (about 30 kpc) in the map before the 50 kpc smoothing.
- Maps smoothed by 0 and 100 kpc and the gas read at 209 and 194 kpc are taken from the same run (peaks for the 0 kpc map from a 20 kpc smoothing, because of particle noise).

**22:12, what departs from the plan:** the clock run without pressure (check h) was stopped: the clock falls into two tiny lumps before the clusters meet (at 0.2 Gyr) and the program then crawls; what was made is in `runs_sabotage/`. n = 0.5, 1.5 and 3, the MACS masses, R = 0.35 and 1.5 and the higher start speed were not made. In `scene.py` a file mix-up between two runs that ended within one second (shock heat, finer cells) was found by comparing names and arguments; both are read from their own files.
