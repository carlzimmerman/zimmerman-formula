# WFI1: does the extra mass follow what a galaxy has gathered, or what kind of galaxy it is?

Frozen 2026-12-22, committed alone before any program of the lane is in the repository and before any real companion speed was looked at for this question. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings (canonical, alt) never pooled. "Cold" means cold dark energy, never a particle.

## The question

Under the law, blue galaxies need nothing beyond the matter seen in them. Red galaxies need 2.3 to 3 times their stars (RBS1), groups about twice the law (FLP1), clusters more still. Two answers are open:

- **IN**: the extra mass follows what has fallen in. Red galaxies need more because they gathered more and hold little of it. Then a blue galaxy that gathered as much as a red one needs as much.
- **KIND**: it goes with the kind of galaxy. Blue ones stay on the law with the matter they hold, however much they gathered.

The tally of what fell in is the company a galaxy keeps: the number K of companions above a fixed star mass. So: **at the same company and the same star mass, do companions of blue galaxies move as fast as companions of red ones?**

Standard cosmology expects IN. An IN outcome therefore does not favour the law. A KIND outcome would be something standard cosmology does not expect.

## Known before freezing

- RBS1 (same catalogue): star masses needed round LONE hosts, red 2.68 / 2.25, blue 1.05 / 0.88 (canonical / alt); round hosts that are only the brightest within 1 Mpc, red 4.24 / 3.57, blue 1.43 / 1.20. Its blue hosts were never compared with red ones of the same company. The second pair of numbers leans toward KIND, but blue galaxies have less company, so it does not decide.
- From the real catalogue only counts were read for this lane: hosts, companions per host, colours, completeness. No speed was printed, binned or fitted; speeds served only as a window (within 1500 or 3000 km/s).
- All forecasts below come from the simulated catalogue. The recipe was chosen there, for power and for safety against wrong centres.
- Literature: red primaries have up to 2 to 3 times more satellites than blue ones of the same star mass, with speeds at most 20 per cent apart (arXiv:1203.0009); red and blue hosts in weak lensing and satellite motion (1003.3203, 1811.03596). No paper was found that compares speeds at the same company.

## Data

DESI DR1 BGS group catalogue v1.0 (its groups and halo masses are not used), galaxies with Z_ASSIGNED_FLAG 0 or -1. Distances: flat, H0 70, matter 0.3. Simulated catalogue: UniverseMachine DR1 on Bolshoi-Planck, z 0.19, three lines of sight, 80 per cent of galaxies kept at random as "measured".

## Selection, the same in both

- Two samples, never sharing a host. **Near**: z 0.02 to 0.09, companions with LOGMSTAR above 9.5 (simulation 9.8). **Far**: z 0.09 to 0.15, companions above 10.0 (simulation 10.25). The simulation's cuts are the ones that give the real companion counts and the real floor for both colours.
- Hosts: log star mass 10.7 to 11.4; no measured galaxy within 1 Mpc and 1500 km/s heavier than the host minus 0.15 dex; no unmeasured target brighter than the host within 300 kpc. Blue: QUIESCENT 0. In the simulation blue is the share with the highest star formation per star mass, the share being the real one.
- Company K: companions at 30 to 500 kpc within 1500 km/s. Three bins: 1, 2, 3 or more. Six comparisons in all.
- Speeds: companions at 30 to 300 kpc within 1500 km/s. Fit: a Gaussian on a flat floor, both free, 20 km/s bins (100 above 1000). Hosts of either colour are weighted to the real blue hosts' mix of company (1, 2, 3, 4-5, 6-8, 9+) and star mass (0.1 dex).
- Real numbers of hosts, blue / red: near 664 / 1944, 232 / 989, 155 / 1113; far 1690 / 5109, 408 / 1862, 207 / 1340.

## The scale

r = ln(width blue / width red) in each of the six comparisons, with 300 draws of hosts for its error. The simulation gives for each two lines: IN (its own speeds) and KIND, where companions in the halo of a blue host get speeds scaled by sqrt(law mass / simulated mass) at their own distance, the law fed by N star masses of the host plus the companions' stars. **N 2.0** is the generous line (stars, cold gas, hot gas up to 0.85); **N 1.15** the plain one (stars and cold gas).

One number per footing: **x = 0 on the KIND line with N 2.0, x = 1 on the IN line**, least squares over the six, errors = draws of real hosts and of simulated hosts added in squares. x' is the same with the N 1.15 line as zero.

Forecast: error of x 0.23 canonical, 0.28 alt; of x' 0.14.

| word, for each footing | when |
|---|---|
| **FOLLOWS WHAT FELL IN** | x - 2 err > 0 and x - 2 err < 1 < x + 2 err |
| **FOLLOWS THE KIND** | x + 2 err < 1, x - 2 err < 0 and x' + 2 err' > 0 |
| **BETWEEN THE TWO** | x - 2 err > 0 and x + 2 err < 1 |
| **CANNOT TELL** | both 0 and 1 inside x +- 2 err |
| **MORE THAN WHAT FELL IN** / **LESS THAN THE LAW** | x - 2 err > 1 / x' + 2 err' < 0 |

If the six do not fit one x (chance below 1 per cent), LINES DO NOT FIT is added. NOT EVALUABLE if a check fails.

## Checks

1. The fit gives back widths of 120, 200 and 350 km/s planted on a 15 per cent floor, with the real pair numbers, within 3 per cent on average.
2. Twins: catalogues of the real size drawn from the simulation, 60 each. IN gets its word in at least 80 per cent and the opposite word in at most 5; the same for KIND with N 2.0.
3. Real labels shuffled within company and star mass: the mean x-scale ratio r is zero within 3 errors of the mean (100 draws).
4. Speeds outside the window (1500 to 3000 km/s) and the fitted floor are printed side by side for both colours. No line; if they differ between the colours by more than a third it is said in the result.

## Rows that can make the word FRAGILE

FRAGILE if any row gives the opposite word (IN against KIND). Rows with a weaker word are listed. Blue in the simulation set by halo mass at fixed star mass, strength 0.4 and 0.6 (they bracket the real ratio of company, blue over red, 0.41 near and 0.45 far; the simulation's own colours give 0.49 and 0.45); margin 0 and 0.3 dex; pairs to 200 and 500 kpc; window 1000 km/s; companions by brightness (M_r -18 / -19.2, simulation 9.6 / 10.2); purer colours (blue also g-r below 0.80, red also above 0.85); blue star masses 0.15 dex up and down; blue hosts with a red companion within 0.7 dex dropped; flag 0 only; simulation's companion cut 0.1 dex up and down; near alone; far alone.

## Also printed, no word

- **The need in star masses N at each company, for each colour**: the simulated hosts of that colour and company put on the law with N star masses; the N whose width is the measured one; both footings.
- The same reading of the IN world, as a forecast of how N climbs when the mass is what fell in.

## After the main run

A second program written from this file alone, by an agent that does not see the result. If the words differ, both are given.

Termination line: WFI1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
