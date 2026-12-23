# Blind repeat of SYN24 (return time of a disturbed halo)

Write your own program and forecast the drift of the Milky Way's disc for return times tau = 0.3, 1 and 3 Gyr on both footings, from the frozen rules only.

**Read:** `../../FROZEN_CRITERIA_SYN24.md` (the model, checks), `../../FROZEN_CRITERIA_SYN23.md` (halos, start, stars, measurement) and `../../SYN23_drift_with_halo/repeat/BRIEF.md` (inputs, files with the halo functions, constants, definition of the fit; ignore its list of rows). You may reuse the halo tables that repeat made: `../../SYN23_drift_with_halo/repeat/rp_halo_tables.npz` and `rp_halo_tables.py`.

**Do not open:** any `syn23_*.py`, `syn23_*.c`, `syn24_*.py`, any `parts/` folder of SYN23 or SYN24 outside your own, any `RESULT.md` or `DEPARTURES.md` of SYN23 or SYN24.

**Speed.** The processor of this machine is overloaded. The graphics chip is not, and `mlx.core` (0.31) is installed: a few hundred thousand tracers with a multipole or grid solver step in about 10 ms there. Use at most two processes at once. Nothing may be installed or downloaded.

**Starting speeds.** Solve for the speed distribution so that the density comes back (plain Eddington with a sharp outer edge is a few per cent off near the edge). Give every tracer a mirror image, so that a lone disc gets no kick.

**The return, exactly.** In a step h each tracer goes home with the chance 1 - exp(-h/tau): place = (its galaxy's centre) + (its first place, turned at random), speed = (its galaxy's speed) + (its first speed, turned the same way). The ordinary matter of that galaxy moves by the opposite of the centre-of-mass change and takes the opposite momentum. The disc's speed in the measurement is the rate at which its place changes, that shift included.

**Search** the start (distance at rest in the radial direction, sideways speed) so that at 49.08 kpc after the first closest pass both speeds are within 4 km/s of 68.2 (outward) and 312.7 (sideways). With few tracers each run's speeds are uncertain by some km/s; fit straight lines through several runs.

**Checks of your own:** a lone galaxy for 3 Gyr with tau = 1 Gyr (drift below 1.5 km/s, mass inside 20, 50, 100, 200 kpc within 4 per cent); very long tau equal to a run without the return; momentum and centre of mass kept.

**Also** compute tau_up of the rules (upper limit) with your own few lines, both footings, and print it.

**Hand back** (short): a table footing x tau with the drift in the 40 to 120 kpc fit, the plain fit (only a free turning taken off), its direction, how far off the start was; your free-end drift; the checks; tau_up; anything in the rules that was unclear or that you think is wrong. Write `RESULT_REPEAT.md` and your programs here, outputs to `parts/` here. No commits, no edits elsewhere, no home paths or user names in files. Footings never pooled. kappa = 1/2 is FITTED. Cold dark energy, never a particle.
