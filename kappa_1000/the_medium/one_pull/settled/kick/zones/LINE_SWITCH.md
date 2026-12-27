# Does a quicker switch let galaxies keep their zones? Lines, written before the new runs (27 December 2026)

**Question.** [The zones page](README.md) left one way out open. With the switch at 20 million years a galaxy loses its zone in a cluster. With 2 or 0.2 million years program one said the zone follows the galaxy, program two said it does not.

## What came first: program one was wrong

[dragged.py](dragged.py) runs program one's own lines for moving the switch q, with one change: no new place may ever light. A zone whose places stand still must then be left behind whole. **It is not** ([dragged.out](dragged.out)): with 2 million years 0.85 to 0.98 of the zone of 1e11 Msun and more travels with the galaxy, with 0.2 million 0.85 to 0.98 at every mass.

- **Why.** q sat on a grid that moves with the galaxy, and each step mixed neighbouring cells. A step shorter than half a cell leaves an edge cell more than half on, and a quick switch then fills it up again. So the grid carried the zone.
- **At 20 million years it dragged too,** less: 0.31 of the zone of 10^11.5 Msun is still there at 3 Mpc where nothing should be. Yesterday's main row of program one is therefore too kind, and is run again here.
- Program two has no such fault (its places stand still), but it puts the pull together place by place instead of solving for it. Neither can be used as it is.

## Two new programs

| | places | pull |
|---|---|---|
| **one, mended** (`rest_one.py`) | stand still on a fixed grid in the cluster, each with its own q; nothing is ever mixed | yesterday's solver, fed with exact cell averages |
| **two, new** (`rest_two.py`) | stand still, other grid, other cluster and other galaxy shape (those of `second_zones.py`) | solved too, another way: round shells and Legendre polynomials about the galaxy |

Both: straight fall from rest at 5 Mpc. The rule is that of [LINE_ZONES.md](LINE_ZONES.md), points 1 to 6, unchanged: kick 300, the same price, on stays on.

**Known answers, both programs, before any row counts:** (a) nothing may light: the zone stays behind, to 0.02; (b) alone: the law inside, ordinary gravity outside, to 3 per cent; (c) law off beside a cluster: ordinary gravity, to 2 per cent; (d) a lit ball without a galaxy in an even pull E, of which g_c is cold: the pull inside is even and equals (3E - g_c)/(2 + m), m = A/(a0 + A), exactly; to 3 per cent; (e) the two solvers on the same still picture: to 0.02 dex at the four radii.

## Runs

Switch times 20, 2 and 0.2 million years and **at once** (a place that can pay lights in the same step). At once is the kindest any switch can be. Four masses, both footings, both programs.

## Lines (canonical and alt, never pooled)

| | number | word |
|---|---|---|
| **Z1, the cluster** | as before | SAFE under 0.40, STRAINED to 0.64, NOT SAFE above |
| **Z2, early galaxies** | as before: pull at the half-light radius, 2 to 1 Mpc from the centre, against +0.005 +- 0.03 dex | PASS within 2 errors, STRAINED to 3, FAIL beyond |
| **Z3, gas discs** | change of log line width of the 52 discs in clusters with hot gas, forecast from the run's own pull at the half-light radius, 10, 20, 30 kpc (`discs.py`, by_run), three in four really inside, against +0.001 +- 0.022 | the same |

- **IT SAVES THEM** on a footing: at one and the same switch time Z1 SAFE, Z2 and Z3 PASS, in both programs.
- **NO SWITCH IS QUICK ENOUGH:** even at once Z2 or Z3 FAILS, in both programs, and no slower one passes all three.
- **STRAINED:** anything between, where the programs agree.
- **CANNOT TELL:** the two programs give different words, or their pulls at once differ by more than 0.05 dex at the half-light radius or 0.10 at 10, 20 or 30 kpc (mean of 10^10.5, 1e11, 10^11.5).
- **FRAGILE** if a row changes the word (rows at once): kick 200 and 350; clusters of 1e14 and 10^14.5; speeds 0.7 and 1.4 times; as much cold matter back as if the law had never been on; none back; one in two discs really inside; steps and places twice as fine.
- **Beside, no vote:** does a quicker switch leave lone galaxies and clusters as they were (`kick.c` with 2 and 0.2 million years)?

## Not blind

I know all of yesterday's numbers, the 52 discs and program two's old answer (a little of the middle follows, -0.03 dex at the half-light radius, -0.28 at 20 kpc). A rescue would be a repair after the failure in any case, and could at most be called open, not adopted.

**Expected:** NO SWITCH IS QUICK ENOUGH 0.65, STRAINED 0.2, SAVES 0.05, CANNOT TELL 0.1.

Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.
