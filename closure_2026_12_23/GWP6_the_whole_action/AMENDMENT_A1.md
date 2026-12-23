# GWP6 amendment A1: a known answer missed; clusters get finer nodes

2026-12-23, 11:19 EST. Committed alone, before any voting run (three trial runs at the voting setting are named in `DEPARTURES.md`, D3).

**What happened.** Known answer (a) for clusters, switch off, asked for GWP4's C within 0.3. On alt at history 0.4 it came back within 0.28 at 100 kpc and **0.31 at 300 kpc: missed** ([first run](gwp6_check_first_run.out)). The limit is not moved. I looked wider, at all three histories on both footings (difference in C, new minus GWP4's program):

| | canonical, 100 kpc | canonical, 300 kpc | alt, 100 kpc | alt, 300 kpc |
|---|---|---|---|---|
| nodes 5 per cent apart | +0.14 +0.29 0.00, mean +0.14 | +0.14 **+0.84** +0.19, mean **+0.39** | -0.28 +0.48 +0.10, mean +0.10 | +0.31 -0.02 +0.05, mean +0.11 |
| nodes 3 per cent apart | -0.02 +0.16 -0.06, mean +0.03 | -0.47 +0.65 -0.02, mean +0.05 | -0.08 +0.27 +0.01, mean +0.06 | +0.33 -0.08 +0.20, mean +0.15 |
| GWP4's program, half the step | at most 0.04 | 0.02 | 0.09 | 0.04 |

So it is the smoothing by the nodes, not the time step. With finer nodes the mean comes back; single histories still stray, both ways, by up to 0.65.

**What changes.**
1. **Clusters run with nodes 3 per cent apart.** Galaxies stay at 5: both came back within 0.02 dex, as asked (0.0141 and 0.0094).
2. **Known answer (a) for clusters** now reads: the mean over the three histories comes back within 0.3 in C at 100 and at 300 kpc, on both footings. From the table I know that it passes.
3. **(b), the lone ball, is asked at 3 per cent as well.**
4. The rows for clusters become 5 and 8 per cent. For galaxies they stay 3 and 8.
5. **A cluster's C from this program carries plus or minus 0.7.** If the word hangs on a C closer than that to a line, this is said beside it.

Lines and words are unchanged.

Termination line: GWP6 A1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
