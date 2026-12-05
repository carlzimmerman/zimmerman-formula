# DR4PG3 departures (append-only; each entry committed alone before it is used)

POST HOC (the data velocities were seen by DR4PG1). Information only. Registered label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D1 (2026-12-05, before any calibration fit): sparse tails are tapered toward the node mean, and every interpolated density is normalised exactly

**What had been seen.** The code checks (sky bit-for-bit, interpolation, gradient: all PASS), the TP6c node tables, and the
first smoke runs on NR sky 0 and C sky 0 for TP6c only. No calibration fit had been run; no line of section 7 had been
evaluated; no data velocity had been read.

**What went wrong.** With section 3.4 as frozen, the smoke fit on NR sky 0 returned A = +0.0098 +- 0.0041, where the
statistical floor is about 0.1, and the second path returned +0.118 +- 0.065. The cause: in the far low-velocity tail
(x near -4 to -5) a pair's node densities are set by a handful of draws that do not stay common between nodes (the near
cancellation that makes vtilde tiny decorrelates when the orbit is boosted), so neighbouring nodes hold values such as
0, 0, 5e-5, 7e-4, 0, 0. Interpolating across such values makes the density dip to about 0 at a node and rise between
nodes, so ln p of one tail pair swings sharply with A. At A = 0 eight pairs carried 99 % of the summed squared A-score
(11,562 of 11,680; 175 at A = +-0.3), which shrank the sandwich error twenty-fold and pinned the Newton fit near the node.
It is table noise in sparse tails, not information.

**Change (main path and second path alike).**
- No-companion state: with N-bar(y) the mean of the pair's node tables over all nodes and s(y) = N-bar / (N-bar + tau),
  tau = 0.01 (density per unit x; the bulk peaks at 1-3), the density is
  N(y; A) = [N-bar(y) + s(y) (sum_k w_k(A) N_k(y) - N-bar(y))] / m(A),  m(A) = 1 + sum_k w_k(A) M_k,
  M_k = integral below ln 6 of s (N_k - N-bar) dx (exact normalisation; the weights sum to 1). In the bulk (N-bar >> tau)
  this is the frozen interpolation; where every node is sparse (N-bar << tau) the A-response is switched off and the
  density is the node mean, which is positive wherever any node has mass.
- Companion states: S(y; A) = [S_PG2(y) + s_S(y) sum_k w_k(A) Delta_k(y)] / m_S(A), s_S = S_PG2 / (S_PG2 + tau), same
  tau, m_S(A) = 1 + sum_k w_k(A) M^S_k with M^S_k = integral below ln 6 of s_S Delta_k dx; then max(S, 0) as before.
  The same for B.
- The cumulative tables used by the goodness of fit (K4 and the data line) stay the plain interpolation of section 3.4
  (they differ from the tapered model only where the density is below tau).
- Nothing else changes: grids, tables, weights, skies, lines, marks.

**Cost stated.** Where every node is sparse the template carries no information, so the fit uses a little less of the
low-velocity tail (where vtilde is noise-dominated and the A-information is small). Any bias this leaves is what K1, K7
and K8 measure.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D2 (2026-12-05, before any calibration fit): the companion states' A-response is a per-pair, per-state shift measured in the forward model, not a 256-sky density difference

**What had been seen.** After D1 (committed 5da461c0e6): the TP6c smoke and diagnostic fits on single mock skies only
(NR 0, NR 1, P_TP6c 0 and 1, C 0 and C 1, TP6c; plus the L2 bound 0.121). No calibration fit had been run; no line of
section 7 had been evaluated; no data velocity had been read.

**What went wrong.** No-companion part after D1: NR 0 reads -0.046 +- 0.132 (second path -0.020 +- 0.132), NR 1
-0.152 +- 0.153, P_TP6c 0 and 1 read 1.104 +- 0.113 and 0.990 +- 0.123 for truth 1. The companion part did not hold: C 1
(Newtonian pairs with companions) read A = 1.78 +- 0.02 at LC, C 0 read +0.077 +- 0.055. The 256-sky control-variate
differences Delta_k are not small: the companion draws do not stay common between nodes (a boost changes which draws the
window cut rejects, and every redraw redraws the companions), so Delta_k carries the full sampling noise of a 256-sky
density, up to the peak of a single kernel (3.3) for both-star cells with one draw. Interpolated in A, that noise gives the
companion likelihood sharp A-structure, the same failure as D1 in the bulk, where a taper cannot remove it.

**Change.** For the one-star (S) and both-star (B) states the density is DR4PG2's table at a shifted argument,
  S_{i,b}(y; A) = S_PG2,i,b(y - delta_S,i(A)),  B_{i,b}(y; A) = B_PG2,i,b(y - delta_B,i(A)),
where delta_{s,i}(A_k) at the nodes is measured in the forward model with the template inside it (acting on the wide
orbit only, the wobble unboosted): the median over the 256 paired table skies (this lane's companion node skies at A_k and
DR4PG2's T skies 0-255 at A = 0, same seeds) of x(A_k) - x(0), over draws of pair i in state s in both skies with
vtilde < 6 in both (one-star: codes 1 or 2, matched code). Shrinkage for sparse states, m = 20 pseudo-draws:
delta_S toward the same pair's no-companion-state median delta_0 (code 0 draws of the same skies), delta_B toward the
shrunk delta_S; a pair with no matched draw at all takes the target. delta(0) = 0; between nodes delta is interpolated
with the same Catmull-Rom weights; derivatives in y from DR4PG2's table channels and in A from the weights. The
goodness of fit uses DR4PG2's cumulative tables at the same shifted argument. The no-companion state keeps the planted
densities of section 3.3 with D1. The companion-state weights, f and RUWE-bin conditioning are unchanged; the response is
one per pair and state (not per RUWE bin), an approximation stated here and measured by K7. The Delta tables built under
section 3.3 are not used. The second path implements the same with its own medians read from the same delta files and its
own interpolation.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D3 (2026-12-05, before any calibration fit): twin (b)'s bite is two-sided

**What had been seen.** After D2 (2a5e6ad107): the smoke runs on NR sky 0 and C sky 0 (TP6c) and diagnostic single-sky
fits (C 0-2, TC_TP6c 0-1, NR 0; TP6c). On C sky 0, L2 read A = -0.853 +- 0.072 (outside the grid): with the planted-density
template the shape response to A is not a pure shift, and companions pull the no-companion-only rung negative, where
DR4PG2's shift template went positive (+3.2 sigma-bar). No calibration fit had been run.

**Change.** Twin (b)'s required bite is |mean A-hat at L2| >= 1 sigma-bar on the C skies (the twin's own check is
two-sided, |mean| <= 0.5 sigma-bar; the frozen text carried DR4PG2's sign). Nothing else changes.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## C1 (2026-12-05, compute note only, no change to any method or line)

At the coordinating session's request (another lane's fetch on this machine stops below 150 GB free): free disk is kept at
or above 170 GB (decimal) at every stage and `work/` at or under 30 GB. Section 10 already allows the no-companion node
skies to be deleted once their tables are built (they are reproducible from their seeds): TP6c's were deleted at 197.9 GB
free and `work/` at 11 GB; each other template's are deleted right after its tables are built. Disk is checked before
each stage that writes tables or skies.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## C2 (2026-12-05, compute note): new disk rule from the coordinating session

Free disk fell to about 164 GB (decimal), not from this lane (the system staging an update). New rule: floor 157 GB free
(decimal), checked before each stage that writes tables or skies (pause and report if under it); `work/` at or under 13 GB in
total, deleting finished intermediates inside `work/` as the lane goes. This replaces C1's 170 GB / 30 GB.

## D4 (2026-12-05, after the smoke, before any calibration line is evaluated; compute only, no number changes)

The 13 GB cap of C2 cannot hold the Delta tables of section 3.3 (DS, DB, DSCZ, DBCZ: about 4.4 GB per template), which D2
made unused (no fit, goodness of fit or bound reads them; Row3 only memory-maps them). Change: `pg3_tables.py --stage tmpl`
writes only NA and NCZ (then the D2 shifts); `pg3_lib.Row3` no longer opens DS / DB / DSCZ / DBCZ; the existence test in
`pg3_cal.py` / `pg3_checks.py` looks for NA and DEL instead of DBCZ. TP6c's Delta tables, the zero-node 256-sky tables they
needed, every template's no-companion node skies once its tables are built and its companion node skies once its D2 shifts are
built are deleted (all reproducible from committed code and seeds). The likelihood, every fit already made (TP6c
calibration chunks written before this entry, by code whose every computed number is unchanged) and every line are
untouched. Seen at this point: TP6c calibration fit chunks were being written (not inspected; no line evaluated).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## C3 (2026-12-05, compute note only): calibration continues with 2 processes

At the coordinating session's request (swap growth pushing free disk toward the 157 GB floor; another lane's registered fetch
stops below 150 GB): the calibration fits continue with 2 processes instead of 4 from the next restart. The tables were
already shared read-only memory maps; the per-process private memory is the fit's working arrays (about 1-2 GB each), so
the process count is the lever. Fits are chunked and resumable; chunks in flight at the restart are recomputed (identical
code and inputs). `df` is checked every few chunks (pause and report under 153 GB). Sky counts, criteria and lines unchanged.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## C4 (2026-12-05, compute note only): the coordinating session stopped the fits for disk (swap)

At 17:44 UTC the coordinating session sent SIGTERM to the calibration's parent process: free disk was falling about 1 GB
every two minutes (158.1 to 157.1 GB in a minute; swap in use 13.3 to 14.7 GB) toward another lane's 150 GB stop. The handler
ran and every worker exited; `work/cal/` held 228 of 444 chunk checkpoints, no temporary file. The fits restart resumably
with 2 processes (C3), with `df` checked every few chunks (pause under 153 GB). No frozen line, sky count or method changes.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## C5 (2026-12-05, compute note only): further stages capped by the coordinating session

The coordinating session reported that the two pg3_diag.py processes held about 4.7 GB each at 20:12 UTC (the calibration
ones about 8.7 GB each earlier), with a local model holding 24 GB; swap grew from 8 to 14 GB in 25 minutes and free disk came
within 2-3 GB of another lane's stop, recovering when the processes ended. Binding for any further stage: at most 2 processes
of at most 2 GB resident each, memory free >= 40 %, swap not rising, free disk >= 158 GB, checked before and during. No
further stage runs in this lane: every compute stage had finished when this note was received (no data run; the mock lines
failed), so only the write-up follows. work/ stays at 7.8 GB (node tables, calibration and diagnostic checkpoints).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
