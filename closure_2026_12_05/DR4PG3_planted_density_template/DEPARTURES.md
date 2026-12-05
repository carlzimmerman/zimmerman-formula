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
