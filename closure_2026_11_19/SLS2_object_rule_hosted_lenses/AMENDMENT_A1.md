# SLS2 AMENDMENT A1 (2026-11-20, before the full graded run)

1. Disclosure: a timing / debugging run on a random 15,000-lens subset (11,633 hosted) printed amplitudes, s values and
   side rows (not kept). Seen, for example: subset hosted early A_G minus host-free -0.32 +- 0.31 (canonical), s +0.26
   +- 0.47; late s +0.53 +- 1.22; flux-corrected side row s 0.27 +- 0.08 (early). Those numbers came from a build that
   failed KA1, and from 8 % of the lenses.
2. KA1 (offset law object, table vs direct) failed in that build (median 9e-3). Forced numerical fixes, nothing
   physical or statistical changed: (a) the direct comparator adds the point mass analytically (a step sampled on a grid
   was part of its error); (b) the bin integral 2 int mu dln(rho) is done by 6-node Gauss-Legendre per bin on the halo
   table (point part exact) instead of a cumulative table; (c) the halo table is laid on (ln(rho/s), ln s) so the kink
   at rho = s sits on a grid line, and refined to 4,097 x 2,400 nodes. KA1 now passes: median 3.5e-4, 99th percentile
   5.4e-3 (3,000-lens debug build). The residual large relative errors are pairs far outside every bin (tidal terms
   that cancel to third order; absolutely negligible).
