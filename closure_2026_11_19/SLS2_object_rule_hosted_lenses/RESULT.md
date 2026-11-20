# SLS2 RESULT: RULE G on the 140,810 hosted lenses (scratch, untracked, 2026-11-20)

Criteria `FROZEN_CRITERIA.md` sha256 0b12ca1b...; A1 f689b4e7... (KA1 numerics; 15k-subset numbers seen), A2 04e6b7a6...
(frozen plant invalid, replaced; run 1 kept as `sls2_run1_frozen_plant.out`). Output `sls2.out` 87c55503....
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing. Nothing here says the data favour the framework. Sigma below
are jackknife x 1.25; p-values use chi2 / 1.5625.

## Verdict (as frozen + A1, A2): RULE G HOLDS ON HOSTED LENSES / RULE G HOLDS ON HOSTED LENSES
All checks pass: KA1 (median 3.8e-4), KA2 (host-free early A_G 1.514 / 1.380 vs SLS1 1.500 / 1.367), KA3 (140,810 /
40,667, host-free set identical to hostscan.py), MU-SWAP, MU-PLANT-A2 (i) and (ii). Frozen MU-PLANT failed for early
types (A2). **Not robust**: see the brackets: the matched (reweighted) comparison, the two-parameter s, the N / S
split and the truncated halos all move s to 1-4 sigma below 1.

## Primary classes (canonical; alt within 0.15 in A, identical in s to 0.01)
| class | N | A_L | A_G | A_T | chi2 G (13) | s (A_ref,G fixed) |
|---|---|---|---|---|---|---|
| host-free late (ref) | 10,282 | 1.270 +- 0.259 | 1.281 +- 0.251 | 1.351 +- 0.256 | 9.6 | |
| host-free early (ref) | 30,385 | 1.766 +- 0.079 | 1.514 +- 0.068 | 1.785 +- 0.080 | 12.5 | |
| hosted late | 83,116 | 1.172 +- 0.099 | 1.064 +- 0.089 | 1.166 +- 0.098 | 19.1 (p 0.51) | +0.113 +- 0.589 |
| hosted early | 57,694 | 2.050 +- 0.085 | 1.646 +- 0.068 | 1.937 +- 0.080 | 32.1 (p 0.082) | +0.782 +- 0.196 |
Level A_G hosted - host-free: late -0.217 +- 0.221 (-0.98 sigma), early +0.132 +- 0.085 (+1.56). Weighted-mean s
+0.715 +- 0.186 / +0.708 +- 0.185: -1.53 sigma from 1, +3.85 from 0, +4.92 from -0.20.
Outer bins 1-6 (6 dof): early L 28.9 (p 0.005), G 29.9 (p 0.004), T 19.2 (p 0.055); late all p > 0.7.
chi2 at fixed A_ref (13 bins): early L 59.4, G 38.0, T 37.1 (G - L -21.4, G - T +1.0); late L 22.0, G 28.3, T 26.4
(G - L +6.3). Alt: early 58.7 / 38.3 / 36.4, late 21.8 / 28.3 / 26.3. G and T are not separated by chi2.

## Brackets (canonical; s = weighted mean unless stated)
- W 460: s +0.638 +- 0.172 (-2.11 sigma from 1); levels -1.08 / +1.21 sigma.
- Flux-corrected (a): shape-excluded (early chi2 425 / 13, late 92.5); s +0.40 +- 0.04.
- Neighbour halos truncated at the lens distance: s -0.62 +- 0.64; early s -3.2 +- 1.2, early level +4.1 sigma.
- Hosted classes reweighted to the host-free (M_b, z, u-r) histogram: s +0.216 +- 0.231 (-3.39 sigma from 1, +1.80
  from -0.20); early level -0.22 sigma, early shape p 0.002.
- POST HOC (A2), A and s both free on the hosted class: late +0.544 +- 0.503, early +0.344 +- 0.161.

## Subclasses (canonical, hosted early; each reweighted to the hosted early (M_b, z, u-r) histogram)
host / lens M* tertiles (edges 2.51, 3.40): s +0.63 +- 0.45, +0.87 +- 0.32, +1.08 +- 0.34. Host distance / R_h tertiles
(edges 0.54, 0.81): +0.96 +- 0.17, +1.11 +- 0.68, -0.07 +- 0.44. One host / 2+: +0.89 +- 0.32 / +0.76 +- 0.24.
**KiDS-S: A_G 1.770 +- 0.077, s +1.51 +- 0.25; KiDS-N: A_G 1.110 +- 0.058, chi2 156 / 13, s -0.47 +- 0.14** (5.7 sigma
apart). Host-free early reference S / N: 1.376 / 1.629. Hosted late: KiDS-S s -0.07 +- 0.83, N +0.66 +- 0.45.

## Mutations
MU-SWAP (neighbour terms permuted among W10 lenses of the same type in (M_b, z, u-r) cells, 10 draws): real
chi2_G - chi2_L summed over the two hosted classes -15.1 / -14.0; swaps -11.0 to -6.8 / -10.2 to -6.0 (G keeps about
half its advantage under the swap, since 78 % of the swap partners are hosted too). MU-PLANT-A2i: 0.479-0.492
recovered for 0.5; A2ii: mean 0.498-0.509, scatter 0.39 / 0.16 vs quoted 0.60 / 0.175 (late sigma conservative).
Frozen plant: +0.23 / +0.01 (not a recovery test, A2).

## Reading
As frozen, the hosted lenses sit at RULE G's host-free level within 1.6 sigma, the shape passes, and s = 0.71 +- 0.19
excludes the field equation's -0.20 (4.9 sigma) and 0 (3.9 sigma) and allows 1 (1.5 sigma). But the s reading rests on
the early types and on A_ref: matching the hosted to the host-free (M_b, z, colour) mix gives 0.22 +- 0.23, letting the
amplitude float gives 0.34 +- 0.16, truncating neighbour halos at the lens gives -0.6 +- 0.6, and KiDS-N against
KiDS-S hosted early types differ by 5.7 sigma in s with KiDS-N fitting badly (chi2 156 / 13). In chi2 at fixed
references, G and T both beat L for early types by about 21 and do not separate from each other. Any picture where each
galaxy carries its own halo would pass this test in kind; what is specific here is the halo fixed by the baryons with
one constant and nothing fitted.

## Traps and assumptions
Selecting on the host (the neighbour field) shapes the profile: G and T model it, L does not. Photo-z (W 230 / 460),
Sigma_crit of lens and neighbour equal, flux limit (uncorrected primary), missing bright / off-edge hosts, neighbours
beyond R_h ignored, LePhare masses + 0.15 dex, u-r 2.0 cut, record's gas formula, KiDS-N / S calibration equal (the data
say it is not, for hosted early types).

## Not done / limits
Peak resident memory reached 4.7 GB (limit 3 GB) in both full runs, first at the pair stage (3.1 GB) and then in the
law-cell projection over 181k lenses x 15 bins x 24 nodes; the script was not changed after run 2. LTP1's edge check
was not run. Per-lens neighbour terms are not kept on disk (size).
