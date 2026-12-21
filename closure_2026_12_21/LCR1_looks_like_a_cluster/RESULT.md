# LCR1 RESULT: the clusters are real. STRETCH CLOSED / UNSETTLED CLOSED / LINE-UP CLOSED, both footings

2026-12-21. Carl's question: what if clusters are not really clusters and only look that way? Criteria
`FROZEN_CRITERIA.md` (sha256 06d4008f..., written before any script; not committed alone first). Information only: adopts
nothing, moves no gate word. kappa = 1/2 and 5.41 are FITTED. Footings canonical / alt, never pooled. Twelve X-COP
clusters, files already on disk.

| question | what the law alone needs | what the data allow | word |
|---|---|---|---|
| Q1 one cloud stretched along our line of sight | baryon pull x2.26 / x1.99 (median; smallest x1.94 / x1.71) | at most x1.022, at any stretch from 0.1 to 10 | STRETCH CLOSED |
| Q2 real gas, not settled | signs of the net push mixed, as in a cloud that breathes in and out | outward in 12 of 12 (5.6 to 20 sigma); it would grow 10 % in 0.62 / 0.67 Gyr (median) | UNSETTLED CLOSED |
| Q3 two equal clouds lined up | T_SZ/T_X = 1.41 | 0.910 +- 0.029 | LINE-UP CLOSED (10.7 sigma after a 10 % temperature-calibration shift; 12 of 12 singly) |

- **Why stretching cannot work.** A stretched cloud holds sqrt(e) more gas than a sphere reading says, but that gas is
  spread along the line of sight and pulls less on the sky plane. The two nearly cancel, so the gain peaks at 2 %.
- **Depth measured.** X-ray gives n^2 L and SZ gives n T L, so T_SZ/T_X = sqrt(depth/width). Depth/width = 0.83 +- 0.05
  (statistical). That is slightly flat, not long: the wrong way for the idea. It is within reach of a 10 % temperature
  calibration error or gas clumping, so no real flattening is claimed.
- **A2029, information.** With only the law on the baryons, gas at 100 to 180 kpc would reach 300 km/s in about 50 Myr.
  XRISM reads 169 +- 10 km/s of broadening and a bulk speed below 100 km/s (3 sigma) in the central 180 kpc
  (arXiv:2501.05514).
- **All favourable shifts together.** QX30's all-favourable bound left +0.329 / +0.298 dex. Stretch adds at most 0.01 dex.
- **The amount.** X-COP at R500 asks for a cold share of 5.25 [5.15, 5.68] (median, 12 clusters, five with imputed
  stars); 5.12 for the seven with measured stars, which is RB1R's f_ret 1.057. The fitted share is 5.41. This is the
  cosmic baryon fraction, so LCDM reads it equally well. It does not derive 5.41.

## Checks
K1 2e-16. K2 1.50000. K3 median M_obs/M_law 1.618 / 1.492 (MMR1 1.64 / 1.52, inside 3 %). K4 B(e) by a Legendre
multipole sum agrees to 2.6e-4. MUTATE (T_SZ x sqrt 2) flips Q3 to NOT CLOSED.

## Departures and limits
- K4 was frozen as a direct 3D summation; a multipole sum was used instead (independent of the homoeoid integral).
- The law is applied algebraically to the sky-plane pull. QX32 found the full field within 0.013 dex of that for spheres.
- SZ points are treated as independent. The Q3 mean uses the cluster-to-cluster scatter, so it does not rest on that.
- Stretch is graded for the hydrostatic masses, not for lensing masses of single clusters. HL3 has the two agreeing in
  shape to about 0.05 dex inside half of R500.
- X-COP is bright, massive and nearby. Clusters found by counting galaxies can still be line-ups.

Files: `lcr1.py` / `.out` / `.json`, `lcr1_MUTATE.*`, `lcr1_check.py` / `.out`. No Lean certificate.
