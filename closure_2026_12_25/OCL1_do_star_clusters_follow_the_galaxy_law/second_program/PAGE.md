# Page for the writer of the second program (OCL1)

## 0. What you may not open
In the folder above only `../FROZEN_CRITERIA.md`. No program or output there. Nothing in `hunt_2026/`. No other lane folder (`closure_*`, `campaign_*`), no RESULT.md, no memory folder, no git command, no web. Write only in this folder. If you meet a number for this reading by accident, say it on the first line of your report.

## 1. Question
Do open star clusters move as the galaxies' law asks (with no outside effect), or as Newton asks? The criteria hold the claim, the reading, the lines, the words and the rows. Follow their stars, clusters and words; make your own tools.

## 2. Data (on disk, from Hunt and Reffert 2024; Gaia DR3)
- `real_research/data/oc_hunt2024_clusters.tsv` : one row per cluster, tab separated, lines with `#` are remarks that also explain each column, then names, units, dashes. Used: Name, Type, N, dist50 (pc), Z, s_pmRA, s_pmDE (mas/yr), logAge50, r50Jpc (pc, half the stars on the sky inside the tidal radius), NJ, MassJ (suns, with the stars too faint to see).
- `real_research/data/opencluster_hr24/members/<cluster>.tsv` : its stars, same layout. inrj = 1 is inside the tidal radius. pmRA, pmDE with errors and pmRApmDECor; RUWE; NSS (not 0 = known double); Gmag; BP-RP; RV, e_RV (km/s).
- "Small" = NJ of 250 or fewer. The claim's table = Type o, dist50 below 3000, |Z| below 150, N of 250 or fewer.

## 3. Formulas
G = 4.30091e-3 pc (km/s)^2 / sun; 1 (km/s)^2/pc = 3.2408e-11 m/s^2; speed (km/s) = 4.74047 x distance (kpc) x motion (mas/yr).
Law: g^2 / (a0 + g) = g_N, a0 = 9.360e-11 (canonical), 1.130e-10 (alt) m/s^2. Spread of one part of the speed for the whole cluster: sigma^2 = (1/3) x mean over the stars of g r. Checks: Newton for a Plummer ball with half its light inside R: sigma^2 = pi G M / (96 R), 0.1678 km/s for 200 suns and 3 pc; deep in the law sigma^2 = (2/9) sqrt(G M a0).

## 4. Do
1. **Your own way of taking out the cluster's motion** and the narrowing of its streaming on the sky, and a part of the motion that a wrong distance cannot spoil.
2. **Your own width of each cluster** that doubles and stray stars cannot blow up (not the first program's likelihood grid if you can think of another good way), with measuring errors taken out star by star.
3. **Your own speeds** for law and Newton, with another layout of stars than Plummer's beside it.
4. **Before any real reading:** made-up Newton and law clusters on the real places, errors, masses and sizes, with doubles of your own recipe; say what A comes back. Law clusters with their fast stars dropped: how do they look, and how would you tell?
5. Then the reading: A for the small clusters, total error, shape, both footings, the three words, the rows (at least the starred ones), the table's slope with distance, the side check along the line of sight.
6. **Attack it hard.** What could make law-following clusters look slow? Quoted errors too large, members dropped by the catalogue's cluster finder (it looks for heaps in place, distance and motion), masses wrong, sizes wrong, clusters not settled, the bulk motion eating up the spread, few stars. And is the reading of the claim fair to its authors?
7. The lines 0.95 and 2.30 come from the first program's made-up clusters. Say if you doubt them.

## 5. Report
`REPORT.md`, at most 45 lines, plain English, answer first; programs `s_*.py` with outputs; slow steps about a minute, at most 3 processes side by side (the machine is shared); no home paths, names or e-mail addresses; files over 1 MB to `_external_data/ocl1b/`.
