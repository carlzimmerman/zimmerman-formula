# Page for the writer of the second program (OCL3)

## 0. What you may not open
Nothing in the folder above (its rules page holds an older answer and a guess; its programs and outputs hold numbers). No other lane folder (`closure_*`, `campaign_*`), nothing in `hunt_2026/`, no RESULT.md, no memory folder, no git command, no web. Write only in this folder and in `_external_data/ocl3b/`. This page holds all you need. If you meet a number for this reading by accident, say it on the first line of your report.

## 1. Question
A 2026 report says that small open star clusters follow the galaxies' law, with no weakening by the Milky Way's pull. Do they, or do they move as Newton asks, or something between? You read clusters with Gaia DR4 motions.

## 2. Data (on disk; run python with -I when reading them, or read them with pyarrow only)
- `_external_data/ocl3/clusters.parquet`: the new catalogue (CCATS 26.1), one row per cluster: name, id, type, ra, dec, l, b, distance_50 (pc), split_cluster, merged_cluster, pmra_std, pmdec_std (mas/yr).
- `_external_data/ocl3/members.parquet`: its stars (1.5 million; filter by id): id, ra, dec, probability, pmra, pmdec (pmra holds cos dec), their errors, pmra_pmdec_corr, ruwe, astrometry_origin, unreliable_astrometry, phot_g_mean_mag, bp_rp, radial_velocity, radial_velocity_error, radial_velocity_origin, source_id.
- `real_research/data/oc_hunt2024_clusters.tsv`: the 2024 catalogue. Tab separated; `#` lines are remarks; then names, units, dashes. Used: Name, Type, N, GLON, GLAT, Z, dist50 (pc), r50Jpc (half-star radius, pc), rJpc (tidal radius, pc), NJ, MassJ (suns, with stars too faint to see), logAge50, s_pmRA, s_pmDE.
- `real_research/data/opencluster_hr24/members/`: one file per cluster that an older test read (names in the file names, or in the files). Use the names only.

## 3. Sample (frozen)
Clusters: type "o" in both tables; not split, not merged; matched by name (spaces and underscores alike, case ignored), new centre inside the old tidal radius, distances within 20 per cent; mass, radii above 0. Small = NJ of 250 or fewer. **FRESH = not among the clusters the older test read. SEEN = the others.** Nearer than 2 kpc.
Stars: inside the old tidal radius of the new centre; astrometry_origin = all_source_astrometry; not marked unreliable; RUWE below 1.4; speed error (distance x mean quoted error) below 0.15 km/s; no cut on probability. 20 stars or more. You should find about 720 FRESH small clusters and 235 SEEN small ones; say so if not.

## 4. Formulas
G = 4.30091e-3 pc (km/s)^2 / sun; 1 (km/s)^2/pc = 3.2408e-11 m/s^2; speed (km/s) = 4.74047 x distance (kpc) x motion (mas/yr).
Law: g^2 / (a0 + g) = g_N, a0 = 9.360e-11 (canonical), 1.130e-10 (alt) m/s^2; the two never pooled. Spread of one part of the speed, whole cluster: sigma^2 = (1/3) x mean over the stars of g r. Checks: Plummer ball with half its light inside R on the sky, Newton: sigma^2 = pi G M / (96 R), 0.1678 km/s for 200 suns and 3 pc; deep in the law sigma^2 = (2/9) sqrt(G M a0).
**A:** log speed = Newton + A x (law - Newton), all clusters in one fit, own scatter free. 0 = Newton, 1 = the law. **Total error e:** clusters drawn again; masses and sizes 0.1 dex up or down; quoted errors as they are or 1.3 times; another recipe for doubles; in quadrature.

## 5. Do
1. **Your own way of taking out the cluster's motion** and the narrowing of its streaming on the sky, and a part of the motion that a wrong distance cannot spoil.
2. **Your own width of each cluster,** that doubles and stray stars cannot blow up, with measuring errors taken out star by star. Gaia DR4 watched for 66 months: doubles with periods much shorter than that average out.
3. **Your own speeds** for law and Newton, with another layout of stars than Plummer's beside it.
4. **Before any real reading:** made-up Newton, law and halfway clusters on the real places, errors, masses and sizes, with your own recipe for doubles: what A comes back? Also law clusters that lost their fast stars, by a sharp cut and softly (the faster, the likelier lost). How would you tell them from slow clusters? Write your own guards and lines down in a file before you open the motions.
5. Then the reading, FRESH small first, SEEN small beside it, both footings: A, e, shape (90th over 50th hundredth of |speed| / width), slopes of log speed with log mass, log size, log distance together.
6. The words of section 6, and the rows.
7. **Attack it hard.** What could make law-following clusters look slow, or Newtonian ones fast? Dropped members; errors wrong; masses or sizes wrong; bright stars slower than the rest; wrong matches; clusters not settled; the bulk motion eating the spread; the field's stars. Is the reading fair to the report?

## 6. Words (frozen, each footing)
1. **RULED OUT:** A at least 3 e below the value your made-up law clusters give (or 0.95), AND your two guards against dropped stars pass. The first program's guards, for its own tool: shape at least 3 errors above 2.40, and slope with size at least 2 errors below -0.10. Give both, and say whether 2.40 suits your tool. **THE CLUSTERS FOLLOW THE LAW:** A within 2 e of that value, or above 0.85. **CANNOT TELL:** else. **FRAGILE** if in a row marked * A lies less than 2 e below the line.
2. Clusters of 1.5 to 3 kpc in both tables, N of 250 or fewer, |Z| below 150: middle log of (new spread of motion / old), each sqrt((ra^2 + dec^2)/2) of the listed spreads. **YES, IN PART** (the old speeds held measuring errors): at or below -0.05 and 5 errors below 0. **NO SIGN:** within 2 errors of 0, or above. **CANNOT TELL:** else.
3. **NOTHING EXTRA SEEN:** A within 2 e of 0. **SOMETHING EXTRA, OF ORDINARY SIZE:** above that and at least 1 e below 0.7. **CANNOT TELL:** else.

**Rows (FRESH small):** errors below 0.05*, 0.10*; nearer and beyond 1.4 kpc*; older than 100 million years*; younger than 30; a quarter of the mass*; half the mass; membership above one half*; brighter and fainter half of the stars*; inner and outer half; part along the motion.

## 7. Report
`REPORT.md`, at most 45 lines, plain English, answer first; programs `s_*.py` with outputs; steps of about a minute, at most 2 processes side by side (the machine is very busy; set OMP_NUM_THREADS=1); no home paths, names or e-mail addresses; files over 1 MB to `_external_data/ocl3b/`.
