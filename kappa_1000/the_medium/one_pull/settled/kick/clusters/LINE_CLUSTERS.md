# Measured clusters against the kick: rule and lines, written before the comparison (26 December 2026)

**Question.** [The kick's page](../README.md) says that with a kick of 300 km/s the law never comes on in a cluster, so clusters "would no longer come out too light". That was seen in my own runs and compared with nothing. Is the pull right in clusters that have been weighed? And how strong may the kick be before clusters break?

## What is compared

- **Prediction from ordinary matter alone.** For each cluster: the lump of the kick's program ([grid.py](grid.py), cold share 5.41, 200 times the mean) that holds the measured ordinary mass inside the outermost radius used. Where the law is on in that lump, the pull is the law's on the measured ordinary matter. Elsewhere it is ordinary gravity of the measured ordinary matter and the lump's cold dark energy. Nothing is fitted to clusters.
- **Clusters weighed by hot gas:** 12 (X-COP), at 0.1, 0.2, 0.3 (inner) and 0.5, 0.7, 1 (outer) of R500.
- **Clusters weighed by light bending:** the 11 of CLASH that reach 600 kpc, at 100, 200 (inner), 400, 600 kpc (outer). Runs at z = 0.2.
- **Groups:** 20 (Lovisari and others 2015), at R2500 and R500, stars taken as 0.4 of the gas. Groups have lost gas, so the lump is chosen twice: by ordinary mass, and by total mass.
- **Number:** D = ln(measured pull / predicted), mean over the radii, then over the clusters. Error: scatter/sqrt(n) with a common error in squares, 0.15 outer, 0.25 inner, 0.2 for groups.

## Lines (canonical and alt, never pooled)

| | |
|---|---|
| **CURED at 300 km/s** | outer and inner, gas and light, all four within 2 errors |
| **STRAINED** | worst of the four between 2 and 3 |
| **NOT CURED** | any of the four beyond 3, or groups beyond 3 at the same radius with both choices of lump |
| **Ceiling of the kick** | the largest v_k run (200, 300, 350, 400, 500, 650, 900) that is not NOT CURED. Discs need 191 at least (10^11.5 Msun), galaxies of 1e12 240. If the ceiling is below 240, **NO ROOM** |
| **FRAGILE** | a row changes the word at 300 |

Rows: lumps gathered twice as early, twice as late; the standard halo shape in place of my lumps' own (cold mass 5.41 times the ordinary inside R500, concentration 3 for R500); stars 1.5 and 0.67 times; gas masses 10 and 20 per cent higher; only the seven clusters with measured stars; without A1644, A2255, A2319, A3266 (not calm); lump chosen at half of R500.

**The law alone** goes through the same reading, to show that it can fail.

## The danger, told with its own number

My lumps are smooth. A real cluster is built of galaxies and groups that already have settled zones with the law on, and by my rule a settled place stays settled while it rests. If the zones they bring stay on, part of the cluster has the law's weak pull.

- **How much comes in so** ([lumps.out](lumps.out), a standard count, no measured cluster used): for a kick of 300, 0.42 to 0.44 of a cluster sat at z = 1 in lumps with the law all over, 0.23 at z = 0.5.
- **How much the clusters allow:** phi, the share of the zone with the law on, spread evenly, at which the outer number reaches 2 errors, and 3.
- **If phi at 3 errors is below 0.42,** the word gets the addition **ONLY IF THE ZONES BROUGHT IN SWITCH OFF.** Nothing here decides whether they do.

## Two programs

Before any good word: a second program with the other solver (`../second_kick.py`), its own reading of the files and the standard halo shape.

## Not blind

Known: the law alone is short in these 12 clusters by 1.6 at R500 and by more further in; ordinary gravity with a cold share near 5.25 fits them at R500 (LCR1). So with the law off the outer number for the gas clusters is close to known, and **a good word is no win over ordinary halos: there the clock is an ordinary halo.** Not known: my lumps' inner pull against the clusters', the light clusters, the groups, the ceiling, phi. Known from the kick's page: the law comes on in part of a lump of 1e14 at 450.

**Expected:** CURED 0.7, STRAINED 0.2, NOT CURED 0.1; ceiling 350 to 500; phi at 3 errors about 0.5, so near the danger.

Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.
