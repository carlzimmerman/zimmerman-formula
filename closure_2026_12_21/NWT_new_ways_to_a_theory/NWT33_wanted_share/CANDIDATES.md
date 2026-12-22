# NWT33 CANDIDATES: committed alone, before any script or number of this lane

Criteria: `../FROZEN_CRITERIA_NWT33.md` (c717263f2e) and section 4 of `../FROZEN_CRITERIA.md`. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical / alt never pooled.
Standard growth of the cold component is used because this reading demands it (NWT28). NWT34's folder and outputs are not opened.

## Record check: parts of the map exist, the whole does not

| lane | what it has | why it is not this |
|---|---|---|
| NWT28, NWT28R | galaxies: share of the counted lump allowed by SPARC (three classes), four lens bins, the Milky Way's V(20) | no groups, clusters or curve |
| NWT27 | 5.41 M_b with the law **off** above a speed; no single share fits | law off |
| KD1 (diagnostic) | extra mass per baryon by class: SPARC at most 0.33 / 0.19, X-COP 4.18 / 3.78, groups 3.46 / 2.86 or 1.23 / 0.93, ellipticals 0.86 / 0.77 | the extra feeds the law; per baryon, not per counted lump |
| CK3, UA1 | groups want a retention of 0.3 to 0.4 rising 0.2 per dex, law on **all** mass. Pitfall: XR13 compared Msun with Msun/h bins; the verdict hung on it | other reading, other reference mass |
| DCS1 (L-bar) | 5.41 with the law on: G10a, G11a, G13a (-8.3 / -9.1 with the gas-scaled halo) | full share only |
| NWT14, NWT29 | free cold profiles on the lenses with at most 5.41 M_b | no lump count, no clusters |
Verdict: go on. Everything here is in Msun (not Msun/h); masses inside radii in kpc, h 0.7 as in the harnesses.

## The counted lump

- **Galaxies** (SPARC, Milky Way, lenses with their neighbours and hosts, ellipticals): NWT28's M_200(M_b), budget (a), unchanged. Cold part = 5.41/6.41 (0.844) of M_200.
- **Where it stops:** the galaxy counts end at lg M_b 11.65, and above that a lump holds many galaxies and hot gas, so one galaxy's mass no longer ranks it.
- **Groups and clusters:** the same lump counts (`lumps()` of nwt28_budget.py, hosts only), ranked by **hot gas inside R500** instead of galaxy mass. Counts of systems: eRASS1 primary catalogue on disk. 0.02 <= z <= 0.25, PCONT <= 0.5, flux
  F500 above a limit, 1/Vmax from L500 and that limit, 13,116 square degrees (from memory, PROVISIONAL; on record in NA2), h 0.7 carried to 0.6736 by volume. Flux limit = the lowest of 3, 5, 10, 20, 30, 50 (1e-13 erg/s/cm2) with mean V/Vmax within 0.45 to 0.55.
  Relation: lg Mgas500 a parabola in lg M_200, 0.15 dex scatter, fitted to counts in 0.2 dex bins that hold at least 10 systems (Poisson and 10 per cent). Used = mean lg M_200 at fixed Mgas500, as in NWT28. A bin is usable if its own V/Vmax is within 0.40 to 0.60; below the last usable bin the relation is carried on
  as a straight line with the slope of its lowest 0.5 dex.
- Used at every redshift without evolution (NWT28 did the same for z 0.3). **Floor printed:** 6.41 times the baryons inside R500.
- Variants printed, never graded: 20,626 square degrees, scatter 0.10 / 0.25, next flux limit, half the sub-lumps, the fair-share lump.
- Shape: NFW, Duffy concentration, cut at R200 (G13a: at 2 R200, the harness's own habit; cut at R200 printed). c and R200 at z 0 (SPARC, Milky Way, ellipticals), 0.3 (lenses), each system's own z (groups, X-COP, G13a).

**Escape speed** of a lump: Newtonian, from its centre, all of M_200 in the cut NFW: v^2 = 2 G M_200 c^2 / (R200 m(c) (1 + c)), at z 0, 0.3 (lenses), 0.02 (groups), 0.07 (X-COP), 0.3 (G13a). It is nearly a function of mass alone, so the two curves of part B should agree.

## Part A

Wanted cold mass = observed mass - law(baryons) inside r; divided by the cold part of the counted lump inside r. Medians over a class; error = 16 to 84 per cent over 1000 draws (systems resampled, every input redrawn). The error of the count itself (0.18 to 0.3 dex) is printed as one factor, not folded in.
- **SPARC**, edges lg M_b 9.5, 10.25, 10.75, 11.1; radii: last measured point and the point nearest half of it. Draws: disc 0.5 and bulge 0.7 with 0.10 dex per galaxy and 0.06 dex common; gas 10 per cent; catalogue errors of distance and inclination.
- **Milky Way:** V(R0) 236.8 +- 2.1, V(20 kpc) 217.9 +- 2.8 and 214.9 +- 3.5 with 3 km/s for streaming; the sealed baryon range.
- **Lenses:** KRR's data; best single factor on all lumps in each of the four bins, with its error; all radii and inside 0.4 Mpc; data 0, 5, 10, 15 per cent lower. **Ellipticals:** seven, at 2, 4, 8 R_e, 0.1 dex on stars.
- **Groups:** 20, at R2500 and R500, lighter and heavier half; catalogue errors, stars 0.5 to 1.5 times the relation. **X-COP:** 0.1, 0.2, 0.3, 0.5, 0.7 R500. **G13a:** the factor that zeroes G-OUT-M1, M2, M3, and where Z is +-1.
- Hydrostatic masses M/(1 - b), b = 0, 0.1, 0.2, printed side by side; 0 is the graded one.

## Part B

- **Curve families, three numbers each, x = escape speed (sets the word) or lump mass (printed):** F: t / (1 + (x0/x)^n), 0 < t <= 1. G: b + (1 - b) / (1 + (x0/x)^n), 0 <= b < 1. Never falling; never above 1.
- **One more number, puff p >= 1:** kept mass inside r = s times the cold lump inside r/p, so it ends at p times the cut.
- **Search:** p 1, 1.25, 1.5, 2, 3, 4; ten values of t or b; x0 100 to 3000 km/s in 16 steps; n 1, 2, 4, 8, 16, 32 (mass: x0 of the same lumps, n/3); then a coordinate search from the ten best of each family and p. Every setting is counted.
- **Rows for the word (six):** G10a <= 0.0660; G11a <= 73.68 on KRR; X-COP |mean| <= 0.05; groups FOLLOW at R2500 (NWT27's `gline`); G13a |Z| <= 2 in both h cells at f* 0.034; Milky Way: `g12_rule.py` with the model in place of form B, **met unless it reads FAILS** (today no published curve can make it read PASSES). R500 groups (same rule) and raw D7 are beside it.
- Order: fewest rows failed, then the smallest sum of excesses in units of each line. G13a is linear in the added mass up to a small shear correction, so the search uses a parabola through three harness runs per cluster; **the best settings are rerun in the harness itself**.
- **Clash:** the smallest sets of rows that no tried setting meets together.
- **No law:** baryons on Newton plus the same families, p, search and rows. Best with each number of rows failed.
- Word at b = 0; the search is repeated at b = 0.1 and 0.2 and the words printed.
- **rows(keep, footing):** keep(M_200 in Msun, r in kpc, type) with type one of disc, milkyway, lens, elliptical, group, cluster (X-COP), cluster_shear (G13a).

## Controls, MUTATE, Lean

keep 0 and law on: 0.0541 / 0.0537, 127.03 / 95.08, +0.4675 / +0.4345, NWT27's groups, G13a +4.759 / +3.987, today's G12 votes. keep 1: with cold = M_200 - M_b NWT28's 0.1286 / 0.1384 and 1393 / 1589 exactly; with 0.844 M_200 the reviewer's 0.1151 / 0.1250, and near his 960 / 1118.
No law and LFX1's halo in G13a: -1.0923. MUTATE: X-COP and group masses and G13a's amplitudes x 0.6; the word or the named clash must change, exit 1. Lean: the wanted share, what one never-falling curve can and cannot meet, extra cold only raises the pull; a twin that fails.

Expected: NO ONE CURVE 55 per cent canonical, 50 alt; BUT FOR G11a 35 / 30. NWT28 already had G11a above its line with a free unpuffed share per lens bin (89.4 / 82.9), so without a puff ONE CURVE FITS is excluded before this lane starts.
Termination line: NWT33; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
