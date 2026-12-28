# SPS6 blind second program: report

2026-12-27. Written from FROZEN_CRITERIA.md, SPS4's RESULT.md and the two LVDB tables only. I did not read this lane's programs, outputs or result. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Cold dark energy, never a particle. Nothing was committed.

Data: `_external_data/sps6/dwarf_mw.csv` sha256 e1869e62549bd52d2cb19972c1102d046f6655f1b6a838aa6005ecc9d157a2e0; `dwarf_m31.csv` sha256 c2af2ab9c8925445e6e0894247c92d6ce564a0fb260d6de068e1524ce4c9f04b. Read with `python3 -I`.

Programs (this folder): `blind_common.py`, `blind_sec1_b1.py` (Section 1 and B1), `blind_b2.py` (known answers and B2). Outputs: `out_sec1.txt`, `out_b1.txt`, `out_b1.json`, `out_b2_input.json`, `out_b2.txt`, `out_b2.json`; mutation: `out_priceoff_sec1.txt`, `out_priceoff_b1.txt`, `out_priceoff_b1.json`, `out_priceoff_b2.txt`, `out_priceoff_b2.json`. Total run time about 3 minutes on one core.

## Headline words per version and footing (vote: B1 at M_b high, A1 at M_b nominal, B2 at f vote and 1 Gyr)

| version | footing | MW B1 | M31 B1 | B2 (MW) | word | rows that move a word |
|---|---|---|---|---|---|---|
| a1 | canonical | EXCLUDED (N 8, U 5.247, 5 at p >= 0.95) | ALLOWED (N 11, U 0) | STRAINED (2 of 8 broken) | **EXCLUDED, FRAGILE** | M31 at M_b nominal: STRAINED; B2 at 0.5 Gyr f = 2/3: says nothing |
| a1 | alt | EXCLUDED (N 8, U 4.428, 4 at p >= 0.95) | ALLOWED (N 11, U 0) | STRAINED (2 of 8) | **EXCLUDED, FRAGILE** | M31 nominal: STRAINED; B2 0.5 Gyr f = 1: EXCLUDED (4 of 8); B2 0.5 Gyr f = 2/3: says nothing |
| a3 eps 0.01 | canonical | no satellite passes A1 | none | none | **DOES NOT BITE** | none (no passer at low, nominal or high M_b) |
| a3 eps 0.01 | alt | none | none | none | **DOES NOT BITE** | none |
| a3 eps 0.1 (headline eps) | canonical | none | CANNOT TELL (N 1: NGC 185, p_tr 0) | none | **CANNOT TELL, FRAGILE** | M_b high in A1: no passer, DOES NOT BITE |
| a3 eps 0.1 | alt | none | none | none | **DOES NOT BITE, FRAGILE** | M_b low in A1: NGC 185 passes (N 1, CANNOT TELL) |
| a3 eps 1 | canonical | CANNOT TELL (N 1: Leo I, p_tr 1.000) | ALLOWED (N 3, U 0) | says nothing (Leo I intact) | **ALLOWED (M31 only; MW CANNOT TELL), FRAGILE** | none found |
| a3 eps 1 | alt | CANNOT TELL (N 1: Leo I, p_tr 0.464) | ALLOWED (N 3, U 0) | says nothing | **ALLOWED (M31 only; MW CANNOT TELL), FRAGILE** | none found |

FRAGILE always, as the page says (it hangs on Q_*). Each host's word holds only if that host is calm. The MW word for a1 rests on the Milky Way being calm.

Plain reading: in a1 the price bites on the Milky Way. Small dwarfs with tiny star shares (Canes Venatici I and II, Carina, Leo V) and Leo I would not stay bound if they paid it. In a3 the calm potential carries gamma h, so the host's pull on the satellite's zone is much larger, d_eq shrinks, and almost no real satellite can be stirred. Then the price mostly cannot bite.

## Section 1, A1 (which satellites pass, M_b nominal)

d_eq = sqrt(G M_* / g_host,Pi); pass if d_eq >= r_1/2 (3D, 4/3 of `rhalf_sph_physical`). In a1, g_host,Pi = y_b, so A1 is the same on both footings.

| host | version | canonical passers | alt passers |
|---|---|---|---|
| MW | a1 | 8: Canes Venatici I, Canes Venatici II, Carina, Fornax, Leo I, Leo II, Leo V, Sculptor | same 8 |
| MW | a3 eps 0.01 | 0 | 0 |
| MW | a3 eps 0.1 | 0 | 0 |
| MW | a3 eps 1 | 1: Leo I | 1: Leo I |
| M31 | a1 | 11: And II, And VI, And VII, And XVI, Cas II, Cas III, IC 10, Lacerta I, LGS 3, NGC 147, NGC 185 | same 11 |
| M31 | a3 eps 0.01 | 0 | 0 |
| M31 | a3 eps 0.1 | 1: NGC 185 | 0 |
| M31 | a3 eps 1 | 3: IC 10, NGC 147, NGC 185 | 3: same |

Rows in M_b:
- MW a1: low 9 (adds Pisces II); high 4 (Fornax, Leo I, Leo II, Sculptor). Both footings.
- M31 a1: low 14 (adds And XX, And XXII, And XXIX); high 8 (drops And II, Cas II, Cas III). Both footings.
- MW a3 eps 1: Leo I at low, nominal and high. eps 0.01, 0.1: none at any row.
- M31 a3 eps 0.1: canonical NGC 185 at low and nominal, none at high; alt NGC 185 at low only. eps 1: the same 3 at every row. eps 0.01: none.

Per-satellite d_eq values for every version and footing are in `out_sec1.txt`.

Sample sizes after the page's cuts: MW 52 satellites (Sagittarius, LMC, SMC out by name; Eridanus II out at 371.7 kpc; Carina IV has no speed; 13 unconfirmed). M31 32 satellites (M32 and NGC 205 out by name; And XVIII, And XXVIII and Perseus I out beyond 300 kpc; 5 with no speed; Triangulum IV unconfirmed).

## Section 1, A2

- Q_lo = 4.856e-12 Msun pc^-3 (km/s)^-3 (rho(r_sp) = 2.947e-6 Msun/pc^3, sigma = 84.67 km/s).
- Q_own lies between 2.6e-6 (And XIX) and 0.15 (Tucana V) Msun pc^-3 (km/s)^-3. Every satellite with a measured spread has Q_own above Q_lo by a factor 5e5 to 3e10. So for every A1 passer there is a window Q_lo < Q_* < Q_own where it is calm and a range Q_* > Q_own where it is stirred. The price CAN bite. Whether it does hangs on Q_* (FRAGILE by construction). All values in `out_sec1.txt`.
- Range of L that lets any real satellite be stirred (10 pc up to the largest d_eq among A1 passers, M_b nominal):
  - MW: a1, 10 pc to 3.51 kpc (Fornax), both footings. a3 eps 1: 10 to 424 pc canonical, 10 to 405 pc alt (Leo I). a3 eps 0.01 and 0.1: none.
  - M31: a1, 10 pc to 8.66 kpc (IC 10), both footings. a3 eps 0.1: 10 to 682 pc canonical (NGC 185), none on alt. a3 eps 1: 10 pc to 2.03 kpc canonical, 1.94 kpc alt (NGC 147). eps 0.01: none.
  - Any L above about 8.7 kpc lets no real satellite be stirred, in any version.

## Section 2, B1 (p_tr per satellite)

Vote at M_b high; row at nominal. U_off is the price-off mutation.

| host / version / footing / M_b | N | U | n(p >= 0.95) | word | U_off | p_tr per satellite |
|---|---|---|---|---|---|---|
| mw / a1 / canonical / high | 8 | 5.247 | 5 | EXCLUDED | 0.183 | CVn I 1.000, CVn II 1.000, Carina 1.000, Fornax 0.000, Leo I 1.000, Leo II 0.035, Leo V 0.955, Sculptor 0.257 |
| mw / a1 / canonical / nom | 8 | 6.867 | 6 | EXCLUDED | 0.339 | CVn I 1.000, CVn II 1.000, Carina 1.000, Fornax 0.000, Leo I 1.000, Leo II 0.888, Leo V 0.979, Sculptor 1.000 |
| mw / a1 / alt / high | 8 | 4.428 | 4 | EXCLUDED | 0.155 | CVn I 1.000, CVn II 1.000, Carina 1.000, Fornax 0.000, Leo I 0.464, Leo II 0.011, Leo V 0.953, Sculptor 0.000 |
| mw / a1 / alt / nom | 8 | 6.784 | 6 | EXCLUDED | 0.297 | CVn I 1.000, CVn II 1.000, Carina 1.000, Fornax 0.000, Leo I 1.000, Leo II 0.806, Leo V 0.978, Sculptor 1.000 |
| mw / a3 eps 1 / canonical / high | 1 | 1.000 | 1 | CANNOT TELL | 0 | Leo I 1.000 |
| mw / a3 eps 1 / canonical / nom | 1 | 1.000 | 1 | CANNOT TELL | 0 | Leo I 1.000 |
| mw / a3 eps 1 / alt / high | 1 | 0.464 | 0 | CANNOT TELL | 0 | Leo I 0.464 |
| mw / a3 eps 1 / alt / nom | 1 | 1.000 | 1 | CANNOT TELL | 0 | Leo I 1.000 |
| m31 / a1 / canonical / high | 11 | 0 | 0 | ALLOWED | 0 | all 0 |
| m31 / a1 / canonical / nom | 11 | 2 | 2 | STRAINED | 0 | Cas II 1, Lacerta I 1, the other nine 0 |
| m31 / a1 / alt / high | 11 | 0 | 0 | ALLOWED | 0 | all 0 |
| m31 / a1 / alt / nom | 11 | 2 | 2 | STRAINED | 0 | Cas II 1, Lacerta I 1, the other nine 0 |
| m31 / a3 eps 0.1 / canonical / high and nom | 1 | 0 | 0 | CANNOT TELL | 0 | NGC 185 0 |
| m31 / a3 eps 1 / both footings / high and nom | 3 | 0 | 0 | ALLOWED | 0 | IC 10 0, NGC 147 0, NGC 185 0 |

All other host, version and footing cells have N = 0 (CANNOT TELL in B1; DOES NOT BITE where neither host has a passer).

Stars' shares s_* of the MW a1 passers: CVn I 0.015, CVn II 0.0071, Carina 0.049, Fornax 0.205, Leo I 0.249, Leo II 0.068, Leo V 0.013, Sculptor 0.099. M31 a3 eps 1 passers: IC 10 1 (no spread measured), NGC 147 1 (0.5 M_*/M_1/2 > 1), NGC 185 0.566. So the a3 eps 1 M31 ALLOWED rests on three bright dwarfs on whose centre of mass the price acts little or not at all.

Nominal apocentres, and the M31 kind speeds and R_proj, are in `out_b1.txt` and `out_sec1.txt`.

## Section 2, B2 (MW satellites in B1 with a measured spread)

a1: 8 satellites. a3 eps 1: Leo I only. a3 eps 0.01 and 0.1: none.

| version / footing | run | broken | B2 word |
|---|---|---|---|
| a1 canonical | 1 Gyr f = 2/3 (vote) | 2 of 8 (CVn I, Carina) | STRAINED |
| a1 canonical | 1 Gyr f = 1 (row) | 2 of 8 (CVn I, Carina) | STRAINED |
| a1 canonical | 0.5 Gyr f = 2/3 (row) | 1 of 8 (Carina) | says nothing |
| a1 canonical | 0.5 Gyr f = 1 (row) | 3 of 8 (CVn I, Carina, Sculptor) | STRAINED (my reading, see choices) |
| a1 alt | 1 Gyr f = 2/3 (vote) | 2 of 8 (CVn I, Carina) | STRAINED |
| a1 alt | 1 Gyr f = 1 (row) | 3 of 8 (CVn I, Carina, Sculptor) | STRAINED (my reading) |
| a1 alt | 0.5 Gyr f = 2/3 (row) | 1 of 8 (Carina) | says nothing |
| a1 alt | 0.5 Gyr f = 1 (row) | 4 of 8 (CVn I, Carina, Leo V, Sculptor) | EXCLUDED |
| a3 eps 1, both | 1 Gyr and 0.5 Gyr, f from the sphere estimate (vote) and f = 2/3 (row) | 0 of 1 | says nothing |

Offsets of the stars' median centre from the halo centre at 1 Gyr, a1 f = 2/3 vote, in units of r_1/2:
- canonical: CVn I 1.91, CVn II 0.41, Carina 68.5, Fornax 0.42, Leo I 0.14, Leo II 0.20, Leo V 0.68, Sculptor 0.64.
- alt: CVn I 60.8, CVn II 0.48, Carina 93.9, Fornax 0.50, Leo I 0.15, Leo II 0.21, Leo V 0.78, Sculptor 0.76.

a3 eps 1, Leo I, vote f: 0.18 (canonical), 0.21 (alt). Offsets are not tested against data: CANNOT TELL on offsets. All ratios, offsets and the share within 3 r_1/2 are in `out_b2.txt`.

## Section 3, known answers and the control

- Kepler, circular orbit apocentre: relative error 6.6e-9 in Newton and 2.4e-11 with the law's tabulated potential (line 1e-4). PASS.
- Integrator energy over 1 Gyr (Newton, eccentric orbit, leapfrog, 20000 steps): relative error 2.9e-12 (line 1e-6). PASS.
- M31 itself: theta = 2e-8 rad (rounding), Delta v = 0. PASS.
- Checks of my coordinates against the LVDB columns: my Galactocentric distances match `distance_gc` to 0.05 kpc. My GSR speeds match `velocity_gsr` to 0.03 km/s.
- B2 alone runs: half-light radius and spread are within 25 per cent of the start for every satellite and both times. The largest change is about 4 per cent (Leo I, a3 eps 1). PASS, so B2 is not CANNOT TELL.
- The halo centre, integrated back and then forward, returns to today's place to better than 1 pc. PASS.
- **Mutation (price off), separate files `out_priceoff_*`:**
  - B1, MW a1: U_off = 0.183 (canonical, high M_b), 0.155 (alt, high); 0.339 and 0.297 at nominal. That is <= 0.1 N = 0.8. PASS.
  - B1, M31: U_off = 0 in every cell. PASS. MW a3 eps 1: U_off = 0.
  - B2: 0 broken in every run. Offsets of host runs differ from the alone runs by at most about 0.015 r_1/2 (for example CVn I 0.044 against 0.053). The line is 0.1 r_1/2. PASS.
  - The separation vanishes when the price is off. The program is not at fault.

## Choices I made where the page leaves a detail open

1. MW sample: every row of `dwarf_mw.csv` that passes the cuts, including those LVDB lists with host = lmc (Carina II and III, Horologium I, Hydrus I, Reticulum II, Phoenix II, Pictor II, DELVE 2). Distance is my own Galactocentric r at nominal values. None of the LMC-listed ones passes A1, so this choice does not move B1.
2. M31 sample: every row of `dwarf_m31.csv` that passes the cuts, with the 300 kpc cut on `distance_m31`. This includes And XXII, which LVDB lists with host = M33; it passes A1 only at low M_b in a1. And XVIII has no `distance_host`; its `distance_m31` is 427 kpc, so it is out.
3. "Measured" spread means `vlos_sigma` is given. An upper limit only (`vlos_sigma_ul`) counts as not measured: s_* = 1, no Q_own, not in B2. IC 10 has no spread: s_* = 1.
4. M_* = 2 L_V from `M_V`, with M_V,sun = 4.83. r_1/2 (3D) = 4/3 of `rhalf_sph_physical` (pc, projected, circularised). M_1/2 = 3 sigma^2 r_1/2 / G with the 3D r_1/2.
5. B1 MC: Gaussian draws of distance, v_los, pmra (taken as pmra cos dec, the LVDB convention) and pmdec, each with sigma = mean of the two quoted sides. Distance draws clipped at 1 kpc (never reached). s_* and the A1 membership are held at nominal values in the draws. Seed 20261227.
6. Coordinates: my own ICRS to Galactic matrix. The Galactic centre is taken at l = 0, b = 0 (not Sgr A*'s exact place), R0 = 8.18 kpc. Tilted by asin(z_sun / R0) with z_sun = 20.8 pc. Solar motion (12.9, 245.6, 7.8) km/s. The LVDB columns agree with this to the digits above.
7. Transient test: the apocentre exceeds 1 Mpc exactly when E - Phi_eff(1 Mpc) - L^2/(2 (1 Mpc)^2) > 0. This holds because r^3 times the pull rises with r, so the radial energy has one hump. Phi_h is tabulated on a log grid from 1e-4 to 1e5 kpc. A Kepler and law apocentre check confirms the table.
8. M31 rule: v_GSR is computed by me from heliocentric speeds with the same solar motion (M31: v_GSR = -113.67 km/s). R_proj = 776 kpc x sin(theta). err = mean of `vlos_systemic_em`/`_ep`. A negative kind speed would be set to 0 (none was negative). All the speed is sideways at R_proj.
9. Words: a host cell with N < 3 is CANNOT TELL. Over hosts and B2 I take the harsher word, where EXCLUDED > STRAINED > ALLOWED. I do not count CANNOT TELL as harsher than ALLOWED, so a3 eps 1 reads ALLOWED (M31) with MW CANNOT TELL. A version and footing with no A1 passer in either host is DOES NOT BITE. If any one host has a passer, the word is not DOES NOT BITE (a3 eps 0.1 canonical: CANNOT TELL).
10. B2 word: the page gives EXCLUDED for broken >= 3 and >= half, and STRAINED for broken = 2. It does not say what 3 or more broken but fewer than half means. I read that as STRAINED (it only occurs in rows: a1 canonical 0.5 Gyr f = 1, 3 of 8; a1 alt 1 Gyr f = 1, 3 of 8).
11. B2 halo: cored isothermal rho0/(1 + (r/r_c)^2), r_c = 0.5 r_1/2 (3D). Mass inside r_1/2 = M_1/2 - M_*/2. Constant mass (point mass) beyond d_eq of that version and footing at M_b nominal and today's r. Rigid.
12. B2 stars: 2000 test bodies, Plummer with scale a = projected half-light radius, truncated at 10 a. Isotropic Gaussian speeds with sigma_r(r) from the Jeans equation in the halo's (cut) mass profile. Stars feel the halo plus the host's y_b + f h(y_b) at their own places (tides included), M_b nominal. In a3, f comes from the page's formula at each star's place, x = law(y_b)/a0.
13. B2 halo centre: the B1 price orbit, centre-of-mass pull y_b + s_* f h with f = 1 as in B1, M_b nominal, today's nominal place and speed integrated back T, then forward with the stars (kick-drift-kick leapfrog). The step is 1/200 of the core period, at least 2000 steps.
14. B2 measures: the half-light radius is the 3D median distance of stars from their component-wise median centre. "Within 3 r_1/2" uses the 3D r_1/2. The spread for the 25 per cent check is the rms 1D velocity spread. The alone run for a given satellite uses the same random stars (same seed) as its host run.
15. The 0.5 Gyr row is a separate run started 0.5 Gyr ago, ending today. It is compared with the alone run at 0.5 Gyr.
16. B2 for a3 at eps = 0.01: there is no passer, so nothing ran. The page names eps 0.1 and 1 only.
17. Price-off mutation: B1 with s_* f = 1. In B2, the halo centre and the stars both feel the full host law y_b + h(y_b), each at its own place, so only tides separate them.
18. Numpy only, one thread. matmul emitted spurious divide-by-zero warnings (a known numpy/Accelerate quirk on macOS). The results match LVDB's own columns, so I silenced them (`-W ignore`) in later runs.

## Red-team notes owed (not done here)

- **Small star shares drive the MW a1 transients.** CVn I, CVn II, Carina and Leo V have s_* of 0.007 to 0.05. Binaries inflating spreads would lower s_* further and make it worse for the theory.
- **Rows that sit near the line.** Leo I (possible first infall) and Sculptor, Leo II cross between transient and bound as M_b moves from nominal to high. The host's ordinary mass, hot gas included, sets this.
- **M31 rows ride on the kind line-of-sight rule.** Cas II and Lacerta I are transient only at nominal M_b.
- **The a3 results depend on two things.** Large gamma (1 + 1/eps) makes d_eq small. The a3 eps 1 M31 ALLOWED comes from bright dwarfs with s_* near 1.

Termination line: SPS6 blind second program; information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
