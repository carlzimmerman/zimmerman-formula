# MBF12_isolated_blind (part B, blind): RESULT

Blind lane of the MBF start and isolated-galaxy addendum, part B. It read only the addendum's header, B2, B3, B4 and L,
V3_FULL_PICTURE lines 25-60, the external-field decision file and data or model files (list in CANDIDATES.md). It
concerns the mu_K = 0 version, in which the action delivers the law; P9 is not evaluated. Information only: it adopts
nothing and moves no gate word; the rows keep their grading. kappa = 1/2, 5.41 and L* are FITTED. The footings
(canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) are never pooled. The charge is cold dark energy, a gravitating field
component, never a particle. Nothing here says the data favour the framework.

Commits: CANDIDATES 5d162057a0 (alone, before any number); scripts and outputs 0dbb210ba9; this file and DEPARTURES.md
in the next commit.

## In five lines

1. **Analytic word: PUSH-EQUALS-EFE.** With the galaxy's own charge held, the charge is pushed relative to its baryons
   by exactly grad Xi_ext, and grad Xi_ext is exactly the vector that adds to grad phi_int inside mu. This holds for a
   held source, an unheld source, with tides and in the deep limit. A law with an external-field effect pushes the
   charge by that same field; no push means no external-field effect.
2. **No restoring force holds the charge against it.** A rigid shift meets only the baryons' Newtonian field difference,
   which is zero on any shell that encloses the baryons. On the side where the push points away from the baryons it
   stays below g_bar(r) (below 0.75 g_bar(r) for a point mass) for any shift smaller than r. So the charge drains where
   g_bar < g_X, the r_t edge of B2.
3. **Reading (ii), actual field (the Milky Way's graded reading): ISOLATED-EXPOSED (0) on both footings.** No SPARC
   galaxy is exposed at g_X (11 of 109 at the r_t/2 edge). In the Milky Way (census C0, r_t = 88.6 kpc, t_f(r_t) =
   4.9 Gyr), 6 of 13 outer globulars and 24 of 54 confirmed satellites are exposed within 10 Gyr. Nothing is exposed
   within 3 Gyr, and the DR4-era curve region is not exposed.
4. **Readings (i) and (iii), Newtonian-source: ISOLATED-EXPOSED (66) canonical and (68) alt, out of 109.** The push is
   about 13 times larger (median 7.8e-12 / 8.6e-12 m/s^2) and reaches 100 / 101 galaxies at the r_t/2 edge.
5. **Mutation met.** With grad Xi_ext dropped from the charge's force law, the push is zero, the identity fails
   (PUSH-DIFFERS), and nothing is exposed (ISOLATED-SAFE everywhere).

## B-1, the analytic step (`mbf12_analytic.py`, `.out`, `.json`)

Equations: the weak-field system of V3_FULL_PICTURE section 2 with mu_K = 0.

- **Identity of the field equations.** Eliminating rho_tau between Poisson and the hold equation gives, for any phi and
  Xi, div(mu(|grad Xi|/a0) grad Xi) = 4 pi G rho_b + lap(Xi - phi) (sympy, generic functions: HOLDS).
- **Push.** Split the fields into a part made by the galaxy (int) and a part made by distant structure (ext). The
  galaxy's charge is held: Xi_int = phi_int + C. The baryons' centre falls at -grad phi_ext(O). A charge element at rest
  in the galaxy's frame then feels P = grad Xi_ext + (tidal part of phi_ext). The tidal part acts on the baryons there
  too. The vector inside mu is grad Xi = grad phi_int + E with E = grad Xi_ext. So P = E up to the shared tide
  (sympy: HOLDS, generic and with a quadratic tidal potential).
  - **Held source** (Xi_ext = phi_ext + C'): P = E = grad phi_ext = -g_ext. The galaxy's charge does not fall at all
    (its absolute acceleration is 0); its baryons fall away from it at the full actual external acceleration. The
    remainder lap(Xi - phi) is 0, so the law is exactly AQUAL with external field E. The push size is the actual
    field: nu(e_N) e_N a0 if the record's number is the source's Newtonian field, e_N a0 if it is the actual field.
  - **Unheld source** (Xi_ext = -e.r, e != g): P = E = -e. The identity still holds. What differs is the push against
    the free fall, by grad(Xi_ext - phi_ext), the source's own charge out of hold. The field identity gains
    lap(Xi_ext - phi_ext), the ambient unheld charge density.
  - **Deep limit** (J_Y -> -1): lap Xi_ext = 4 pi G rho_tau,ext, so Xi_ext is the Newtonian potential of the distant
    charge. For a held source the push is sqrt(g_N a0); nu(y) y = sqrt(y) + y/2 + ... (sympy series), so
    nu(e_N) e_N a0 -> sqrt(e_N) a0.
- **Word: PUSH-EQUALS-EFE.** No term differs between the push and the external field in the law.
- **Restoring force (rigid shift).** The hold equation is translation covariant in isolation, so a held charge shifted
  by d against its baryons feels f(r) = g_N,b(r) - g_N,b(r - d) per unit charge (sympy: HOLDS). Only the baryons'
  Newtonian field enters. Numerical checks with point-mass baryons:
  - net force on a shifted shell that encloses the baryons: below 1e-16 (shell theorem, control C6);
  - local force per unit shift: +2 g_b/r along a radial shift (anti-restoring), -g_b/r for a transverse shift;
  - on the downstream side, the largest inward force over all shifts |d| < s r is 0.36, 0.56, 0.67 and 0.75 g_b(r) for
    s = 0.25, 0.5, 0.75 and 0.99.

  Proof: for |d| < r the image point (r - d) lies on the same side, so -g_N,b(r - d) adds an outward piece, and the
  inward force stays below g_bar(r). Where g_X > g_bar(r), no shift smaller than r can hold the charge at r against the
  push, so it drains. That is B2's r_t edge, as a necessary condition. A non-rigid rearrangement of the charge is outside
  this rigid analysis.
- **Kinematics behind t_f** (control C1): a constant g = 1.191e-12 covers 50 kpc in 1.6129 Gyr, integrated, equal to
  sqrt(2r/g). The factor 2.3 is B2's and is checked by B-3 in the open lane, not here.

## B-2, the counts (`mbf12_counts.py`, `.out`, `.json`, `_per_galaxy.tsv`; recount `mbf12_handcheck.py`)

**SPARC set-up.** Upsilon_disk 0.5, Upsilon_bulge 0.7, gas as given. The external field is Chae et al. 2021 Table 3
maxclu, converted with Chae's own a0 = 1.2e-10. 109 galaxies have e_N on disk; 66 of the 175 are missing. Columns
below: galaxies exposed in time at R_last out of 109, with the points beyond the exposed radius r_t summed over the
exposed galaxies in parentheses.

| footing | reading | g_X, 10 Gyr | g_X, 3 Gyr | 4 g_X, 10 Gyr | 4 g_X, 3 Gyr | median g_X (m/s^2) |
|---|---|---|---|---|---|---|
| canonical | (i) Newtonian-source | 66 (453) | 66 (453) | 100 (1048) | 100 (1048) | 7.81e-12 |
| canonical | (ii) actual field | 0 (0) | 0 (0) | 11 (46) | 9 (43) | 6.01e-13 |
| canonical | (iii) baryons-only = (i) on Chae's baryon field | 66 (453) | 66 (453) | 100 (1048) | 100 (1048) | 7.81e-12 |
| alt | (i) | 68 (503) | 68 (503) | 101 (1076) | 101 (1076) | 8.55e-12 |
| alt | (ii) | 0 (0) | 0 (0) | 11 (46) | 9 (43) | 6.01e-13 |
| alt | (iii) | 68 (503) | 68 (503) | 101 (1076) | 101 (1076) | 8.55e-12 |

**Galaxies exposed at the strictest cut (g_X, 3 Gyr):**
- **Readings (i) and (iii), canonical, 66 galaxies:** D512-2, D564-8, DDO064, DDO154, DDO168, DDO170, F563-1, F563-V1,
  F565-V2, F567-2, F568-3, F568-V1, F571-8, F571-V1, F574-1, F574-2, NGC0100, NGC2683, NGC2841, NGC3198, NGC3726,
  NGC3741, NGC3769, NGC4013, NGC4183, NGC4214, NGC4559, NGC5033, NGC5055, NGC5585, PGC51017, UGC00634, UGC00891,
  UGC04499, UGC05005, UGC05716, UGC05721, UGC05750, UGC05764, UGC05829, UGC05986, UGC06399, UGC06446, UGC06614,
  UGC06667, UGC06818, UGC06930, UGC06983, UGC07089, UGC07125, UGC07261, UGC07399, UGC07524, UGC07559, UGC07577,
  UGC07603, UGC07608, UGC07690, UGC07866, UGC08286, UGC08490, UGC08550, UGC08837, UGC09133, UGC12732, UGCA281.
- **Alt, 68 galaxies:** the same 66 plus UGC05999 and UGC06787.
- **Reading (ii):** none, on either footing.
- **Reading (ii) at the r_t/2 edge** (4 g_X, 10 Gyr): D512-2, D564-8, DDO154, DDO170, F571-V1, NGC3741, NGC3769,
  UGC06614, UGC07125, UGC07261, UGC08490. At 3 Gyr, the same without NGC3769 and UGC06614.

**Information (counts at g_X, 10 Gyr, canonical / alt):**
- (i) with e_N moved by -0.288 / +0.288 dex (the median quoted error): 48-83 / 55-85.
- (i) with stellar Upsilon moved by +-0.1 dex: 64-73 / 67-77.
- (i) with e_N read in footing units (no 1.2e-10 conversion): 63 / 68.
- (ii) with e_N + 0.288 dex: 4 (D564-8, DDO154, DDO170, NGC3741); with -0.288 dex, Upsilon moved, or footing units: 0.
- Baryons-only noclu (observed baryons only, Newtonian-source): 11 / 13.
- Subsets at (i): EFT1's 82, 49 / 50; Q <= 2 and Inc >= 30, 58 / 59 of 94.

**Checks.**
- The independent recount (pure Python, separate parsing) agrees at every footing, reading, cut and time.
- C4 (EFT1 U = Chae maxclu): PASS.
- C2 (NGC 2841 never exposed) FAILED at readings (i) and (iii), because its last point really lies below the push (6.00e-12 against
  6.97e-12 / 7.64e-12); it passes at (ii). See DEPARTURES item 2.

**Milky Way set-up.** The record's census control C0 (McMillan 2017 stars, 5.455e10 here, C3 PASS; the bulge 8.878e9
matches the record's 8.8775e9) plus McMillan 2017 HI and H2 gas (1.19e10), 6.645e10 Msun in all. The baryonic circular
speed at R0 = 8.178 kpc is 176.7 km/s. The low census end L1 (stars 2.64e10, gas unchanged) is beside it. Tracer sets
are exposed when a member radius has g_bar < g_X and t_f <= 10 Gyr. R_3 = 99.5 kpc is stated beside.

| reading (footing) | g_X (m/s^2) | r_t C0 / L1 (kpc) | t_f(r_t) C0 | sets exposed, C0 census (10 Gyr) |
|---|---|---|---|---|
| **(ii) actual, GRADED** (both) | 1.191e-12 | 88.6 / 67.9 | 4.94 Gyr | outer globulars 6/13 (AM 1 120 kpc, Eridanus 90, NGC 2419 96, Pal 3 98, Pal 4 104, Crater 147; t_f 4.97-6.36 Gyr); satellites 24/54 confirmed, 33/68 all LVD (t_f 4.95-8.49 Gyr); DR4 curve region NO; Bird 2022 halo (73 / 52 kpc) NO (yes at the r_t/2 edge); none within 3 Gyr |
| (i) Newtonian-source (canonical / alt), info | 1.117e-11 / 1.221e-11 | 29.7 / 22.7 (alt 28.5 / 21.6) | 0.93 Gyr | measured DR4-era points (last 27.31 kpc) NOT exposed on C0, only the 30 kpc region edge (7 measured points on L1); Bird halo 2/2; globulars 13/13; satellites 49/54 |
| (iii) baryons-only (canonical / alt), info | 4.99e-12 / 5.47e-12 | 44.0 / 34.1 (alt 42.1 / 32.6) | 1.70 Gyr | Bird halo 2/2; globulars 8/13; satellites 41/54; DR4 curve region NO |

The satellites exposed at (ii) on C0 (confirmed): Antlia II, Aquarius II, Canes Venatici I, Canes Venatici II, Carina,
Carina IV, Centaurus I, Columba I, Crater II, Fornax, Grus I, Hercules, Hydra II, Leo I, Leo II, Leo IV, Leo V, Leo VI,
Pegasus III, Pegasus IV, Pisces II, Reticulum III, Sextans, Ursa Major I. On L1 the Bird K giants (73 kpc, t_f 4.48 Gyr)
and Pal 14 (68.5 kpc) join. Eridanus II (372 kpc) lies beyond the t_f = 10 Gyr radius (363 kpc). On the monopole of
the census total, r_t = 88.2 kpc (handcheck), against 88.6 kpc with the disc geometry.

**Illustration, a 4e8 Msun dwarf** (point mass; Plummer with half-mass radius 1 kpc in parentheses):
- At the graded 1.191e-12: r_t = 6.84 (6.78) kpc, t_f(r_t) = 1.37 Gyr; r_t/2 = 3.42 (3.29) kpc, t_f 0.97 Gyr.
- At reading (i): r_t 2.23 / 2.14 kpc, t_f 0.26 / 0.24 Gyr. At the r_t/2 edge the Plummer body's pull is below 4 g_X
  everywhere.
- At reading (iii): r_t 3.34 / 3.19 kpc, t_f 0.47 / 0.44 Gyr.
- Information, the same dwarf as a Milky Way satellite, its push being the Milky Way's own pull on the law: at 50, 100
  and 250 kpc, r_t = 1.63, 2.38 and 3.83 kpc, with t_f 0.16, 0.28 and 0.57 Gyr (canonical; alt within 5 per cent).

## Words (B3), per footing and reading

| footing | reading | lane word | n / 109 | 3 Gyr | r_t/2 edge 10 / 3 Gyr | Milky Way sets exposed (C0) |
|---|---|---|---|---|---|---|
| canonical | (i) | ISOLATED-EXPOSED (66) | 66 | 66 | 100 / 100 | halo, globulars, satellites (information) |
| canonical | (ii) | ISOLATED-EXPOSED (0) | 0 | 0 | 11 / 9 | **outer globulars, satellites (GRADED)** |
| canonical | (iii) | ISOLATED-EXPOSED (66) | 66 | 66 | 100 / 100 | halo, globulars, satellites (information) |
| alt | (i) | ISOLATED-EXPOSED (68) | 68 | 68 | 101 / 101 | halo, globulars, satellites (information) |
| alt | (ii) | ISOLATED-EXPOSED (0) | 0 | 0 | 11 / 9 | **outer globulars, satellites (GRADED)** |
| alt | (iii) | ISOLATED-EXPOSED (68) | 68 | 68 | 101 / 101 | halo, globulars, satellites (information) |

Mutation twin (`*_MUTATE.*`): PUSH-DIFFERS (residual -grad Xi_ext), push 0, nothing exposed, ISOLATED-SAFE in every
cell; expectation MET in both scripts.

**What the words mean and do not mean.**
- They concern the mu_K = 0 version only, not form B at P9, where the placement is by rule (NOT EVALUABLE there).
- "Exposed" means that the rigid-push bound, with B2's drain time, puts the galaxy's charge at its last measured radius
  (or at a Milky Way tracer's radius) outside the region where the baryons can hold it. Neither this lane nor its
  numbers show that the charge is gone from any real galaxy; B-3 (open lane) calibrates t_f and r_t.
- The rows these words bear on are G1 and the other SPARC rows (readings i and iii), G12 (DR4 curve: not exposed on the
  graded reading), G13a and G10 (outer halo and satellite radii under the graded reading). That is for Carl; no gate
  word moves and the rows keep their grading.

## Not run

- B-3 calibration (the open lane's).
- Lean certificate (the open lane's).
- A hot corona in the Milky Way model.
- A non-rigid rearrangement, or the co-falling state, of the charge.
- The restoring bound for disc geometry.
- mu_K > 0 and P9.
- Per-star radii of the outer halo samples, and a published DR4 curve table (neither is on disk).

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
