# MBF11 (part B, open lane): do bodies the hosted result calls hosts carry the same exposure? CANDIDATES

Written and committed alone, before any script or number of this lane. The contract is
`../FROZEN_CRITERIA_START_AND_ISOLATED_ADDENDUM.md` (header, Part B sections B1 to B4, section L; frozen at 5db076a1ab).
Where this file is silent, the addendum holds; where they differ, the addendum holds and the difference is logged in
`DEPARTURES.md`.

Information only. Adopts nothing; no gate word moves; the rows keep their grading (the hosted rows their static grading,
Carl's decision 2026-12-05c). README, STANDING, the flagship and the website are untouched. kappa = 1/2, 5.41 and L*
FITTED. The footings (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) are run separately and never pooled. The clock's
charge is cold dark energy, a gravitating field component, never a particle. Nothing here says the data favour the
framework. mu_K = 0 only; P9 is not evaluated (placement by rule). The blind lane MBF12 is not read by this lane.

## 1. B-1, the analytic step (sympy `mbf11_analytic.py`, Lean `MBF11.lean`)

Premises, from `covariant_push_2026_10_22/V3_FULL_PICTURE.md` lines 47 and 53-56: the hold equation
div[c(|grad Xi|) grad Xi] - mu_K^2 Xi = 4 pi G rho_tau with c = 1 - mu = 1/(1 + |grad Xi|/a0); Poisson with all mass;
D v_tau/Dt = -grad phi + grad Xi; D v_b/Dt = -grad phi. The galaxy's baryon centre of mass at release accelerates at
-grad phi_ext (no net self-force of the static configuration: the Bekenstein-Milgrom momentum identity of U1 T3, a premise
here, checked numerically by MBF5's "selfb" to 0.7 per cent of g_ext).

Split Xi = Xi_int + Xi_ext and phi = phi_int + phi_ext (Xi_ext, phi_ext: the fields of distant structure at the galaxy).
The script derives, symbolically, in 3-D components:
- **A1** the relative acceleration of a charge element against a baryon at the same point is grad Xi (identity of the
  force law, no regime used);
- **A2** the push on the galaxy's charge relative to its baryon centre of mass, with the internal part in its held state
  (grad(Xi_int - phi_int) = 0 at release), is grad Xi_ext;
- **A3 held source** (Xi_ext = phi_ext + C at the galaxy): push = grad phi_ext = grad Xi_ext; the charge itself feels no
  force from the distant source (T3) and the baryons do;
- **A4 unheld source** (Xi_ext = phi_ext + s.x + C): push = grad phi_ext + s = grad Xi_ext; it differs from the baryons'
  external acceleration by s, and that term is written out;
- **A5 the field in the law:** far from the galaxy's own sources |grad Xi| -> |grad Xi_ext|, so the external field that
  enters c(|grad Xi|) is |grad Xi_ext|, the size of the push (A2);
- **A6 deep limit and every regime:** the push contains no c and no a0, so it is the same for c -> 1 - x (deep), c -> 1/x
  (Newtonian) and the exact c; the regime only changes how Xi_ext follows from its sources (the reading question, (i)
  against (ii)).

Word: **PUSH-EQUALS-EFE** if A2 and A5 give the same vector in every case A3, A4, A6; **PUSH-DIFFERS** otherwise, with
the term. Named in advance as terms that are not part of the identity and are reported, not graded: tides across the
galaxy (the gradient of grad Xi_ext, order r/D), and the time-dependent back-reaction of a lagging charge on the baryons
(it changes the fall rate after release, not the push at release; B-3 measures it).

**Lean** `MBF11.lean` (no sorry; axioms reported; compiled from `fable_independent_2026/lean_2026` with
`nice -n 10 lake env lean <absolute path>`, output in `compile.txt`): the push identity in any additive group of
vectors (A1, A2, A3, A4), its norm equal to |grad Xi_ext|, push = 0 iff grad Xi_ext = 0; the exposure chain for the
Milky Way on the graded reading with rational inputs (G, census mass, g_X, radii, Gyr): G M_tot / R^2 < g_X (so
g_bar(R) <= G M_tot/R^2 < g_X), and (2.3)^2 (2 R / g_X) <= T^2 at T = 10 Gyr, with its failure at 3 Gyr.
`MBF11_MUTATE.lean` carries the mutated force law (no grad Xi_ext on the charge) and the same claims; every mutated
statement must fail; the file must exit 1 (`compile_MUTATE.txt`).

## 2. B-2, the bound (`mbf11_counts.py`; record numbers only, no download)

**Constants.** G = 6.674e-11, Msun = 1.989e30 kg, kpc = 3.0857e19 m (as EFC1), Gyr = 3.15576e16 s; a0 as the header.

**The push g_X, per reading** (EFC1's kernel nu(y) = 1/(1 - exp(-sqrt(y))) wherever a Newtonian source is turned into
an actual field):

| body | (i) Newtonian source | (ii) actual field | (iii) baryons-only source |
|---|---|---|---|
| Milky Way | EFC1 reading R: x = 1.191329e-12 / a0, g_X = nu(x) x a0 (information) | 1.191329e-12 m/s^2 on both footings: **graded** (Carl's decision 2026-11-12) | EFC1 reading B: e = 2.530020e-13 / a0 (efc1_results.json g_baryons_only), g_X = nu(e) e a0 (information) |
| SPARC (Chae 2021 Table 3, maxclu, the record's EFT1 primary) | e = 10^U x 1.2e-10 / a0 (EFT1's conversion), g_X = nu(e) e a0 | g_X = 10^U x 1.2e-10 m/s^2 (the same on both footings) | Chae's table is itself a Newtonian field of baryons (EFT1 INVENTORY section 1), so with it (iii) is (i). The record's second per-galaxy baryons-only source, EFT1's local KT2017 proxy U_kt (groups as baryons, M = 10^logMK / 6.41), is graded under (iii) as a Newtonian source: e = 10^U_kt / a0, g_X = nu(e) e a0 |

Information beside these: Chae's noclu variant under (i) and (ii); U_kt taken as the actual field; EFC1's R' (0.01273
on alt) for the Milky Way.

**Data.**
- SPARC: `real_research/data/sparc_data/*_rotmod.dat` (175) and `real_research/data/SPARC_Lelli2016c.mrt`, read with
  QX8's loader logic (`closure_2026_11_06/QX8_sparc_exact_field/qx8.py` lines 39-70, copied, not imported).
- **Upsilon, as the record's SPARC rows:** QX8 / LCT1 / EFT1's I50 cell: V_bar^2 = sign(V_gas) V_gas^2 + 0.50 V_disk^2 +
  0.70 V_bul^2; g_bar = V_bar^2 / R. Valid points as QX8's mask at that cell (g_bar > 0, g_obs > 0). R_last is the last
  valid point.
- Chae: `real_research/reviews/directional_efe_2026/laneB_data/chae21_env.csv` (109 rows), as EFT1's `eft1_env.chae()`.
- KT2017 proxy: `closure_2026_12_05/EFT1_external_field_versus_tides_on_sparc/eft1_env.py` `kt_env()`, imported
  read-only with bytecode writing off.
- Milky Way census baryons: EFC1's McMillan 2017 model (`closure_2026_11_12/EFC1_external_field_convention/efc1.py`
  lines 40-61, copied): g_bar(r) = G M_sph(r) / r^2. Information: with MB15 hot gas (EFC1's `m_hot`, 4.3e10 (r/250)^1.5).
- Milky Way tracer sets:
  - **DR4 curve (G12):** the gate's 39 bins, R from `closure_2026_12_21/MGR1_milky_way_gate_rescore/mgr1_sb1_repaired_mwb1.json`
    (radii only); the published DR4 points used by the row reach 20 kpc (Monari, Dillamore) and the slope rows 27.5 kpc;
  - **outer halo tracers:** (a) the DR4 halo run OCR1 / OCR1B, 20 to 80 kpc (RR Lyrae, BHB); (b) PLT1's halo-star rows
    (`closure_2026_11_12/PLT1_outer_mass_vs_literature/plt1_results.json`, rows H, 100 to 200 kpc);
  - **satellites:** (a) the 68 Milky Way satellites of the Local Volume Database on disk
    (`real_research/data/dsph/lvd_dwarf_mw.csv`, column distance_gc); (b) PLT1's satellite and cluster rows (rows S, 100
    to 273 kpc).
  - R_3 = 99.5 kpc (RSC1) is stated beside.

**Exposure (frozen in the addendum, restated).**
- A radius r is exposed when g_bar(r) < g_X (the r_t edge). Information cut: g_bar(r) < 4 g_X (the r_t / 2 edge).
- t_f(r) = 2.3 sqrt(2 r / g_X). Exposed in time: t_f <= 10 Gyr (graded); 3 Gyr is information.
- **Per galaxy:** the exposed radius r_X is the inner end of the outermost unbroken run of valid points with g_bar below
  the cut that ends at R_last. The galaxy counts when R_last is in such a run and t_f(R_last) <= T. "Points beyond the
  exposed radius" are the points of that run with t_f <= T. Also reported: galaxies with any point exposed in time.
- Counts per footing and reading at the four cells (g_X, 4 g_X) x (10, 3 Gyr), out of the galaxies with that reading's
  field on disk; galaxies with no field counted as missing (Chae: 175 - 109; KT proxy: 175 minus those defined). As
  information, the same counts for Chae's 94 with Q <= 2 and i >= 30.
- **Milky Way:** r_X and r_4X from the census g_bar(r); each tracer set is exposed in time when its outermost radius is
  beyond the edge with t_f <= T; members beyond the edge and with t_f <= T are counted.
- **Illustration:** a 4e8 Msun dwarf in the Milky Way's field (g_X as the Milky Way's, each reading): r_X = sqrt(G M / g_X),
  r_4X, t_f there, and the radius reached by the drain in 10 and 3 Gyr (point mass outside the body).

**Controls (known answers, the script stops if one fails):** the census total 6.6814e10 Msun (MWI1 KA1, EFC1) from
M_sph at large r within 0.1 per cent; EFC1's actual fields 0.1193 / 0.0534 a0 (canonical) and 0.1080 / 0.0484 a0 (alt)
for readings R and B within 1e-3 relative, recomputed with EFC1's own a0 values (9.36e-11, 1.13e-10); 109 Chae rows matched to SPARC names; the KT proxy defined for 137 galaxies
with 45 members and U_kt range -13.23 to -10.46 (EFT1 inventory); 175 SPARC rotmod files; nu(e) e = x round trip to
1e-10.

## 3. B-3, calibration (information; `mbf11_core.py`, `mbf11_run.py`, copied from MBF5, never edited there)

- MBF5's core and driver are copied into this folder (renamed; the mutation switch renamed MBF11_MUTATE; outputs in
  `runs/` here). Scaled units G = M = a0 = 1. Multi-stream, effect (ii) (released from rest, no host stream, free fall),
  start S-EFE, mu_K = 0, back-reaction "selfb" (MBF5 DEPARTURES 21).
- x_e = 1.191329e-12 / a0: about 0.012728 (canonical) and 0.010532 (alt).
- **Bodies (Plummer):**
  - Milky-Way-like: M = 6.6814e10 Msun (census), r_h = the census half-mass radius from M_sph, a = r_h / 1.3048;
  - 4e8 Msun dwarf: r_h = 1.0 kpc (a choice, stated here; the record has no 4e8 Msun dwarf; the scalings concern radii
    of several kpc, mostly outside the body).
- Rigid core r_in = 0.05 a (MBF5's Plummer convention), box 2000 r_M, resolution xlo (MBF5's named-system grid).
- **Graded radii:** r_X (Plummer g_N(r_X) = x_e) times 0.25, 0.5, 1, 2, 3. Run length: 2.2 times the predicted t_f at
  3 r_X (about 300 t_M), output every 2 t_M.
- **Measured:** f_EFE (direction-averaged) at each graded radius; t_f as MBF5 (time after which f stays within 0.02 of its
  final value) where the final f < 0.5; the first time f < 0.5; r_s (MBF5: smallest radius beyond which f < 0.5); the
  fall rate a_body / g_ext.
- **The check, within a factor 2:** t_f(run) / t_f(pred) in [0.5, 2] at every graded radius >= r_X where f drains below
  0.5; r_s(run) / r_X in [0.5, 2]. Words: SCALING-HOLDS / SCALING-FAILS (with the direction: the drain deeper or
  shallower, faster or slower). If r_s < r_X / 2, the B-2 counts at g_X are lower bounds (the 4 g_X cell is then the
  nearer one); if r_s > 2 r_X or the charge is kept, the B-2 counts overstate the exposure. Neither changes a B3 word
  (B-3 is information), but the RESULT says which.
- **Checks, where the load allows** (canonical, Milky-Way-like): no back-reaction ("fixed"); resolution lo; box 8000 r_M.
- **Run order:** at most 2 processes at a time, each `nice -n 10`, OMP_NUM_THREADS=1, wall cap 90 min, under 4 GB.
  Process ids are kept in `logs/`.

## 4. Mutation (required)

Drop grad Xi_ext from the charge's force law:
- sympy (`mbf11_analytic.py --mutate` -> `mbf11_analytic_MUTATE.out`): the push becomes grad(Xi_int - phi_int) = 0 in
  the held state; the check "push = grad Xi_ext" must FAIL (exit 1);
- counts (`mbf11_counts.py --mutate` -> `mbf11_counts_MUTATE.out/json`): the push is 0, so t_f is infinite and nothing
  is exposed; the counts must be 0 at every cell and the analytic check must read FAIL;
- calibration (`MBF11_MUTATE=2`, MBF5's mutation 2, which is the same thing in the body frame: the charge then falls
  with the body): f must stay >= 0.99 at every graded radius (canonical, both bodies, 100 t_M); `runs/*_MUTATE2.json`;
- Lean twin as section 1.

## 5. Words (per B3, per footing and per reading)

- Analytic: PUSH-EQUALS-EFE / PUSH-DIFFERS (one word for the lane; it does not depend on footing).
- Lane word: **ISOLATED-EXPOSED (n)** if PUSH-EQUALS-EFE and at least one SPARC galaxy (that reading) or one Milky Way
  tracer set is exposed in time (10 Gyr, g_X cut) at its last measured radius; reported with n out of those with the
  field on disk, the counts at 3 Gyr and at 4 g_X, and the tracer sets exposed. **ISOLATED-SAFE** if there is no push or
  nothing is exposed in time. **NOT EVALUABLE** with what is missing.
- The Milky Way enters the word on its graded reading (ii); under (i) and (iii) its tracer sets are listed as
  information and the word for those readings is set by SPARC, with the Milky Way line shown beside it.
- What they mean and do not mean (stated again in RESULT): the mu_K = 0 version, where the action delivers the law;
  not form B at P9; no gate word moves; the rows keep their grading; the rows each word bears on are listed for Carl
  (the addendum names G1 and the other SPARC rows, G12, G13a, G10).

## 6. Known limits, stated before any number

- The exposure edge g_bar = g_X is the record's (U1 T3) static edge; MBF5 found the drain of a point mass goes inside it
  (r_s about 0.6 r_t, falling with the core). B-3 tests this for galaxies in the deep regime.
- t_f's constant 2.3 is MBF5's plunge (radial, g_ext along the motion). Circular orbits and tides are not in it.
- Upstream charge falling past the body over the long runs, and the grid's spurious charge of the uniform field (MBF5
  DEPARTURES 7 and 20), are checked by the box run where affordable.
- No download. The tracer radii are those on disk.
