# HLZ1 frozen criteria: the curl term (Helmholtz identification) as a number on what the gates grade

Written 2026-12-10, committed alone, before any HLZ1 script or computed number. Lane opened under Carl's decision
(2026-12-10) to keep pushing on the honest gaps. TEST lane, information only: adopts nothing, changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED. Footings canonical / alt, never pooled. Cold dark energy is a gravitating field
component, never a particle. Anything changed after this file goes in DEPARTURES.md with its timing.

## 0. The gap and what the record already holds (read before writing this file)

DRV1 SPINE.md gap (ii) / row S10c-disc: form B's action gives the AQUAL equation
div[mu(|grad Phi|/a0) grad Phi] = 4 pi G rho, mu(x) = x/(1+x) (the exact inverse of nu(y) = 1/2 + sqrt(1/4 + 1/y)).
The gates read the law as the algebraic rule g = nu(g_N/a0) g_N. The two agree in spherical, slab and cylinder symmetry
(A1: Disc.slab_exact, Disc.cylinder_exact); in a disc mu(g) g = g_N + curl h. The residual named in the spine is the
identification of K with the L^2 gradient fields (Helmholtz); numerically it is the size of curl h where graded.

Step 0 (record read, no new number): three lanes already solved AQUAL with this mu:
- QX4 (2026-11-06, `closure_2026_11_06/QX4_udg/aqual.py`): AGC 114905 exact/algebraic V 0.82-0.98; exponential
  discs |log10(g_exact/g_alg)| up to 0.097 dex at R = R_d (Sigma_0 = 10 Msun/pc^2), <= 0.006 by 6 R_d.
- QX8 (2026-11-06): SPARC graded on the exact field, per-point T = log10(g_exact/g_alg) in `parts/{canonical,alt}`.
  PD1's P2 (gate G10a's graded number, 0.0563 / 0.0558) already multiplies the law by 10^T_exact. So G10a is already
  graded with the curl term (law alone 0.0541 / 0.0537 in QX8).
- PSR1 (2026-12-07): the Milky Way's exact (AQUAL) field on the census rows; G16's "exact field alone" column (RKZ2:
  K_z(R0, 1.1 kpc)/2piG band 70.84-84.92 / 75.00-89.34 Msun/pc^2, d = 2.02 / 3.91 sigma from 66.4 +- 2.2) is AQUAL.

Not on record, and HLZ1's job: (a) an independent AQUAL solver (new code, cylindrical (R, z), not QX4's (ln r, theta)
grid) that re-derives QX8's T on a subset and PSR1's K_z; (b) the QUMOND reading (the curl-free projection of nu g_N,
the Helmholtz-identified field) beside AQUAL and the algebraic rule on the same baryons; (c) the HUD class, FRIDA and
AGC 114905 at the radii their graders use (RAW10, HLD1, RAW_CUBE), which use the point-mass algebraic rule;
(d) a disc grid; (e) the Milky Way vertical row under QUMOND. By-hand guess (before any number): the literature
(Brada & Milgrom 1995) says AQUAL and QUMOND disc curves differ by a few percent at most; QX4 says AQUAL sits up to
~0.1 dex below the algebraic rule in the inner parts of low-surface-density discs, and less at large R. Guess: SPARC
NEGLIGIBLE (already in G10a), HUDs BOUNDED at <= 0.05 dex at 3 a_h (far below the ~0.4 dex needed), MW K_z BOUNDED.

## 1. Solver (hlz1_core.py)

- Axisymmetric cell-centred finite volume on (R >= 0, z >= 0), 5-point stencil, mirror symmetry at z = 0 (zero normal
  flux), zero area at R = 0. R: uniform cells of width dR to R_u, then geometric growth x1.06 to R_max; z: first cell
  dz0, then growth x1.06 to z_max = R_max. Densities cell-averaged with 3 x 3 Gauss points.
- Outer box faces: Dirichlet with the spherical potential of the total mass M at r = sqrt(R^2 + z^2): Newton -GM/r;
  AQUAL and QUMOND the radial integral of the algebraic law for a point mass (exact for spherical sources, the leading
  term for any source). R_max >= 300 x the largest graded radius.
- Newton: one sparse LU solve. AQUAL: Picard on mu at faces (normal difference plus the transverse component averaged
  from the adjacent cells' centred differences), relaxation 0.7 on Phi, start from the QUMOND solution; stop when the
  largest relative change of |g| over cells with r < 20 x graded radius is < 1e-8 (K2), cap 300 iterations.
  QUMOND: Newton solve, then nu(|g_N|/a0) g_N on every face (same face-gradient rule), its discrete divergence as the
  source of a second Poisson solve with the same Dirichlet values.
- In-plane g_R(R) at the graded radius: from the two lowest cell rows, Phi(R, z) = A(R) + B(R) z^2 extrapolated to
  z = 0, then dA/dR by centred differences, interpolated in log R. Vertical K_z(R, z) = |dPhi/dz| interpolated.
- Units: kpc, Msun, km/s; G = 4.30091e-6; a0 canonical 9.360324825027975e-11, alt 1.1312035414413022e-10 m/s^2.
- One thread, nice 15, checkpoint per solve to `work/` (resumes after SIGTERM); yields (pauses) while free memory
  < 3 GB or free disk < 20 GB.

Shifts reported per point, in dex of g (in-plane, midplane):
- S_A = log10 g_AQUAL - log10[nu(g_N/a0) g_N] (the curl term as the gates would see it: the action vs the rule)
- S_Q = log10 g_QUMOND - log10[nu(g_N/a0) g_N]; S_AQ = S_A - S_Q (AQUAL vs the Helmholtz-projected field).
g_N is the same model's in-plane Newtonian field from the same grid.

## 2. Controls (all must pass before any graded target is read; production grid)

- K0a spherical: Plummer (b = 1 kpc; M such that y = g_N/a0 spans ~10 to ~0.01 over r = 0.3-30 b): AQUAL and QUMOND
  midplane g vs the exact law: max relative error < 0.1 % (one footing; the grid is a0-free in its numerics).
- K0b slab (same code, Cartesian areas, zero-flux side walls): rho(z) exponential, g_z(z) vs nu(2piG Sigma(<z)/a0)
  2piG Sigma(<z): max relative error < 0.1 % for z in [0.2, 20] h, AQUAL and QUMOND.
- K0c cylinder (same code, zero-flux top/bottom): rho(R) exponential, g_R vs the law: < 0.1 % for R in [0.2, 20] R_d.
- K0d Newton: (i) the AQUAL path with mu planted = 1 reproduces the Newton solve (max rel. diff < 1e-6); (ii)
  Miyamoto-Nagai (b/a = 0.1 and 0.3) midplane g_R vs analytic: < 0.1 % over R = 0.3-10 a.
- K0e (information, line 2 %): Miyamoto-Nagai b/a = 0.02 (near Kuzmin): AQUAL just above the plane vs the BM95 form
  nu(|g_N|/a0) g_N with |g_N| including the vertical part.
- K1 grid: the ladder (dR, dz0 x 2/3) on the thinnest and thickest disc-grid models, 3 HUDs and the MW middle row:
  |change in S_A| < 0.005 dex at graded radii (K_z: < 0.5 %). Boundary: R_max x 2: < 0.003 dex.
- K3 independent reproduction of QX8: 12 SPARC galaxies, QX8's own subset rule (indices 0, 15, 30, ... of its sorted
  list), QX8's baryon recipe re-coded (disc from SBdisk with z_d = 0.196 R_d^0.633 exponential, bulge as spherical
  shells, gas by non-negative least squares on sech^2 annuli of half-thickness 0.15 kpc fitted to Vgas^2 with this
  solver's Newton mode), U = 0.60 (a QX8 node). Line: median |T_HLZ1 - T_QX8| <= 0.01 dex over the subset's points,
  both footings. Fails -> "QX8 NOT REPRODUCED", reported to Carl, and the SPARC word becomes NOT EVALUABLE here.

## 3. Targets and graded radii

1. Disc grid: exponential discs rho = M/(4 pi R_d^2 h_z) exp(-R/R_d - |z|/h_z), h_z/R_d in {0.05, 0.1, 0.2, 0.3},
   Y = G M/(R_d^2 a0) in {30, 3, 0.3, 0.03, 0.003} (canonical a0); S_A, S_Q at R/R_d = 0.5, 1, 2, 3, 4, 6 with the
   local y printed (spans y ~10 to ~0.01). Information; no word.
2. SPARC (G10a): K3's subset T against QX8; QX8's per-point T distribution at its graded points read from its parts
   (U node 0.60, both footings); G10a's rms change law -> exact field is QX8's (0.0541 -> 0.0560 canonical,
   0.0537 -> 0.0558 alt), carried, not recomputed.
3. HUDs (G10c): RAW10's usable HUDs (`raw10_table.csv` rows of kind hud with finite Delta; 91 expected), graded radius
   R = R_kpc = 3 a_h. Baryons: stars M* = M_b - M_gas, M_gas = 1.33 x 2.356e5 D^2 S (RAW10's steps), exponential with
   R_* = a_h / 1.678; gas exponential with R_g = R_HI / 3, R_HI from Wang et al. 2016 (log10 D_HI/kpc =
   0.506 log10 M_HI - 3.293, M_HI = M_gas / 1.33); h_z = 0.1 x scale length for each. Primary sweep ends (frozen):
   h_z/R in {0.05, 0.3}; R_g x {2/3, 1.5}. S_A and S_Q per HUD at R, both footings; the class median and 5-95 %.
   Beside (information, no word): W = log10 g_AQUAL(model) - log10 g_RAW10 (point mass M_b at R), the full model
   change including the mass-geometry term, which is not the curl term.
4. FRIDA (HLD1 holdout rows, 9): same recipe with M_b = 10^(lmb+8), M* = 10^(lms+8), r_h = 10^lrh kpc as a_h
   (RAW10 convention), graded radius r_kpc. Information beside the HUD word.
5. AGC 114905 (RAW_CUBE row, R = 9.9 kpc): M_b = V_b^2 R / G with V_b = 21.4 km/s (RAW_CUBE / RAW10); M* = 1.4e8,
   R_* = 1.79 kpc (Mancera Pina et al. 2022); gas = M_b - M*, recipe as item 3. S_A at 9.9 kpc and over 4-12 kpc.
   Beside: QX4's exact/algebraic V (0.82-0.98).
6. Milky Way (G16 exact-field column): PSR1's four halo-free census rows (densities by PSR1's census_density,
   imported read-only), R0 = 8.122 kpc. K_z(R0, 1.1 kpc)/2piG for AQUAL, QUMOND and the algebraic rule applied to the
   Newtonian vector at (R0, 1.1 kpc); in-plane g_R(R0). AQUAL cross-checked against RKZ2's exact-field values
   (information line 2 %). The QUMOND band's d against 66.4 +- 2.2 by RKZ2's rule (nearest band edge / sigma).

## 4. Words (per target, per footing)

Shift used: the class median of S_A at the graded radii (HUDs, AGC 114905); for SPARC the G10a rms change; for the MW
the change of the K_z band edge nearest 66.4 between the AQUAL and the QUMOND readings.
- NEGLIGIBLE: |shift| < 0.02 dex (MW: < 0.02 dex in K_z) at the primary model and both sweep ends.
- BOUNDED (size stated): otherwise, if at the primary and at every frozen sweep end the shift cannot carry the gate
  across its line: G10c HUDs need the median Delta (RAW10 -0.507 / -0.545) to reach -0.10, i.e. -median S_A >= 0.407
  / 0.445; AGC 114905 needs -S_A >= 0.737 / 0.776 (RAW_CUBE -0.837 / -0.876); G10a needs the rms to cross 0.0660;
  G16's exact-field column needs d to cross 3 (either direction) on either footing.
- MATERIAL: the shift could change a gate word (any of the above crossings at the primary or a sweep end). Then it
  goes to Carl before anything is adopted; HLZ1 changes no word itself.
- NOT EVALUABLE: a control fails (stated which).

## 5. MUTATE (must fail; run once each after the controls)

- M1: mu planted = 1 in the AQUAL path: K0a must FAIL by > 10 x its line.
- M2: transverse gradient dropped when evaluating mu on faces: K0a must FAIL (> 0.1 %).
- M3: z = 0 treated as Dirichlet (Phi = 0) instead of mirror symmetry: K0b must FAIL.
- M4: a0 x 10 on the HUD primary: the HUD median S_A must move by > 0.02 dex (the a0 wiring bites).

## 6. Lean

`HLZ1.lean` (stand-alone, checked with `lake env lean` in `fable_independent_2026/lean_2026`, no lakefile edit):
the word rule of section 4 as a decidable function on rationals, each target's word as a theorem from the run's
numbers (rounded to 4 decimals, by norm_num / decide), and the crossing arithmetic (e.g. -0.507 + s >= -0.10 iff
s >= 0.407). `HLZ1_MUTATE.lean` plants a false word and must fail. Standard axioms only, 0 sorry.

## 7. Outputs

hlz1_core.py, hlz1_run.py, hlz1.out / hlz1.json, hlz1_MUTATE.out, RESULT.md, HLZ1.lean (+ MUTATE). No raw data
downloaded. Paths repo-relative, no personal paths.
