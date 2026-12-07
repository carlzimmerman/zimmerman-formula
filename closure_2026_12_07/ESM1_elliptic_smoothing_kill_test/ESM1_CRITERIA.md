# ESM1: elliptic smoothing of g_N inside nu, and its inner-curve kill test (criteria, frozen before any number)

A TEST lane on an outside model's proposal (Neon). Adopts nothing: no gate word or record form changes without the
owner's dated decision. Kappa = 1/2 and 5.41 FITTED; not theory closed. Footings canonical a0 = 9.3603e-11 and alt
1.1312e-10 m/s^2, graded separately, never pooled. Record check: `RECORD_CHECK.md` (PARTLY TESTED: the idea is on
the record at other lengths and in a spherical SPARC approximation; the exact-disc tilt test is not).

Not blind. I know QMD1 (QUMOND, l = 0: G10a 0.0562 @ U 0.58 / 0.0560 @ 0.52; tilt +0.180 canonical FAILS, +0.090 alt
PASSES), QX11 (AQUAL +0.170 / +0.090), MIN1 (about 85 % of the thin-disc deficit traced to g_Nz entering |g_N|),
THK1 (thicker discs make canonical worse, +0.220) and KT19 (spherical smoothing, inner median +0.036). No ESM1 number
on any galaxy or test body has been computed.

## 1. The proposal and the field form used
Neon: smooth the Newtonian acceleration over a length l before it enters nu,
  a_bar = (1 - l^2 lap)^-1 g_N,
so that g_Nz, odd across the midplane, cancels at small |z| when l >~ z_d, while the far field (monopole) is kept.

**Form used (form N, the primary): QUMOND with nu's argument smoothed and nothing else changed.**
  lap Phi_N = 4 pi G rho;   (1 - l^2 lap) Phi_bar = Phi_N;   a_bar = -grad Phi_bar;
  lap Phi = div[ nu(|a_bar| / a0) grad Phi_N ],   nu(y) = 1/2 + sqrt(1/4 + 1/y) (STANDING.md).
Why this form:
- It is Neon's form as written ("g = nu(|a_bar|/a0) g_N in the QUMOND-like form"): nu multiplies the UNsmoothed
  g_N. The claimed mechanism acts only through nu's argument, so only the argument is changed.
- The QUMOND divergence keeps a potential field (curl-free g, conserved orbital energy). The literal product
  g = nu(|a_bar|) g_N is not curl-free in a disc and has no potential; it is not used.
- l = 0 is exactly QMD1, so every difference is the smoothing and nothing else.
- Smoothing the potential instead of each component: in infinite space grad commutes with (1 - l^2 lap)^-1, so
  -grad[(1 - l^2 lap)^-1 Phi_N] = (1 - l^2 lap)^-1 g_N exactly. On QX8's (ln r, theta) grid the scalar route is one
  screened-Poisson solve per mass component (gas, disc, bulge; linear, so U enters by superposition) and avoids the
  vector Laplacian's curvilinear terms. Far field: (1 - l^2 lap) leaves harmonic functions unchanged, so outside
  the matter Phi_bar -> Phi_N and the monopole is kept (checked, KE4).

**Information row only, no word (form P, KT14 / f29):** lap Phi = lap Phi_N + div[(nu(|a_bar|/a0) - 1) a_bar] (the
phantom sourced by the smoothed field). Printed beside, so the two forms can be compared; it does not grade.

## 2. Discretisation and solver (read-only reuse)
- Grid, components, loader, U nodes: QX8 (`closure_2026_11_06/QX8_sparc_exact_field/qx8.py`: `grid_for`, `GRID`
  160x48, `LADDER` 240x72, `components`, `NODES`, `load_sparc`), imported read-only.
- QUMOND operator: QMD1's (`closure_2026_12_07/QMD1_qumond_sparc_exact_field/qmd1.py`): the finite-volume face-flux
  operator of `closure_2026_11_06/QX4_udg/aqual.py` assembled with nu on each face; for ESM1 the face coefficient
  is evaluated from grad Phi_bar and the operator is applied to Phi_N. Same boundary (Phi = 0 at r_max = 300 R_last,
  zero flux at the plane, the axis and r_min).
- Smoothing: (V - l^2 L) Phi_bar = V Phi_N, where L is the same integrated Laplacian (aqual.assemble, mu = 1) that
  QX8/QMD1 solve Poisson with and V the diagonal of cell volumes 2 pi / 3 (r_{i+1}^3 - r_i^3)(cos t_j - cos t_{j+1});
  same boundary conditions. One sparse LU per l per galaxy, three solves (one per component).
- T_l = log10( g_ESM(l) / (nu(g_N/a0) g_N) ) at the data radii on the plane-adjacent row, U nodes as QX8, interpolated
  in ln U exactly as QMD1. Parts in this lane's `parts/`, one file per galaxy holding both footings and all l.
- l grid (frozen): l in {0, 0.2, 0.4, 0.7, 1.0, 1.5} kpc. l = 0 is the control (= QMD1).

## 3. Gates and words, per l > 0 and per footing (never pooled)
**(K) KILL ROW, inner curves of high-surface-brightness discs.**
- Subset H: the top tercile of SPARC's SBdisk (Lelli 2016 table, central disc surface brightness): the 59 galaxies
  with the largest SBdisk (rank order; ties broken by name).
- Points: data radii R < 1.5 l with OK at U = 0.50 (QX8's mask: g_bar > 0, V_obs > 0).
- Statistic K(l) = median over the pooled points of dlogV = (T_l - T_0) / 2 at U = 0.50 (log V = log g / 2 at fixed
  R), T interpolated in ln U as above. Positive = the smoothed field predicts a faster inner curve than l = 0.
- **Line: K(l) >= +0.020 dex (4.7 % in V) reads KILLED AT THE INNER CURVES.** Below, SURVIVES THE INNER CURVES.
  Fewer than 20 points or fewer than 5 galaxies: KILL ROW NOT EVALUABLE at that l.
  Why 0.020: QMD1's l = 0 field passes G10a; SPARC's inner velocity errors are a few per cent; 0.020 dex in V is
  0.040 dex in g, more than half the whole G10a rms line (0.066). A shift that size, one-signed, in the inner
  points of the brightest discs is a change in the curves, not noise.
- Beside, not graded: the galaxy-equal median; the bulge subset (any Vbul > 0) at the same radii; the data residual
  median log10(V_pred / V_obs) at the same points for l and for 0 (at each galaxy's own l = 0 best U).

**G10a:** pooled exact-field rms <= 0.0660 AND median U in [0.50, 0.80] (SPD1's `sline`).
**G10b:** t = median U(good, Vflat < 100) - median U(good, Vflat > 150), good = Q <= 2 and Inc >= 30; |t| <= 0.15;
bootstrap 4000, seed 20261106, via SPD1's `grade_set` (all 175, catalogue distances, as QMD1). RESOLVED if the
bootstrap sd < 0.075, else NOT RESOLVED.

Words per l and footing: **KILLED AT THE INNER CURVES / SURVIVES THE INNER CURVES (or KILL ROW NOT EVALUABLE);
G10b PASSES / FAILS (RESOLVED or not); G10a PASSES / FAILS.**
Summary word per footing, over l > 0: a l is CLEAN if it passes G10b AND G10a AND survives the kill row.
- Canonical: **ESM RESCUES G10b at l = X** (X the smallest clean l); else **ESM KILLED** if some l passes G10b but
  every such l is killed at the inner curves or fails G10a; else **ESM DOES NOT MOVE G10b** (no l passes G10b).
- Alt (passes G10b at l = 0): **ALT KEPT at l = X1..Xn** (the clean l listed); **ESM BREAKS ALT** if no l is clean.

**Solar System and wide binaries (argued, not graded):** to be written in the README from the form above:
whether l >= 0.2 kpc, far above form B's L* = 25 pc and f30's Helmholtz floor 0.8 pc, reaches the screened regime,
and what a uniform nu over a star's neighbourhood does to the locally measured G.
**Lensing:** this lane takes Phi = Psi (no relativistic completion), as QMD1; the smoothing changes Phi and the same
Phi lenses. Nothing about lensing is tested here; said so in the README.

## 4. Controls (must pass before any word is read)
- KE1 l = 0 reproduces QMD1's parts: max |T_0 - T_QMD1| <= 1e-6 over all 175 galaxies, all U nodes, both footings.
- KE2 smoothing operator, manufactured solution (Plummer): take Phi_bar_true = the Plummer potential (M 1e9 Msun,
  b 1 kpc), Phi_N = Phi_bar_true - l^2 4 pi G rho_Plummer, solve, compare -dPhi_bar/dr with the Plummer force at
  r = 0.5, 1, 3, 10 kpc on the midplane row and the middle theta row; l = 0.4 and 1.0 kpc; max rel <= 2e-3.
- KE3 Kuzmin (QMD1's KQ3 set-up, M 1e9, a 2, h 0.04 kpc) at l = 0: QUMOND v_c vs algebraic, max rel <= 0.02.
- KE4 far field kept: the same Kuzmin disc at l = 1.0 kpc: |v_c(l) / v_c(0) - 1| <= 0.005 at R = 16 and 32 kpc.
- KE5 grid ladder: 240x72 vs 160x48 on QX8's 12-galaxy subset, max |dT_l| <= 0.005 dex at every l and footing.
  A failed ladder at one l -> GRADER FAILED for that l's words only.
- KE6 grader: with QMD1's parts this lane's grader reproduces qmd1.json's t and S rms exactly (|d| <= 1e-9).
- Information (no gate): the sheet test of the mechanism, |a_bar_z| / |g_Nz| on the Kuzmin disc at z = h and 3 h
  for each l (for a thin sheet smoothed only vertically the value is 1 - exp(-z/l)).
A failed KE1-KE4 or KE6 -> GRADER FAILED for all words.

## 5. Mutation (separate outputs esm1_MUTATE.*; exit 1 expected)
- M1 (kill row bites): at l = 0.7 kpc, nu's argument divided by 4 (|a_bar| / (4 a0)), all galaxies; the kill row
  must read KILLED on both footings.
- M2 (tilt bites): g_obs x 1.5 at 0 < Vflat < 100 on the l = 0.7 parts; G10b must FAIL on both footings.
If either does not bite, the words it guards (K for M1, G10b for M2) are not used.

## 6. By-hand expectation (before any number)
- Mechanism: for a thin sheet a_bar_z(z) = g_Nz(z)(1 - exp(-|z|/l)) under vertical smoothing; with z_d = 0.196
  R_d^0.633 (0.1-0.4 kpc) l >= 0.4 kpc removes most of g_Nz in the layer that sets the plane-adjacent faces. So the
  low-surface-brightness deficit should shrink and the canonical tilt fall from +0.180 toward the algebraic +0.020;
  my guess is that G10b canonical passes by l = 0.4-0.7.
- Cost: inside R ~ l the smoothing also lowers |a_bar_R| (a cored field). In HSB inner points g_N is 3-30 a0, where
  nu - 1 is 0.03-0.3; dropping |a_bar| by 30-50 % there gives +0.02 to +0.05 dex in g, +0.01 to +0.025 in V.
  Guess: K about +0.005 at l = 0.2-0.4, +0.015 to +0.03 at 1.0-1.5: KILLED at the long end only, probably l >= 1.0.
- G10a: rms rises a little with l (inner points over-predicted); U falls (more boost needs less stellar mass), so
  the alt U window (0.52 at l = 0) may break first: ESM BREAKS ALT is possible at long l.
- Overall guess: a window around l = 0.4-0.7 that rescues canonical G10b and survives the kill row. Low confidence.

## 7. Compute
Nice 15, OMP_NUM_THREADS=1, at most 6 workers, one part file per galaxy written atomically (a restart skips done
galaxies, so the run is preemptible). Checked with `ps` before starting; if another heavy lane is running, workers are
cut to 2. QMD1 took about 75 CPU-seconds for 175 galaxies; ESM1 is about 12 times that.

## 8. Lean
`decide` on rational instances of the printed K, rms, U and |t| against their lines per l and footing, plus a MUTATE
file that must fail.

## 9. Not covered (stated)
No relativistic completion, PPN or lensing test; Solar System and wide binaries argued, not computed; one smoothing
kernel (Helmholtz) and one field form graded; catalogue distances only; G10c / G10d not re-run (spherical or point
statistics, where smoothing on l << the system changes little, but not checked).
