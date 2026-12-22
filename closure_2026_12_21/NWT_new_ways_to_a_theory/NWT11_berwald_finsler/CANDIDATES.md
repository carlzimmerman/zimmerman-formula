# NWT11 CANDIDATES: Berwald-Finsler geometry with its own light cone (written before any NWT11 number)

Lane NWT11 of `../FROZEN_CRITERIA_NWT8_17.md` (with amendment A1), which outranks this file. Information only; adopts nothing; changes no
gate word; kappa = 1/2, 5.41 and L* FITTED; footings (canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2) never pooled.

## Step 0. Record check: not answered before

- `closure_2026_12_07/FPP2_open_cells_O3_O6/RESULT.md` O4a, O4b: closes a shared light cone and the Randers type; line 72 lists
  Berwald-Finsler as "Not covered".
- `closure_2026_12_03/ARA4_modified_inertia/RESULT.md`: modified inertia, killed by lensing. A different question.
- `opus_48_extended_research/reviews/routeC_finsler/ROUTE_C_FINSLER_VERDICT_2026-06-17.md`: the published Berwald-Finsler MOND puts the law
  in through a velocity function, and its lensing factor is a stated hypothesis. Carried from there, not reopened: PROVISIONAL.

## Not blind

The hand derivation below was done before this file. No number of step 3 or 4 has been computed. Two source papers were opened (TeX):
arXiv:1812.11161 (field equation) and arXiv:2212.08603 (spherical Berwald connections and their classification).

## Step 1. Field equation chosen

The action-based Finsler vacuum equation (arXiv:1812.11161): (1/2) g^{ij} R_{.i.j} - 3 R/L - (Landsberg terms) = 0. For Berwald geometry the
Landsberg terms vanish. For a quadratic L it is 3 r_ij - g_ij r = 0, whose trace gives r = 0, so r_ij = 0.

## Step 2. The obstacle, to be proved with no positivity assumption

L(x, y) is 2-homogeneous. Berwald: L is constant under parallel transport of one torsion-free affine connection Gamma(x). Stationary and
spherical: w^2 = theta'^2 + sin^2 theta phi'^2, and with t -> t + h(r) used to set Gamma^t_thth = 0,

    k1 = G^t_tt, k2 = G^t_tr, k4 = G^r_tt (the pull), k6 = G^r_tr, k8 = G^th_tth, k9 = G^th_rth, k10 = G^r_thth
    V L = [(k1 t' + k2 r') d_t' + (k4 t' + k6 r') d_r' + k8 w d_w] L = 0      (stationary)
    W L = [k10 w d_r' + (k8 t' + k9 r') d_w] L = 0                              (rotations)

**Claim T1.** If k4 and k10 are not 0, then L is quadratic (an ordinary metric), or one of two exceptions holds:
- E1: k9 = 0, so the sphere-plane curvature is a14 = 1 + k9 k10 = 1 (ordinary weak fields have a14 of order Phi/c^2);
- E2: k2 = 0, k6 = k8, k4 k9 = -k8 (k1 - k8).

**Claim T2.** In E2 let Omega^2 = -k4/k10 (the rate at which rotation balances the pull) and d = k1 - 2 k8 (the rate at which Omega then
changes, d ln Omega/dt). Then (1 - a14) Omega^2 <= d^2/4. In a weak field no steady circular orbit exists: Omega changes at a rate of
at least 2 Omega.

If k10 = 0, no rotation balances a pull, so such spaces are out by the same requirement.

If T1 and T2 hold, the "own light cone" is the light cone of an ordinary metric wherever there is a pull and there are steady orbits.
This would hold for every field equation, not only the one chosen.

## Step 3. The law

Exterior of a body of baryons M: solve the field equation of step 1 on the geometry step 2 leaves. Line: |g/g_law - 1| <= 0.05 at 10, 30,
100 and 300 kpc for M = 1e10 and 1e11 Msun, where g_law solves g^2/(a0 + g) = g_N. A law that enters only through a free function is
reported as an input, and that does not pass step 3.

## Step 4. Light

Light deflection from the null cone of the same L. Line: |M_lens/M_dyn - 1| <= 0.05, where M_dyn is the law's mass, same radii and masses.
Computed and printed even if step 3 fails, as information.

## Step 5

Only if steps 3 and 4 pass.

## Controls and breakers

- C1: the Schwarzschild connection must come back as the Schwarzschild metric. C2: an explicit member of E2 must solve V L = W L = 0 and be
  non-quadratic (so the test can see non-metric spaces). C3: with no pull (flat space) a non-quadratic L must be allowed.
- MUTATE 1: a0 divided by 1e8, where the law is Newton's: steps 3 and 4 must then pass and the word must change. MUTATE 2: a sign flip in W must
  break C1. Exit 1.
- Rescue tried once: drop time-reversal symmetry (already inside T1); drop vacuum (any source, any field equation: T1 and T2 use none).

## Words

PASSES LENSING / FAILS AT (step) / NOT EVALUABLE. Expected: FAILS AT step 3.
