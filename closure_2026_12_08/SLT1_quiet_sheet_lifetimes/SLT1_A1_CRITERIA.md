# SLT1 addendum A1 frozen criteria: flattened cores, the window below 1e2 cm^-3, and the nonlinear end state

Frozen 2026-12-08 at about 12:26 UTC (clock read first), committed alone, before any script, number or paper of the
addendum. Written after SLT1's result (e54572da0f), so it is not blind. Requested by the coordinating session, which
reports that Carl asked to keep going on this from first principles. kappa = 1/2, 5.41, n and T* FITTED. Footings never
pooled. **Information for form B-T. Adopts nothing. Changes no gate word.**

Setting as in SLT1: n 0.7, T* 4.22e-26 s^-2, g0 = GEXT 2.32e-10, T_host 9.0786e-30, k = 10/(0.1 pc), a0 canonical
9.3603e-11 / alt 1.1312e-10. General jet: N(n) = (W_Q/3)[q S_TT + (1-q) S_T / T_F], q = (n.H.n)^2 / H:H; c*^2 at a point
= tr(H) max_n N(n) (N rises with q, so n is the eigenvector of largest |lambda|).

## (i) Flattened starless / prestellar cores

- **Jets.** (U) uniform oblate spheroid, axis ratio p: H = 2 pi G rho diag(A1, A1, A3) (Binney & Tremaine A_i, sum 2).
  (C, graded) centrally concentrated oblate core on similar homoeoids, rho(m) = rho_c / (1 + m^2/a^2), m^2 = R^2 + z^2/p^2,
  truncated at m = 3a; H from the heterogeneous-homoeoid integral (BT 2.140) by quadrature; c*^2 maximised over the core
  (on a grid in R, z), with rho_c set so that the mean density inside m = 3a equals the population's quoted n_H2.
- **Population rows.** A population row needs, each from an OPENED source: an intrinsic (deprojected) axis-ratio
  distribution (median p); T_kin and sigma_NT of starless cores (median, NH3 or N2H+, sigma_NT with the tracer's thermal
  width removed); a density; and a MEASURED lifetime for the same population or a comparable one (number ratios or a
  fitted chemical clock). Where the lifetime population and the kinematic survey differ, the row says so and is graded
  only if both are starless/prestellar dense cores at comparable density (within a factor 3).
- **Regime (graded row C).** At median p, median T_kin, median sigma_NT and the population's density: unstable iff
  max over the core of c*^2 > c_s^2 + sigma_NT^2 (mu 2.33), with t_g = 1/(k sqrt(c*^2 - a^2)) at the maximum, and t_g < t_ff.
- **Word (i), per footing:**
  - **CORES CONTRADICT:** some graded population row is in the unstable regime (row C) with a measured lifetime > 3 t_g.
  - **CANNOT BE DECIDED WITH DATA IN HAND:** no row contradicts, but some row is within its own stated uncertainty of the
    line (the median sits in the stable side but the quoted spread of p or sigma_NT reaches the unstable side with
    lifetime > 3 t_g there), or a needed median is not available from an opened source. Names the deciding data.
  - **CORES DO NOT CONTRADICT:** otherwise.
  Uniform row U is information. Fraction of the (p, sigma_NT) quoted ranges that is unstable: information.

## (ii) Below 1e2 cm^-3: the floor and diffuse quiet media

- Extend the sheet (q = 1) grid in n_H down to where T_F = T_host (and one decade below). Report c*(n), the stabilising
  sigma_NT at T 10, 20, 50, 100 K with mu 2.33 (molecular) and 1.27 (atomic), and t_g.
- Media from OPENED sources: HINSA clouds (Li & Goldsmith 2003; Goldsmith & Li 2005; Krco et al. 2008), CNM sheets
  (Heiles & Troland 2003), diffuse molecular gas if found. Rows record n, T, sigma_NT (or Mach), geometry evidence and any
  MEASURED age (e.g. HI/H2 conversion ages).
- Geometry rule as SLT1: q = 1 only for a sheet with evidence beyond projection; otherwise the medium is graded with the
  flattened-core jet at its measured axis ratio if one is quoted, else geometry is open.
- **Word (ii), per footing:** DIFFUSE MEDIA CONTRADICT (a medium in the unstable regime at its own geometry, support and
  density, with a measured age > 3 t_g) / CANNOT BE DECIDED WITH DATA IN HAND (exactly one condition open; names it) /
  DIFFUSE MEDIA DO NOT CONTRADICT.

## (iii) Nonlinear end state (information only, no word)

On a 1D sheet the screen's extra term is local, so the instability acts as an effective barotropic EOS,
dP_eff/drho = c_s^2 - c*^2(rho) (q = 1 jet, 10 K, mu 2.33). Report: the spinodal densities (dP/drho = 0), whether P_eff
turns up again at high density (window-bounded) or not (runaway), and the Maxwell coexistence densities n1, n2 (equal P
and equal mu = integral dP/rho) on both footings. For cores, state (from the same EOS with the core's q) whether a
short-axis collapse drives the density out of the window, and whether that is compatible with observed axis ratios.
RESULT_A1.md will say plainly that this turns "lifetime" into the observable "how long a smooth structure sits inside the
spinodal window", and that SLT1's lifetime test assumed linear growth to destruction.

Information beside, one line, no claim: T*/(4 pi G) corresponds to n_H2 about 1.07e4 cm^-3, close to the usual
dense-gas threshold for star formation, which is conventionally explained by the critical line mass of filaments.

## Controls

- **K1:** the general N with q = 1 reproduces SLT1's sheet c* (0.2274 / 0.2437 km/s at the frozen density) to 1e-10.
- **K2:** the homoeoid quadrature at p = 1 on a uniform sphere gives H = (4 pi G rho / 3) I to 1e-6; the uniform oblate
  A_i from the quadrature match BT's closed form to 1e-6; tr(H) = 4 pi G rho(x) at interior points to 1e-5.
- **K3:** the threshold q* from N = 0 (T_host = 0) is checked against the closed form q* = 1/(2 - n + 2n u/(1+u)),
  u = tau^n (the coordinating session's by-hand form; if it fails, the departure is stated and the numeric q* is used).
- **KP:** a planted spherical core (p = 1) must read stable at 10 K, sigma_NT 0; a planted p = 0.05 core must approach
  the sheet value.
- **MUTATE:** S_T -> -S_T (convex term flipped) must change the oblate-core c* (the lane can see the S_T term).
- **Lean:** margin rows of (i) and (ii) and the coexistence ordering n1 < spinodal < n2 of (iii) as integer inequalities;
  exit 0; a mutant with one sign flipped exits 1.

## By-hand expectation (from the coordinating session's numbers, not yet checked)

Uniform p 0.5: q 0.71, c* 0.205 / 0.220 km/s at 1e4 cm^-3; stabilising sigma_NT 0.08 / 0.11 at 10 K. Observed starless
sigma_NT 0.05-0.15 km/s: marginal. Central concentration lowers q away from the centre (q -> 1/3 at a spherical edge)
and raises density at the centre (c* falls above the window), so row C should be LESS unstable than U. Expected word (i):
CANNOT BE DECIDED WITH DATA IN HAND (or DO NOT CONTRADICT), deciding data = the joint (p, sigma_NT) of cores with
measured lifetimes. Expected (ii): CNM sheets stabilised (T 20-100 K, Mach ~3); HINSA quiet but not sheets: DO NOT
CONTRADICT or CANNOT BE DECIDED. Expected (iii): window-bounded (c*^2 -> 0 at both ends), so a phase split, not runaway.

## Files

`SLT1_A1_CRITERIA.md` (alone first), `slt1_a1.py` (+ `.out`, `.json`, `_MUTATE`), `SLT1_A1_SOURCES.md`,
`slt1_a1_grade.py` (+ `.out`, `.json`), `SLT1_A1.lean`, `SLT1_A1_MUTATE.lean` and outputs, `RESULT_A1.md`.
