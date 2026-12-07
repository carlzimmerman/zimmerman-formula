# O6C1 criteria: carry FPP2's O6a all-space self-force R6 to convergence (FROZEN; committed alone before any script or number)

kappa = 1/2 and 5.41 FITTED. Footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2. Form B, rule 6
and P9 stay ADOPTED. **Adopts nothing.** The word covers only FPP2's representative O6a (GRT, field phantom
rho_ph = -div[(nu(|g_N|/a0) - 1) g_N] / (4 pi G), Newtonian order), on FPP2's two-body set-up unchanged: Plummer spheres
M_A = 5e10, M_B = 5e9 Msun, softening 2 kpc, separation 40 kpc, barycentre at the origin, nu(y) = 1/2 + sqrt(1/4 + 1/y).

## Why this lane

FPP2 (`closure_2026_12_07/FPP2_open_cells_O3_O6/`) left O6a two ways: the frozen 200 kpc / 128^3 FFT grader gives
R6 = 0.0208 / 0.0220 (> 0.01, CLOSED); its post-result D1 (all space by Newton's third law, F_net = -int rho_ph g_N,
nested cubes to 12.8 Mpc) gives 0.0047 / 0.0049 (< 0.01), while the 200 kpc box term alone fell 15x between 128^3 and
192^3. Neither grader was shown converged, so O6a is the one FPP2 cell still UNDECIDED.

## By-hand expectation (written before any number, so it can be wrong in public)

With g = g_N = -grad Phi_N (so d_j g_i is symmetric) and W = (nu - 1) g:
int_V (div W) g_i = oint (W.n) g_i dS - int W_j d_j g_i, and W_j d_j g_i = (nu - 1) g_j d_i g_j = d_i P(|g|^2), with
P(s) = int_0^s (nu(sqrt(s')/a0) - 1)/2 ds'. So the force of the phantom inside any volume V on all the baryons is a pure
surface term (a stress tensor), F_V = -int_V rho_ph g = (1/4 pi G) oint [(W.n) g - P n] dS. Far out, with the origin at the
baryonic barycentre, the odd (net-force) part of the surface term is monopole x octupole, so it falls about as L^-4 in the
deep regime and vanishes as L -> infinity. **Expectation: the all-space R6 is exactly 0 in the continuum** (this is
QUMOND's momentum conservation), D1's 0.0047 / 0.0049 is finite-difference quadrature error at h ~ 1 kpc (Plummer cores,
the null point of g_N where rho_ph ~ r^-1/2), and the frozen box number is the box surface term plus grid error. Expected
word: **SURVIVES** on both footings. The physically right quantity is the all-space one: the theory's phantom does not stop
at the grid edge, and cutting it drops a force equal and opposite to the cut-off phantom's.

## Grader (primary): all-space R6 with an analytic rho_ph and an exact far-field tail

- rho_ph analytic at each cell centre: div W = (nu - 1) div g + (nu'(y)/a0) g . grad|g|, with div g = -4 pi G rho_b and
  grad|g| = (T g)/|g| from the analytic Plummer tidal tensor T = d_i g_j. No finite differences.
- F_vol(L_k; N) = -sum rho_ph g_N h^3 over nested cubes of side L_k = 200 x 2^k kpc, k = 0..6 (12.8 Mpc), each cube on N^3
  cells with the previous cube masked (as D1). Grid ladder N = 128, 192, 256, 384, 512, 768 (the same N for every cube).
  Evaluated in z-slabs (bounded memory), one thread, nice 15, checkpointed per (footing, N, cube) to a JSON part file and
  resumable after SIGTERM.
- Far-field tail outside the outermost cube: F_tail(L) = -(1/4 pi G) oint_L [(W.n) g - P(|g|^2) n] dS (the identity above,
  with the surface at infinity -> 0), on the six faces by tensor Gauss-Legendre over panels; P by 1-D quadrature. Printed
  also: the tail at every L_k and its log-slope (by hand ~ -4), as the multipole check.
- R6_all(N) = F_x,all / |F_A|, F_x,all = F_vol(12.8 Mpc; N) + F_tail(12.8 Mpc), signed; |F_A| = FPP2's frozen FA_x per
  footing (1.8846e29 / 2.0497e29 N), as D1. The word reads |R6|.

## Convergence rule (frozen)

On the last three rungs (N = 384, 512, 768), per footing:
1. Richardson: fit R(h) = R_inf + C h^p through the three points (h = 1/N). If the successive differences change sign or
   p is not in (0.5, 6), no fit: R_inf = R(768) and the error is 3 x |R(768) - R(512)|. Otherwise the error is
   sigma = max(|R(768) - R_inf|, |R(768) - R(512)|).
2. Steps: CONVERGED requires both successive changes |R(512) - R(384)| and |R(768) - R(512)| < 10 % of
   |0.01 - |R(768)||.
3. Box ladder: at N = 768, R6 with the tail taken at each L_k (k = 2..6, i.e. F_vol(L_k) + F_tail(L_k)) must vary by less
   than 10 % of |0.01 - |R(768)||; else NOT CONVERGED.
**Word per footing.** SURVIVES if CONVERGED and |R_inf| + sigma < 0.01; CLOSED if CONVERGED and |R_inf| - sigma > 0.01;
NOT CONVERGED otherwise. If memory or time stops N = 768, the rule runs on 256 / 384 / 512 and this is said; nothing else
moves.

## Secondary (information, not graded)

- D1's finite-difference integrand (np.gradient of W) on the same ladder up to N = 384, to show where D1's 0.0047 came from.
- The frozen FFT grader itself at N = 128, 192, 256 (200 kpc box), against the continuum box value F_S(200 kpc) / |F_A| from
  the surface integral: this states why the frozen and all-space numbers differ.

## Controls

- K1: FPP2's frozen grader (its `o6` code, executed from `fpp2.py` unchanged) reproduces R6 = 0.0208 / 0.0220 (|diff| < 1e-4).
- K2: D1 (`fpp2_d1.py`'s `shell`, unchanged) reproduces all-space 0.00475 / 0.00486 (|diff| < 1e-5).
- K3: O6b point-mass form reproduces 0.660 / 0.662 (|diff| < 1e-3).
- K4: analytic rho_ph agrees with a fine centred finite difference at three test points (relative diff < 1e-4).
- K5: surface quadrature converged: doubling the Gauss-Legendre panels changes F_tail(L) / |F_A| by < 1e-5 at every L_k.
- K6: Gauss identity: at N = 768 the analytic volume sum over the 200 kpc cube matches the surface value F_S(200 kpc) to
  better than 10 % of |0.01 - |R(768)|| (absolute, in R6 units).
A failed K1-K3 or K5 makes the word NOT EVALUABLE; a failed K4 or K6 makes it NOT CONVERGED.

## MUTATE (must flip the word)

M1: the per-body phantom (O6b's reading: each body's phantom from its own spherical field) through the same primary grader
(analytic rho_ph per body, nested cubes, rule above; no stress tail exists for it, so tail = 0, stated) on N = 128..512 with
the rule on 256 / 384 / 512. It must read CLOSED, near O6b's 0.660 / 0.662. If it does not, the grader cannot see a real
self-force and the O6a word is NOT EVALUABLE. Script exit 1 if M1 does not bite.

## Lean

`O6C1.lean`: decide on the printed R_inf +- sigma (integer units of 1e-5) against the 0.01 line, per footing, plus the M1
value above the line. `O6C1_MUTATE.lean`: the planted false comparison of the word's direction, which must fail (exit 1).

## Outputs

`o6c1.py` -> `o6c1.out` / `o6c1.json` (+ checkpoint `o6c1_parts.json`); `RESULT.md`. Words printed beside FPP2's frozen
O6a word (CLOSED, frozen grader) and D1's (UNDECIDED); FPP2's files are not edited.
