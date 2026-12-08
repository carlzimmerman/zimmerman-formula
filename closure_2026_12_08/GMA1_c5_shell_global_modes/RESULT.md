# GMA1 RESULT: C5's global shell modes

**Word, both footings, as frozen: NOT EVALUABLE.** The frozen K3 needs both the ghost number R_T and the growth rate
Gamma_max to converge on halving the step. R_T converges in 32 of 32 cells; Gamma_max converges in 2 of 32.

**Beside the word (D2): GHOST on both footings, at every eps (0.1, 0.3, 1, 3) and every l (0-3).** This reading rests
on R_T, the grid-converged quantity. The kinetic form of the khronon is negative on a fixed, shell-localised trial
function: the quotient is -4.9e7 (canonical) and -6.0e7 (alt) at eps 0.1, and still -660 / -810 at eps 3. The S = 1 value
is +0.42. Halving the step changes it by 0.2 %. At N_w 400 the change is 0.05 %. The energy is UNBOUNDED below.

So the global analysis does not rescue C5. TWA1's frozen-coefficient band (-1 < w < 0) was the wrong reading. The
right one is worse: once gravity's mixing is included, the khronon's kinetic form IS the second variation H of the
screened W term. H's principal symbol is negative in every direction in the outer half of the shell. The negative-norm
directions are therefore resolved at a few-percent-of-width wavelength, where WKB holds. TWA1's item 1 does not hold.

Context:
- Criteria: `GMA1_CRITERIA.md`, origin 33f070195d (local 451804848e), committed alone before any script or number.
- Departures D1 (control cells at N_w 200 only for l = 0; run order) and D2 (K3 applied as frozen): `DEPARTURES.md`.
- TWA1 RESULT: origin 14f59ad442.
- kappa = 1/2 and 5.41 FITTED. Adopts nothing. Changes no gate word. Footings never pooled.

## What was solved

**C5's linear system** (NR weak field, mu_K = 0, terms of relative order Phi/c^2 dropped):
- Background: a 1 Msun point mass, the screened QUMOND solution with chi = Phi_N, at TWR1's in-band T* (3.65e-26
  canonical, 2.982e-26 alt).
- The khronon enters as xi-dot through A and Q, and through the charge's tilt term -(1/2) Pi |grad xi|^2.
- The charge Pi is the screened phantom density, S' double divergence included.

**Eliminating dPhi and dchi exactly** (`gma1_d1_derive.*`; sympy, plus an operator identity on random indefinite
matrices to 1e-14):

| reading | kinetic coefficient of xi-dot (frozen Fourier) |
|---|---|
| with gravity's mixing, mu_K = 0 | **k^2 w**; globally, the form **H** itself |
| decoupling limit (TWA1) | k^2 w/(1+w) + mu^2, i.e. alpha_eff = 2w/(1+w) |
| mixing, general mu | -k^2 (k^2 w + mu^2 (1+w)) / (mu^2 (1+w) - k^2), which goes to k^2 w for k >> mu |

The A^2 term's coefficient equals GR's, so the mixing is O(1) at every k. This is Blas-Pujolas-Sibiryakov's
alpha/(2 - alpha) at bare alpha = 2. The ghost test is therefore the sign of H, with no pole.

**The radial problem** (`gma1_modes.py`):
- Per l, dchi = f(r) P_l. The tensor form of delta^2 [S(K) W_Q] is evaluated exactly at each point, with Gauss-Legendre
  quadrature in angle.
- Domain: from the shell's inner edge (natural boundary) to r_s + 10 widths (Dirichlet).
- N_w = 100 and 200 points per width; one extra cell at N_w = 400.
- Modes: V xi = omega^2 (H + delta L) xi, with delta in {1e-6, 1e-8, 1e-10} x w0.

## Controls

| control | word | evidence |
|---|---|---|
| K0 | PASS | rho~ at S = 1 equals div((nu-1) grad chi) to 1.4e-10. The shell's net charge equals the Gauss-law charge to 2.6e-7 (the S' double divergence adds none). -(1/2) dW/de equals ∫ rho~ phi to 2.3e-8 at every eps (`gma1_k0.out`) |
| d1 | PASS | kinetic = H with mixing (sympy); operator identity 1.3e-14; d_i d_j M formula; W_Q closed form |
| K1 (S = 1) | PASS | R_T in [0.31, 0.54] (w0 = 0.42 / 0.55), no negative eigenvalue of (H, L), no growth: 20 cells |
| K2 (planted -2 w0 \|grad dchi\|^2) | PASS | R_T in [-0.40, -0.09], negative count >= 1 in every cell |
| K3 as frozen | **FAIL** | R_T part passes (0.18-0.21 % in all 32 cells). Gamma_max part fails (2 of 32; changes of 5-98 %, regulator-dependent at eps <= 1) |
| MUTATE (S' terms flipped) | word UNCHANGED | R_T moves by 0.005 % at eps 0.1 and 0.6 % at eps 3; still GHOST beside, still NOT EVALUABLE as frozen. **The lane cannot see the sign of the S' W_Q term**: the radially dominated trial functions at l <= 3 are carried by S'', so flipping S' moves R_T by under 1 % (the cone where S' alone carries the sign is not sampled at l <= 3) |
| Lean | as required | `GMA1.lean` exit 0, `GMA1_MUTATE.lean` (one R_T sign flipped) exit 1 |

## Numbers per (footing, eps), N_w 200 (l = 0; l = 1-3 agree to 1.5 %)

| footing | eps | R_T (trial, u = 1/4) | negative eigenvalues of (H, L) | b in (-1, 0) (decoupling, I1) | Gamma_max /s (not converged) | growth time |
|---|---|---|---|---|---|---|
| canonical | 0.1 | -4.89e7 | 100 (51 at N_w 100) | 2 | 1.1e-14 (3.5e-13 at 100; 9e-17 at 400) | 0.1-3 Myr, unconverged |
| canonical | 0.3 | -8.02e5 | 103 | 2 | 1.6e-14 | ~2 Myr, unconverged |
| canonical | 1 | -1.40e4 | 112 | 2 | 1.7e-13 | ~0.2 Myr, unconverged |
| canonical | 3 | -6.62e2 | 121 | 1 | 2.8e-13 (K3 0.6 %) | 1.1e5 yr |
| alt | 0.1 | -5.95e7 | 101 | 2 | 9.4e-15 | ~3 Myr, unconverged |
| alt | 0.3 | -9.76e5 | 103 | 2 | 1.4e-14 | ~2 Myr, unconverged |
| alt | 1 | -1.70e4 | 112 | 1 | 1.6e-13 | ~0.2 Myr, unconverged |
| alt | 3 | -8.09e2 | 122 | 2 | 2.5e-13 (K3 0.5 %) | 1.3e5 yr |

Reference times: the orbital period at r_s is 1.47 Myr canonical and 1.63 Myr alt; at 10 kAU it is 1.0 Myr; the age
is 10 Gyr.

- **Growth.** It is present at every resolution, with every growth time far below 10 Gyr. But the generalized pencil
  is ill-conditioned: H spans about 1e14 in magnitude, and V is indefinite (72-76 negative directions, from the S'
  double divergence). The rate is not a converged number except at eps 3, so it does not enter a word.
- **Energy.** UNBOUNDED below. H has a negative count that doubles with N_w. Its most negative eigenvalue grows 16x per
  halving: the k^4 symbol times a factor from central differences, which nearly annihilate the grid checkerboard in L.
  That is why R_T, not b_min, is the ghost number.
- **TWA1's band, globally (I1).** In the decoupling limit, 1-3 eigenvalues of (H, L) fall in (-1, 0) in every cell. So
  TWA1's literal band does exist as global modes. The mixed reading makes it moot.
- **mu_K at P9 (I2).** 1e9 per Mpc is 3.2e-14 /m. The trial wavenumber 1/(0.05 width) is 3.3e-13 /m, so 10 mu. There the
  mixed coefficient is k^2 w and the sign is H's: P9's dust stiffness does not cure it.

## Why (and what it says about any smooth screen)

The principal symbol of H on chi is:

    W k^4 [s'' K_xi^2 / eps^2 + s' H(theta) / (eps (1 + eps u))] / T*^2

- In the outer half of the shell, s'' < 0 and s' < 0, so the symbol is negative in every direction. This holds at every
  eps (`gma1_d1_derive.out` item 5).
- On the cone k_perp^2 = 2 k_r^2, K_xi = 0, so it is s' H < 0 across the whole shell, for any monotone step. An outside
  model's claim (Neon, via the coordinating session, information) says the same, and this lane confirms it.
- Any C^2 monotone screen on a key built from D D chi therefore gives C5 a negative-norm direction. This includes
  TSS1's smooth family and wide steps. Widening the step only shrinks |R_T| (as about eps^-4 at fixed T*); it never
  changes its sign.

**What would change this (information):**
- A regulator that dominates the symbol in the shell. TWA1 found a constant Horava term is 20 orders too large.
- A key that is not a second derivative of chi.
- A sharp interface in place of S'' and S'.

## Files

| file | what it holds |
|---|---|
| `GMA1_CRITERIA.md` | frozen criteria (origin 33f070195d) |
| `DEPARTURES.md` | D1, D2 |
| `gma1_d1_derive.*` | the elimination (kinetic = H), operator identity, d_i d_j M, W_Q closed form, outer-half symbol |
| `gma1_k0.*` | K0, I2, reference times |
| `gma1_modes.py`, `gma1_modes.log`, `parts/` | the radial eigenproblems, one JSON per cell (169 cells) |
| `gma1_grade.py`, `gma1_grade.out`, `gma1.json` | the words |
| `gma1_grade_MUTATE.out`, `gma1_MUTATE.json` | MUTATE: word unchanged |
| `GMA1.lean`, `GMA1_lean.out`; `GMA1_MUTATE.lean`, `GMA1_MUTATE_lean.out` | exit 0 / exit 1 |
