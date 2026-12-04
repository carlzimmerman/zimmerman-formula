# H2N1 RESULT: G8b (H2) step 2, the Pi^6 blend's non-radial test, at P9 and at mu_K = 0

Criteria `FROZEN_CRITERIA.md` (d10bb6a4cc), committed alone first; departures D1-D5 in `DEPARTURES.md`.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Cold dark energy is a
gravitating field component, never a particle.

## Words (as frozen)

| | canonical | alt |
|---|---|---|
| **P9 (graded)** | **NOT DECIDED (CONVERGENCE)** | **NOT DECIDED (CONVERGENCE)** |
| mu_K = 0 (information, superseded) | NOT DECIDED (CONVERGENCE) | NOT DECIDED (CONVERGENCE) |

- **Why not decided:** the frozen ladder line (20 -> 24 cells per decade, < 5 %) misses for the smallest eigenvalue of
  the gradient operator V_l on the lone-Sun background B4 (up to 44 %) and the galaxy background B5 (up to 23 %), on both
  footings; on alt the 30 / 40-digit precision line also misses (4.45e-10 against 1e-10, lambda_min(A-hat), B5, l = 1).
- **What was not found:** no direction and no background point with negative gradient energy or lost ellipticity, on
  any background, footing or mu_K. Every graded eigenvalue is positive. There is therefore no growth rate or wavelength
  to give.
- **G8b:** stays NOT DECIDED under FBR1's rule (step 1 met, step 2 not decided). G8 stays FAILS (G8c, H3, the owner's
  decision). This lane changes no word in the gate table.
- **The record froze no definition of step 2;** the test is this lane's own, from ARA2's H2 wording (linear
  positivity). BL3's sense of "non-radial" (the nonlinear crossing of a non-spherical switch, Kato theory) is NOT
  tested here and stays open.
- The Jeans branch at P9 is not graded (a mass term; H2's wording does not cover it). It stays the owner's question.

## Calibration and twins

| check | canonical | alt |
|---|---|---|
| K1: FBR1's radial result on B3 (l 0-4, nd 16/20/24) | PASS: min omega^2 2.83325219e-5 (FBR1 2.8332522e-5); min eig A-hat 1.01252e-10; min eig V-hat 193409.5982921; ladder 0.02313 (FBR1 0.02313); all omega^2 > 0, both matrices PD; max rel dev 2.1e-5 | PASS: 2.26566656e-5 (2.2656666e-5); 7.076849e-11; 233737.0998665; 0.02300 (0.023); max rel dev 1.6e-4 |
| K2: Pi^6 term off -> v3s symbol | PASS (residual 0, V3X W4c-c-sym form at mu = 0 and FBR1 D2 / V3X b0 form with mu) | same |
| K3: uniform ball through the per-cell path | PASS, max rel 4.3e-29 (D3: first reading 3.2e-20 was string rounding) | same |
| TW1: V3X noscreen background | BITES: 15 of 30 cases flagged, min omega^2 -0.14744782 (FBR1 -0.14744782), rho_tau < 0 | BITES: min omega^2 -0.059234171 (FBR1 -0.059234171) |
| TW2: Theta -> -f'' on B4 | BITES: V indefinite, min omega^2 -399 / -601 / -866 at nd 16 / 20 / 24 (grows with the ladder: a gradient instability) | BITES: -296 / -447 / -643 |
| TW3: h < K | counter-instance, full root -499/1000 (sympy and Lean) | same |

## Route (i), symbolic (`h2n1_symbol.out`, 9/9 PASS)

- **S1:** with a generic stiffness F(div P), L2 equals V3X's L2s with gamma_L -> F''(Pi-bar); F' does not appear. In flat
  PN the blend enters the quadratic action ONLY as Theta = f''(q).
- **S2:** for H = diag(h1, h2, h3), general xi, G = gamma_L Theta, mu, rho, the 5-field determinant has one root,
  Omega^2 = rho (k^2/chi - K), chi = xi.(H + G xi xi^T)^-1.xi + mu^2/K (residual 0); Sherman-Morrison gives
  xi.S_P^-1.xi = qH/(1 + G qH).
- **S3:** principal coefficient c^2 = rho G K/(K + G mu^2), the same in every direction (no H, no direction). At
  mu = 0, Omega^2 = rho [G k^2 + (k^2/qH - K)] with k^2 - K qH = sum xi_i^2 (1 - K/h_i) >= 0. At G = 0 (q <= 0) the root
  has no |xi|^2 term (degenerate, raw = blend).
- **S4 (exact):** the blend's f'' is A q^4 on (0, 1/2] (A = 734183424/8922115) and has no real root on the closed pieces
  (1/2, 5/8], (5/8, 9/10], (9/10, 1] (Sturm counts); it is continuous at the knots with f''(1) = 1. So f'' >= 0 for every
  real q and f'' > 0 for every q > 0. Smallest interior minimum 0.005718 at q = 0.9084; largest value 6.2385.
- **Note at P9.** The UV coefficient is reduced by 1/(1 + gamma_L Theta mu_K^2/K) against the mu_K = 0 value
  gamma_L Theta rho_tau. On the Solar-System background (Theta = 1) gamma_L mu_K^2/K = (mu_K L*)^2/2 ~ 2.9e8, so the
  P9 sound speed is about 5.9e-5 of the mu_K = 0 one. The sign is unchanged. FBR1's note quotes the mu_K = 0 form; its
  D2 already gives the P9 UV constant.
- **Wrong sign at P9.** With G < 0 and |G| mu^2 > K, c^2 comes back positive. But S_P = H + G xi xi^T then loses
  definiteness at |xi|^2 > h/|G|, and G2 flags it.

## Route (ii), numerical

**Backgrounds (`h2n1_backgrounds.json`):**
- B3, FBR1's: q_min 6.4e4 / 4.9e4 (blend inert, Theta = 1).
- B4, LSB1's lone Sun: Newton err 2.5e-12 / 5.4e-11; q < 1 beyond 127.6 / 82.7 L*.
- B5, a 5e10 M_sun, 3 kpc ball built with LSB1's solver: err 3.4e-13 / 2.7e-13; npd 500 vs 1000 agree on Z to
  8.8e-6 / 6.7e-6; q < 1 beyond 1.07e5 / 8.8e4 L*, about 2.3 / 2.0 Mpc.
- B1 Minkowski (degenerate) and B2 FRW (q = 2).

**Pointwise (`h2n1_point.json`)** covers 1073 / 1089 points and 2000 directions; the pencil roots are in mpmath on 20
directions per point and scale (D4).
- G1-G5 hold on both footings at P9 and at mu_K = 0. Points in the layer (0 < q < 1): 113 / 125.
- G2: min lambda(S_P) = 1.0. G3 > 0 at every point.
- G4: min rho_tau at a graded point 2.0e-11 / 1.7e-11.
- G5, worst point: B4 at s = 9.46e3 L* (205 / 217 kpc), q 5.7e-4 / 3.8e-4, Theta 8.5e-12 / 1.8e-12.
  - c^2 = 8.41e-23 / 1.53e-23 in a0 L* units at P9 (8.43e-23 / 1.53e-23 at mu_K = 0).
  - The full root is positive at every graded |xi| (>= 10 mu_K at P9); smallest 3.7e-12 / 6.2e-13.
  - c^2 falls like q^5 toward q -> 0 at large radius: it is positive at every finite point, and its infimum over an
    unbounded domain is 0.
- Route agreement: pencil vs closed form agree to double precision (max rel 0.0 at float64 print); colinearity <= 1.4e-37.
- Minkowski: rho_tau = 0 and Theta = 0, so the root is 0 (the omega = 0 pair, as raw v3s). G2 = 1 and G3 > 0 there.

**Per l = 0-8 (`h2n1_grade.out`)** runs 162 cases per footing at mu_K = 0.
- A-hat and V are positive definite and V >= gamma min Theta. Every omega^2 > 0.
- Smallest values (canonical / alt):
  - B4: lambda(A-hat) 2.8e-18 / 2.4e-18; omega^2 3.2e-18 / 2.4e-18.
  - B5: omega^2 1.6e-13 / 1.2e-13.
- Ladder: A-hat <= 2.1 %, omega^2 <= 1.7 %, both under the line. V on B4 / B5 misses it.
- D5 post hoc, not graded:
  - On grids out to 96 per decade lambda_min(V) keeps falling toward gamma min Theta over the domain, the
    high-wavenumber limit of V, which is the principal symbol (3e-12 on B4, 1e-6 on B5, canonical).
  - It is positive but not converged on any frozen ladder.

**P9 per-l (reported):**
- On B3 up to 80 of 163 modes are negative; the most negative is -6e-5, far above the mass floor -K rho_max = -0.049.
- On B4 / B5 every mode on these grids lies below the Jeans wavenumber (D2), so all modes are negative, bounded above
  the floor (-5.84e-4 vs -6.03e-4; -0.4075 vs -0.4097). The ladder change of the most negative mode is <= 1.8 %.
- This is a mass branch, not a gradient instability.

## Lean (`H2N1.lean`, `lean_run.txt`)

- **H2N1.lean compiles, exit 0.** It holds L1-L5, the lemma K qH <= k^2, exact-rational instances at the worst B4
  point on each footing, and the counter-instances TW2 (root -50; S_P not positive definite) and TW3 (-499/1000).
- **H2N1_MUTATE.lean fails, exit 1, with an error in each of its 3 theorems:** G > 0 dropped, h_i >= K dropped, and
  G > 0 flipped.
- **Certified under the stated hypotheses:** I1-I6 imply that the P-constraint symbol is positive definite, that
  xi.S_P^-1.xi > 0, that c^2 > 0 in every direction, and that the mu = 0 root is > 0 for every xi != 0.
- **Not certified by Lean:** that I3 holds on pieces 2-4 of f'' (that is sympy's exact count), and that I4 / I5 hold
  on the backgrounds (that rests on the numerical route).

## Files and commits

- Scripts: `h2n1_symbol.py`, `h2n1_numeric.py`, `h2n1_grade.py`, `h2n1_posthoc_vladder.py` (post hoc).
- Outputs: `*.out`, `*.json`, `run_*.txt`, and per-case `ckpt/*.json`. The background `.npz` files are rebuilt by
  `h2n1_numeric.py bg` and not committed.
- Compute: at most 2 processes, nice 10. The per-l run took about 75 min per footing.
