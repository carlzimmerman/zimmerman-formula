# FROZEN CRITERIA — K16: scalar-gradient realization of the TVP-1 one-point law

Lane `deepseek_push/another_kappa_attempt`. Written 2026-12-17 before the K16 script, output,
Lean library or numbers. (A scratch Lean feasibility check of the 3x3 matrix tactic was run
outside the lane before this charter; no K16 files or numbers existed.) K16 adds no fitted
parameter and changes no gate word.

## Question

TVP-1 posits a **three-component** canonical acceleration field with quadratic energy. Can the
same one-point distribution be realized by **one** scalar degree of freedom, with the number 3
coming from the spatial dimension rather than from an independent vector postulate?

If a real canonical scalar \(\phi(x)\) is in an isotropic centred Gaussian state (free quadratic
action, thermal/isotropic covariance), then at a point
$$A_i=\partial_i\phi,\qquad
\langle A_i A_j\rangle=\frac{1}{3}\delta_{ij}\,\langle|\nabla\phi|^2\rangle\equiv \sigma^2\delta_{ij}.$$
Thus \(A\) is a centred 3D Gaussian with independent components; \(|A|\) has the chi-3
distribution, and the first two radial moments obey
$$\frac{M_2}{M_1}=\sqrt{\frac{3\pi}{8}},$$
which is exactly the TVP-1 three-component moment ratio. The number 3 is the dimension of
space; Gaussianity is the free-scalar thermal state; the gradient components are statistically
independent at one point even though the field is curl-free globally. K16 tests this
realization and its finite-lattice covariance; it does not claim to derive TVP-1 from frozen
v3s or to change the completion's postulate count beyond identifying a scalar-gradient
realization.

## Criteria (fixed before the script / Lean edits)

| id | criterion | PASS condition |
|---|---|---|
| W0 | continuum moment identity | sympy simplifies for positive \(\sigma\): \(M_1=2\sigma\sqrt{2/\pi}\), \(M_2=\sqrt3\,\sigma\), \(M_2/M_1=\sqrt{3\pi/8}\), and \((M_2/M_1)\kappa_{\rm PT}=1/2\) exactly, with \(\kappa_{\rm PT}=\sqrt{8\pi/3}/(2\pi)\) |
| W1 | exact lattice scalar covariance | for periodic cubic lattices \(L=4,6,8\), masses \(m=0.1,0.5,1.0\), central-difference gradients, and two isotropic kernels \(P(k)=1/(k^2+m^2)\) and \(1/(k^2+m^2)^2\) (lattice \(k^2=4\sum_i\sin^2(k_i/2)\)): off-diagonal covariance \(\max|G_{ij}|<10^{-12}\), diagonal spread \(\max|G_{ii}-G_{jj}|/\mathrm{mean}<10^{-12}\), all diagonal \(>0\); isotropy holds exactly to numerical precision |
| W2 | Monte Carlo scalar gradient | for \(L=8\), \(m=0.5\), \(N=100\,000\) Gaussian realizations of the periodic scalar field: empirical covariance is scalar to \(<2\%\) (diagonals equal within 2%, off-diagonals \(<0.02\,\mathrm{mean}\)); empirical \(M_2/M_1\) agrees with \(\sqrt{3\pi/8}\) to \(<2\%\) |
| W3 | Lean covariance isotropy | new 12th Lean library `ScalarGradientKappa` proves `cubic_cov_eq_scalar`, `cubic_cov_offdiag_zero`, `cubic_cov_diag_eq` for a \(3\times3\) real covariance matrix invariant under the cyclic permutation \(P_3\) and the reflection \(R_3=\mathrm{diag}(1,-1,1)\), with symmetry; build exit 0; axioms allowed; `sorryAx` 0; 3 theorems |
| W4 | capture totals | total across 12 libraries = 71 theorems (68 + 3); all captures match; allowed axioms only; `sorryAx` 0 |
| W5 | scope | K16 is a realization/provenance statement, not a derivation from frozen v3s; canonical conditional TVP wording and frozen v3s FITTED wording unchanged; no gate word moves; no new fitted number; the vector TVP-1 is not erased from the record |
| W6 | verdict | `SCALAR-GRADIENT-REALIZATION`: a single isotropic Gaussian scalar gradient has the exact TVP-1 one-point chi-3 law and \(M_2/M_1=\sqrt{3\pi/8}\); exact lattice covariance and Lean covariance isotropy certified; 71 theorems / 12 libraries; no gate word moves |

## Declared mutation

`KAPPA16_MUTATE=1`: replace the isotropic scalar spectrum by the anisotropic kernel
\(P_\mathrm{aniso}(k)=e^{0.35(k_x^2-k_y^2)}\,P(k)\) in the lattice and Monte Carlo checks.
Expected: W1 and W2 fail (diagonals no longer equal; off-diagonals nonzero); W6 fails as
declared; exit 1. The Lean files are untouched.

## Scope

Real scalar Gaussian field, periodic cubic lattice, central differences; statistical identity
and linear algebra covariance theorem only. No new dynamics; no change to the frozen record;
footings never pooled.
