# K16 — scalar-gradient realization of the TVP-1 one-point law

Lane `deepseek_push/another_kappa_attempt`. Charter `FROZEN_CRITERIA_K16.md` committed alone
(`7bf6da6e03`) before the script/output/Lean file. Script `kappa16_scalar_gradient.py` normal
**7/7 PASS** (exit 0); MUTATE (`KAPPA16_MUTATE=1`, anisotropic scalar kernel) **4/7**, W1/W2/W6
fail as declared (exit 1). No fitted number and no gate word moves.

**Verdict: `SCALAR-GRADIENT-REALIZATION`** (Lean: 9 theorems in `ScalarGradientKappa`). If a single real canonical scalar $\phi$ is in an
isotropic centred Gaussian state, then at a point
$$A_i=\partial_i\phi,\qquad
\langle A_iA_j\rangle=\frac13\delta_{ij}\langle|\nabla\phi|^2\rangle\equiv\sigma^2\delta_{ij}.$$
Thus $A$ is a centred 3D Gaussian with independent components, $|A|$ is chi-3, and
$M_2/M_1=\sqrt{3\pi/8}$ exactly --- the TVP-1 moment ratio. The number 3 is the spatial
dimension; Gaussianity is the free-scalar state. This is a realization/provenance statement for
TVP-1's one-point law, not a derivation from frozen v3s and not a change to TVP-T/TVP-3.

## 1 · Exact moment identity (W0)

Sympy computes the chi-3 radial integrals for any $\sigma>0$:
$$M_1=2\sigma\sqrt{\frac{2}{\pi}},\qquad M_2^2=3\sigma^2,\qquad
\frac{M_2}{M_1}=\sqrt{\frac{3\pi}{8}}=1.085401881837\ldots,$$
and with $\kappa_{\rm PT}=\sqrt{8\pi/3}/(2\pi)$:
$$\frac{M_2}{M_1}\,\kappa_{\rm PT}=\frac12 \quad\text{exactly}.$$
The ratio is independent of $\sigma$; no energy scale enters the moment law.

## 2 · Exact lattice scalar covariance (W1)

For a periodic $L^3$ cubic lattice and a translation/cubic-invariant scalar spectrum $P(k)$,
the central-difference gradient covariance is
$$G_{ij}=\frac{1}{L^3}\sum_k \sin(k_i)\sin(k_j)P(k),\qquad
k^2=4\sum_i\sin^2(k_i/2).$$
18/18 configurations ($L=4,6,8$; $m=0.1,0.5,1.0$; $P=1/(k^2+m^2)$ and
$P=1/(k^2+m^2)^2$) give off-diagonal $\max|G_{ij}|\le 5.1\times10^{-19}$ and diagonal
spread $\le 4.3\times10^{-16}$; all diagonals positive. Sample diagonal: $L=8,m=0.5$:
$G_{ii}=9.687722\times10^{-2}$ for all three axes.

## 3 · Monte Carlo check (W2)

$L=8$, $m=0.5$, $N=100\,000$ Gaussian scalar realizations (filtered white noise, seed 1616):
empirical diagonal $[9.634469,9.671858,9.703212]\times10^{-2}$, spread $0.71\%$;
off-diagonal max $4.11\times10^{-4}$ ($0.42\%$ of mean, threshold $2\%$); empirical
$M_2/M_1=1.08554442$ vs exact $1.08540188$ (relative error $1.3\times10^{-4}$). The one-point
gradient vector passes the scalar-covariance and chi-3 ratio checks.

## 4 · Lean covariance isotropy and scaled chi-3 moments (W3; new 12th library)

`ScalarGradientKappa` (9 theorems; `lake build ScalarGradientKappa` exit 0; axioms
`[propext, Classical.choice, Quot.sound]`; `sorryAx` 0):

| theorem | statement |
|---|---|
| `cubic_cov_eq_scalar` | symmetric 3x3 real $C$ invariant under cyclic $P_3$ and reflection $R_3=\mathrm{diag}(1,-1,1)$ satisfies $C=\lambda\mathbf 1$ |
| `cubic_cov_offdiag_zero` | $C_{01}=C_{02}=C_{12}=0$ |
| `cubic_cov_diag_eq` | $C_{00}=C_{11}=C_{22}$ |
| `gauss_radial_moment_one_scaled`, `gauss_radial_moment_two_scaled` | scaled radial integrals $2\sigma^4$ and $3\sqrt{2\pi}\sigma^5/2$ |
| `gauss_mean_abs_scaled`, `gauss_mean_sq_scaled` | $M_1=2\sigma\sqrt{2/\pi}$, $M_2^2=3\sigma^2$ for arbitrary $\sigma>0$ |
| `gauss_rms_over_mean_scaled` | $(\sqrt3\sigma)/(2\sigma\sqrt{2/\pi})=\sqrt{3\pi/8}$ |
| `scalar_gradient_landing_scaled` | $(M_2/M_1)\,\kappa_{\rm PT}=1/2$ |

This certifies both the finite-dimensional covariance step and the scaled chi-3 moment/landing
identities for arbitrary $\sigma>0$; the continuum scalar-gradient identification itself is
analytic (W0), not a theorem of frozen v3s. Capture totals: every library 12/12 matches;
**77 theorems / 12 libraries**, clean axioms, no `sorryAx`.

## 5 · Scope and interpretation

- The three components of $A=\nabla\phi$ are statistically independent at one point even though
  $A$ is globally curl-free; the one-point law cannot distinguish a 3-vector field from a
  single-scalar gradient. The realization therefore supplies a **one-scalar provenance** for
  the TVP-1 3D Gaussian, provided the scalar is in an isotropic free/quadratic Gaussian state.
- It does **not** derive TVP-1 from frozen v3s, does not remove the vector formulation from the
  record, and does not touch TVP-T, TVP-3, or any gate word. Canonical conditional wording and
  frozen v3s $\kappa=1/2$ FITTED remain unchanged; footings are never pooled.
- The comparison with the framework's existing scalar (whether its state is the required free
  isotropic Gaussian at $T_{\rm dS}$) is a further reading, not asserted here.

## 6 · Files

`FROZEN_CRITERIA_K16.md` (`7bf6da6e03`), `ScalarGradientKappa.lean`,
`ScalarGradientKappa_build.out`, `ScalarGradientKappa_axioms.out`,
`kappa16_scalar_gradient.py`, `kappa16_scalar_gradient.out`,
`kappa16_scalar_gradient_MUTATE.out`, `kappa16_results.json`,
`kappa16_results_MUTATE.json`; installed copy and 12th `[[lean_lib]]` in
`fable_independent_2026/lean_2026/lakefile.toml`; `README.md` and `build.sh` extended.
