# Can the Milky Way supply the escape depth at the outer aperture?

At **53 and 74.55 kpc**, two published Galactic potentials give midplane escape speeds to infinity of **363–427 and 329–392 km/s**, respectively. These are specific model predictions. Both fall below the fixed canonical **521.77 km/s** required for the convex sub-cosmic splice to reach cosmic charge density. At 20 kpc the two models straddle the requirement. An outer stellar-tail measurement at 42 kpc puts a useful condition on the unmeasured exterior contribution, independently of extrapolating the rotation curve. This is an isolated Milky Way comparison at the stated radii. Other galaxies need their own potentials and boundaries. [Constitutive premise](../constitutive/RESULT.md) · [Reproduction](compare.py) · [Results](results.json)

## What the stellar tails constrain

In a stationary potential write $B=v_\infty(r_b)=\sqrt{-2\Phi(r_b)}$ with $\Phi(\infty)=0$. A finite-boundary speed satisfies $v_\infty(r)^2=v_b(r)^2+B^2$. For the same radial potential, monotonic depth gives $v_b(r_2)\le v_b(r_1)$ for $r_2\ge r_1$ inside $r_b$. These are Newtonian weak-field identities. The tail of a sampled stellar distribution constrains a cutoff through a fitted distribution function. Associating that cutoff with a particular boundary adds a physical assumption.

Wu et al. use $r_b=2r_{200}$ in Eq. 8. Their outermost bin, centered at 42.06 kpc, gives $337.59^{+22.46}_{-21.15}$ km/s. Taking this radial estimate at its central radius, an outer aperture at 50.35–74.55 kpc reaching the canonical floor requires **$B\ge397.84$ km/s** at the bin's central speed, or **$B\ge377.63$ km/s** at its quoted upper endpoint. Their overlapping alternative bin centered at 42.27 kpc gives $342.88^{+48.91}_{-22.38}$, weakening the latter requirement to **344.59 km/s**. These are evaluations at quoted endpoints, not a hard confidence bound. Both binnings use a sparse outer sample (55 or 52 stars). Transferring the radially binned inference to the plane assumes that it tracks a common radial potential. [Wu et al. 2025, §5 and Table A1](https://arxiv.org/pdf/2510.18227)

For any spherical isolated finite nonnegative mass distribution, shell averaging gives $-\Phi(r_b)=G[M(<r_b)/r_b+\int_{r_b}^\infty dM(s)/s]\le GM_{\rm tot}/r_b$. At the **model-dependent** $r_b=384.58$ kpc these two upper-endpoint requirements translate to $M_{\rm tot}\ge6.38$ or $5.31\times10^{12}\,M_\odot$, scaling linearly with the adopted $r_b$. These bounds concern **total** gravitating mass out to infinity. A published $M_{200}$ refers to a smaller aperture and supplies no direct upper bound on that total. Uniform potential offsets from external systems require a different boundary definition. [Wu et al. 2025, §5](https://arxiv.org/pdf/2510.18227)

## Solar tail and work to 20 kpc

For a planar circular-speed curve, $W(r_1,r_2)=\int_{r_1}^{r_2}v_c^2\,d\ln R$ and $v_b^2(r_2)=v_b^2(r_1)-2W$, for either choice of boundary. The archived SB1 DR4 curve gives $W(8.2,20)=43{,}686\pm2{,}681\ ({\rm km/s})^2$. The canonical floor at 20 therefore requires $v_\infty(8.2)\ge599.68$ km/s, with a 4.47 km/s linear uncertainty from the curve. This integrates piecewise-linear $v_c^2$ in $\ln R$ and propagates the tabulated independent velocity errors and 3% common normalization in quadrature. The record's radial stretch uncertainty is zero. Its solar calibration is 8.178 kpc. We retain each tail paper's own radius below and use the SB1 curve as a transport estimate. The papers use different solar velocities and sample-selection assumptions. [Frozen SB1 record](../../../../../../dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json) · [Native work method](../check.py)

| Published solar tail | Finite reference | Transported finite-reference speed at 20 kpc, km/s | Required $B$ at central estimate, km/s |
|---|---|---:|---:|
| Monari et al., $580\pm63$ km/s at 8.34 kpc | $3r_{340}$ | 500.81 (426.26–572.59) | 146.40 |
| Wu et al., $523.74^{+13.47}_{-12.83}$ km/s at 8.122 kpc | $2r_{200}$ | 431.20 (415.52–447.46) | 293.79 |

The ranges propagate the published tail endpoints through the central SB1 work. The Monari upper endpoint permits the threshold without extra depth at 20 kpc. Wu's direct inner-side bin at 17.59 kpc gives $433.96^{+11.44}_{-7.65}$ km/s. Monotonicity requires $B\ge289.69$ km/s at that central estimate or 271.77 km/s at its upper endpoint to reach the floor at 20 kpc. The older and newer finite-boundary results have different limits and cannot be subtracted or averaged as direct infinity measurements. [Monari et al. 2018, §§2–4](https://arxiv.org/pdf/1807.04565) · [Wu et al. 2025, §§2, 4–5 and Appendix A](https://arxiv.org/pdf/2510.18227)

## Separate evaluations in two fitted potentials

All entries are $v_\infty(R,0)$ in km/s. The outer radii evaluate each published mass distribution directly. The two columns are examples, not a posterior interval. Rows marked $0.95R_3$ are the inner edges of the two example outer bands.

| $R$, kpc | Wu et al. central model | McMillan main best fit |
|---:|---:|---:|
| 20 | 461.42 | 522.81 |
| 50.35 ($0.95R_3$) | 367.78 | 431.80 |
| 53 | 362.68 | 426.58 |
| 70.8225 ($0.95R_3$) | 334.26 | 396.98 |
| 74.55 | 329.31 | 391.74 |

Wu's midplane Plummer bulge and two Miyamoto–Nagai discs use their Eq. 9–10 parameters. The NFW halo uses their central $c=13.47$, $r_{200}=192.29$ kpc, $H_0=70$ km/s/Mpc, or $M_{200,\rm DM}=0.81\times10^{12} M_\odot$. Continuing that halo to infinity gives $B=191.45$ km/s. Its predicted finite-reference speed at 20 kpc is 419.83 km/s. The quoted medians summarize the fit to the escape curve and a local circular speed. The reported single-model predictions use its own potential throughout. [Wu et al. 2025, §5](https://arxiv.org/pdf/2510.18227)

McMillan's independently calibrated best-fit potential contains four axisymmetric discs, a flattened bulge, and an untruncated NFW halo. We integrated its midplane Green function with azimuth evaluated by the complete elliptic integral and the halo potential evaluated analytically. Doubling the Gaussian quadrature order per segment from 28 to 56 changes every quoted aperture speed by less than $10^{-6}$ km/s. The recovered $v_c(8.2)=233.11$ km/s agrees with the published solar calibration. This model gives $W(8.2,20)=46{,}625\ ({\rm km/s})^2$ and the Wu model gives 46,129, compared with 43,686 from SB1. Each model uses its own work and potential zero. [McMillan 2017, §§2–4 and Table 2](https://arxiv.org/pdf/1608.00971) · [Agama rendition of the fitted density parameters](McMillan17.ini)

McMillan clears the 20-kpc floor by only 1.04 km/s, sensitive to unmeasured exterior material. Hold the fitted halo density fixed inside $r_t$ and remove its outer shells. The potential depth decreases by $4\pi G\rho_s r_s^2/(1+r_t/r_s)$ at every interior radius, preserving the interior circular-speed curve. Keeping true Kepler escape exterior to the removed halo, the resulting $v_\infty(20)$ is 491.75, 506.79, or 514.67 km/s for $r_t=200,400,800$ kpc. In this particular hard-truncation family, clearing the floor at 20 kpc requires $r_t\ge6.34$ Mpc. This exercise shows sensitivity to the isolated continuation of a fitted NFW profile. The actual Milky Way is embedded in the Local Group and an expanding universe. No stellar-tail inference here fixes a potential zero for that full system. [McMillan 2017](https://arxiv.org/pdf/1608.00971)

Run `OPENBLAS_NUM_THREADS=1 python3 -B compare.py` in this directory with NumPy and SciPy. The input paths are resolved from the project root. The alternative constitutive footing changes the required floor from 521.77 to 521.66 km/s and leaves the reported threshold comparisons unchanged. [Archived constitutive outputs](../constitutive/results.json)

The local parameter table reproduces the six-component Agama input at the pinned source revision. [Upstream parameter table](https://github.com/GalacticDynamics-Oxford/Agama/blob/f302756b8af2b763db58e278e30478517dc8eea3/data/McMillan17.ini)
