# Planck 2018 Plik-lite score at fixed F1A parameters

This uses the 2018 **high-multipole TT+TE+EE Plik-lite v22 likelihood**, with all 613 foreground-marginalized bands and their full inter-spectrum covariance. Every scored model has a newly calculated **lensed** temperature and polarization spectrum from the self-consistent adiabatic CLASS implementation. The earlier unlensed arrays are not used. Cosmological parameters and each mass's nuclear helium yield are held fixed. A single common calibration parameter is optionally profiled with its released Gaussian prior. No low-multipole, four-point lensing, ACT, abundance or galaxy likelihood is added. [Planck likelihood paper](https://arxiv.org/abs/1907.12875) · [Cobaya release](https://github.com/CobayaSampler/planck_native_data/releases/tag/v1) · [Perturbation model](../RESULT.md)

## Measurement and validation

The six native data files match every SHA-256 previously recorded in C2b's independently installed copy. They specify 215 TT bands over $30\le\ell\le2508$, and 199 TE plus 199 EE bands over $30\le\ell\le1996$. We use the data release's multipole offset, weights and ordering to convolve the theory. The binary covariance is one Fortran record. Its documented lower triangle reconstructs a positive-definite $613\times613$ covariance. The released weights act on $C_\ell$ in $\mu{\rm K}^2$; our CLASS output is converted from dimensionless $D_\ell$ with $(2.7255\times10^6)^2$ and $2\pi/[\ell(\ell+1)]$ before binning. [Native implementation](https://github.com/CobayaSampler/cobaya/blob/master/cobaya/likelihoods/base_classes/planck_pliklite.py) · [C2b data hashes](../../../../../../../covariant_push_2026_10_22/C2_aest_cosmology/PROVENANCE.md)

For data $D$, model bandpowers $B$ and covariance $C$, the reported data statistic is $(D-B/A^2)^T C^{-1}(D-B/A^2)$. The profiled statistic adds $[(A-1)/0.0025]^2$, preserving the released absolute calibration convention. Gaussian normalization common to every model is omitted. The known-answer check feeds the independent archived Planck-2015-fit theoretical spectrum into exactly this 2018 high-$\ell$ calculation. It reproduces $\ln L=-291.33481235418026$ at $A=1$ to better than $10^{-9}$. The name of this test spectrum indicates its fit year; the scored data, window and covariance are 2018. [Calibration prior](https://github.com/CobayaSampler/cobaya/blob/master/cobaya/likelihoods/base_classes/planck_calib.yaml) · [Independent reference likelihood and test vector](https://github.com/heatherprince/planck-lite-py)

The nominal theory uses linear Weyl-potential lensing with CLASS remapping, evolved photon/baryon/neutrino feedback and scalar input cutoff $\ell_{\max}=3000$. Canonical checks raise that cutoff to 3500 and separately use CLASS's standard Halofit nonlinear correction at 3000. Halofit is a sensitivity test transferred from conventional gravity. The orientation-even action has no independently validated nonlinear Weyl-power prediction here. All of these runs inherit the positive, initially adiabatic dark branch, zero initial frame entropy, the finite-mass closure and early matching choices documented with the primary spectra.

## Fixed-footing scores

The original $10^{-20}$ eV circular-branch calculation with its own helium yield, $Y_{\rm He}=0.3310703$ on the canonical footing, is penalized by **$\Delta\chi^2=+345.03$** relative to the same-footing dust reference after profiling calibration. Fixing $A=1$ increases its difference to $+490.83$. Its optimized $A=0.990998$ already incurs a calibration-prior contribution of 12.97. The two heavier histories with helium near the common reference have high-$\ell$ scores within 0.17 of dust at the same cosmological parameters. Such small changes do not select one of them.

| Footing | Cold history | Data $\chi^2$ at $A=1$ | Profiled $A$ | Data + calibration $\chi^2$ | Difference from profiled dust |
|---|---|---:|---:|---:|---:|
| Canonical | Dust | 585.792 | 0.999931 | 585.784 | 0 |
| Canonical | $10^{-20}$ eV | 1076.624 | 0.990998 | 930.819 | +345.035 |
| Canonical | $3\times10^{-19}$ eV | 585.698 | 0.999792 | 585.619 | −0.164 |
| Canonical | $10^{-18}$ eV | 585.657 | 0.999882 | 585.632 | −0.152 |
| Alternate | Dust | 585.471 | 0.999799 | 585.398 | 0 |
| Alternate | $10^{-20}$ eV | 1085.130 | 0.990875 | 935.332 | +349.935 |
| Alternate | $3\times10^{-19}$ eV | 585.505 | 0.999663 | 585.298 | −0.099 |
| Alternate | $10^{-18}$ eV | 585.392 | 0.999744 | 585.273 | −0.125 |

On the canonical footing the profiled $10^{-20}$ eV difference is +345.36 with $\ell_{\max}=3500$ and +349.52 with Halofit. The corresponding $10^{-18}$ eV differences are −0.151 and −0.143. Each uses dust computed with the same lensing recipe and numerical cutoff. The earlier common-helium primary comparison attributes the large mismatch chiefly to recombination at the calculated helium abundance. This data score does not establish a mass bound for arbitrary primordial states or a full Planck fit. [Full score table](results.json) · [Lensed spectra and model bandpowers](lensed.npz)

## Reproduction

From this directory run `python3 -B fetch.py`, then `OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B score.py`. The first command verifies the two cached inputs or retrieves them from their public releases and verifies their hashes. The score rebuilds two private CLASS executables using the parent experiment's build routine. It saves dimensionful lensed spectra as arrays with columns $\ell$, $D_\ell^{TT}$, $D_\ell^{TE}$, $D_\ell^{EE}$ and calibrated-independent model bands in release order. Calibration is applied only when evaluating the likelihood.

Run `python3 -B verify.py` for an independent replay of all 14 saved models. It constructs an explicit normalized window matrix, reconstructs the covariance from the transposed binary view, solves with a Cholesky factor, and minimizes over all positive real stationary points of the calibration posterior. It reproduces the forward $\chi^2$ values to $2.96\times10^{-12}$. The largest discrepancy from unit row sums in the band window is $1.12\times10^{-16}$. [Data retrieval](fetch.py) · [Forward calculation](score.py) · [Independent checks](verify.py)
