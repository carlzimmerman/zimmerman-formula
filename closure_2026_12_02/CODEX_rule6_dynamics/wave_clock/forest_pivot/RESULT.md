# Cold-wave matter power at the measured Lyman-alpha pivot

At redshift three the heavy orientation-even wave and the matched dust cosmology give almost identical linear matter power at the forest pivot. Both fixed calibrations predict larger power than the two published eBOSS summaries considered here. The wave changes the amplitude by 0.034% relative to dust. Its large suppression at much higher wavenumber today does little to improve this particular comparison. [Charge-transfer tests and assumptions](../initial_spectrum/RESULT.md)

## Physical scale and measured coordinates

The velocity-space pivot is 0.009 s/km. For each cosmology use its calculated H(3) to convert it to the comoving wavenumber k = 0.009 H(3)/4 in inverse Mpc. This gives 0.6931–0.6933 Mpc⁻¹. CLASS reports wavenumber in h/Mpc and power in (Mpc/h)³. Multiplying the former by h and dividing the latter by h³ gives the dimensional matter power P used for Δ² = k³P/(2π²). P is the default comoving-gauge total matter output even though perturbations are integrated in Newtonian gauge. The slope is d ln P / d ln k. The native and wave computations use their own reaction-network helium yields and the same primordial and cosmological parameters within each calibration. Neither model was fitted to these forest data. [Wave and native CLASS implementations](../even_frame/einstein/spectra/RESULT.md)

The published two-coordinate eBOSS Gaussian uses mean (0.310, −2.340), marginal errors (0.020, 0.006), and correlation +0.512. We evaluate the joint quadratic distance using this covariance. The PRIYA reanalysis of eBOSS, after excluding internally discrepant redshift bins, instead reports an amplitude of 0.302 with errors +0.024/−0.027 and slope −2.264 with +0.026/−0.018. PRIYA gives correlation 0.42 for its flux-only cut and 0.40 with the gas-temperature data. Its abstract and the earlier compression use 0.009 s/km, while one sentence by its pivot equations prints 0.0009 s/km. This comparison uses the abstract value. The two summaries draw on overlapping flux data and hydrodynamic modeling. Their differences illustrate the uncertainty in interpreting the compression. [Joint covariance and pivot, Table I](https://link.aps.org/accepted/10.1103/PhysRevLett.131.201001) · [Fernandez, Bird and Ho, PRIYA results](https://arxiv.org/abs/2309.03943)

| Model | Δ² | Local log slope | 2% secant slope | Gaussian χ², local slope | Gaussian χ², 2% secant |
|---|---:|---:|---:|---:|---:|
| Canonical dust | 0.37664 | −2.30251 | −2.30074 | 39.07 | 42.81 |
| Canonical wave | 0.37677 | −2.30247 | −2.30072 | 39.14 | 42.85 |
| Alternate dust | 0.37875 | −2.30255 | −2.30071 | 39.04 | 42.90 |
| Alternate wave | 0.37888 | −2.30250 | −2.30068 | 39.15 | 42.95 |

Each row uses 400 modes per decade. Separate calculations at 100 and 200 modes per decade give local slopes from −2.30121 to −2.30084 and joint scores around 42. The instantaneous numerical derivative varies appreciably relative to the difference between the two theories. The symmetric log secants at half-widths 0.02, 0.04 and 0.08 are more stable. Relative to the PRIYA central values, these four amplitudes are 3.1–3.2 upper marginal errors high. The slopes are about two lower marginal errors low. We do not combine asymmetric marginal summaries into a joint likelihood. The two fixed predictions are in tension with the earlier compression and slightly displaced from one another. Nuisance fits, a hydrodynamic prediction of transmitted flux for this action and a model-wide exclusion remain open.

Run `python3 -B check.py PATH_TO_BUILD/class` in this directory after building the native and modified CLASS binaries with the spectra workflow. Twelve cosmologies/grid combinations test the conversion and numerical derivatives. The script independently reproduces the quadratic form by covariance inversion. The JSON includes H, the pivot, five secant widths, marginal residuals and binary hashes. [Computation](check.py) · [Results](results.json)
