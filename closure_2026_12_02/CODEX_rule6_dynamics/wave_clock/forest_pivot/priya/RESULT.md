# PRIYA's flux-only posterior at the forest pivot

The public flux-only chain reproduces the paper's 68% marginal intervals and amplitude–slope correlation. Its 99.9% empirical covariance ellipse excludes all four fixed predictions. The canonical wave and dust give the same sampled radial tail fraction, 0.0176%. Only 20 retained chain rows reach that distance. This comparison identifies a shared tension at the forest pivot and provides little leverage between the two predictions.

## Posterior reconstruction

| Statistic | Amplitude $\Delta_L^2$ | Slope $n_{\rm eff}$ |
|---|---:|---:|
| Published central value | 0.302 | −2.264 |
| Weighted mean | 0.301540 | −2.265014 |
| Weighted median | 0.300744 | −2.262928 |
| Published 68% limits | [0.275, 0.326] | [−2.282, −2.238] |
| Weighted shortest 68% interval | [0.275094, 0.325739] | [−2.281703, −2.237673] |
| Weighted equal-tail 68% interval | [0.275933, 0.326650] | [−2.287864, −2.242875] |

At 95%, the shortest weighted slope interval [−2.3055, −2.2260] matches the printed [−2.306, −2.226]. For amplitude the shortest interval is [0.2525, 0.3526] and the equal-tail interval is [0.2540, 0.3545], compared with the paper's [0.254, 0.355]. The two marginal shapes therefore need different care when comparing interval estimators.

The reconstructed correlation is 0.4180, compared with 0.42 in the paper. Systematic thinning by 40 weighted steps gives means (0.30150, −2.26497) and correlation 0.4156. The table caption describes its central values as maxima. The authors' released code prints GetDist marginal tables, whose two-tailed column centers on the mean in the documented implementation. The highest-joint-posterior retained sample has coordinates (0.31449, −2.25317). This reconstruction matches the published 68% endpoints to the printed precision without identifying the central entries with a particular chain row. [Paper, Table 3](https://arxiv.org/html/2309.03943v2#S4.SS1) · [Authors' table code](https://github.com/sbird/lya_emulator/blob/27dac4f6c89b9126e141ed58316aff613d311c4f/plots/fernandez2023.py#L267-L305) · [GetDist table formatter](https://getdist.readthedocs.io/en/latest/_modules/getdist/types.html#MargeStats)

## Fixed predictions in the two-dimensional sample

| Fixed prediction | $\Delta_L^2$ | $n_{\rm eff}$ | Squared distance | Weight at least this far | Accepted rows | Directional rows |
|---|---:|---:|---:|---:|---:|---:|
| Canonical dust | 0.376643 | −2.300932 | 18.691 | 0.01760% | 20 | 3 |
| Canonical wave | 0.376769 | −2.300915 | 18.729 | 0.01760% | 20 | 2 |
| Alternative dust | 0.378754 | −2.300907 | 19.415 | 0.01236% | 13 | 2 |
| Alternative wave | 0.378881 | −2.300884 | 19.452 | 0.01236% | 13 | 2 |

For each chain row or prediction $x$ we compute $d^2=(x-\bar x)^T\Sigma^{-1}(x-\bar x)$ from the weighted chain mean and covariance. Empirical 68%, 95%, 99% and 99.9% enclosures have $d^2$ thresholds of 2.307, 5.761, 8.933 and 13.974. Directional counts use the outer half-plane through the predicted point $p$ with normal $\Sigma^{-1}(p-\bar x)$. Each point lies inside the convex hull of the sampled coordinates. The ellipse contents describe this chosen ordering of the published cosmological and intergalactic-medium posterior. A posterior-density contour, a flux likelihood for either model, or a frequentist significance would require a different calculation. The original compressed eBOSS comparison and this PRIYA posterior draw on overlapping flux observations. [Fixed predictions](../results.json) · [Empirical counts](results.json)

Serial correlation and sparse tails limit the numerical fractions. Reestimating mean and covariance on each of four contiguous chain quarters gives canonical-wave radial tail fractions of 0.0354%, 0%, 0.0176% and 0.0151%. Dropping the first further 20% of retained rows gives 0.0109%. The retained 127,120 rows have total integer weight 687,589. A Kish count of 61,489 accounts only for differing weights. This public run provides one chain file, so independent-chain convergence of this tail is unverified.

## Public chain and derived coordinates

Use the public Cobaya chain `Chains/fps-only/mf-48-z2.6-4.6.1.txt`, which supplied the first column of Fernández et al.'s Table 3. The authors excised the two lowest-redshift eBOSS bins and fitted the one-dimensional flux power alone. The chain contains 133,840 accepted rows with integer multiplicities. Its release commit is `11c02580ed4c53bef93aabf683b3f3e793c4ac2a`. The official `.progress` file and the authors' burn-in rule discard the first 6,720 rows. Both download hashes are checked before the calculation. [Public chain and progress log](https://github.com/mafern/InferenceLyaData/tree/11c02580ed4c53bef93aabf683b3f3e793c4ac2a/Chains/fps-only) · [Paper, §4.1 and Table 3](https://arxiv.org/html/2309.03943v2#S4.SS1)

The chain stores primordial amplitude and slope, $h$, and $\omega_m$. The two linear-power coordinates are derived. The authors' Table 3 postprocessor sets $\Omega_b=0.0486$, $\Omega_c=\omega_m/h^2-\Omega_b$, flat geometry, $A_s=A_P(0.4/2\pi)^{n_P-1}$, and $k_*=0.009 H(3)/4$ with a matter-plus-$\Lambda$ expression for $H$. Their slope is a forward difference with $k_2/k_1=1.001$. The same 0.009 s/km appears in their Table 3 caption and abstract. A sentence immediately below Eq. 11 prints 0.0009. The simulation-suite paper fixes the physical density $\omega_b=0.0224$. Following the table script's fractional $\Omega_b$ matters here because $h$ varies across chain rows. [Authors' analysis code, `find_sigma8` and `print_latex_table`](https://github.com/sbird/lya_emulator/blob/27dac4f6c89b9126e141ed58316aff613d311c4f/plots/fernandez2023.py#L171-L200) · [PRIYA simulation parameters](https://arxiv.org/pdf/2306.05471)

We use native CLASS with massless neutrinos, $N_{\rm ur}=3.046$, $T_{\rm CMB}=2.7255$ K and $Y_{\rm He}=0.245$. A $9\times9$ grid in $(h,\omega_m)$ covers the full chain priors. The exact linear rescaling with primordial amplitude and tilt then recovers both coordinates on every retained row. This uses the available native CLASS version and a directly interpolated matter power spectrum in place of the authors' earlier Python CLASS wrapper. The authors' table thins weighted chain steps by 40. We keep every positive weight for the main sample and repeat the marginal check after thinning. [Reconstruction](check.py) · [Saved results](results.json)

The points in the table use the parent calculation's log-symmetric slopes with halfwidth 0.04, while the chain follows the paper's forward slope. Applying the same symmetric slope to both predictions and the chain gives a canonical-wave radial fraction of 0.01585% (16 rows). Pairing the parent calculation's local slope with the paper's forward slope gives 0.01454% (15 rows). Three off-grid chain rows independently recomputed in CLASS with their actual tilt and amplitude at the conventional $0.05$ Mpc$^{-1}$ pivot agree with the grid to $5.8\times10^{-8}$ in amplitude and $3.7\times10^{-5}$ in slope. Across all rows a coarser $5\times5$ grid changes those coordinates by at most $2.7\times10^{-6}$ and 0.00126.

## Reproduction

Run from this directory with NumPy, SciPy and a native CLASS 3.3.4 executable. CLASS work directories are temporary. The checked downloads occupy roughly 47 MB. The JSON records their hashes, the native executable digest and the digest of the four fixed model inputs. [CLASS source and pinned build procedure](../../even_frame/einstein/spectra/RESULT.md)

```sh
release=https://raw.githubusercontent.com/mafern/InferenceLyaData/11c02580ed4c53bef93aabf683b3f3e793c4ac2a/Chains/fps-only
curl -fsSL "$release/mf-48-z2.6-4.6.1.txt" -o /private/tmp/priya_fps_z26_46_11c02580.txt
curl -fsSL "$release/mf-48-z2.6-4.6.progress" -o /private/tmp/priya_fps_z26_46_11c02580.progress
OPENBLAS_NUM_THREADS=1 python3 -B check.py \
  /private/tmp/priya_fps_z26_46_11c02580.txt \
  /private/tmp/priya_fps_z26_46_11c02580.progress /path/to/native/class
```
