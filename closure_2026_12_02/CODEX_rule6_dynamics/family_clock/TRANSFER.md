# Does the fitted acceleration repeat at another mass?

At fixed initial shape and angular support, all eight new seed sizes reached today. The larger objects generally produced a larger inferred acceleration scale. Halving the fitted seed radius gave **70.2%** of the required force at its corresponding inner aperture. Doubling it gave **141.2%**. At the original seed radius the force reached **100.0%**. The two-aperture fit therefore selects a size and epoch in this experiment. [Inputs and contract](SIMILARITY_CONTRACT.md) · [Numerical results](transfer_run/rows.json)

For the table, let the fitted seed have unit size. Compare at a physical radius equal to the size ratio times 10 kpc. These points have the same dimensionless radius relative to the launch patch. Keep the same redshift-ten density contrast, Hubble radial motion, initially homogeneous cold charge, and dimensionless baryonic tangential speed. The latter fixes the shape of the random-plane angular momentum distribution. Its dimensional speeds change with the seed size.

| Size ratio | Initial cold mass | Matched physical radius | Actual gravity / galaxy law | Inferred acceleration scale / adopted $a_0$ |
|---:|---:|---:|---:|---:|
| 0.5 | $6.46\times10^{12} M_\odot$ | 5 kpc | 0.702 | 0.490 |
| 1 | $5.17\times10^{13} M_\odot$ | 10 kpc | 1.000 | 1.000 |
| 1.5 | $1.74\times10^{14} M_\odot$ | 15 kpc | 1.225 | 1.506 |
| 2 | $4.14\times10^{14} M_\odot$ | 20 kpc | 1.412 | 2.011 |

The inferred scale is $a_{\rm inferred}=g(g-g_b)/g_b$, obtained by inverting the project's simple law on the actual enclosed excesses at each radius. In the pressureless limit a length rescaling $r\mapsto s r$ at fixed density and cosmic time gives $M\mapsto s^3M$ and specific angular momentum $L\mapsto s^2L$. Both $GM/r^2$ and $L^2/r^3$ scale by $s$. Thus $a_{\rm inferred}\mapsto s a_{\rm inferred}$ exactly for geometrically similar pressureless flows with positive baryon field. DBI polarization can break this scaling. The factor inferred from the full DBI runs at the inner apertures closely follows the pressureless prediction for these sizes. [Lean algebra](../ClockFamily.lean)

The smaller, galaxy-mass patches show a force deficit even though they stay regular to today. At size ratios 0.1 and 0.2 the initial cold masses are $5.17\times10^{10}$ and $4.14\times10^{11}M_\odot$. At homologous apertures corresponding to 100 kpc in the fitted patch (10 and 20 kpc in the smaller runs) they produce 12.0% and 28.5% of their respective required forces. The fitted patch itself reaches 64.2% there. None of these numbers is a predicted population trend without independently specified initial conditions. The 384-to-768-cell change in the matched force ratios was below 0.063% relative. An independent execution reproduced all sixteen output records byte for byte. [Source](transfer.py) · [Evidence record](transfer_run/manifest.json)
