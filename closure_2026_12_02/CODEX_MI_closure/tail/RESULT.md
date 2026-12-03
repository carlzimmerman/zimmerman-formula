# Can the July binary curve survive removal of the planetary anomaly?

Yes, at the level of an interpolation law. This is an existence example constructed after DR4. The two cutoffs are choices. The example tests whether matching the July binary prediction mathematically forces its planetary failure.

Let $y=g_N/a_0$. The July force magnitude in units of $a_0$ is $y+d(y)$, where

$$
d(y)=\frac{1}{1+\sqrt{1+1/y}}.
$$

Replace it by $y+w(y)d(y)$. Set $w=1$ up to $y=16$ and $w=0$ from $y=32$ upwards. In between use $w=1-10t^3+15t^4-6t^5$, with $t=(y-16)/16$. The force and its first two derivatives match at both joins. It increases strictly because $0<d<1/2$, $d'>0$, and $|w'|\le15/128$, so its derivative is at least $1-15/256$.

For the equal-mass 1.5-solar-mass binary used by the July calculation, the largest field on either star is at most $E_N+G(0.75M_\odot)/r^2$. Across both acceleration calibrations this is below $16a_0$ for every orientation and every **true separation** of at least 2,000 AU. The model therefore gives exactly the original vector accelerations throughout the July 7–30 kAU comparison, including its orientation average. The imposed Galactic field is on the unchanged branch as well. On an isolated Saturn orbit the field is above $32a_0$, even at aphelion. The extra solar monopole in this example is exactly zero there. [Original binary calculation](../../../real_research/reviews/wb_dr4_prereg_framework_curve.py) · [Numeric replay](check.py)

This retains the original instantaneous force where the local action counterexample is evaluated. The obstruction there survives the change of tail. With GR photon propagation, the bare model's lensing also stays baryonic. Other stellar masses, eccentric-orbit populations, the Sun's many-body motion, and photon couplings require their own calculations. This construction supplies no covariant action or ephemeris fit.
