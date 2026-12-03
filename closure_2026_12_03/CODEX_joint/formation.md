# Formation from the archived cosmological launch

The finite lensing field does not yield the right mass profile in the live collapse tested here. At 10 and 30 kpc the saved inventories require incompatible acceleration scales. The incompatibility holds even if the magnitude of the field's source at each radius can be chosen arbitrarily.

## The finite launch

The foundation is the [December 2 partial-capture calculation](../../closure_2026_12_02/CODEX_rule6_dynamics/wave_clock/cosmic_fold/baryon_capture/partial/RESULT.md). Its early conditioned host supplies enough cold charge to overshoot in the inner galaxy. The older CSD1 underdelivery refers to different launches and dynamics. Both can be true.

Use the two native b3-z1 wave profiles at \(z=10\) and evolve signed radial material sheets to \(z=1.10\) in the parent matter-plus-constant expansion. Only 90% of ordinary matter is eligible for perfectly dissipative capture at 2 physical kpc. The remainder and the cold sheet continue through the center. Gravity uses the excess over the cosmological mean. Report the local unsmoothed force from the total material inside the aperture, plus the induced field, against Form B evaluated with all the enclosed baryons. The transfer functions, expansion and capture are supplied inputs. The cold sheet represents the dust limit through multistreaming. The finite clock, frame and nonlinear field waves are outside this simulation.

| Numerical setting | Inner label intervals | Inner gravity step | Force softening | Time step |
|---|---:|---:|---:|---:|
| Base | 3,200 | 1 kpc | 2 kpc | 1 Myr |
| Fine | 6,400 | 0.5 kpc | 2 kpc | 0.5 Myr |
| Reduced softening | 6,400 | 0.5 kpc | 1 kpc | 0.5 Myr |

Regular positive-source annular results are used here with a further extrapolation. Apply the extra force to the **peculiar** baryonic flux, with the sign reversed on a negative flux. Project the same effective potential after collapse. Shell crossing, underdensities, the center and the homogeneous limit are outside the stability proof. The instantaneous response is a quasistatic assumption. This is a stress test of that extrapolation, on one conditioned family of initial data.

## Results

Base grid, canonical / alternate in separate rows. Columns give the **total ordinary inward force divided by the target**, with unity the desired value.

| Gravity in the collapse | Calibration | Captured \(10^{10} M_\odot\) | 10 kpc | 20 kpc | 30 kpc |
|---|---|---:|---:|---:|---:|
| Newtonian control | Canonical | 2.433 | 1.347 | 1.175 | 1.033 |
| Newtonian control | Alternate | 2.433 | 1.251 | 1.083 | 0.961 |
| Compensated source, slope \(X\) | Canonical | 1.675 | 1.796 | 1.556 | 1.152 |
| Compensated source, slope \(X\) | Alternate | 1.675 | 1.726 | 1.434 | 1.057 |
| Fixed outer/inner ratio 6.5 | Canonical | 24.605 | 1.085 | 0.939 | 0.812 |
| Fixed outer/inner ratio 6.5 | Alternate | 31.171 | 1.054 | 0.904 | 0.782 |
| Fixed outer width 1.43 Mpc | Canonical | 23.922 | 1.092 | 0.956 | 0.826 |
| Fixed outer width 1.43 Mpc | Alternate | 29.975 | 1.040 | 0.880 | 0.771 |

Compared with the control, the last response enhances capture by roughly a factor of 10–12. Across its three grids the 30 kpc ratios are 0.809–0.826 and 0.761–0.782. In the canonical base host the target needs about \(2.8\times10^{10}M_\odot\) **less** material within 10 kpc and \(9.8\times10^{10}M_\odot\) **more** within 30 kpc. Moving the surplus at the center outward within 30 kpc alone would leave the 30 kpc enclosed mass unchanged.

To test delayed formation, let the physical source flux relax from zero over \(\tau=1,4,8\) Gyr on the base and fine meshes. Advance \(\tau\dot B_{\rm lag}=B_{\rm source}-B_{\rm lag}\) with an exponential step and the end-of-step flux. Evaluate \(T\) on the lagged flux. This implements the [spherical relaxation](field.md) on the physical grid with a time-dependent source. The extrapolation through zero flux is imposed. The compact surface and unperturbed exterior are tracked separately. Delay reduces the captured mass. The 30 kpc ratios span 0.795–0.801 canonical and 0.736–0.763 alternate (rounded). At the surviving baryon third fold the ratios are also below unity. Fold radii depend substantially on resolution. These cases cannot establish a prediction for the observed galaxy population.

## A force limit independent of the source

In the successful lensing geometry, put \(b=b_0(m/M_0)^p\), \(c_o=b+D\). The expression in square brackets in \(T\) equals
\[
\int_b^{b+D}\left[\arctan(r/t)-\frac{r/t}{1+(r/t)^2}\right]dt.
\]
The integrand is \(\int_0^{r/t}2u^2/(1+u^2)^2\,du\le 2r^3/(3t^3)\). Thus for \(p=1/6\)
\[
 |g_\chi|\le v(r)\sqrt{a_0},\qquad
 v(r)=\frac{2D r\sqrt{GM_0}}{3b_0^3}.
\]
This single-center bound includes signed sources and all delays. It is sharp as the source mass tends to infinity at fixed \(r>0\). Within the fixed-width family with \(p>0\), requiring a nonzero finite limiting \(g_\chi/r\) at infinite mass actually selects \(p=1/6\), since this limit scales as \(m^{1/2-3p}\). The limiting tidal strength itself depends on both fitted lengths and \(a_0\). No separate physical principle requires that particular saturation in the universe.

At the adopted coefficient the required correction at 30 kpc is **6.8–15.9 times the bound** across all 22 saved fixed-width and delay rows (including four zero-delay controls). A source-only modification of the additional field cannot fix this on the saved profiles. To allow the coefficient to vary, write \(a=A=2\kappa a_{0,\mathrm{ref}}\), \(B_b=GM_b(<r)/r^2\), \(N=G(M_b+M_d)/r^2\). Exact agreement requires
\[
 N-v\sqrt A\le g_{\rm law}(B_b,A)\le N+v\sqrt A.
\]
For these data \(B_b>v^2,\ N>B_b\). Each equality has one positive root in \(\sqrt A\), given by
\[
 (B_b-v^2)y^2\mp(2N-B_b)vy-N(N-B_b)=0,\qquad y=\sqrt A .
\]
The minus correction sets the lower endpoint of the permitted coefficient interval. The plus correction sets the upper. This follows also from continuity, the larger force at \(A=0\), and the larger asymptotic slope \(\sqrt{B_b}>v\) of the target.

Over the 22 rows the lowest allowed lower endpoint at 10 kpc is **0.50918** and the highest allowed upper endpoint at 30 kpc is **0.29870**. Independently of rounding the roots, exact rational inequalities on the saved decimal masses certify that 0.4 separates the intervals in every row. [Certificate](force_bound.py) · [Intervals](bound/result.json)

This comparison scales each of the record's two reference accelerations relative to its own adopted half. Only the canonical one uses the dark-energy density. The alternative uses the total-density convention. The simulations were evolved at the adopted coefficient. Changing gravity and evolving anew could change their material inventories. The certificate is a theorem about **these inventories** at fixed geometry.

## Other force tested

To escape the v3s charge lock, couple an independent potential to the density \(\rho_b-\rho_d/X\), where \(X=\bar\rho_d/\bar\rho_b\) is the exact native share. Set \(y=G(M_b-M_d/X)/r^2\), and
\[
 R(y)=\operatorname{sgn}(y)\min\big[\lambda |y|,\sqrt{y^2/4+a_0|y|}-|y|/2\big].
\]
Ordinary and cold accelerations receive \(R\) and \(-R/X\), respectively. For \(\lambda>0\) a convex static field energy is \(K^{-1}\int_0^{|\nabla\chi|}R^{-1}(u)\,du\) on \(0\le |\nabla\chi|<a_0\), plus source coupling. For a small imbalance the acceleration from the opposite component has factor \(1-\lambda/X\) in either equation. At \(\lambda=X\) the two species decouple on that branch. At \(2X\) they repel each other there. In the latter runs the compact mass falls below \(10^7 M_\odot\) and the 10 kpc force ratio exceeds 26. Even at \(X\) the added response reduces outer shear in the tested host. A related difference-mode idea occurs in Milgrom's symmetric bimetric calculation. The regulated response and unequal charges here are separate assumptions. [Milgrom (2010)](https://arxiv.org/abs/1006.3809)

## Reproduction and numerical limits

Run the following from this directory, using fresh output paths. The exact argument lists, input hashes, software and run status are also in the manifests.

~~~sh
python3 -B collapse.py /tmp/joint-contrast.json
python3 -B finite.py /tmp/joint-ratio.json
python3 -B width.py /tmp/joint-width.json
python3 -B history.py /tmp/joint-history.json
python3 -B force_bound.py /tmp/joint-bound.json
~~~

The last two commands read the archived results for the controls or certificate. Parent code is transformed only in the temporary build. Each radial mass is integrated over all signed sheet preimages. The projection assumes equal potentials, spherical symmetry and constant enclosed excess beyond a finite boundary. Three area-averaged bands are 80–130, 500–1,100 and 1,300–2,700 kpc. For a shell of unit mass at \(r\), the projected cylinder fraction is \(1-\sqrt{1-\min(1,R^2/r^2)}\). The code integrates the shear of each shell analytically over the aperture. Across the four runs, doubling projection nodes from 240 to 480 at 6 Mpc changes each full projected value by less than 0.21%. Cutting off at 4.5 Mpc instead changes it by up to 1.75%. This is an internal convergence check at one projected epoch with a conditioned source. It cannot be substituted for the KiDS or cluster stacks.

The control reproduces the parent canonical compact masses and fold force to the asserted tolerances. Reordering the instantaneous force arithmetic in the history code preserves the captured mass to 1% and the projected bands to 2% in its four controls. Individual stream phases and enclosed inner masses vary, as the two zero-delay calculations show. Positive mass conservation, monotone capture and the signs of two analytical projection controls are checked. The exact separator is valid on the resulting saved numbers. Continuum convergence and the detailed cold and baryon microphysics remain open.

