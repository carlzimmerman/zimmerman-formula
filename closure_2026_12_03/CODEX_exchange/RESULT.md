# Can an evolving halo explain the rotation and lensing of one galaxy?

**Elastic exchange moves enough cold matter to flatten rotation curves. It leaves a systematic excess of inner gravity.** Weaker exchange comes close for the larger starting peak. The smaller peak favors less extra gravity in lensing. No tested choice works robustly across both. The coefficient \(1/2\) is still an input. A new analytic model recovers the shape of Form B and shows exactly which energy scale it leaves undetermined.

This is an exploratory extension of [the joint test](../CODEX_joint/RESULT.md). The cold density evolves from initial perturbations. No terminal cold halo, concentration, circular-orbit distribution or target force enters the evolution. **The additional force law does have a prescribed radial shape.** A separate set of controls removes it for the entire history. The experiments do not change the project's adopted equations or establish a globally stable theory.

![Lensing and rotation from one simulated galaxy and its exchange controls](joint/joint.png)

## Follow the same object across epochs

For each launch we measured the shear at \(z=0.30\), continued through \(z=0.15,0.05\) to today, and compared the final rotation curve at the observed radii. We used the same gravity and material inventories for both observables. A [same-snapshot comparison](rotation/RESULT.md) at \(z=0.30\) is also available. The [KiDS](https://arxiv.org/abs/2106.11677) lenses and [SPARC](https://arxiv.org/abs/1606.09251) disks are distinct observed populations. There is no observational identification of their individual descendants.

The main comparison identifies the captured baryons with stars plus cold gas. For the example in the figure, the compact mass grows from \(4.58\) to \(8.10\times10^{10}\) solar masses. At each epoch select analogues within 0.05 dex of the simulated compact mass. The local KiDS analysis remeasured 74,679 approximately isolated lenses within 0.05 of the target redshift. The figure shows the 5,621 selected for the strong exchange case. The five local disks in the other panel are a small sample. No amplitudes were adjusted on those individual galaxies.

### What exchange actually changes

For the higher peak, vacuum-density calibration, seed 51, base resolution, all three predictions below use the **same comparison samples**. Speeds are circular speeds in km/s. Speed bias is the geometric mean of model/observed speed minus one, weighted equally by disk. Slope error is the median paired difference in \(\Delta\log V/\Delta\log r\) for disks spanning a factor of at least 1.5 in radius. A negative error means too steep a decline. \(Q\) is the squared distance of the shear prediction from the data using the estimated covariance of 12 radial bins.

| Exchange | Cold mass within 30 kpc today, \(10^{10}M_\odot\) | Speed at 10 / 30 kpc | Speed bias | Slope error | Lensing \(Q\) |
|---|---:|---:|---:|---:|---:|
| None | 16.3 | 254 / 202 | +9.5% | −0.149 | 19.80 |
| Weaker | 20.5 | 252 / 216 | +12.7% | −0.081 | 20.17 |
| Strong | 23.4 | 263 / 229 | +17.9% | −0.059 | 20.27 |

The weak and strong cases undergo 3,165 and 11,336 pair collisions. Raising the exchange rate preferentially raises the outer speed but also raises the mean. For the stronger case, only 39% of the cold packet mass originally inside 30 kpc at \(z=0.30\) is there at \(z=0\). These are growing objects with substantial turnover.

### Replication of the closest case

After the initial experiments, we set three descriptive guides for a [bounded comparison](trade-contract.json) of two peak amplitudes, two exchange rates and two initial transverse speeds. They are absolute speed bias ≤10%, absolute slope error ≤0.10 and \(Q\le24\). There is no calibrated statistical interpretation of these limits. The scatter among galaxies, covariance noise and model selection matter. One of 32 settings met all three. We held its exchange and transverse speed fixed and repeated the other axes with [four fresh seeds](replicate-contract.json).

Each row below summarizes five seeds × two resolutions. We rematch the observations for each history and give the median of each statistic. The calibrations use vacuum density and total density respectively to set the acceleration. They are separate hypotheses. These are numerical runs on two initial peak amplitudes, **not 40 independent galaxies**. The two peaks also produce similar compact masses today.

| Calibration | Peak | Speed bias | Slope error | Lensing \(Q\) | Within all guides |
|---|---:|---:|---:|---:|---:|
| Vacuum | 1.65 | +5.5% | −0.108 | 28.94 | 0/10 |
| Vacuum | 1.80 | +12.3% | −0.089 | 19.82 | 1/10 |
| Total | 1.65 | +5.9% | −0.110 | 24.97 | 0/10 |
| Total | 1.80 | +6.5% | −0.105 | 18.11 | 3/10 |

Three of the 32 fresh runs met the guides. **Every one of the 40 has positive speed bias and negative slope error.** Some are near a boundary. Loosening the guides to 15%, 0.15 and 32 would include all 40. The signs and sizes of the residuals convey more than the count. Doubling the transverse launch speed lowers the speed but steepens the decline. [Initial scores](joint/scores.json) · [Fresh runs](seeds/scores.json)

## Which gravity supplies the signal?

1. **The formed material supplies almost all inner gravity.** The extra field accounts for at most 0.533% of the predicted inward force over sampled 10–30 kpc radii today in the original 36 distinct histories. Even removing it at fixed material profile could lower the speed by at most \(1-\sqrt{1-0.00533}<0.27\%\). Changing its normalization only at readout cannot fix a 10% speed excess.
2. **The larger peak relies on the extra field for shear.** With the entire evolution rerun without this field, \(Q\) rises from 20.27 to 50.90 for strong exchange with the same vacuum-calibrated lens membership. For weaker exchange at the same peak and grid it rises from 23.15 to 60.45 using the weaker case's own field-on sample. At the smaller peak the changes run in the opposite direction, from 30.39 to 24.29 and from 24.75 to 20.65. None of the 16 material-only histories meets all three guides with its own mass selection. [Full controls](remove/scores.json)
3. **Baryon visibility changes the apparent fit.** The illustrated galaxy has \(7.50\times10^{10}M_\odot\) of baryons inside 30 kpc at \(z=0.30\) and \(13.14\times10^{10}M_\odot\) today. Matching by this mass instead raises its shear \(Q\) from 20.27 to 45.54 and changes the sign of its speed bias. At the compact-mass selection, counting every baryon toward the observable baryonic acceleration gives zero simultaneous radius-and-force matches today. The calculation has no gas temperature, disk or star formation prediction to decide visibility.
4. **The surrounding density matters.** Tapering the initial perturbation lowers the predicted shear at 2.60 Mpc from 1.758 to 0.367 \(M_\odot/{\rm pc}^2\) for the illustrated host. The local matched measurement is \(0.92\pm0.44\), the broader published bin \(0.26\pm0.15\). These are related measurements with differing selections. The taper was chosen using these data.

The practical target is to reduce the inner mass concentration while retaining enough mass farther out. A rotating baryonic disk with angular momentum, cooling and a predicted observable gas fraction would allow a sharper test than changing which spherical sheets count as visible. A decisive comparison would freeze those rules and the environment before examining a new sample with both kinematics and stacked shear. [Rotation methods](rotation/RESULT.md) · [Lensing methods and calibration sensitivities](lensing/RESULT.md)

## Equations and physical scope

The [launch](launch.py) starts from archived growing profiles at \(z=10\). The [evolution](evolve.cpp) advances expanding spherical baryon sheets and cold packets by gravity, drift and pair exchange. With scale factor \(a\), the collisionless between-event equations for comoving vector position and canonical specific momentum are \(\dot{\bf x}={\bf p}/a^2\) and \(\dot{\bf p}=-a\nabla_r U\) for cold matter. Baryons feel \(U+\chi\). The Newtonian source is the material excess over the homogeneous background. The two weak-field potentials seen by light are set equal to \(U+\chi\).

For enclosed baryon excess \(E\), use \(b=250\,{\rm kpc}(|E|/(5\times10^{10}M_\odot))^{1/6}\), \(d=b+1430\,{\rm kpc}\) and
\[
M_\chi=w\,{\rm sgn}(E)\sqrt{|E|a_0/G}\,[d\arctan(r/d)-b\arctan(r/b)],\qquad
\partial_r\chi=GM_\chi/r^2.
\]
The field is zero at zero excess. Lensing projects the total excess including \(M_\chi\). The circular-speed diagnostic uses total material plus \(M_\chi\) without mesh softening or the local cosmological-constant acceleration. Evolution uses softened excess gravity. In the always-on, high-capture examples with comparable compact masses, the cold component fails to arrive, the collision count is zero and the 30 kpc acceleration is only 31–32% of the Form B target. [Original controls](production/rotation.json)

The improved cases use several new assumptions. They turn on the extra field with \(w=\operatorname{clip}(2-\bar\rho_m/\rho_\Lambda,0,1)\), admit 25% of baryons on first passage into a 2 kpc sink, and add paired opposite initial angular momenta. They taper the initial displacement and peculiar motion outside comoving 2 Mpc with width 0.5 Mpc. The smaller transverse setting has tangential speed approximately twice the radial peculiar speed. It adds kinetic energy and zero net angular momentum. These choices and the field shape are empirical. The typical base run has 12,288 cold packets, 2 kpc softening and 1 Myr steps. Fine runs double the packet count, halve the time step and refine the gravity and exchange meshes.

Within 300 kpc the local exchange rate uses a specific cross section of \(30\) or \(100\ {\rm cm}^2/{\rm g}\) times \((1+\rho_{\rm shell}/[10^6 M_\odot/{\rm kpc}^3])^{-2}\). A central elastic impulse exchanges individual energy and angular momentum while conserving pair kinetic energy, linear momentum and vector angular momentum in the selected event frame. Maximum scaled errors in these quantities stayed below \(3\times10^{-15}\) on the final tracks. Orbital phases are reassigned at events. There is no persistent three-dimensional linear momentum, gravitational torque, or derivation of the scattering kernel from the cold field. The sink dissipates energy. [Pair proof and tests](impulse.md)

**Coupled stability is open.** The code uses an instantaneous field and an imposed switch. The earlier positive perturbation energy proof holds on regular annuli with a fixed source. At fixed radius the field response scales as \({\rm sgn}(E)\sqrt{|E|}\) near zero excess, where the corresponding quadratic stiffness degenerates. Equal ordinary potentials and a distinct cold force require a species-dependent coupling. Neither the metric backreaction nor propagation across the zero-excess surfaces is evolved here.

## What can be derived about ½?

The target is \(a_0=\kappa c\sqrt{G\rho_{\rm DE}}\) in the vacuum calibration. A positive continuum of two-level responses at zero temperature and imposed critical susceptibility gives exactly \(g_N=g^2/(g+a_0)\). If the same modes supply the vacuum energy, with a common reference acceleration of \(y a_0\), then
\[
\kappa^2=\frac{4\pi}{y-\ln(1+y)}.
\]
An exact half requires \(y=54.2778548306\ldots\). The response determines the weighted spectrum but leaves its reference energy free. Varying that reference as a scalar gives no positive stationary point. An algebraic ratio of scales cannot give an exact half in this construction. The positive vacuum and a principle fixing its absolute scale remain to be derived. This local calculation and the extended force used in the simulations are separate proposals.

Elastic exchange alone also admits a rescaling of the initial lengths, velocities and specific cross section that changes the acceleration at fixed vacuum density. In the fixed-lens comparison the predictions for \(\kappa=0.4,0.6\) differ from the half by less than 0.5 in covariance-normalized distance. [Mode derivation and limitations](half.md) · [Scaling argument](exchange.md)

## Replay

Run `python3 -B closure_2026_12_03/CODEX_exchange/replay.py` from the repository root with NumPy and SciPy. It recomputes the three main observables for 84 distinct histories, including the 16 material-only cases, from simulations and derived survey measurements. It needs no raw survey catalog. To evolve the eight reference histories again, create a fresh output directory and run `python3 -B closure_2026_12_03/CODEX_exchange/track.py track OUTPUT_DIRECTORY` with clang++ available. Stochastic histories may differ across compiler and library versions.

[Projection and scoring](judge.py) · [Portable data provenance](portable/manifest.json) · [Survey extraction](lensing/stage/manifest.json) · [Evolution](track/manifest.json) · [Replication](replicate/manifest.json)

The initial local revision was `7c64062cba3fd30ef0886e9604d2b01b4149268e`. Concurrent work changed local revisions between runs. Each manifest records its command, actual revision, inputs and output hashes. Full raw-data remeasurement requires the external catalogs listed there. The research branch includes the computed profiles, derived survey data and the simulator dependencies. It omits unrelated local history and raw survey catalogs.
