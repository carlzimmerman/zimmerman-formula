# Cold-envelope forces on a conditioned launch

Use only the existing canonical early (three reservoirs, collapse barrier at redshift one) adiabatic CLASS launch and cosmological mean charge. Follow the two material sheets and the independently specified 90% dissipative baryon model used in the earlier partial-capture experiment. Stop at redshift 1.10. Retain the old gravity resolution, compact surface, time units and epoch clipping. Use the seed's physical mass, 3 × 10⁻¹⁹ eV. Apply the D0 positive-circle chemical and radial amplitude-gradient potentials to the cold component only. At the first cold map crossing, a single velocity ceases to characterize this density. Beyond it the test is a conditional density-smoothed force comparison, distinct from evolving the complex Cartesian wave. The tilt and metric source beyond near-alignment are independent dynamical contributions.

Compare dust, gravitating rest energy at the saturation value, and that energy plus both envelope forces. On the primary grid smooth the Eulerian radial density by a 2 kpc three-dimensional Gaussian with 0.5 kpc bins. Vary the smoothing to 1 and 4 kpc, halve label, time and gravity-grid spacings, and repeat with reduced 1 kpc gravity softening. Record earliest cold crossing, first ordinary five-to-seven fold clearing two force lengths and common final epoch. Compare at common times and measure the full radial response, including accumulated work along incoming cold matter. Diagnose the signed forces of both potentials, numerical controls and central/finite-boundary limitations. Track host stock and radius using the same encloses and benchmark as the parent partial comparison. This is a finite comparison without a prescribed halo or a target-dependent force.
## Build and run status

The solver compiled at closeout. No evolution or force comparison was archived. From this directory, copy the parent solver's helper definitions into a temporary build directory and compile with C++17.

```sh
build_dir=$(mktemp -d)
sed '/^int main(/,$d' ../baryon_capture/partial/partial.cpp > "$build_dir/capture_helpers.hpp"
clang++ -std=c++17 -O2 -I "$build_dir" -I ../baryon_capture/partial envelope.cpp -o "$build_dir/envelope"
```
