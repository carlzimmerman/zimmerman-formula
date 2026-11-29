# Successive streams in the same galaxy

For a fixed compact baryon mass of 10¹⁰ solar masses, the native reflected clock streams repeatedly cross the evolving third-caustic radius. **About 58% of the mass entering the aperture had entered before. Even with these returns, the enclosed cold mass never approached the halo target.** The peak was 3.77% of the softened compact-source demand on canonical and 3.42% on alternate. The experiment tracks the original mass of each shell in a single galaxy on each calculation, including shells that repeatedly enter and leave.

## Measured moving-boundary current

NED3's N1 solver starts the homogeneous clock in Hubble flow at z=10. A compact Plummer baryonic seed grows over 1 Gyr. Cold ranks gravitate and feel the background-subtracted native polarization. After crossing, N1 continues them with fixed label-dependent forces and reflection at its prescribed wall. These assumptions matter for extrapolating to the single-field action or to a different assembly history.

The aperture R₃(z) is the XJ1 physical third-passage radius at the exact same compact baryon mass, interpolated linearly in redshift like the native halo code. This continuous tabulated edge is shared across spatial resolutions. At every native step, count shell mass with r<R₃, using dM from the homogeneous initial clock density. The archived NED3 array named m_b is a baryonic tracer, so it is not used to weigh the clock. A first entry is the first time the moving aperture includes a shell since it formed; a returning entry is the second or any later inclusion. Outward means exit relative to the moving boundary. In particular, an expanding edge can include material that is moving outward in physical coordinates.

| z=4.4 to 0, original 2,400 labels | Canonical | Alternate |
| --- | ---: | ---: |
| Measured duration (Gyr) | 12.421 | 12.422 |
| Initial / final enclosed mass (10⁹ solar masses) | 0.157 / 4.892 | 0.159 / 4.892 |
| First entries / returning entries (10⁹ solar masses) | 8.265 / 11.228 | 8.265 / 11.248 |
| All exits (10⁹ solar masses) | 14.758 | 14.780 |
| Mean inward / outward / net inward rate (solar masses/yr) | 1.569 / 1.188 / 0.381 | 1.571 / 1.190 / 0.381 |
| Max gross enclosed / softened compact demand | 0.03772 | 0.03420 |
| Max background-subtracted enclosed / same demand | 0.03756 | 0.03405 |

The current identity is M_end−M_start = M_first+M_return−M_exit. Every 50-Myr bin closes against an independent sum of its enclosed label masses within 0.000002 solar masses at both tested resolutions. Counting new entrants did not reset at z=4.4. Over the window 2.69/2.71 billion solar masses of entries occurred while the material was physically stationary or moving outward at the timestep level. The distinction prevents interpreting boundary growth as fresh infall. Absolute mass includes the homogeneous cold background. Subtracting (4π/3)ρc,0 (R₃/a)³ removes about 20.6 million solar masses at the final epoch. The outermost entering shell initially enclosed 8.59 billion solar masses on either footing, compared with a minimum available native turnaround cold stock of 557 billion. The shortfall cannot be attributed to discarding entrants because the cap was already exhausted.

At every one of the 622 archived CSD1 outputs in this window the 2,400-label calculation reproduces the original enclosed mass divided by demand to about 10⁻¹⁶ absolute. There were 449,478 / 456,230 actual timesteps over the full z=10 integration. Doubling to 4,800 canonical labels gives a 3.762% peak, changes the final enclosed mass by 0.355%, the whole-window inward rate by 0.0053%, and the outward rate by 0.102%. First-arrival rates in short windows are less well converged. For example, over the last approximately 1.02 Gyr, canonical first-entry rates are 0.384 and 0.321 solar masses/yr at the two resolutions. The 2,400-label returning rate there is 0.797, compared with 0.799 at 4,800 labels. These finite-label crossing counts measure changes of membership at step endpoints. A complete entry and exit between successive updates need not contribute to their gross totals.

An independent bound covers every complete native drift in the z≤4.4 window, including the outward reflection. For each label take the smallest radius allowed by its starting position, final position and any unreflected trial step through the wall. Sum *every* label that could reach the largest aperture during the step, then divide by the demand at the smallest aperture, including every interpolation knot. This deliberately overcounts charge that can arrive at different times. Even this upper bound is only **3.787% canonical and 3.434% alternate**, over 430,541 and 437,085 complete drifts. Thus the shortfall is present between the archived outputs, as well as at those outputs, in this discrete trajectory model. All six numerical manifests passed current-file hash validation.

## Match the target at the same epoch

The actual speed gate matters. Using FRZ1's halo geometry and PD1 share, solve for the halo with the same physical compact baryon mass at each archived redshift, then apply the native condition v_vir≤v*(z). The fixed-mass model is in this slow-galaxy regime only below z=2.99537 canonical and z=3.44070 alternate. Earlier epochs in the flux table characterize the dynamics of the sheet. The third-caustic prescription is applied in the following table only when its speed gate passes.

| 10¹⁰ solar mass galaxy, within slow regime | Canonical | Alternate |
| --- | ---: | ---: |
| Samples, first to last span (Gyr) | 583, 11.64 | 598, 11.94 |
| Flow / original XJ1 compact-source cold demand, min–max | 2.228–3.769% | 1.924–3.418% |
| Flow / modified all-baryon R₃ demand, min–max | 1.850–2.223% | 1.654–2.008% |
| Samples reaching either demand | 0 | 0 |
| R₃ / physical turnaround radius | 0.0469–0.0746 | 0.0421–0.0745 |

The target check reuses the native halo geometry, compact-law mass, redshift-dependent turnaround share, concentration and speed gate. The continuous mass inversion reproduces the cap, compact demand, uncapped all-baryon demand and R₃/turnaround of the archived neighboring native mass-grid records to 2×10⁻¹⁵ relative. The all-baryon comparison uses the minimum-rearrangement trial at its R₃ boundary. Both exact targets on this track exceed the softened compact-source denominator used in the timestep test. The comparison to the exact target uses archived epochs. The linear tail in the compact prescription is zero at every sampled slow epoch. Outside the speed gate it can be nonzero; the two target definitions need not be ordered there.

A separate matched sensitivity uses the archived 10¹⁰·⁴⁵ solar mass galaxy. CSD1's prescribed growing-mode perturbation with A=11.3 raised the largest slow-epoch fraction of the original demand from 4.51% to 8.00% canonical and from 4.09% to 7.24% alternate (549/569 samples). Relative to the all-baryon trial, maxima rose from 2.72% to 4.75% and from 2.45% to 4.32%. Each perturbation is compared at its own third caustic. Its amplitude was previously calibrated in CSD1 with polarization off. That sensitivity tests an inherited initialization and has no measured label-by-label flux in this package.

The cosmological expansion and inherited halo mapping are conditional inputs. The streams reported here are simulated, not observed astronomical mass currents. No comparison uses a stream drawn from a different galaxy. An independently supplied stream population, an unsuppressed self-gravitating phase, a different transition, or a different crossing law would require its own dynamics and conserved mass.

## Reproduction

From the repository root, with NumPy and SciPy installed:

```bash
p=reviews/claude_closure_review_2026_11_29/streams/trajectories
python3 -B "$p/measure.py" canonical 2400 /tmp/streams-canonical.json
python3 -B "$p/measure.py" alt 2400 /tmp/streams-alternate.json
python3 -B "$p/measure.py" canonical 4800 /tmp/streams-resolution.json
python3 -B "$p/matched.py" /tmp/streams-targets.json
python3 -B "$p/substep.py" canonical 2400 /tmp/streams-within-step-canonical.json
python3 -B "$p/substep.py" alt 2400 /tmp/streams-within-step-alternate.json
```

The saved JSON ledgers include 50-Myr bins, individual mass currents, closure errors and background masses. The matched output includes source and target comparisons. The manifests identify Python, NumPy, SciPy and SHA-256 of execution inputs and outputs. All 16 inherited input files match checkpoint `ef41b94dff333c237aad6ef7043b765e9e792a45` byte for byte. The principal output SHA-256 digests begin `c5e3dcc0` (canonical), `abaef312` (alternate), `68dc4ae3` (doubled spatial resolution), and `e32bdf74` (exact matched targets).
