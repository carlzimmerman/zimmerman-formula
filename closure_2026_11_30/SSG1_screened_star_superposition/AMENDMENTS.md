# SSG1 amendments and disclosures (kept apart from RESULT)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.

## D1. A solver fix after the first launch (disclosed; not a change of physics or readout)

The first launch of `ssg1_patch.py` hit two problems, and it was stopped (SIGTERM) before any patch finished. Its logs
are kept in `attempt1_roundoff_floor/`.

- **A crash.** A negative RNG seed crashed the ka and mt2 tasks. KA2, KA3a and KA3b had already printed PASS.
- **A residual floor.** The 0.5 Msun base solve of the 1 kpc sphere stalled at a residual of 1.7e-10, just above the
  frozen 1e-10 line. The R - 1 it printed was -8.04e-11. The cause was cancellation: Y was computed from the full
  grad psi = x0 + eta, which loses about five digits of eta.

The fix had two parts:

- Y - Y(x0) was rewritten in a form free of cancellation, with |v| - x0 = (2 x0 eta_z + eta^2)/(|v| + x0).
- R - 1 is now read directly from that difference (`R_from_dY`).

Then every task was rerun from the start. The rerun's numbers for the patches the first launch reached agree with it:
for example, the sphere at 1 kpc gives -8.036e-11 both times. Every real-star solve now converges in 1-2 iterations to a
residual of 1e-10 or below. The seeds were also changed to deterministic crc32 seeds, since Python's `hash` changes from
one run to the next.

## D2. Boosted granules inside the galaxy patches: not all converged (reported, not graded)

The frozen criteria grade KA4 on "the boosted series". Its graded points come from the validation patches of the `ka`
task: 9 window points, all converged, max rel 0.6 %.

The fixed-density boosted rows inside the galaxy patches, with granules of 5 to 5e4 Msun, often stopped at 300
iterations with residuals of 1e-6 to 4e-3. The fixed-memory Anderson step stalls there. Those rows are reported in the
json files but are not used for any verdict. Where they converged, they match PT2 to 0.3 %. The statement in RESULT that
R - 1 reaches about -6e-4 only for 5e4 Msun granules is a POST HOC reading of the unconverged rows. It is not a graded
number.

## D3. The lone Sun under the blend (recorded item)

No grid-converged solution was found with the spherical Newton method. The probe script was added after
`ssg1_sph.py` ran, to show the grid study. No number is claimed.
