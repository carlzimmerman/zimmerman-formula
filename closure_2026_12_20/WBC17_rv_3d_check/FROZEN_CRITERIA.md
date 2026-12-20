# WBC17: radial-velocity (3D) check of the published new companions — frozen criteria

Written and committed before any radial velocity of a target was fetched.

## Targets
- The 262 WBC14 v1.1 companions (Zenodo 10.5281/zenodo.25397900): host = Gaia DR4 resolved pair A + B.
- The 98 WBC16 companions (Zenodo 10.5281/zenodo.25400156): host = one Gaia DR4 acceleration-solution star A
  with an unseen inner companion.

## Data
Gaia DR4 `gaiadr4.gaia_source` for C, A and B: `radial_velocity`, `radial_velocity_error`, `rv_nb_transits`,
`rv_renormalised_gof`, `rv_assumed_sb2`, `rv_invalid_reason`, `has_systemic_rv`, `radial_velocity_origin`, ra, dec.
A radial velocity is **usable** if it and its error are not null, the error is ≤ 5 km/s, `rv_invalid_reason` is null
and `rv_assumed_sb2` is not true. No other RV source is used in this lane.

## Host velocity
- WBC14, both A and B usable: mass-weighted centre-of-mass RV, (M_A RV_A + M_B RV_B)/(M_A + M_B), masses from
  WBC14_masses.csv; inner allowance 0.
- WBC14, one of A, B usable: that component's RV; inner allowance v_in = 29.78 √(M_A+M_B / s_AB) km/s
  (s_AB projected, AU, from DR4 positions and the host parallax), the largest circular orbital speed of a component
  about the other, used as an upper bound on its offset from the centre of mass.
- WBC16: A's RV; inner allowance 0, but every WBC16 result is labelled `inner orbit not removed` because the unseen
  companion can shift A's RV by an unknown amount.

## Test
σ = √(σ_C² + σ_host²) (for the centre-of-mass RV, σ_host from the mass-weighted errors).
d = max(|RV_C − RV_host| − 3σ − 1 km/s − v_in, 0). The 1 km/s covers gravitational-redshift and convective-shift
differences between unlike stars. room_N = √(max(v_esc² − v_sky², 0)), room_a0 = √(max(v_esc_fw² − v_sky², 0)),
with v_sky = v_rel and the escape speeds of the published tables (host masses without unseen companions, so
lower limits).

Classes, per companion with a usable RV for C and the host:
- `COMOVING_3D` if d = 0 (radial velocities agree within errors and allowances);
- `BOUND_3D_N` if 0 < d ≤ room_N;
- `BOUND_3D_A0_ONLY` if room_N < d ≤ room_a0;
- `NOT_BOUND_3D` if d > room_a0.
Others: `NO_RV_C`, `NO_RV_HOST`.

`COMOVING_3D` and `BOUND_3D_N` both count as **3D-consistent with a Newtonian-bound pair**. `NOT_BOUND_3D` in WBC14
is a candidate retraction: no change to the published lists or Skydex without Carl's decision. `NOT_BOUND_3D` in
WBC16 is reported with the inner-orbit caveat.

## Mutation check
Re-run with the C velocities shuffled among companions that have one (fixed seed, 20 shuffles); the
`COMOVING_3D` fraction must drop well below the real one, otherwise the test does not discriminate.

## Output
Counts per class per batch, a table per companion, and a figure of ΔRV/σ. No deposit without Carl's decision.
