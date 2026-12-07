# ESM1 stage 1: record check (has any lane put a smoothed or nonlocal g_N into nu?)

Kappa = 1/2 FITTED; not theory closed. Written before any ESM1 script or number.

**Answer: PARTLY TESTED. The idea is on the record; the test ESM1 is asked to run is not.**
Smoothing the Newtonian field before it enters nu has been tried at kpc lengths on the Milky Way, dwarfs, Cassini
and (in a spherical approximation) SPARC, and at sub-pc lengths as the "coherence-length law" on the Solar System,
wide binaries and globulars. No lane has run it on SPARC's exact thin-disc field or graded G10b (the tilt) or an
inner-curve kill row. So ESM1 goes ahead, and its words are read beside these rows, not instead of them.

## What the record holds

| lane | smoothing | where tested | what it said |
|---|---|---|---|
| STANDING.md section "The coherence-length law" (`hunt_2026/f27_*`, `f29_coherence_length_law.py`) | QUMOND on a smoothed potential, Gaussian S_xi (Helmholtz named as the local-action kernel) | Solar System, wide binaries, 4 outer-halo globulars, a Draco-like dwarf, "a 3 kpc disc" | Cassini needs xi >= 0.045 pc; xi >= 0.3 pc makes wide binaries Newtonian at every separation; globulars want xi of about 50-140 pc; a 3 kpc disc keeps 100 % of its boost at 84 pc. No SPARC grade. |
| `hunt_2026/f30_ppn_screening_door.py` (quoted in STANDING) | Helmholtz (1 - xi^2 lap)^-1, the kernel ESM1 uses | Sun | The Helmholtz kernel's point-source core gives a constant force G M / (2 xi^2) inside xi; the ephemerides need xi >= 0.8 pc. ESM1's l >= 200 pc is far above that floor. |
| `rebuild_2026_10_22/KT14_filtered_phantom_mw` | Gaussian smoothing of rho (equivalently of g_N), phantom = div[(nu(|a_bar|) - 1) a_bar] | Milky Way K_z, v_c, Oort | Universal xi = 2 kpc passes the MW on alt (box corners), no xi passes canonical. |
| `KT15_filtered_phantom_dsph` | same | 24 Local Group dwarfs | Universal 2 kpc HURT (9 of 24 vs 15). |
| `KT16_filtered_phantom_cassini` | same | Cassini | Universal 2 kpc PASSES; the size-scaled filter fails. |
| `KT17_mond_radius_filter` | xi = 0.55 x MOND radius | MW, dwarfs, Cassini | Passes all three on both footings (a lead with a window). |
| `KT19_filter_sparc` | KT17's filter | SPARC, 175 galaxies | SURVIVES SPARC on rms (+0.0029 canonical, -0.0004 alt); inner points lose boost (inner median +0.036). **Spherical approximation for the smoothing; no disc solve; no tilt.** |
| `KT42_curvature_filter` | curvature-only smoothing | MW, Solar System, Draco | No survivor in the sampled tests. |
| `astra_goal_2026_11_03/P2/AZ9_*`, `AZ10_*` | Yukawa resolvent n = 1, 2 | Cassini quadrupole | n = 1 NO VERDICT (point kernel unsuitable); n = 2 partial pass, AZ11 then fails the radial monopole. |
| `rebuild_2026_10_22/KT2_mu2_action_gas_tail` | (remark) | - | A gradient term in a chi field gives a Yukawa kernel (1 - l^2 lap)^-1, not a Gaussian. |

Also grepped, nothing on smoothing g_N in nu: NED3 (`closure_2026_11_20/NED3_native_layout_audit`, an audit of
lensing/forest keys), ARA3 (`closure_2026_12_03/ARA3_action_search_all_gates`, families K/S/B/A/N/E/F; family S is a
fixed screen length, not a smoothing of nu's argument), CSM2 (`rebuild_2026_10_22/CSM2_single_L_search`, a crossing
estimator), FPP1 (`closure_2026_12_07/FPP1_first_principles_phase0`, its O3 cell lists nonlocality as an option, no
SPARC test). `opus_48_extended_research/reviews/*nonlocal*` are nonlocal modified-inertia notes (time nonlocality),
not a smoothed g_N.

## What is new in ESM1
1. The exact axisymmetric thin-disc field on SPARC (QX8's grid and components, QMD1's QUMOND operator), not a
   spherical stand-in. This is what Neon's mechanism needs: the vertical g_Nz that MIN1 traced the deficit to
   exists only in a disc solve.
2. G10b (the tilt) and G10a graded with SPD1's `grade_set`, per smoothing length and footing.
3. An inner-curve kill row for high-surface-brightness discs, frozen before any number.
4. Neon's form: nu evaluated on |a_bar| and multiplying the UNsmoothed g_N (KT14 and f29 let nu multiply the smoothed
   field). KT14's form is carried as an information row.
