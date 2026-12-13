# QW7_TWOFLUID_BOGOLIUBOV · R35 (R3 SLACS + R5 Milky Way) · DEPARTURES and stated conventions

Written BEFORE any R3/R5 number of the model was computed (only the committed record numbers named in
FROZEN_CRITERIA.md had been read). Each item states a convention the frozen text leaves open, fixed once and kept.
None is tuned to pass. qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.

## R3 (SLACS)

- **D1 · the lens device per lens.** `R_out = 3.5 x_ta` "of the record's lens device". The device is the record's
  RGK1 node (`qw5mvl_common.node('c', footing, log10Mb, z)`, read-only). PRIMARY: each lens uses the node at its OWN
  Salpeter `log10 M_b` (nearest grid node, 0.05 dex grid) at the device redshift `z = 0.3` (the device redshift the
  record's SLACS estimator uses); `R_out[m] = 3.5 * xta_node * rM_node`, converted to the lens's own `u = r/r_M`.
  Printed, not gated: (i) every lens on the single node `log10 M_b = 11.35`, `z = 0.3` (the node whose `X` the record's
  estimator uses), (ii) per-lens mass at the lens's own `z_l` (nearest node).
- **D2 · M_sf and M_d,tot.** `M_sf(<r)` = the committed estimator's charge on the frozen family (Sersic `n = 2.5`,
  Salpeter): `Q(u) = min(law_charge, X)` exactly as `qw6ssi_common.lens_fdm` builds it. `M_d,tot = Q(R_out) = X M_b`
  (the cap is reached at `u = sqrt(X(X+1)) ~ 60 < R_out`; checked and printed per lens).
- **D3 · v_vir for a lens.** `v_vir = sqrt(G M_tot(<R_out)/R_out)` with `M_tot = M_b [mu_b(R_out) + X]` in the
  Salpeter mass (the IMF the gate is graded in). This is the record's own counted mass at its own boundary; it is a
  model-side number (the lenses have no measured mass at `R_out`); stated as such.
- **D4 · the estimator on the split.** The aperture mass is linear in the enclosed-mass profile, so
  `m_dark(f) = (1-f) m_dark[M_sf] + f m_dark[M_qp]` with `M_qp(<u) = X min(u/U_out, 1)`, projected by the committed
  `m2d_dim` out to `U_out` (the SIS is truncated at `R_out`; nothing beyond). The baryon aperture mass is the committed
  one, integrated to the same `U_out`. The f = 0 control is run twice: through the committed `lens_fdm` unchanged
  (must give 0.19932 / 0.22365 to 1e-5) and through this lane's split at f = 0 (must agree with it to 1e-6).
- **D5 · Chabrier.** Gated only through the frozen identity `f_C = 1 - (1 - f_S)/1.75` from the Salpeter median. A
  direct Chabrier-mass run is NOT made (it would change `v_vir` and `X M_b` with the IMF, a second model reading).

## R5 (Milky Way)

- **D6 · the 2-D lift of the superfluid part (the f = 0 end).** The record's Form-B field on the McMillan baryons is
  the exact AQUAL field of PSR1 (`psr1_field.solve`, read-only), whose phantom force is `g_ph := g_exact - g_N`
  (no grid reconstruction, so f = 0 is the exact field identically and C5 is an identity test of the path).
  The model field is `g = g_N + (1 - f) g_ph + f g_qp`.
- **D7 · K_z of the spherical quasiparticle term (the convention asked for).** `K_z` is the VERTICAL FORCE of the
  total field at `(R0, |z| = 1.1 kpc)`, converted by `K_z/(2 pi G)` exactly as the committed `kz_over_2pG`. The
  quasiparticle term contributes its OWN exact spherical force: `g_qp(r) = G M_d,tot/(R_out r)` (r < R_out), radial,
  so its vertical component at `(R0, 1.1)` is `g_qp(r) z/r`, `r = sqrt(R0^2 + 1.1^2)`. It is NOT entered through its
  local density (a slab `2 pi G Sigma` reading would be a different, non-equivalent observable). Kept.
- **D8 · M_d,tot.** `M_d,tot = M_ph(<80 kpc) = (g_law(g_bar) - g_bar) r^2/G` at `r = 80 kpc` with `g_bar` = the
  in-plane Newtonian radial force of the McMillan baryons at `(80, 0)` from the PSR1 Newton solve (the criteria's
  formula literally). Printed beside, not used: the exact field's own `(|g_exact| - |g_N|) r^2/G` at (80, 0).
- **D9 · v_vir.** The OBSERVED circular speed at 80 kpc: `v_vir = sqrt(G M(<80)/80 kpc)` with DESI DR2 III
  `M(<80) = 6.36e11 Msun` read from `closure_2026_11_11/DW1_desi_dr2_mw_mass/dw1_results.json` (`M_lt80`). Same on
  both footings (a datum). The model's own `V_c(80)` at f = 0 is printed beside, not used.
- **D10 · V_c.** `V_c(R) = sqrt(R |g_R(R, 0)|)` of the total field (the committed `vc_km_s` on the exact-field
  arrays, plus the SIS term `G M_d,tot/R_out` added to `V_c^2` analytically), at the six frozen radii.
- **D11 · C5's M1 half.** The committed M1 `68.68 / 69.63` is reproduced by re-running the committed path
  (`phantom_density` -> `smooth` -> `newton_field`) read-only; it is the carrier reading, not this lane's model.

## Both

- **D12 · v_c grid.** Graded at `v_c = 250 km/s`; sensitivity printed at `v_c = 250, 260, ..., 380` (14 values) as
  instructed (a sub-grid of the frozen 131-value grid; §3.6 allows a stated sub-grid). The f-linearity of both
  observables means the full f in [0, 1] band (§4) is also printed, so no v_c between grid points can hide a pass.
- **D13 · a0 digits in the R3 machinery.** The committed SLACS estimator (`qw5mvl_common.A0`) carries
  `a0 = 9.3603e-11 / 1.1312e-10` (5 significant digits), not the full footing values. R3 runs the committed module
  unchanged so that the f = 0 control can reproduce 0.19932 / 0.22365; the relative difference (3.5e-6 / 3.1e-5 in
  a0) is printed and is far below every quoted digit. R5 uses PSR1's full values `9.360324825027975e-11 /
  1.1312035414413022e-10`. Noted on reading the machinery, before any model number.
