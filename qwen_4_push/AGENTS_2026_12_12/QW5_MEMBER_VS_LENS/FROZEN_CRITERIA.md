# QW5_MEMBER_VS_LENS — FROZEN CRITERIA

Lane folder: `qwen_4_push/AGENTS_2026_12_12/QW5_MEMBER_VS_LENS/` (the only place this lane writes).
Shared brief: `qwen_4_push/AGENTS_2026_12_11/BRIEF.md`; wave status: `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md`.
Record inputs pinned in `SOURCES.md`. Information only: this lane adopts nothing, changes no gate word,
edits no record file. kappa = 1/2, the share 5.41 and L* stay FITTED; footings never pooled (canonical
a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2, reported separately and never averaged).

Committed ALONE, before any script, number, `.out`, results file or twin exists in the lane folder.

## 1. The frozen question

`QW5_INNER_MATCH` (`0ee9ada7cc`, criteria `4ddab68c5b`) produced the FIRST full carrier member: one member
`0 -> 3.5 x_ta` per cell (variants c/m/p x footings canonical/alt) that passes every frozen carrier test
(C1-C9), with the record's fitted charge preserved at every shell edge and `Q = C + u^2 p` the non-held
forward law. No number in that lane touched a lens, a surface density or a dark fraction.

Frozen: take that member, with NO fitted parameter, to the record's own lensing estimator and compute

1. `DeltaSigma(R)` = the excess surface density of the member (the record's ESD, SRH1R's observable);
2. `kappa(R)` = the convergence on the record's declared lens geometry, with the same-Lambda background
   subtraction;
3. `f_DM(<R)` = the projected dark fraction inside the record's Einstein radius, on the record's estimator
   (SLX1's `f_DM = 1 - 1/B`, `B = M_lens,2D/M_b,2D`);

per footing and per cell, and compare against the frozen SLACS data facts (Chabrier and Salpeter) and the
frozen X-COP R500 line, stating the member's numbers, the data, and the honest MATCH/GAP/FAIL.

And report both halves explicitly:

4. what the member does NOT change (if its prediction equals the record's fitted profile, say so with the
   number), and what it does change (any cell where it differs, with the number).

## 2. The member (frozen input; nothing here is fitted)

`QW5_INNER_MATCH`'s full member, per cell, is a composite pair on `[0, 3.5 x_ta]`:

- on `[0, u_m]`, `u_m = 0.20 x_ta`, a degree-7 carrier-first polynomial in `s = u/u_m` fixed by the eight
  frozen conditions (`C(0)=C'(0)=C''(0)=C''''(0)=0`; `C(u_m)`, `C'(u_m)` continuous; `Q(u_m)=Q_rec(u_m)`;
  `Q(0.12 x_ta)=Q_rec(0.12 x_ta)`), with the charge recovered from the carrier by
  `Q = C + u^2 B/(u^2+|B|)`, `B = (2 C_u/u - C_uu)/eta^2`. Its origin class is `q2 = 0` exactly (`c2 = c4 = 0`),
  `c3 = +0.0140 .. +0.0190`;
- on `[0.12 x_ta, 3.5 x_ta]`, the `F[C,Q]` stationary annulus of `QW5_CARRIER_NONHELD` (`68a731632c`) with the
  record's fitted charge as source (`M3` from the committed adopted layout + the record's compensated shell
  table `w = 0.2, 0.2, 0.2, 0.0, 0.4` of `X` for the 10.75 bin, minus the matched debit on `[1.0, 3.5] x_ta`),
  `C = 0` at both faces, `mu = 198/Mpc` (MKV1 benchmark), `eta = mu r_M`, both footings separate.

The six cells are `(variant, footing)` at `log10 M_b = 10.75`, `z = 0.3`, with `r_M = sqrt(G M_b/a0)`,
`u = r/r_M`, `x_ta` from the committed RGK1 node parameters. The member's charge profile is stored in
`QW5_INNER_MATCH_results.json` (fields `cells[key]['c']`, `['Q_profile']`, `['Q_04']` etc. as committed); this
lane re-solves the same frozen construction and uses its own solution, checking it against the stored one (A0).

**No parameter is fitted in this lane.** The member is fully determined by the frozen matching construction;
the only data-side inputs are the record's frozen SLACS and X-COP numbers of section 5.

**Scope note, stated here and not after the fact.** The member's central charge profile below `0.12 x_ta` is
NOT a record input: the record supplies no charge below `0.12 x_ta`, and `q2 = 0` is the only target of the
frozen carrier-first degree-7 family that passes the frozen positivity gates (`QW5_INNER_MATCH` §7). The
central profile is therefore a construction consequence, and the lensing prediction below `0.12 x_ta` is
reported as such. The record's own cusp (`q2 = 1`) has no `C^2` carrier at any `eta` (`QW5_CARRIER_NONHELD`
§3) and is carried in this lane only as the comparison profile `Q_rec = Mph(u)`.

## 3. The estimator (frozen definitions; none redefined later)

**Density.** `THEORY.md` (`fbb4b0d5be`): `T = 1 + Q` is the enclosed gravitating mass in units of the point
baryon mass `M_b`, `g = G M T/r^2`. Hence the member's effective gravitating density is

    rho_member(r) = M_b Q_u(u) / (4 pi u^2 r_M^3)        [kg/m^3],

and the baryon is a point mass `M_b` at the origin (the record's point-baryon split). The carrier density
`rho_c = M_b C_u/(4 pi u^2 r_M^3)` is reported beside it as a diagnostic (the carrier carries `C/Q` of the
charge); the lensing mass is `T = 1 + Q`, never `1 + C`.

**Surface density, ESD (SRH1R's estimator, `d74922437a`).**

    Sigma_dark(R) = 2 Int_R^inf rho_member(r) r dr / sqrt(r^2 - R^2)          [kg/m^2, Msun/kpc^2]
    M_2D,dark(<R) = 2 pi Int_0^R R' Sigma_dark(R') dR'
    Sigma_bar(<R) = [M_b + M_2D,dark(<R)] / (pi R^2)
    DeltaSigma(R) = Sigma_bar(<R) - Sigma_dark(R)                            [the record's ESD]
    gamma_t(R)    = DeltaSigma(R)/Sigma_crit,  Sigma_crit = c^2/(4 pi G D_eff)

**Convergence.**

    kappa_member(R) = 4 pi G D_eff Sigma_dark(R)/c^2 = Sigma_dark(R)/Sigma_crit.

**Same-Lambda background subtraction.** The Λ-only background is the record's exact first-order de Sitter
patch of the SRA1/TPS1 chart (`QW4_LENSING_HALF`, `8868a98052`, H4). Three frozen facts, all checked:

  (i) its column is uniform, `Sigma_bg = rho_Lambda L` with `rho_Lambda = Lambda/K`, `K = 4 pi G`,
      `Lambda = 16 pi a0^2/c^2`; a uniform column contributes `DeltaSigma = 0` IDENTICALLY (SRH1R's
      uniform-ESD-zero), so the ESD needs no subtraction and is invariant under it;
  (ii) its convergence is the potential-route value `kappa_bg = -Lambda_nd D_eff L/6` (the `d^2/dz^2` piece of
      the `lap_perp` does NOT vanish for a non-localized source; the mass route `4 pi G D_eff rho_Lambda L/c^2`
      is invalid for it and is printed as the diagnostic `kappa_bg,mass`), which this lane must reproduce:
      `-2.3215000734e-02` canonical, `-3.3905328634e-02` alt;
  (iii) the contrast convergence is `kappa_exc(R) = kappa_member(R) - kappa_bg` with `kappa_bg` the value
       of (ii): the background's offset is subtracted, never dropped and never sign-flipped. The member's
       own column is the excess column (the profile is the field's stress-energy; the Λ background is the
       separate same-Λ solution), so `kappa_exc` is the contrast's convergence and `kappa_bg` is the offset
       that the contrast removes.

**Dark fraction (SLX1's estimator, `5ae71b2c0d`).** With `B = M_lens,2D(<R_E)/M_b,2D(<R_E)` and the point
baryon `M_b,2D = M_b`,

    f_DM(<R) = 1 - 1/B = M_2D,dark(<R) / [M_b + M_2D,dark(<R)].

The SLACS data side uses Auger's measured stellar fraction `f_*` inside `R_E`: `f_DM,obs = 1 - f_*` with
`f_* = M_star,2D(<R_E)/M_E`; the prediction and the data must use the SAME IMF (the IMF-diagonal gate, T3).

**Geometry and constants (the record's; frozen).** `z_l = 0.3`, `z_s = 1.0`; flat background with
`h = 0.6736`, `Omega_b h^2 = 0.02237`, `Omega_c h^2 = 0.1200` (SRH1R); `D_eff = 0.787842292265392 Gpc`,
`L = chi(z_s) = 3.405702283363153 Gpc` (the `QW4_LENSING_HALF` declared geometry, H8/H9). Constants
`G = 6.674e-11`, `c = 299792458`, `MSUN = 1.989e30`, `KPC = 3.0857e19`, `MPC = 3.0857e22` (SRH1R). All
lengths in the report are physical kpc/Mpc; `u = r/r_M` is printed beside every physical radius.

**Radius grid (printed, no gate).** `R = 1, 3, 5, 10, 30, 100, 300 kpc`, and the member's own
`u = 1e-3, 0.02, 0.05, 0.08, 0.10, 0.12, 0.16, 0.20, 0.42, 0.80, 1.00, 1.70, 3.50` in units of `x_ta`,
per cell and per footing, with `Sigma_dark`, `Sigma_bar`, `DeltaSigma`, `kappa_member`, `kappa_exc`,
`f_DM`, `rho` and `C/Q` printed.

## 4. The member at other masses (a diagnostic, frozen)

The member is solved at `log10 M_b = 10.75`; the SLACS lenses sit at `log10 M_b = 11.0 .. 11.7` and the
X-COP clusters at `13.66 .. 14.17`. Frozen port rule: the member's DIMENSIONLESS profile `Q_cell(u)` is used
at each data object's own `u = R_meas/r_M(M_b)` (per lens `u_E = R_E/r_M`; per cluster
`u_500 = R500/r_M`). This is exact at the member's own cell and a port at other masses; the port's size is
MEASURED by A5 below (the construction re-run at `log10 M_b = 11.3` and `13.9`, variant c, both footings) and
reported as the ratio of the inner charge coefficient. The port never changes a word: if A5 completes, the
ported number is printed beside the six-cell number; if it does not complete, the six-cell number stands and
A5 is reported OPEN.

## 5. The frozen data facts (read from the record, never from memory)

- **SLACS.** The committed Auger+2009 table `real_research/data/slacs_auger2009_lenses.tsv` (sha256
  `d78d7627d6bbcc0789bde334ca607f760b40b5b7f8a1d04720eae8206f2d7b6d`, pin `f33d4e86a9`), 70 lenses,
  `z_l`, `z_s`, `R_E` (V band), `F_c`, `F_s`, `log M_c`, `log M_s`, Auger's cosmology
  (`Omega_m = 0.3`, `Omega_L = 0.7`, `h = 0.7`) for the arcsec-to-kpc conversion and `Sigma_crit`.
  Frozen data medians (SLX1, `5ae71b2c0d`): `f_DM,obs = 60.5%` Chabrier (16-84: 50.0-67.0),
  `31.0%` Salpeter (10.0-41.0).
  Frozen record predictions (SLX1; the record's own law-on-stars estimator, de Vaucouleurs stars, cylinder):
  `f_pred = 25.2%` canonical / `28.0%` alt Chabrier; `17.7%` / `20.0%` Salpeter.
- **X-COP.** The record's 12 clusters in `closure_2026_12_11/MMR1_missing_mass_ratio/mmr1_main.json`
  (`ee2666f778`, points `set = "X-COP"`): each cluster's `r_kpc` (R500), `Mb_tot`, `R = M_obs/M_B` with
  `M_B` the law's mass on the baryons (MMR1's definition), `yN = g_N/a0`. Frozen medians: `R = 1.6448`
  canonical (16-84 1.52-1.76) / `1.5153` alt; `R500` 1.05-1.43 Mpc; `M_b` 4.58e13-1.47e14 Msun.
  The A1 frozen line (`QW4_A1_CENTRES`, criteria `50ee7d60ea`): missing mass inside R500 = `5.07e13 Msun`,
  inside SLACS `R_E` = `1.88e11 Msun`, inside 2 Mpc = `2.27e13 Msun` (A1's convention
  `M_req = (R-1) M_b`; quoted as such, not redefined).

## 6. Checks — thresholds (this section) and measured values (REPORT.md) are stated separately

**Controls (must PASS; a control that fails means an implementation error and the lane stops).**

- **A0 construction.** The re-solved member reproduces the stored `QW5_INNER_MATCH_results.json` values:
  `|C(0.8 x_ta) - stored|/|stored| <= 1e-6`, `|C(x_ta) - stored|/|stored| <= 1e-6`, and `|Q(u) - stored|/|Q|
  <= 1e-6` at the eight stored `Q_profile` radii, every cell.
- **A1 charge identity.** `Q_member(u) = Q_rec(u)` at the twelve record shell edges and at `u_m`, to
  `<= 1e-9` absolute in `Q` (Q is O(10-100)); and the member's inner charge is a hole: `|q2| <= 1e-6` and
  `Q_member(u) < Mph(u)` for every `u <= 0.05 x_ta`.
- **A2 Lambda background.** `kappa_bg = -Lambda_nd D_eff L/6` reproduces `-2.3215000734e-02` (canonical) and
  `-3.3905328634e-02` (alt) to `<= 1e-9` relative; `DeltaSigma` of the uniform `rho_Lambda L` column is
  `<= 1e-12` of `max|DeltaSigma_member|` at every radius; `kappa_bg,mass = 4 pi G D_eff rho_Lambda L/c^2` is
  printed and its ratio to `kappa_bg` is `-6` to `<= 1e-9` (the diagnostic that fixes which route the record's
  `kappa` uses).
- **A3 projection.** The lane's projection reproduces the record's own SRH1R implementation, imported
  read-only (`srh1r_model.dsig_exact` on a `("one1", X)` law-halo layout), at `R = 30, 100, 300 kpc` for both
  footings, to `<= 1e-9` relative, using the same `G`, `MSUN`, `KPC`, `r_M` and the untruncated law halo.
- **A4 data read.** The SLACS table sha256 matches the frozen value, `N = 70`; the median `R_E`, `F_c`, `F_s`,
  `M_E` and `f_DM,obs` reproduce the frozen values of section 5 (`f_DM,obs` median `<= 1e-3` from 0.605 /
  0.310; `M_E` geometry median offset `<= 0.01` dex, scatter `<= 0.01` dex, SLX1's K0a).
- **A5 port.** Re-run the frozen construction at `log10 M_b = 11.3` (z = 0.3) and `13.9` (z = 0.1), variant c,
  both footings; report the inner `q3`, `Q(u_h)` and the `Q(u)` profile at the same `u/u_h` values. Gate: the
  construction completes the A0/A1 analogue (annulus solver residual `<= 1e-6`, `Q(u_m) = Q_rec(u_m)` to
  `<= 1e-9`, `max|p| < 1`). If a cell cannot be built, A5 is reported OPEN with the reason; the lane's primary
  numbers are the six cells.

**Predictions (the result; every number printed, no gate on its size).**

- **P1 SLACS f_DM(<R_E).** Per cell and per IMF: `f_pred = median over the 70 lenses of f_DM,member(u_E)` with
  `u_E = R_E/r_M(M_b,IMF)`, plus its 16-84 range. Classification against the frozen data median:
  **MATCH** iff `|f_pred - f_obs| <= 0.05`; **GAP** iff `0.05 < |f_pred - f_obs|` and
  `f_pred >= f_obs/10`; **FAIL** iff `f_pred < f_obs/10`. Printed beside it: the record's own `f_pred`
  (SLX1) and the ratio `f_member/f_record` at the same `u_E`.
- **P2 the member's lensing table.** `Sigma_dark`, `Sigma_bar`, `DeltaSigma`, `kappa_member`, `kappa_exc`,
  `f_DM` at the section-3 radius grid, per cell and per footing. No gate: these are the prediction.
- **P3 what the member does NOT change.** For `R >= 0.12 x_ta` the member's charge IS the record's charge
  (A1); the check is that the DERIVED observables then agree: `|DeltaSigma_member/DeltaSigma_record - 1| <=
  1e-9`, `|kappa_member/kappa_record - 1| <= 1e-9`, `|f_DM,member - f_DM,record| <= 1e-9` at every radius
  `R >= 0.12 x_ta` on the grid. A failure makes the statement FALSE. The printed number is the worst
  relative deviation and the radius where it occurs.
- **P4 what the member DOES change.** For `R < 0.12 x_ta` the ratio `f_DM,member/f_DM,record` at `u_E` and at
  `u = 0.001, 0.02, 0.05, 0.08, 0.10, 0.12 x_ta`; gate: the ratio must be `< 1` (the hole removes central
  mass); the number is the finding. If any cell's ratio is `>= 1`, the statement is FALSE.
- **P5 X-COP R500.** Per cluster and per cell/footing: `M_member(<R500) = M_b (1 + Q_member(u_500))`;
  `M_obs = R_obs M_b (1 + Mph(u_500))`; `R_member = M_obs/M_member`. Classification of the median against
  the frozen median `R` (1.6448 canonical / 1.5153 alt): **MATCH** iff `|R_member - R|/R <= 0.10`; **GAP**
  otherwise (no FAIL class here; the record's own shortfall is 1.64 and a member above it widens it).
  Printed: the member's `M_member`, the data's `M_obs`, A1's `M_req = (R_obs - 1) M_b`, and the record's
  `M_law = M_b(1+Mph)`.

## 7. Words this lane will use (and only these)

- **PREDICTION COMPUTED** — the member's `DeltaSigma(R)`, `kappa(R)`, `f_DM(<R)` are printed per footing and
  per cell by the committed scripts, with the same-Λ background subtraction and no fitted parameter, and A0-A4
  pass.
- **MATCH / GAP / FAIL** — exactly the section-6 classifications, per cell, per IMF, per footing, with the
  numbers and the thresholds stated separately.
- **PROVED (scope)** — only for the structural statements that are exact: the member's charge equals the
  record's above `0.12 x_ta` (A1/P3), the uniform-Λ column contributes exactly zero to `DeltaSigma`, and
  `kappa_bg = -Lambda_nd D_eff L/6` on the frozen geometry.
- **STATEMENT FALSE** — for any reading that fails its gate (the twins, and any P3/P4 violation).
- **OPEN (step)** — for the port at other masses (A5), for the central charge profile below `0.12 x_ta`
  (a construction choice, not a record input), and for `q2 < 0` central families outside the frozen degree-7
  construction (named by `QW5_INNER_MATCH` §10).
- **NOT EVALUATED** — anything outside the static spherical, fixed-time, point-baryon, thin-lens estimator
  frozen above (finite apertures, ellipticity, the moving solution, formation history).

## 8. Twins (each MUST FAIL on content; a twin that passes means the criteria are wrong and DEPARTURES.md
## records it, with the affected word becoming NOT EVALUATED)

- **T1 drop_Lambda_subtraction.** `kappa_exc = kappa_member + kappa_bg` (the offset left in). Must fail the
  A2/P2 gate `|kappa_exc - kappa_member| <= 1e-9`; measured shift `|kappa_bg|` = 2.32e-2 / 3.39e-2.
- **T2 flip_Lambda_sign.** The background taken with `Lambda -> -Lambda`, i.e. `kappa_exc = kappa_member +
  |kappa_bg|`. Must fail the same gate at twice the shift; it also flips the sign of `d psi'/d Lambda`
  (`+0.250 r -> -0.250 r`), printed.
- **T3 Salpeter_for_Chabrier.** The Chabrier comparison computed with Salpeter's `M_b` (and vice versa). Must
  fail the IMF-diagonal gate `|f_pred(same IMF) - f_pred(mixed IMF)| <= 1e-9`; measured difference printed in
  f_DM points.
- **T4 local_3D_instead_of_projected.** `f_DM = Q/(1+Q)` (the local 3-D reading at `R_E`) instead of the
  record's projected/cylinder value. Must fail the projection gate `|f_2D/f_3D - r_proj| <= 1e-6` with
  `r_proj` the A3-verified projection ratio; measured ratio printed.
- **T5 carrier_instead_of_charge.** `M_lens/M_b = 1 + C` instead of `1 + Q`. Must fail the identity gate
  `|T - (1+Q)| <= 1e-9`; measured deviation `Q - C` at `0.12 x_ta` and at `x_ta` printed (the non-held
  `C/Q` values are 0.9966 / 0.9994 in the annulus).

Controls (each MUST PASS): **C1** A0/A1 construction; **C2** A3 SRH1R projection; **C3** A2 Λ background and
uniform-column ESD; **C4** A4 data read. The twins are separate scripts under `twins/` (exit 1 = caught, the
required outcome), the controls under `twins/controls/` (exit 0 = pass).

## 9. Failure rules

1. Any check below its threshold is reported **FAIL** with the measured value and the threshold, separately.
   No threshold moves after the freeze; no rerun-to-pass; a FAIL is a deliverable.
2. A twin that passes means these criteria were wrong: DEPARTURES.md records it and the affected word becomes
   NOT EVALUATED.
3. A control that fails means an implementation error, not a physics result: the lane stops, the fault is fixed,
   and the fix is reported in DEPARTURES.md with the number changed.
4. Nothing enters REPORT.md that is not in `QW5_MEMBER_VS_LENS_results.json` and reproducible from the committed
   scripts. Every number is printed with its cell, footing, radius and the hypothesis set it depends on.
5. No absolute repo path in any committed output; no network; no fabricated number.
6. If a sibling lane's edit appears in a read-only record path mid-run: stop, reconcile, report; never overwrite.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
