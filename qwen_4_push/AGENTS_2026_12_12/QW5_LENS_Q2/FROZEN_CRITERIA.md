# QW5_LENS_Q2 · FROZEN CRITERIA

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_LENS_Q2/` (the only place this lane writes). Shared brief:
`qwen_4_push/AGENTS_2026_12_11/BRIEF.md`; wave status: `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md`.
Record inputs pinned in `SOURCES.md`. Information only: this lane adopts nothing, changes no gate word,
edits no record file. kappa = 1/2, the share 5.41 and L* stay FITTED; footings never pooled (canonical
a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2, reported separately and never averaged). No network;
no fabricated number; every number below the result line is printed by the committed scripts.

Committed ALONE, before any script, number, `.out`, results file or twin exists in the lane folder.

## 1 · The frozen question

`QW5_Q2NEG` (result `2b36579c6f`, criteria `80f3c76946`) constructed the F2K34 witness: a `q2 < 0`
inner charge/carrier pair on `[0, u_m]`, `u_m = 0.20 x_ta`, `q2 = -2.000e-02`, joined to the record's own
`F[C,Q]` annulus member with `C`, `C'`, `C''` continuous and the record's shell charges preserved, passing
the frozen carrier battery on all six cells (variants c/m/p x footings canonical/alt). It named the
lensing comparison as the next test. `QW5_MEMBER_VS_LENS` (criteria `19349cbf6b`, result `fdebbb9ebe`)
computed the `q2 = 0` carrier member's own lensing prediction on the record's estimator and found SLACS
**FAIL** in all four (footing x IMF) cells: f_DM(<R_E) = 1.10% / 1.14% Chabrier and 0.62% / 0.65%
Salpeter against 60.5% / 31.0%, and X-COP **GAP** on both footings (R_member 3.8276 / 3.7502 against
1.6448 / 1.5153). It stated the one-line dilemma: the record's `q2 = 1` cusp admits no `C^2` carrier,
while the `q2 = 0` member admits essentially no central dark mass.

Frozen: take the F2K34 `q2 = -0.02` witness member, with NO fitted parameter, to the SAME frozen
estimator and the SAME same-Lambda subtraction, and compute

1. `DeltaSigma(R)`, `kappa(R)`, `f_DM(<R)` per footing and per cell, at the frozen radius grid and at
   each SLACS lens's own Einstein radius `R_E`;
2. the comparison against the frozen SLACS (Chabrier and Salpeter) and X-COP facts — numbers, gaps,
   ratios, and the honest MATCH / GAP / FAIL;
3. the LIFT relative to the frozen `q2 = 0` member of `QW5_MEMBER_VS_LENS`, per footing, per cell and per
   IMF: `Delta f = f_q2neg - f_q2zero` at `R_E`, the ratio `f_q2neg/f_q2zero`, and the fraction of the
   data gap closed, `(f_q2neg - f_q2zero)/(f_obs - f_q2zero)` using medians;
4. a sensitivity row at the deeper `q2 = -5.000e-02` member of the same F2K34 family (`QW5_Q2NEG` §8),
   whose ONLY frozen-battery failure is the Z1a four-term-fit clause (`1.26e-9 .. 1.68e-9` against
   `1e-9`, an estimator truncation bias documented in `QW5_Q2NEG` DEPARTURES D2); the row is computed
   and reported BESIDE the witness, never substituted for it;
5. the honest answer: does the `q2 < 0` central charge move `f_DM(<R_E)` toward 60.5% (and by how much),
   or is the central mass still negligible by the same frozen threshold?

Frozen outcomes for this lane: **PREDICTION COMPUTED + COMPARISON** (with the inherited per-check
MATCH / GAP / FAIL, numbers and thresholds stated separately) or **OPEN** (a named check or input that
cannot be computed). The dilemma reading is a FINDING derived from the frozen MATCH/GAP/FAIL and the
frozen arithmetic of item 3; it is not a new gate word.

## 2 · The member (frozen input; nothing here is fitted)

The primary member is `QW5_Q2NEG`'s F2K34 witness, re-constructed in this lane by the committed
`QW5_Q2NEG` scripts imported READ-ONLY (its `Cell`, `Basis('spline', ... KNOTS['K34'])` and
`linear_member(q2 = -0.02)`), per cell (`c`, `m`, `p`) and per footing (canonical, alt), at
`log10 M_b = 10.75`, `z = 0.3`, `mu = 198/Mpc` (MKV1 benchmark). Its structure is the one frozen by
`QW5_Q2NEG`: on `[0, u_m]` the quintic B-spline carrier `C_in` with 28 interior knots in `s = u/u_m`,
clamped ends, the unique minimiser of `E[C] = int_0^{u_m} (C_uu)^2 du` subject to (K1)-(K5), target
`q2 = -2.000e-02`; on `[u_m, 3.5 x_ta]` the record's `F[C,Q]` stationary annulus member, `C = 0` at both
faces; `C`, `C'`, `C''` continuous at `u_m`; `Q = C + u^2 B/(u^2 + |B|)`, `B = (2 C_u/u - C_uu)/eta^2`,
on the inner piece; `Q = Q_rec` (the record's fitted charge) on the annulus. The lensing mass is
`T = 1 + Q`, NEVER `1 + C` (the carrier-for-charge twin, T4).

The baseline member is the frozen `q2 = 0` carrier member of `QW5_INNER_MATCH` (`0ee9ada7cc`) as stored
in `QW5_INNER_MATCH_results.json` and read by `QW5_MEMBER_VS_LENS`'s committed `member_stored` (its
stored inner coefficients `c_k` plus the record charge on the annulus). The record-side comparison
profile is the record's own inner charge branch `Q = Mph(u) = sqrt(1/4+u^2) - 1/2` capped at `X`
(point baryon, no carrier), exactly as `QW5_MEMBER_VS_LENS` P1 used it.

The sensitivity member is the same F2K34 family at `q2 = -5.000e-02`, constructed by the same read-only
code. It is NOT a witness: it fails the frozen Z1a four-term-fit clause for the documented estimator
bias, and the sensitivity row is labelled as such wherever printed.

**No parameter is fitted in this lane.** The member is fully determined by the frozen matching
construction; the only data-side inputs are the frozen SLACS and X-COP numbers of section 5.

**Scope note, stated here and not after the fact.** The central charge profile below `0.12 x_ta` is a
DATA INPUT the record does not supply (`QW5_Q2NEG` §1, §11). The lensing prediction below `u_m` is
therefore a construction consequence, reported as such. The record's own cusp (`q2 = 1`) has no `C^2`
carrier at any eta (`QW5_CARRIER_NONHELD` §3) and is carried only as the comparison profile `Mph`.

## 3 · The estimator (frozen; identical to `QW5_MEMBER_VS_LENS` §3; none redefined later)

**Density.** `THEORY.md`: `T = 1 + Q` is the enclosed gravitating mass in units of the point baryon
mass `M_b`, `g = G M_b T/r^2`. Hence

    rho_member(r) = M_b Q_u(u) / (4 pi u^2 r_M^3)        [kg/m^3],   u = r/r_M,  r_M = sqrt(G M_b/a0),

and the baryon is a point mass `M_b` at the origin. The carrier density `rho_c = M_b C_u/(4 pi u^2 r_M^3)`
is a diagnostic; the lensing mass is `T = 1 + Q`, never `1 + C`.

**Surface density, ESD (SRH1R's estimator, `d74922437a`).**

    Sigma_dark(R) = 2 Int_R^inf rho_member(r) r dr / sqrt(r^2 - R^2)          [Msun/kpc^2]
    M_2D,dark(<R) = 2 pi Int_0^R R' Sigma_dark(R') dR'
    Sigma_bar(<R) = [M_b + M_2D,dark(<R)] / (pi R^2)
    DeltaSigma(R) = Sigma_bar(<R) - Sigma_dark(R)                            [the record's ESD]
    gamma_t(R)    = DeltaSigma(R)/Sigma_crit,  Sigma_crit = c^2/(4 pi G D_eff)

**Convergence.**

    kappa_member(R) = 4 pi G D_eff Sigma_dark(R)/c^2 = Sigma_dark(R)/Sigma_crit.

**Same-Lambda background subtraction (frozen).** The Λ-only background is the record's exact
first-order de Sitter patch of the SRA1/TPS1 chart (`QW4_LENSING_HALF`, `8868a98052`, H4):

  (i) its column is uniform, `Sigma_bg = rho_Lambda L`, `rho_Lambda = Lambda/K`, `K = 4 pi G`,
      `Lambda = 16 pi a0^2/c^2`; a uniform column contributes `DeltaSigma = 0` IDENTICALLY, so the ESD
      needs no subtraction and is invariant under it;
  (ii) its convergence is the potential-route value `kappa_bg = -Lambda_nd D_eff L/6` (the `d^2/dz^2`
      piece of `lap_perp` does not vanish for a non-localized source; the mass route is invalid for it
      and is printed only as the route diagnostic);
  (iii) the member's own column IS the excess column (the scalar's stress-energy; the Λ background is
      the separate same-Λ solution), so `kappa_exc = kappa_lens,tot - kappa_bg = kappa_member` with
      `kappa_lens,tot = kappa_member + kappa_bg` printed. The offset is subtracted, never dropped and
      never sign-flipped.

**Dark fraction (SLX1's estimator, `5ae71b2c0d`).** With `B = M_lens,2D(<R_E)/M_b,2D(<R_E>` and the
point baryon `M_b,2D = M_b`,

    f_DM(<R) = 1 - 1/B = M_2D,dark(<R) / [M_b + M_2D,dark(<R)].

The SLACS data side uses Auger's measured stellar fraction inside `R_E`: `f_DM,obs = 1 - f_*` with
`f_* = M_star,2D(<R_E)/M_E`; prediction and data use the SAME IMF (the IMF-diagonal gate, T3).

**Geometry and constants (the record's; frozen).** `z_l = 0.3`, `z_s = 1.0`; flat background with
`h = 0.6736`, `Omega_b h^2 = 0.02237`, `Omega_c h^2 = 0.1200` (SRH1R); `D_eff = 0.787842292265392 Gpc`,
`L = chi(z_s) = 3.405702283363153 Gpc` (the `QW4_LENSING_HALF` declared geometry, H8/H9). Constants
`G = 6.674e-11`, `c = 299792458`, `MSUN = 1.989e30`, `KPC = 3.0857e19`, `MPC = 3.0857e22` (SRH1R). All
lengths in the report are physical kpc/Mpc; `u = r/r_M` is printed beside every physical radius.

**Radius grid (printed, no gate).** `R = 1, 3, 5, 10, 30, 100, 300 kpc`, and `u = 1e-3, 0.02, 0.05, 0.08,
0.10, 0.12, 0.16, 0.20, 0.42, 0.80, 1.00, 1.70, 3.50` in units of `x_ta`, per cell and per footing, with
`Sigma_dark`, `Sigma_bar`, `DeltaSigma`, `kappa_member`, `kappa_exc`, `f_DM`, `rho` and `C/Q` printed.
A separate Einstein-radius block prints, per cell, per footing and per IMF, the data's median `R_E` and
`u_E`, and the lens medians of `Sigma_dark`, `Sigma_bar`, `DeltaSigma`, `kappa_member`, `kappa_exc`,
`f_DM`, `4G DeltaSigma`.

## 4 · The member at other masses (a port, frozen; inherited)

The member is solved at `log10 M_b = 10.75`; the SLACS lenses sit at `10.9 .. 11.7` and the X-COP
clusters at `13.66 .. 14.17`. Frozen port rule (identical to `QW5_MEMBER_VS_LENS` §4): the member's
DIMENSIONLESS profile `Q_cell(u)` is used at each data object's own `u = R_meas/r_M(M_b)` (per lens
`u_E = R_E/r_M`; per cluster `u_500 = R500/r_M`). This is exact at the member's own cell and a port at
other masses; no cluster-mass member exists in the record's committed machinery (RGK1's node grid ends
at `log10 M_b = 13.0`, the compensated table at 11.3), so the X-COP number is a PORT and is labelled as
one. The port never changes a word.

## 5 · The frozen data facts (read from the record, never from memory)

- **SLACS.** The committed Auger+2009 table `real_research/data/slacs_auger2009_lenses.tsv` (sha256
  `d78d7627d6bbcc0789bde334ca607f760b40b5b7f8a1d04720eae8206f2d7b6d`, pin `f33d4e86a9`), 70 lenses,
  `z_l`, `z_s`, `R_E` (V band), `F_c`, `F_s`, `log M_c`, `log M_s`, Auger's cosmology (`Omega_m = 0.3`,
  `Omega_L = 0.7`, `h = 0.7`) for the arcsec-to-kpc conversion. Frozen data medians (SLX1,
  `5ae71b2c0d`): `f_DM,obs = 60.5%` Chabrier (16-84: 50.0-67.0), `31.0%` Salpeter (10.0-41.0).
  Frozen record predictions (SLX1's de Vaucouleurs-star estimator): `f_pred = 25.2%` canonical / `28.0%`
  alt Chabrier; `17.7%` / `20.0%` Salpeter. The record-side point-baryon comparison in THIS estimator is
  recomputed (`Mph`), not copied.
- **X-COP.** The record's 12 clusters in
  `closure_2026_12_11/MMR1_missing_mass_ratio/mmr1_main.json` (`ee2666f778`, points
  `set = "X-COP"`): `r_kpc` (R500), `Mb_tot`, `R = M_obs/M_B` with `M_B` the law's mass on the baryons,
  `yN = g_N/a0`. Frozen medians: `R = 1.6448` canonical (16-84 1.52-1.76) / `1.5153` alt; `R500`
  1.05-1.43 Mpc; `M_b` 4.58e13-1.47e14 Msun. The A1 frozen line (`QW4_A1_CENTRES`, criteria
  `50ee7d60ea`): missing mass inside R500 = `5.07e13 Msun`, inside SLACS `R_E` = `1.88e11 Msun`, inside
  2 Mpc = `2.27e13 Msun` (A1's convention `M_req = (R-1) M_b`; quoted as such, not redefined).

## 6 · Checks — thresholds (this section) and measured values (REPORT.md) are stated separately

**Controls (must PASS; a control that fails means an implementation error and the lane stops).**

- **A0 F2K34 reconstruction.** The member re-constructed by the read-only `QW5_Q2NEG` construction
  reproduces the stored `QW5_Q2NEG_results.json` witness-table numbers (`witness_table[key]`), per cell:
  `|q2_fit - stored| <= 1e-9`, `|q3_fit - stored| <= 1e-9` relative, `|Q_u1 - stored| <= 1e-9` relative,
  `|Q_um - stored| <= 1e-9` relative, `|rho0 - stored| <= 1e-9` relative, `|c3 - stored| <= 1e-9`
  relative, `|energy - stored| <= 1e-9` relative, `|C_08 - stored| <= 1e-12` relative,
  `|C_x - stored| <= 1e-12` relative, `|ratio - stored| <= 1e-12` relative, and `Z2, Z3, Z4, Z5, Z6, Z8,
  Z7` all TRUE and equal to the stored booleans.
- **A1 charge identity and hole.** `|Q_member(u) - Q_rec(u)| <= 1e-9` at the record's six shell edges
  and at `u_m`; `|Q(u1) - Q_rec(u1)| <= 1e-12` and `|Q(u_m) - Q_rec(u_m)| <= 1e-12` (relative to Q);
  `q2_fit < 0` with `|q2_fit - q2_target| <= 1e-9`; `Q(u) < 0` for every `u < u_z` (the negative-charge
  interval is non-empty); the `[0.12, 0.20] x_ta` band deviation `max |Q_member/Q_rec - 1|` is printed
  as the measured exception (it is not the record's charge across the band; inherited from
  `QW5_MEMBER_VS_LENS` D7).
- **A2 Lambda background.** `kappa_bg = -Lambda_nd D_eff L/6` reproduces `-2.3215000734e-02` (canonical)
  and `-3.3905328634e-02` (alt) to `<= 1e-9` relative; the uniform `rho_Lambda L` column's `DeltaSigma`
  is `<= 1e-12` of `max|DeltaSigma_member|` at every radius; `kappa_bg,mass/kappa_bg = -6` to `<= 1e-9`.
- **A3 projection.** The lane's projection reproduces the record's own SRH1R implementation
  (`srh1r_model.dsig_exact` on a `("one1", X)` law-halo layout, imported read-only) at `R = 30, 100,
  300 kpc` for both footings, to `<= 1e-9` relative, with the same `G`, `MSUN`, `KPC`, `r_M`.
- **A4 data read.** The SLACS table sha256 matches the frozen value, `N = 70`; the median `R_E`, `F_c`,
  `F_s`, `M_E` and `f_DM,obs` reproduce the frozen values of section 5 (`f_DM,obs` median `<= 1e-3` from
  0.605 / 0.310; `M_E` geometry median offset `<= 0.01` dex, scatter `<= 0.01` dex).
- **B baseline reproduction.** The frozen `q2 = 0` member's SLACS medians reproduce
  `QW5_MEMBER_VS_LENS`'s stored P1 values (`member_median` 0.010964 / 0.006249 / 0.011424 / 0.006512 for
  canonical|Chabrier, canonical|Salpeter, alt|Chabrier, alt|Salpeter) to `<= 1e-6` absolute, and the
  X-COP medians reproduce 3.8276 / 3.7502 to `<= 1e-3`. A failure means the lift comparison is not
  apples-to-apples and the lane stops.

**Sensitivity check (must be reported, not gated as a witness).**

- **S1 deep target.** Construct F2K34 at `q2 = -5.000e-02` in all six cells; require the construction to
  complete (`res <= 1e-12`), `Z2, Z3, Z4, Z5, Z6, Z8, Z7` TRUE, and the Z1a four-term-fit deviation in
  the documented range `1.26e-9 .. 1.68e-9` (the `QW5_Q2NEG` D2 estimator bias; threshold `1e-9`
  printed beside it). Compute and print its `f_DM(<R_E)` beside the witness, labelled `sensitivity
  (fails frozen Z1a fit; not a witness)`. If S1's documented range is not reproduced, the row is
  reported with its measured value and the criterion is recorded as mis-stated in DEPARTURES; the
  witness's numbers do not change.

**Predictions (the result; every number printed, no gate on its size).**

- **P1 SLACS f_DM(<R_E).** Per cell (six), per IMF (Chabrier, Salpeter): `f_pred = median over the 70
  lenses of f_DM,member(u_E)` with `u_E = R_E/r_M(M_b, IMF)`, plus its 16-84 range. Classification
  against the frozen data median: **MATCH** iff `|f_pred - f_obs| <= 0.05`; **GAP** iff
  `0.05 < |f_pred - f_obs|` and `f_pred >= f_obs/10`; **FAIL** iff `f_pred < f_obs/10`. Printed beside
  it: the frozen `q2 = 0` baseline (same estimator), the record-side `Mph` value (same estimator), the
  frozen SLX1 prediction, and the ratios.
- **P2 the member's lensing table.** `Sigma_dark`, `Sigma_bar`, `DeltaSigma`, `kappa_member`,
  `kappa_exc`, `f_DM`, `rho`, `C/Q` at the section-3 grid and at the Einstein-radius block, per cell and
  per footing. No gate: these are the prediction.
- **P3 the lift.** Per cell and per IMF at `R_E`, and per cell at `u = 0.001, 0.02, 0.05, 0.08, 0.10,
  0.12 x_ta` (and at `0.16, 0.20, 0.42, 0.80, 1.00 x_ta` for the profile shape): the paired median
  difference `Delta f = f_q2neg - f_q2zero`, the ratio `f_q2neg/f_q2zero`, and the gap fraction
  `(med_neg - med_zero)/(f_obs - med_zero)`. Sign stated: positive = toward the data.
- **P4 is the central mass still negligible?** The same frozen rule as P1: negligible iff
  `f_pred < f_obs/10` in every cell for that IMF. Printed: `f_pred/(f_obs/10)` per cell (the margin to
  the FAIL threshold) and the ratio `f_obs/f_pred` (how far the data sit above the member).
- **P5 X-COP R500.** Per cluster and per cell/footing: `M_member = M_b (1 + Q_member(u_500))`,
  `M_obs = R_obs M_b (1 + Mph(u_500))`, `R_member = M_obs/M_member`. Classification of the median
  against the frozen median `R` (1.6448 canonical / 1.5153 alt): **MATCH** iff
  `|R_member - R|/R <= 0.10`; **GAP** otherwise. Also printed: `R_member/R_data` (the shortfall), the
  paired lift against the `q2 = 0` baseline, `M_req = (R_obs - 1) M_b`, and `M_law = M_b(1+Mph)`.
- **P6 the dilemma reading (finding, frozen arithmetic).** **DISSOLVED** iff at least one P1 cell is
  MATCH and its P3 lift is non-negative; **NOT DISSOLVED — LIFTED** iff every P1 cell remains FAIL or
  GAP and the P1 median lift is positive in every cell/IMF; **NOT DISSOLVED — UNMOVED** iff the P1
  lift is zero to `1e-6` in absolute value everywhere; **NOT DISSOLVED — WORSE** iff any P1 lift is
  negative. The measured lift and gap closure are printed either way; no threshold moves.

## 7 · Words this lane will use (and only these)

- **PREDICTION COMPUTED + COMPARISON** — the F2K34 member's `DeltaSigma(R)`, `kappa(R)`, `f_DM(<R)`
  are printed per footing and per cell by the committed scripts, with the same-Λ background subtraction
  and no fitted parameter, and A0/A1/A2/A3/A4/B pass.
- **MATCH / GAP / FAIL** — exactly the section-6 classifications, per cell, per IMF, per footing, with
  the numbers and the thresholds stated separately.
- **PROVED (scope)** — only for structural statements that are exact: the member's charge equals the
  record's above `u_m`, the uniform-Λ column contributes exactly zero to `DeltaSigma`, and
  `kappa_bg = -Lambda_nd D_eff L/6` on the frozen geometry.
- **STATEMENT FALSE** — for any reading that fails its gate (the twins).
- **OPEN (step)** — for any named check or input that cannot be computed, including the cluster-mass
  member (a port here), the central charge profile below `0.12 x_ta` as a record input, and the
  `mu` ladder below MKV1.
- **NOT EVALUATED** — anything outside the static spherical, fixed-time, point-baryon, thin-lens
  estimator frozen above (finite apertures, ellipticity, the moving solution, formation history).

## 8 · Twins (each MUST FAIL on content; a twin that passes means the criteria are wrong and
## DEPARTURES.md records it, with the affected word becoming NOT EVALUATED)

- **T1 drop_Lambda_subtraction.** `kappa_exc = kappa_member + kappa_bg` (the offset left in). Must fail
  the A2/P2 gate `|kappa_exc - kappa_member| <= 1e-9`; measured shift `|kappa_bg|` =
  2.3215000734e-02 canonical / 3.3905328634e-02 alt.
- **T2 flip_Lambda_sign.** The background taken with `Lambda -> -Lambda`, i.e.
  `kappa_exc = kappa_member + |kappa_bg|`. Must fail the same gate at twice the shift; the `Lambda`-odd
  slope `d psi'/d Lambda = +0.250 r` flips to `-0.250 r`, printed.
- **T3 Salpeter_for_Chabrier.** The Chabrier comparison computed with Salpeter's `M_b` (and vice
  versa). Must fail the IMF-diagonal gate `|f_pred(same IMF) - f_pred(mixed IMF)| <= 1e-9`; the measured
  difference in f_DM points is printed.
- **T4 carrier_instead_of_charge.** `M_lens/M_b = 1 + C` instead of `1 + Q`. Must fail the identity gate
  `|T - (1+Q)| <= 1e-9`; the measured deviation `Q - C` at `0.12 x_ta` and at `x_ta` is printed.

Controls (each MUST PASS): **C1** A0 F2K34 reconstruction; **C2** A3 SRH1R projection; **C3** A2 Λ
background and uniform-column ESD; **C4** A4 data read; **C5** B baseline reproduction. The twins are
separate scripts under `twins/` (exit 1 = caught, the required outcome), the controls under
`twins/controls/` (exit 0 = pass).

## 9 · Failure rules

1. Any check below its threshold is reported **FAIL** with the measured value and the threshold,
   separately. No threshold moves after the freeze; no rerun-to-pass; a FAIL is a deliverable.
2. A twin that passes means these criteria were wrong: DEPARTURES.md records it and the affected word
   becomes NOT EVALUATED.
3. A control that fails means an implementation error, not a physics result: the lane stops, the fault
   is fixed, and the fix is reported in DEPARTURES.md with the number changed.
4. Nothing enters REPORT.md that is not in `QW5_LENS_Q2_results.json` and reproducible from the
   committed scripts. Every number is printed with its cell, footing, radius and the hypothesis set it
   depends on.
5. No absolute repo path in any committed output; no network; no fabricated number.
6. If a sibling lane's edit appears in a read-only record path mid-run: stop, reconcile, report; never
   overwrite.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
