# FXG13 A2 FROZEN CRITERIA: Model U on clusters (G13a, all 15 keys, X-COP), and the link to G11a

Carl's decision (2026-12-10): find one derived quantity that links G11a and G13a. The data decide and Lean certifies.
This file is committed alone, before any A2 code or number. A1's criteria are frozen and are not edited.
**Information only: adopts nothing, changes no gate word.** kappa = 1/2, 5.41 and L* FITTED. Footings are never pooled.
Cold dark energy is a gravitating field component. No network. Peak RSS <= 6 GB.

## 0. The question

FXG11 A1 (criteria 5fb447236a, RESULT 5e4373b8c0) found that G11a's per-bin demand for extra charge just outside r_ta
(q = 2.01 / 0.80 / 0.74 / 0.68 X) is matched within 4% in bins 2-4 by the uncapped law's own charge at turnaround:
Mph(x_ta)/X = 2.32 / 1.88 / 1.74 / 1.61 canonical.

Model U (FXG11 AMENDMENT_A2): the cold charge is the law's own phantom mass out to r_ta, then flat.
- C_U(r) = M_b,t Mph(min(r, r_ta)/r_M), with Mph(x) = sqrt(1/4 + x^2) - 1/2.
- r_M = sqrt(G M_b,t / a0), with a0 of the footing.

Does the cluster value of the same quantity supply the outer-shear lift G13a needs, overshoot it, or fall short?
The needed lift is L_req = 1.273 / 1.247 on ZN4's chain and 1.171 / 1.144 counted-once.

## 1. Model U in ZN4's own chain (all 15 keys, four cells, both footings, X-COP)

- **Harness.** A1's wrapper pattern on `zn1_fn` through OTA1's driver (fs mode), new mode `U`. For every cluster and
  every X-COP object the record cold M_c(r) is replaced by C_U(r), using the chain's own quantities:
  - M_b,t = pp["Mb"][-1] (the chain's baryons, flat beyond r_ta);
  - r_ta = pp["rta"];
  - G = GE, in SI.
  Flat beyond r_ta, as the record's cold is.
- **The quantity.** Per cluster I print:
  - lambda_U = C_U(r_ta) / M_c(r_ta), U's charge over the chain's own record charge;
  - FXG11's function `u_cold_over_record_from_rta(M_b,t, r_ta, foot)` = Mph(r_ta/r_M)/5.41, imported read-only from
    `closure_2026_12_10/FXG11_g11a_fix/fxg11_u.py`, not refit;
  - `u_share_scaled(M_b,t, foot)` beside, as a cross-check only.
- **Cells.** f* 0.034 and 0.0615 × h 0.672 and 0.686; both footings; all 15 keys; X-COP mean and rms.
- **G13a word per footing.** PASSES if |Z(G-OUT-M3)| <= 2 in both h cells at one f* (the gate's own line). Otherwise
  FAILS, labelled OVERSHOOT (Z < -2) or SHORT (Z > +2). Every other key over 2 is listed.
- **X-COP.** Passes if |mean| <= 0.05 and rms <= 0.10 (A1's line).

## 2. The link: lift against charge factor

- **The achieved lift.** L_U = the outer band ESD ratio (U over the record) on the G-OUT-M3 key's band:
  L_U = 1 + (Z_base - Z_U) s / pred.
- **The decomposition.** L_U = 1 + f_c (kappa_U - 1), with:
  - f_c = the cold share of the record's outer-band ESD;
  - kappa_U = the cold ESD ratio in that band.
  Both are computed per footing on the chain at f* 0.034, through mode `B` (baryons only) beside base and U.
- **The demanded factor.** lambda_req = 1 + (L_req - 1)/f_c is the uniform cold factor that would supply L_req.
  It is set against the clusters' median lambda_U.
- **Words.**
  - **SUPPLIES** if L_U puts G-OUT-M3 inside |Z| <= 2.
  - **OVERSHOOTS** if Z < -2.
  - **FALLS SHORT** if Z > +2.
- **The one plot** (`fxg13a2_curve.png`):
  - Mph(x_ta)/(record share) against log M_b, from the lowest KiDS group bin (FXG11's four node values) to the most
    massive cluster.
  - The G11a demand points 1 + q_i (FXG11 A1: 3.01 / 1.80 / 1.74 / 1.68), drawn as demanded factors.
  - The G13a demand lambda_req at the clusters' median M_b (both readings, ZN4 and counted-once).
  - The A_charge class (section 3) sits at charge factor 1 by construction; it is drawn as a marked line with its
    0.5236 / 2 interval annotated.

## 3. The outside tension claim (data, verified here, not adopted)

The claim (deepseek_push FINISH_2026_12_10, ONESHOT): the amplitude axis is empty, G13a <= 0.5236 < G11a's 2.
- **The class it lives in.** A_charge is the amplitude of a COMPENSATED redistribution: a unit lobe in [r1, r2]
  minus the same mass in [r2, rc] (JLS1 `redistribution`; shape T in r_ta units). It carries:
  - one A for every mass;
  - the total charge fixed at the record's (CHG M_b).
  G13a needs A in [0.3966, 0.5236]: the upper end is the tightest cluster's cold-density non-negativity (G13A_CONV
  beta_tail). G11a needs A >= 2 (G11R2's measured C-type).
- **No-go stated and certified (Lean).**
  - Within the class (fixed total, mass-independent amplitude, the non-negativity cap), the two windows are disjoint.
  - The compensated shape has zero net charge at r >= rc.
- **Model U is outside the class** on both counts: its total charge changes (factor lambda_U != 1), and the factor
  depends on mass. The no-go therefore does not reach it. U is graded on its own (section 1).

## 4. Lean (`FXG13A2.lean`, plus a MUTATE twin that must fail)

- `lift_identity`: (b + lam c)/(b + c) = 1 + (c/(b + c))(lam - 1).
- `lam_req`: L = 1 + f(lam - 1) iff lam = 1 + (L - 1)/f, for f != 0.
- `mph_bounds`: x - 1/2 <= Mph(x) <= x for x >= 0. `mph_mono`.
- `compensated_zero`: the lobe-minus-deficit enclosed fraction is 0 at r >= rc.
- `windows_disjoint`: [0.3966, 0.5236] ∩ [2, ∞) = ∅.
- Micro-unit `decide` theorems for the words.
- MUTATE twin: `mph_bounds` with the upper bound flipped to Mph(x) <= x - 1 must fail.

## 5. Controls

- **K0.** Mode `off` reproduces canonical G-OUT-M3 +4.408134 / +4.073681 to 1e-6, and X-COP +0.0129 / 0.0750.
  FXG11's function reproduces 2.3194 / 1.8765 / 1.7372 / 1.6083 at its four bins (canonical) to 1e-3.
- **K1.** Mode `U` with Mph replaced by the record's own M_c (identity) reproduces base to 1e-9.
  C_U(r_ta) = M_b,t Mph(x_ta) per cluster to 1e-9.
- **Beside.** The counted-once harness (`mc_g13a.dsig_M`, as FXG11 A2 uses it) gives G-OUT-M3 and G-MID-T3 under U
  at f* 0.034. If these differ from mine, both are printed with the cause.
- **MUTATE (M1).** x_ta halved in U: the numbers must change.

## 6. By-hand guess (before any A2 number)

- Clusters: x_ta = r_ta/r_M with r_ta ∝ M^(1/3) and r_M ∝ M^(1/2), so x_ta falls with mass (∝ M^(-1/6)).
  - Extrapolating the bins' 1.61 X at log M_b ~ 11.3 by M^(-1/6) out to log M_b ~ 13.5-14 gives a cluster lambda
    of roughly 0.6-0.8 of the record. U would carry less cold than the record in clusters, so G13a FALLS SHORT,
    moving away from the needed lift.
  - The clusters' X differs from the galaxies' X, and the share is 5.41, so the exact factor is the computation's.
- X-COP: also short (lower lambda).
- Tension class: no-go holds within it; U outside it.

## 7. Files

`A2/fxg13a2.py`, `A2/fxg13a2.json` / `.out`, `A2/fxg13a2_curve.png`, `A2/fxg13a2_make_lean.py`, `A2/FXG13A2.lean`,
`A2/FXG13A2_MUTATE.lean`, `*_lean.out`, `A2/DEPARTURES.md`, `A2/RESULT.md`. No raw data, no home paths, no names.
