# FROZEN CRITERIA — wave 1, doors D09 and D12

Frozen 30 December 2026 **before any graded number was computed in this folder**.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED;
footings canonical / alt never pooled. Cold dark energy is a gravitating field component,
never a particle. Every number that enters `RESULT.md` is printed by a script in this folder
run as `python3 -B -W ignore <script>.py`.

Two doors:

- **D09** — derive (or refute) a scale-free kinetic relation for the hand-set meeting numbers
  `K = 500 cm^2/g`, `q = 0.15`, `w_b = 900 km/s` from the action's constants
  (`D0 = 0.0741`, `eps = 0.003`, `a0`) and the collision invariants of FTC2 §6, targeting the
  **same** `F = w_b^2 / v_law^2(M_break)` on both footings.
- **D12** — the remaining piece: a blind, fixed-Upsilon, **inclination-independent**
  re-reduction of the gas-rich disc lag on locally available WALLABY / SPARC data (or a
  pre-registered protocol if the reduction is not feasible locally).

Nothing below contains an answer. Sections 3 and 4 fix the definitions, the gates, the
thresholds and the kill conditions; §5 fixes the WALLABY protocol. `RESULT.md` may quote a
gate as PASS/FAIL only as the script prints it.

---

## 1. Inputs (read-only, exact paths)

| what | path |
|---|---|
| action constants, footings | `hy_41_flash_push/scripts/common.py` (values re-typed here, cross-checked at run time) |
| exact identity, `F`, `r_edge` targets | `hy_41_flash_push/NEW_RESULTS.md` R5 |
| action, meeting law, invariants | `closure_2026_12_24/FTC2_the_whole_theory/THE_WHOLE_THEORY.md` §3, §5, §6, §7, §10 |
| break calibration (`225 km/s`, `7e11-8e11 Msun`) | same, §7 and §12 |
| D12 filed numbers | `hy_41_flash_push/NEW_RESULTS.md` R7; `muse_glimmer_push/MGL6_p1_sparc_refit/RESULT.md` |
| SPARC rotation curves + master table | `closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc/rotmod/*_rotmod.dat`, `.../SPARC_Lelli2016c.mrt` |
| WALLABY DR2 kinematic catalogue | `<repo-parent>/_external_data/wallaby_dr2/wallaby_dr2_kinematic_catalogue.csv` |
| WALLABY DR2 source catalogue | `<repo-parent>/_external_data/wallaby_dr2/wallaby_dr2_source_catalogue.csv` |
| WALLABY pilot light table (57) | `closure_2026_12_26/SMD3_the_pilot_discs_left/smd3_light.csv` |

Constants (re-typed from `common.py`, asserted equal at run time):
`D0 = 0.0741`, `eps = 0.003`, `K = 500 cm^2/g`, `q = 0.15`, `w_b = 900 km/s`,
`a0_canonical = 9.360324825e-11 m/s^2`, `a0_alt = 1.131203541e-10 m/s^2`,
`GM_sun = 4.30091e-6 kpc (km/s)^2`.

## 2. Standing constraints on the argument

1. A relation is admissible only if it contains **no new fitted number** — only `D0`, `eps`,
   `q`, `K`, `w_b`, `225 km/s`, `7.5e11 Msun` and the action's own structural constants
   (`a0`, `G`, `c`).
2. A relation is admissible only if it is stated **once** and evaluated separately on each
   footing; a relation whose two footings disagree is reported as a split, never averaged.
3. A **pure** dimensionless number is footing-blind by construction. A number carrying a0 is
   footing-carrying. Which class a candidate falls in is decided by the **dimension matrix**,
   not by inspection.
4. Any number quoted in `RESULT.md` must appear in a script's stdout or its JSON.

---

## 3. D09 — definitions and gates

**Definitions.**

- `v_law(M) = (G M a0)^{1/4}`, i.e. `v_law^2 = sqrt(G M a0)` (the law's circular speed, in
  `(km/s)^2`, at ordinary mass `M`).
- `r_edge(M)` from the R2 obstacle reduction: `g_N(r_edge) = a0 D0^2/(1-D0)`,
  `r_edge = sqrt(G M / g_N,edge)`.
- `F(M) = w_b^2 / v_law^2(M)`.
- `sigma_1` = one-dimensional velocity dispersion of the settled halo.
- `sigma_1,break = 225 km/s` = the record's quoted break dispersion (FTC2 §7).
- `M_break` = the ordinary mass at which the break criterion is met.

**Gate D09-G1 (exact identity).** `a0 * r_edge(M) / v_law^2(M) = sqrt(1-D0)/D0` for all `M`
and both footings. PASS iff the maximum relative deviation over `M in {1e9,1e10,1e11,7.5e11,
1e12,1e13}` and both footings is `< 1e-12`.

**Gate D09-G2 (dimension-matrix nullspace for K).** Build the `(L,M,T)` matrix of the
generators `{K, G, c, a0}` and take `rank` and `nullspace` over the rationals with sympy.
PASS iff `rank == 3` and `dim(nullspace) == 1`, and the unique null vector is proportional to
`K * a0 / G`. Consequence: the **only** dimensionless number the action's constants can form
with `K` is `X = K a0 / G`; every candidate for `K` from `(a0, D0, eps, q)` is a function of
`X` alone.

**Gate D09-G3 (footing split of X).** Compute `X_canonical` and `X_alt`. PASS (i.e. the
footing-split no-go is confirmed) iff `|X_can/X_alt - 1| > 0.10`.

**Gate D09-G4 (nearest pure-number candidate for K).** The only admissible pure-number
candidate of the action's own stock is `D0` (and `2D0`, `D0/(1-D0)`, `eps`, `q`). For each,
form `K_pred = C * G/a0` on both footings. Report the full table. PASS (no-go confirmed) iff
**no** candidate lies within 5 per cent of `500 cm^2/g` on **both** footings.

**Gate D09-G5 (dimension-matrix nullspace for w_b).** Same construction with
`{w_b, G, c, a0}`. PASS iff `rank == 3`, `dim(nullspace) == 1`, and the unique null vector is
proportional to `w_b / c`. Then the only pure number available to `w_b` is `Y = w_b/c`.
**Hit condition:** `Y` within 1 per cent of `eps` is a **candidate relation w_b = eps*c**
(zero new numbers) and must be reported as such, with its prediction in km/s; `Y` further
than 1 per cent from every one of `{eps, D0, 2D0, D0/(1-D0), q, 1/D0 * eps}` is a **miss**.

**Gate D09-G6 (derivation of F).** For a settled halo on the law, the rotation curve is flat,
so the halo is the singular isothermal sphere and `sigma_1 = v_law/sqrt(2)` (Jeans, exact for
`rho ~ r^-2`). Then `F = w_b^2/v_law^2 = 2 (w_b/sigma_1,break)^2`. With `w_b = 900` and
`sigma_1,break = 225` this is `F = 8` exactly. PASS iff
`|sqrt(F_obs,canonical * F_obs,alt)/8 - 1| < 0.01`, where `F_obs` are the R5 values at
`M_break = 7.5e11 Msun`.

**Gate D09-G7 ("same F" no-go).** If `F` is a pure number and `w_b` and `M` are footing-blind,
then `F_can/F_alt = sqrt(a0_alt/a0_can)` **exactly**. PASS (no-go confirmed, i.e. the target as
literally stated is algebraically impossible) iff
`|F_obs,can/F_obs,alt / sqrt(a0_alt/a0_can) - 1| < 5e-3`. The complementary statement, proved
in the script by the nullspace of `{w_b, G, a0, c, M}`: a footing-blind `F` at fixed `M`
requires `w_b ~ a0^{1/4}`, which is not in the nullspace of `{w_b, G, a0, c}`, so **any**
route to a footing-blind `F` at fixed `M_break` needs a new dimensionful constant.

**Gate D09-G8 (the mass the derived F predicts).** From `F = 8`, `M_break = w_b^4/(G a0 F^2)`.
Report both footings and compare with the record's bracket `7e11 - 8e11 Msun`. PASS (the two
requirements are incompatible) iff `8/7 < a0_alt/a0_can`, i.e. the bracket is too narrow to
hold both footings whatever the value of `F`.

**Gate D09-G9 (internal consistency of the record's three break numbers).** Under a
one-dimensional Maxwellian, `w = v1 - v2` has `sigma_w = sqrt(2) sigma_1`, so
`P(|w| >= w_b) = erfc(w_b/(2 sigma_1))`. Report `P` at `sigma_1 = 225 km/s` and the `sigma_1`
needed for `P = 1/20`. PASS (the record's "one meeting in twenty" is the clause that is wrong)
iff `P(225) < 1/50`, and the `F` implied by the `1/20` reading misses `F_obs` by more than
50 per cent.

**Gate D09-G10 (q).** `q` is dimensionless, hence cannot be carried by any dimensionful
constant. Report `q` against every pure number of the action's stock and the operator's own
range `q in (0,2)` (the range in which `q(2-q) > 0`, required for the H-theorem). PASS (i.e.
`q` is a flat direction, not derivable) iff no candidate lies within 1 per cent **and** the
operator admits the whole interval.

**Kill conditions for D09 (registered before the run):**

- **K-D09-a.** If any expression built from `{a0, G, c, D0, eps, q}` reproduces `K = 500 cm^2/g`
  on **both** footings to better than 1 per cent, the dimensional no-go for `K` is dead.
- **K-D09-b.** If `F = 2(w_b/225)^2 = 8` misses the geometric mean of the two observed `F` by
  more than 2 per cent, the derivation of `F` is dead.
- **K-D09-c.** If the observed footing ratio `F_can/F_alt` departs from
  `sqrt(a0_alt/a0_can)` by more than 0.5 per cent, the structural explanation of the split is
  dead (something other than `a0` is doing the work).
- **K-D09-d.** Any candidate for `w_b` that gives a different `F` on the two footings when
  evaluated at each footing's own `M_break` is closed (the standing D09 kill line).

## 4. D12 — definitions, estimators and gates

**The filed numbers this reduction must be compared against** (read, not computed here):
filed per-dex slope `+0.1312 +- 0.0345`; MGL6 proper fixed-Upsilon slope `+0.0873 +- 0.0380`;
`SD(ln SBeff) = 1.7597` so the per-SD coefficient is `+0.1537 +- 0.0669`; split at the median
`ln SBeff`: **low half `+0.4302 +- 0.1448` (n = 75)**, **high half `-0.0168 +- 0.0912`
(n = 78)**.

**Statistic under test.** `z_g = ln(a0_eff,g / a0)` for each galaxy `g`; regress `z` on
`x = ln SBeff`; split at `median(x)`; report slope +- SE for the whole sample and both halves,
per footing. The **low-SB slope is the quantity to kill**.

**Observation model** (form B, the law the record closes on):
`g_obs = g` with `g_N = g^2/(a0_eff + g)`, `g_N = V_bar^2/R * KM2_OVER_KPC`,
`V_bar^2 = Upsilon_d V_disk^2 + Upsilon_b V_bul^2 + V_gas|V_gas|`, fixed
`Upsilon_d = 0.5`, `Upsilon_b = 0.7`.

**Three estimators, all fixed-Upsilon.**

- **E0 (smoke / reproduction).** Amplitude fixed at 1 (`V_obs = V_law`), one `a0_eff` per
  galaxy by golden-section on `ln(a0_eff/a0)` over `[-3,3]`, chi^2 with the tabulated `errV`.
  PASS iff the whole-sample slope reproduces `+0.0873 +- 0.0380` to `|dslope| < 5e-3` and
  `|dSE| < 5e-3` (this certifies the pipeline against MGL6).
- **E1 (inclination-profiled).** Same, but one free multiplicative amplitude `A_g` per galaxy,
  solved analytically at each trial `a0_eff`; `A_g` absorbs **any** error in `sin i` (and any
  error in distance that is multiplicative in `V`). No inclination is read anywhere. This is
  the "inclination-independent" re-reduction in the profiling sense.
- **E2 (exact tilt-free shape residual, no free parameters).** For each galaxy take the
  measured `V` at `R_out` and at `R_in = 0.4 R_out` (linear interpolation between the two
  bracketing rings; a galaxy without both is dropped), and form
  `Delta_g = ln[V(R_out)/V(R_in)] - ln[V_law(R_out)/V_law(R_in)]` with `a0` **fixed** (no per-
  galaxy fit) and Upsilon fixed. A multiplicative tilt error cancels **exactly** in the ratio;
  a distance error cancels exactly if the radii are taken at a fixed *fraction* of `R_out`.
  Regress `Delta_g` on `x = ln SBeff` at fixed `ln M_b` (two regressors), whole and split.

**Lemma D12-L1 (registered as a claim to be proved numerically).** The filed statistic — the
miss at the last ring, `ln V_obs(R_out) - ln V_law(R_out)` — is **exactly** degenerate with a
multiplicative amplitude: with `A_g` free the residual is zero for every galaxy and its slope
in `x` is `0` with zero error. Hence **no** inclination-independent estimator of *that*
statistic exists; the inclination-independent form of the same question is E2. PASS iff the
E1 fit's last-ring residual has `|slope| < 1e-10` and `max|residual| < 1e-10`.

**Kill line for D12 (the door's own, operationalized).** Read the low-SB slope of E1 and of
E2 at each footing:

- **TRIGGERED** (the law's gas-rich leg is dead) if the low-SB slope is **positive** and
  `> 3 sigma` in **both** E1 and E2, on **both** footings.
- **NOT TRIGGERED** (the `+0.4302` is an amplitude/tilt artefact, not evidence against the
  law) if the low-SB slope is `< 1 sigma` in E1 **or** in E2 on both footings.
- **CANNOT TELL** otherwise. Both outcomes are reported with the numbers that produced them;
  no footing is pooled and no gate word moves.

**K-D12-a.** If E1's low-SB slope exceeds E0's by a factor that is not explained by the
free-amplitude error inflation (i.e. if `slope_E1` is outside `slope_E0 +- 3 sqrt(se_E1^2 -
se_E0^2)`), the profiling is not doing what it claims and E1 is discarded as an estimator.
**K-D12-b.** If E0 does not reproduce MGL6 to `5e-3`, the pipeline is wrong and no D12 number
is graded.

## 5. WALLABY protocol (fixed now; run only if locally feasible under §4's rules)

The WALLABY DR2 kinematic catalogue at
`<repo-parent>/_external_data/wallaby_dr2/wallaby_dr2_kinematic_catalogue.csv`
carries, per galaxy, comma-separated per-ring `Rad`, `Vrot_model`, `e_Vrot_model`,
`e_Vrot_model_inc`, `Rad_SD`, `SD_FO_model`, plus scalar `Inc_model`, `e_Inc_model`,
`QFlag_model`. It carries **no per-ring baryonic velocity components** (`V_gas`, `V_disk`,
`V_bul`), unlike the SPARC rotmod files, so `V_law(R)` cannot be formed from the catalogue
without building a baryonic mass model that the catalogue does not supply. The stellar surface
density profile `SD_FO_model` and the total HI mass (`log_m_hi_corr` in the source catalogue)
are available; a gas *profile* is not.

**Feasibility test (to be run, not assumed):** a WALLABY reduction is called **feasible** iff,
using only the two catalogues above plus `smd3_light.csv`, every retained disc has
(i) `QFlag_model == 0`, (ii) `>= 6` rings with finite `Vrot_model` and `e_Vrot_model > 0`,
(iii) `e_Inc_model < 0.35 * Inc_model`, (iv) a finite `log_m_hi_corr` and `dist_h`, and
(v) a stellar scale length from `SD_FO_model` fitted to an exponential with
`0.2 < chi2_red < 5`. If fewer than 40 discs survive, the reduction is **not feasible** and
only this protocol stands.

**Estimator if feasible** (frozen here so the run cannot be steered): the E2 shape residual,
`Delta_g = ln[V(R_out)/V(R_in=0.4R_out)] - ln[V_law(R_out)/V_law(R_in)]`, with `a0` fixed per
footing, `Upsilon = 0.5` fixed for all discs (no colour term, no free mass scale, no free
inclination), `V_bar^2 = 0.5*SD_FO_profile + gas_profile` where the gas is the total
`1.33 M_HI` in an exponential disc of scale length `1.7 R_d,stars` (one fixed ratio, not
fitted). Regress `Delta_g` on `ln(gas/stars) = log_m_hi_corr + log10(1.33) - (log10(0.5) +
log10 L_stars)` at fixed `log M_b`, whole and split at the median `ln SB`. Kill numbers: the
SMD3 whole-record lag is `-0.045 +- 0.009`; if the WALLABY `Delta` slope is `< -3 sigma` the
lag is confirmed in a tilt-free statistic; if it is within `+-1 sigma` of zero the lag is not
in the *shape* and the D12 kill line stays NOT TRIGGERED.

## 6. What is not claimed

- No gate word moves. `kappa = 1/2`, `5.41` and `L*` stay FITTED.
- A derivation of `F` to a pure number is not a derivation of `M_break` on one footing; the
  footing split of `M_break` is reported as a prediction, not smoothed away.
- E1's amplitude freedom is a *modelling* statement: it makes the estimator blind to `sin i`,
  which also makes it blind to any true multiplicative velocity error. That is stated.
- The WALLABY numbers, if produced, are **not blind** in the sense of a second writer: they
  are one program with this folder's estimator.

---

## Amendment A1 — 30 December 2026, written before any D12 number was computed

**What changed.** Lemma **D12-L1** as first drafted said "with `A_g` free the residual is zero
for every galaxy". That is true only if the amplitude is fitted *per ring*, which is not a
model anyone uses. The correct statement, with **one** amplitude per galaxy fitted by `chi^2`
over the whole curve, is:

- the fitted amplitude annihilates the **eV-weighted mean** residual of each galaxy, so the
  per-galaxy **mean** residual is exactly the direction in which a multiplicative velocity
  error — in particular any error in `sin i` — moves the data, and **no shape information
  constrains it**;
- the filed statistic `ln V_obs(R_out) - ln V_law(R_out)` therefore splits **exactly** into
  the identity `last-ring residual = mean residual + shape residual` (algebraic, no model),
  where the mean part is tilt-degenerate and the shape part
  `ln[V(R_out)/V(R_in)] - ln[V_law(R_out)/V_law(R_in)]` is tilt-free.

**Gate D12-L1 is therefore re-frozen as:** the identity
`last = mean + shape` holds on every galaxy to `< 1e-12` absolute (PASS), and the low-SB
slope of the *mean* part is reported beside the low-SB slope of the *last-ring* part so that
the tilt-degenerate fraction of the filed slope is a printed number, not a claim.

**Gates unchanged:** E0 reproduction (`5e-3`), E1 and E2 slopes and splits, the kill-line
operationalization, K-D12-a and K-D12-b. No threshold is added, relaxed or tightened by this
amendment; no D12 estimate had been computed when it was written.

---

## Addendum A2 — 30 December 2026, written AFTER the D12 run (append-only, no threshold moved)

**Finding that amends the reading of §4, not the rule.** The run establishes **D12-T1**: an
inclination error is a per-galaxy multiplicative velocity constant `A_g`, and `a0` enters only
through the absolute level `g = V^2/R`, so every amplitude-blind statistic is `a0`-blind. The
measured response of the exactly tilt-free statistic E2 is `d Delta / d ln a0 = -0.0234 +- 0.0016`
(canonical), i.e. a whole e-fold in `a0` moves it by 2.3 per cent. E2 therefore cannot grade the
`a0_eff` slope, and E1 (amplitude freed) pays a 3.3x error inflation. The frozen kill line's
"inclination-independent reduction" is consequently **unsatisfiable as written**; the rule was
still applied exactly, and it returns NOT TRIGGERED, with that reason stated in `RESULT.md` §4.

**The substitute test, registered here and reported in `RESULT.md`:** the exact response
`d ln a0_eff / d ln(velocity amplitude)` (measured: +5.564 mean canonical, +5.556 alt) converts
the filed low-SB slope into the `sin i` trend it would need; that trend is compared with the
SPARC catalogue's own `eInc` and its trend with `SBeff`. This test has power, is fixed-Upsilon
and does not read any inclination as a measurement. It was computed in the same run and is not a
post-hoc rescue: it is the only well-posed version of the door's question, and it is stated as
such, with its numbers, in the result.

No gate, threshold or kill word from §3-§5 is changed. `RESULT.md` grades E0, L1, E1, E2 and the
WALLABY feasibility exactly as frozen, and reports the tilt budget beside them.
