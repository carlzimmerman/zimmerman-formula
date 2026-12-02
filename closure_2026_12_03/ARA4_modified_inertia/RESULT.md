# ARA4 result — the modified-inertia family on the bare law

**Family DEAD: killed by gate L1 (lensing consistent with dynamics). In every modified-inertia formulation in print the
metric stays sourced by baryons and light has no inertia to modify, so lensing mass = baryonic mass while dynamical mass =
nu x baryonic mass; the record's own committed calculation puts clusters at M_dyn/M_lens = 6.44 against an observed
1.0-1.3 (about 21 sigma). Gates C (same number) and A (no covariant LOCAL action: Milgrom's 1994 theorem forces time
nonlocality) also FAIL. The Solar System gates S1-S3 PASS by hundreds of orders of magnitude.**

> The Gaia DR4 wide-binary fit carried NO registered label when this was written (gamma-hat 1.1375 +- 0.0475 canonical,
> 1.1575 +- 0.0487 alt, 7,416 pairs, statistical error only; contamination can only raise the ratio). Row W is NOT
> EVALUATED by rule; the distances below are arithmetic, not support. kappa = 1/2 FITTED; footings never pooled; rule 6
> stays ADOPTED; form B stays the form the record closes on; this lane adopts nothing.

Criteria: `FROZEN_CRITERIA.md` (commit 071a5c1e27, committed alone before any derivation). No departures. Record quotes
are pinned at commit 8e9cb98433. Computation: `ara4_compute.py` -> `ara4_compute.out` (all checks pass, exit 0); twins
`ara4_compute_TWIN_T{1,2,3}.out` (each CAUGHT).

## Formulations examined

- **F1 — instantaneous algebraic MI** (the record's Route A per-star prescription behind Amendment 8's 1.1582):
  mu(|a|/a0) a = g_N with g_N the body's TOTAL Newtonian field, external field included; hence a = nu(|g_N|/a0) g_N.
  An equation of motion, not an action.
- **F2 — Milgrom 2022 time-nonlocal MI** (PRD 106, 064060, arXiv:2208.07073): m a(omega) I[{r}, omega, a0] = F(omega)
  in Fourier space, Galilean invariant, absolute inertial frame, no action ("not necessarily governed by an action");
  external field enters as mu(theta <a_ex>/a0) with theta >= 1 a free function "of the order of a few". READ (HTML text
  to about 80 % of the paper, by a look-up agent; the conclusions section was summary only).
- **F3 — the record's own covariant MI action v1-v11** (dS-Unruh MI, S_matter = -1/2 Int sqrt(-g) rho_m [s u^mu K(Box_u/a0^2) u_mu],
  `PREREGISTRATION_DR4.md:75`; STANDING.md:564). K is a non-analytic function (K ~ sqrt z) of the worldline operator
  Box_u, so it is nonlocal in proper time; and the record proved the law is not the Euler-Lagrange equation of any
  fixed-kernel action across four families (STANDING.md:1310-1317).
- McCulloch-type (quantised inertia) and Unruh-type heuristics: no equations of motion beyond an interpolating function
  for circular orbits were found in print; not a separate formulation (PROVISIONAL — not read tonight).

## 1. The record: what Route A assumed, where 1.1582 and 1.09 came from, why MI was superseded

- **1.09 / band 1.05-1.10** (16 July, `PREREGISTRATION_DR4.md:30, 126`): the "per-star MI-EFE prescription" with the
  then kernel nu = sqrt(1 + 1/y) (alpha = 1); dynamical asymptote 1.1015 (magnitude convention), observable-diluted edge
  1.0508; flagged at the time as "a prescription, not a completion" (`:131-133`). Re-derived 30 July as 1.0799
  (`:162-164`), then 1.0246 and 1.0310 under alpha = 2 (`:224-232, 311, 438`).
- **Gate fork** (`:75-89`): Amendment 1 registered a "GATED" MI branch at 1.0004-1.0006 from a frequency gate
  G = 1/(1 + i omega/omega_c); its basis was **withdrawn** (`:475-486`: the eigenvector identity was "FALSE AS STATED",
  the time leg was never formed) and the dead-zone prediction withdrawn (`:522`).
- **Amendment 8, Route A** (`:705-777`): the power-law kernels failed the Solar System (alpha = 1 at 1279x the Earth/Mars
  bound; alpha = 2 at 8.5x / 12.4x via the Sun's Jupiter reflex at about 2233 a0), so the kernel became
  nu = 1/(1 - e^-sqrt y). Route A ASSUMED F1: the per-star law on the total acceleration, with the closure-inverted
  Newtonian external field y_extN, linear response eigenvalues gamma_par^2 = d(nu y)/dy along the field and
  gamma_perp^2 = nu across it, and gamma_v = sqrt((gamma_par^2 + 2 gamma_perp^2)/3) (radial convention) or the isotropic
  mean of |a_rel|/g_N (magnitude convention) (`real_research/reviews/mi_route_a_wb_gamma_v_2026.py:19, 185-204`).
  Point 1.1582 = canonical footing, primary field; range 1.1311-1.1964 over both footings and both fields.
- **Why superseded** (Amendment 9(a), `PREREGISTRATION_DR4.md:833-840`): "Modified inertia requires the metric to stay
  baryon-sourced, and photons have no rest mass to modify. It therefore predicts M_dyn/M_lens = 1/f_bar ≈ 6.44 in
  clusters against an observed 1.0–1.3: ≈21.2σ" ... "MI-as-fundamental is closed." Source calculation
  `real_research/reviews/mi_lensing_axis_2026.py:1-24`. Rescues closed in the same place: enhancement in both metric and
  inertia gives a = nu^2 g_bar; the Randers-Finsler null cone degenerates at mu = 1/2. STANDING.md:389 and :399 carry
  the same ("Modified inertia: lensing-dead at ~20σ"; arm is modified gravity since 2026-08-08). The completion v10
  says of itself that the static limit "fails ... lensing as modified inertia" (STANDING.md:111).
- **Other MI work in the record, and its fate:** the MI action v1-v11 (published; the law is not its EL equation,
  STANDING.md:1310-1317); Milgrom-2022 theta route to the planetary anomaly (closed, three grounds, STANDING.md:1153);
  MI on the cosmological background (structurally impossible, Thm 4, STANDING.md:1161); dwarf-spheroidal sigma door
  (headline retracted, weaker tau_mem-conditional door survives, `real_research/reviews/DWARF_SIGMA_MI_DOOR_2026.md`);
  off-circular completion (omega_c free, `MI_OFFCIRCULAR_COMPLETION_2026.md`); rotation-curve dipole from the derived EFE
  (STANDING.md:1131, an MI-favourable observable, never scored); "pure MI predicts zero directional asymmetry" withdrawn
  as wrong (STANDING.md:1430).

## 2. Gate table

| gate | word | number / calculation | source |
|---|---|---|---|
| W | **NOT EVALUATED** (rule) | F1 on Amendment 8's definitions, re-derived by independent code to 1e-5 of every committed corner: canonical 1.15820 rad / 1.16166 mag (primary field), 1.13107 / 1.13393 (alt field); alt footing 1.19640 / 1.20069 (primary), 1.16431 / 1.16791 (alt field). Fit minus prediction in fit errors, own footing, primary field: canonical -0.44 (rad) / -0.51 (mag); alt **-0.80 / -0.89**. Alt field: +0.14 / +0.08 canonical, -0.14 / -0.21 alt. Against the superseded 1.09 point: +1.00 canonical, +1.39 alt. F2: no number (theta free); illustration 1/mu(theta x_ext): theta = 1, 2, 3 gives 1.214, 1.097, 1.057 canonical (PROVISIONAL). | `ara4_compute.out` W blocks |
| S1 | **PASSES** | MI leaves the metric GR: gamma = beta = 1 exactly in every formulation. | definition of MI; `mi_lensing_axis_2026.py:15-18` |
| S2 | **PASSES** | F1 anomalous acceleration (nu-1)\|g\|: Mars 10^-2271 / 10^-2067, Saturn 10^-365 / 10^-333, the Sun (Jupiter reflex, y = 2231 / 1848) 10^-27.2 / 10^-25.4 m/s^2 (canonical / alt), both external fields; bounds 1.4e-15 / 7.0e-15. F2's argument a_in + theta a_ex >= F1's minimum, so F2 is bounded by the same rows. | `ara4_compute.out` S2/S3 block |
| S3 | **PASSES** | No phantom density in MI; anomalous tidal gradient <= da/r: worst 10^-344.7 s^-2 (Saturn, alt) against 5.2e-27. The Galactic field (y_ext about 1.9) enters each body's argument only added to the Sun's field, which dominates by 10^5-10^7. | same |
| S4 | **NOT EVALUATED** | no covariant completion to compute alpha1, alpha2 in; record's nearest: alpha2^MI ~ 1e-13 for the old v-series action (STANDING.md:1443). | — |
| R | **NOT EVALUATED** | Circular orbits: a = nu(g_N/a0) g_N exactly (Milgrom 1994, READ abstract and Sec. III; Milgrom 2022 Eq. 29, READ). No committed, labelled SPARC score for this kernel at the framework a0 on both footings (as ARA2 row R). Nearest: SPARC discs prefer the algebraic relation to the MG disc field (STANDING.md:389, f26). | ARA2 constraint_table.json row R |
| N | **NOT EVALUATED** | F1: non-circular orbits feel the instantaneous nu; F2: orbits with several frequencies are "not obviously solvable", Kepler's second law fails (READ); record: off-circular completion leaves omega_c free; dwarf sigma door weak and conditional. No scored data row. | §1 |
| L1 | **FAILS** | Metric baryon-sourced, light on null geodesics of it: M_lens = M_bar, M_dyn = nu M_bar. Clusters 6.44 vs 1.0-1.3 (about 21 sigma). No relativistic MI in print modifies the photon sector (Milgrom 2022 footnote: a relativistic version will probably have to modify all parts of the action, READ). | `PREREGISTRATION_DR4.md:833-840`; `mi_lensing_axis_2026.py` |
| L2 | **NOT EVALUATED** | Galaxy-galaxy lensing: L1's structural result says lensing = baryons; the KiDS-1000 lensing RAR (Brouwer et al. 2021) is not read tonight (PROVISIONAL), no committed MI-specific score. | — |
| C | **FAILS** | M_dyn/M_lens = 6.44 vs 1.0-1.3, 21.2 sigma (4.2 sigma on a fivefold systematic). | `PREREGISTRATION_DR4.md:835-836` |
| G | **NOT EVALUATED** | no covariant completion; in F1/F2 the metric is GR, so gravitational waves would move at c, but nothing is derived from an action. | — |
| A | **FAILS** | Milgrom 1994: a Galilean-invariant kinetic action with the Newtonian and MOND limits "must be time-non-local", and is not even "a limit of a sequence of local, higher-derivative theories" (READ, arXiv:astro-ph/9303012 abstract and Sec. III). Milgrom 2022/2023: no action for the models (READ). Record: its covariant MI action has K(Box_u), non-analytic, nonlocal in proper time, and the law is not its EL equation (STANDING.md:1310-1317). Nothing local could be written tonight that the theorem allows. | — |
| H1 / H2 | **NOT EVALUATED** | no local action. | — |
| E | **FAILS** for F1; F2 conditional | F1: m_i a_i = nu_i F_i with F_ij = -F_ji gives Sum m_i a_i = Sum nu_i F_i != 0 when the nu_i differ, so total momentum is not conserved (two-line algebra). F2: total momentum conserved; energy if forces derive from potentials; angular momentum if forces are central; all defined nonlocally (READ, Sec. II). | algebra; arXiv:2208.07073 |
| B | **NOT EVALUATED** | record: MI cannot act on the comoving background (Thm 4, STANDING.md:1161); peaks need a cold component either way (ARA2 row B). | — |

Verdict rule (frozen): a formulation is DEAD iff S1, S2, S3, L1, C or A FAILS. F1, F2 and F3 all fail L1 and A; F1 and F2
fail C (F3 has the same metric). Family DEAD; first killing gate in the frozen order: **L1**.

## 3. Information only (no word)

- F1 predicts perpendicular pairs boosted more than parallel: gamma_par 1.038 / gamma_perp 1.214 (canonical, primary).
  DR4's pipeline split reads gamma_par 1.0100 +- 0.0587, gamma_perp 1.2175 +- 0.0662 (canonical), but DR4AN1 found the
  split NOT SPECIFIC TO THE FIELD DIRECTION (`closure_2026_12_02/DR4AN1_split_direction_null/RESULT.md`), and the
  pipeline's split axis is not checked here to be the eigen-axis of F1. Not scored.
- The caller's "-0.01 alt" distance uses the canonical corner 1.1582 against the alt fit; on the alt footing's own
  corner it is -0.80 (radial) / -0.89 (magnitude). Footings are not to be crossed.
- Solar-System safety of MI with this kernel is real and large: no phantom halo exists, and the exponential kernel's
  residual at the Sun's own acceleration is 10^-20.5. The family dies on light, not on planets.

## 4. Checks and twins

- SI: a0 two ways (kappa c sqrt(G rho) and c^2 sqrt(Lambda/32 pi) / c H0 / sqrt(32 pi/3)), agree to 1e-12, round to the
  frozen values; log10(nu-1) by mpmath and by the closed asymptote, agree on every row; gamma_v corners re-derived by
  independent code (mpmath findroot inversion, numerical derivative, quadrature) and matched to the committed
  `mi_route_a_wb_gamma_v_2026.py` corners within 1e-5; every distance computed in exact rationals and in floats.
- T1 (MI factor of the external field alone): S2 and S3 flip to FAILS (worst 10^-3.0 m/s^2) — CAUGHT.
- T2 (simple kernel, power-law approach to Newton): S2 FAILS (10^-9.95 m/s^2 vs 1.4e-15) — CAUGHT.
- T3 (footing swap in W): the alt distance no longer equals the independent closed value — CAUGHT.

## 5. Unverified

- Milgrom 2022's conclusions section and Milgrom 2023 (arXiv:2310.14334) past about 40 % of the text were read only as a
  tool summary; McCulloch / Unruh-type proposals were not read. Brouwer et al. 2021 not read tonight.
- The 21.2 sigma cluster number is the record's (`mi_lensing_axis_2026.py`), not re-computed here.
- S3's bound uses da/r as the tidal scale, an upper estimate; the margin is more than 300 orders of magnitude.
- A hybrid that puts the enhancement in the light cone only (a disformal metric for photons, the record's v7-v10
  "disformal lensing construction") is a metric modification, so it leaves this family; the record says it fails as
  modified inertia (STANDING.md:111). Not re-examined tonight.
