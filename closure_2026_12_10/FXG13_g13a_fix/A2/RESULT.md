# FXG13 A2: Model U on clusters, and the G11a-G13a link

**Verdict.** On ZN4's own chain, Model U **SUPPLIES** G13a's line on both footings, in all four cells: G-OUT-M3 has
|Z| <= 2. But U **BREAKS OTHER KEYS AND X-COP**:
- canonical keeps 9 of 15 keys (base 12), alt keeps 7 and 6;
- X-COP fails on both footings (mean +0.19 / +0.13; base +0.013).

Information only: this adopts nothing and changes no gate word. The card stays at 10 / 4 / 2 / 1.
- kappa = 1/2, 5.41 and L* are FITTED. Footings are never pooled.
- Frozen criteria: `FROZEN_CRITERIA.md`, committed alone first.
- Departures D1 and D2 are in `DEPARTURES.md`.
- Carl's decision (2026-12-10): find one derived quantity linking G11a and G13a; the data decide; Lean certifies.

Model U is the law's phantom mass out to turnaround, then flat: C_U(r) = M_b,t Mph(min(r, r_ta)/r_M), with
Mph(x) = sqrt(1/4 + x^2) - 1/2 and r_M = sqrt(G M_b,t / a0). It adds no new number.

## 1. G13a and the 15 keys on ZN4's chain (`fxg13a2.json`, `run_main.txt`)

G-OUT-M3 Z values (h 0.672 / 0.686):

| footing | f* | base | U |
|---|---|---|---|
| canonical | 0.034 | +4.408 / +4.074 | **+0.584 / +0.274** |
| canonical | 0.0615 | +4.130 / +3.809 | **+0.395 / +0.092** |
| alt | 0.034 | +4.407 / +4.070 | **-0.716 / -0.974** |
| alt | 0.0615 | +4.129 / +3.805 | **-0.925 / -1.175** |

- **The G13a line passes on both footings at both f\*.** Lean: `g13a_line_passes_*`.
- **Other keys (OTA1's word): OTHER KEYS BROKEN.** These keys pass in the base and fail under U:
  - canonical (both f*): G-MID-b, G-OUT-M2, G-OUT-T1, G-OUT-T2, G-OUT-all;
  - alt adds G-MID-T1 and G-OUT-M1, and at f* 0.0615 G-OUT-T3.
- **Keys that move in:** G-OUT-M3 and G-MID-T3.
- **G-OUT-Mall** fails in both runs, but flips sign: +3.36 becomes -2.78 canonical and -4.02 alt, an overshoot.
- **How the broken keys fail.**
  - The outer keys overshoot (Z < -2): G-OUT-all -3.60 / -4.47; G-OUT-M2 -3.13 / -4.01; G-OUT-T1, G-OUT-T2 and alt's
    G-OUT-M1 sit at -2.3 to -3.1 (h 0.672, canonical / alt). U lifts the lower-mass terciles more than the M3 tercile.
  - G-MID-b falls short: +2.70 / +2.60, against +1.07 in the base.
- **X-COP: FAILS** on both footings. Mean +0.192 / +0.134 and rms 0.209 / 0.156, against the line |mean| <= 0.05 and
  rms <= 0.10. The base passes at +0.0129 / 0.0750 (Lean: `xcop_fails_*`).

## 2. The key question: does the cluster value supply, overshoot, or fall short?

**In charge it overshoots about 4×. In shear it supplies.**

| | canonical | alt |
|---|---|---|
| lambda_U = C_U(r_ta) / chain record cold, KiDS median (16-84) | 5.08 (4.05-6.65) | 5.60 (4.47-7.32) |
| FXG11's `u_cold_over_record_from_rta` = Mph(x_ta)/5.41, KiDS median | 3.68 | 4.06 |
| the same, X-COP median | 3.05 | 3.36 |
| the chain's own record cold at r_ta, per baryon | 3.79 | 3.79 |
| x_ta median | 20.4 | 22.4 |
| f_c, cold share of the G-OUT-M3 band | 0.832 | 0.832 |
| lambda_req = 1 + (L_req - 1)/f_c, ZN4 / counted-once | 1.33 / 1.21 | 1.30 / 1.17 |
| kappa_U, the band's cold ratio | 1.52 / 1.55 | 1.70 / 1.72 |
| L_U, the achieved lift (h 0.672 / 0.686) | 1.433 / 1.453 | 1.580 / 1.602 |
| L_req, ZN4 (|Z| = 2 bottom) / window top | 1.273 / 1.726 | 1.273 / 1.724 |

- **The charge factor at r_ta overshoots the demand about 4×.** lambda_U is about 5 against lambda_req of about 1.3
  (`charge_factor_overshoots_*`).
- **The band lift lands inside the window**, above the centre-line demand and below the top (`lift_inside_window_*`).
  - Canonical sits near the centre of the window.
  - Alt sits nearer the bottom (Z about -1).
- **Why they differ.** U's mass grows as M ∝ r (Mph(x) ≈ x for x ≫ 1, `mph_bounds`), so most of its excess lies beyond
  the outer band's reach.
  - **MUTATE M1** (cap at r_ta/2) moves G-OUT-M3 only from +0.584 to +0.482. The outer band reads U's inner isothermal
    shape, not its total at r_ta.
  - So the cluster value of Mph(x_ta) is not what sets the lift. The link runs through the shape Mph(x) ≈ x, which is
    the same at every mass.
- **The decomposition is approximate.** L = 1 + f_c(kappa - 1) is the Lean identity `lift_identity` for a band that is
  linear in the cold mass. The chain's band is linear only to about 0.5%: an added control, L(×2) - 1 - f_c, reads
  +4.8e-3 against my 1e-3 and **FAILS** (D1). So f_c, kappa and lambda_req carry about 0.5% systematics. The words use
  the chain's direct Z and do not depend on it.
- **The cross-check `u_share_scaled` (0.59 / 0.65) does not extrapolate.** It divides by the galaxy regions' X (59.5
  per baryon), not by the clusters' record charge.

## 3. The one quantity across masses (`fxg13a2_curve.png`, frozen; `fxg13a2_curve_abs.png`, information, D2)

- **Ratio units (frozen plot).** Mph(x_ta) over each host's record charge jumps between the harnesses: about 0.8 at
  log M_b 13 on the galaxy-region curve, against about 5 for the clusters. The jump is in the record's denominators,
  not in U: galaxy regions carry X = 59.5 per baryon, and ZN4's cluster chain carries 3.79.
- **Absolute units (information plot).** U's quantity, Mph(x_ta) per baryon, is one continuous falling curve:
  - groups: 137 / 112 / 103 / 95 at the four bins;
  - KiDS clusters: median 19.9 canonical / 21.9 alt;
  - X-COP: about 12-17.
- **G11a demand, (1 + q) X:** 179 / 107 / 104 / 100. Bins 2-4 match U within 5% (`g11a_bin2-4_matched`, canonical);
  bin 1 is short by 24%.
- **G13a demand:** a uniform-factor equivalent of 5.0 per baryon (window top 7.1). U's 20 per baryon at r_ta
  overshoots it in charge, yet supplies it in shear (section 2).

## 4. Beside: the counted-once harness (`mc_g13a.dsig_M`, FXG11 A2's lines)

| | canonical (h0672) | alt (h0686) |
|---|---|---|
| outer lift | +22.0% | +34.9% |
| G-OUT-M3 Z | +4.41 → +2.47 (short by 0.47) | +4.07 → +1.15 |
| G-MID-T3 Z | +0.27 | -0.24 |
| Mph(x_ta)/5.41 median (109 clusters) | 2.93 | 3.26 |

- These reproduce FXG11 A2's printed lines exactly (its `run_a2.txt`, origin caded63ce0).
- **Why they differ from mine.** mc_g13a's record cold is S1 = 5.41 × the C* baryons cut at 3 Mpc. ZN4's chain holds
  3.79 M_b,t at r_ta on ZN3's zoom shape, with its own baryons and r_ta. U's ratio over the record is therefore 2.9
  there and 5.1 here, and the relative lift is taken against a different record ESD. The 109 M3-tercile clusters also
  carry mc_g13a's band weights.
- The ledger's G13a line is ZN4's chain (GTL1 LEDGER G13a, OTA1 criteria line 27), so section 1 governs. On it,
  canonical passes; on mc_g13a, canonical is 0.47 short.

## 5. The outside tension claim: what it is, and why U escapes it

- **What A_charge is.** The claim "G13a <= 0.5236 < G11a's 2" (ONESHOT, from G13A_CONV and G11R2) is on A_charge: the
  amplitude of a **compensated** redistribution, a unit lobe in [r1, r2] minus the same mass in [r2, rc] (JLS1
  `redistribution`, shape T in r_ta units).
  - It has one A for every mass, and the total charge stays at the record's.
  - 0.5236 is the tightest cluster's cold-density non-negativity cap (G13A_CONV beta_tail; K0 there reproduces it
    exactly).
  - 2 is G11R2's measured group demand.
- **The no-go, certified.** For the class {compensated (net charge zero at r ≥ rc), one mass-independent amplitude,
  the non-negativity cap}, no member passes both: [0.3966, 0.5236] ∩ [2, ∞) = ∅. Lean: `compensated_zero`
  (`frac_one`) and `windows_disjoint`.
  - The peer's first question asked between "fixed enclosed mass" and "mass-independent amplitude". It is both
    together: a fixed total and one amplitude.
- **Model U is outside the class on both counts.**
  - It is not compensated: its charge factor at r_ta is not 1 (about 1.6-2.3 X in the groups, about 4-5 times the
    record in the clusters).
  - Its factor falls with mass.
  - The no-go does not reach it, and the grade above shows U does move G-OUT-M3 into the window.
- **On the common axis.** On the plot's charge-factor axis the whole A_charge class sits at exactly 1. Its 0.5236 and
  2 are positions on a separate moved-fraction axis, drawn as an annotation on the line y = 1.

## 6. Controls and MUTATE

- **K0.**
  - FXG11's function reproduces 2.3194 / 1.8765 / 1.7372 / 1.6083 canonical (alt 2.5502 / 2.0633 / 1.9103 / 1.7685).
  - The chain base reproduces +4.408134 / +4.073681 to 1e-6, and X-COP +0.0129 / 0.0750.
- **K1.**
  - The identity mode reproduces the base exactly (max dZ 0).
  - C_U(r_ta) = M_b,t Mph(x_ta) to 0 relative error.
  - Band linearity FAILS at 4.8e-3 (added control, D1).
- **Totals.** 9 of 10 checks pass in the main run; MUTATE 6 of 6.
- **MUTATE M1** (x_ta halved): the numbers change (M3 +0.482 / +0.167 canonical; X-COP still fails). It bites
  weakly; see section 2.
- **M2:** the Lean twin with `mph_bounds`' upper bound flipped to x - 1 fails to build (exit 1).
- **Lean:** `FXG13A2.lean` builds with exit 0, standard axioms (propext, Classical.choice, Quot.sound; `decide`
  theorems none) and zero sorry.
- **Memory.** The parent process peaked at 0.61 GB (`/usr/bin/time -l`, MUTATE). The chain workers are subprocesses
  run one at a time, and their RSS is not in that figure.

## 7. Where this leaves the link

- **One derived quantity does carry both rows, in the sense the brief asked.** The law's own phantom mass Mph,
  unscaled to turnaround:
  - matches G11a's per-bin demand within 5% in bins 2-4;
  - moves G13a's line into its window on ZN4's chain on both footings.
- **It does not keep the rest.**
  - On G11a's registered cell it FAILS: chi2 128.9 / 96.3 against the record 199.1 / 195.8, better than the record
    but not passing (FXG11 A2).
  - On clusters it overshoots G-OUT-Mall, the lower-mass terciles and X-COP.
  - On the counted-once harness the canonical G13a line stays 0.47 short.
- **The open item.** U's isothermal envelope lifts the low-mass clusters and X-COP's inner-outer balance too much.
  What is needed is the mass-dependence inside the cluster sample, not the turnaround total.

## 8. Files and how to rerun

- `fxg13a2.py`: run as `nice -n 15 python3 -I -B fxg13a2.py`, or with `MUTATE`; it takes about 340 s.
- `fxg13a2_abs_plot.py`: reads the json only.
- `fxg13a2_make_lean.py` writes `FXG13A2.lean` and `FXG13A2_MUTATE.lean`. Build with `lake env lean <path>` from
  `fable_independent_2026/lean_2026`; this needs no lakefile change.
- Outputs: `fxg13a2.json` / `.out`, `fxg13a2_MUTATE.*`, `fxg13a2_curve.png`, `fxg13a2_curve_abs.png`,
  `fxg13a2_abs_plot.json`, `run_*.txt`, `*_lean.out`.
- Read-only inputs: FXG11's `fxg11_u.py` (sha 8c3932c3), OTA1's driver (ZN4's chain), JLS1 `jls1_core` / mc_g13a.
