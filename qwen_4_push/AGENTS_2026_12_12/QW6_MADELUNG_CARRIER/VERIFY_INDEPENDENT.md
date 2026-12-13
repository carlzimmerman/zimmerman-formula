# QW6_MADELUNG_CARRIER · INDEPENDENT VERIFICATION (not the lane report)

Independent checks of the frozen criteria (`FROZEN_CRITERIA.md`, commit `912110c16f`) and of the
numbers committed under `scripts/` and `N1_T*.out`, run by a second agent in the same folder.
Every number below was recomputed from the record files by the scripts in `verify/`
(`verify_t1t2.py`, `verify_mw.py`, `verify_t4.py`) — not copied from the lane's outputs — except
the lane's own T2 (not yet committed at verification time; the `T2` section below is mine).
Read-only; no network; footings never pooled; adopts nothing; changes no gate word.

## 1. What was checked, and what was found

| check | my independent result | lane's artifact | status |
|---|---|---|---|
| T1a Madelung split | continuity residual `rho_t + div(rho grad th) - 2 rho·Im = 0`; inertia residual `th_t + |grad th|^2/2 + mu_eff^2 + Q + Re = 0`; `dP/drho - mu_eff^2 = 0`; both literal sympy zeros | T1a literal zero | **VERIFIED** |
| T1b strict F[C,Q] under mu -> mu_eff | kinetic term `= 2 pi rho_* C_r/(M mu0^2)` (linear: total derivative); EL `= -W'(p)`, so `p = 0`, `C = Q` | same conclusion | **VERIFIED** |
| T1d R_core exponent | `R_core = pi/mu_eff ∝ rho_c^(-1/2)`; the brief's `-1/4` needs `p = 3/4`, which is a `|psi|` weight, and its stiff exponent `-4.5` gives `R(3e8) = 1.29e-5` — that branch **passes** BBN, so `-1/4` is not BBN-forbidden, only not the canonical Madelung weight | same (DEPARTURES D1) | **VERIFIED (corrected: `-1/4` is not BBN-killed)** |
| T1c OSP2 key | `rho_c` site intervals: forest `[6.13e-26, 1.45e-25]`, KiDS wells `[6.42e-21, 7.22e-21]` kg/m^3, gap `4.645` dex -> the two populations do NOT share `rho_c` -> **NOT CLOSED** (outside OSP2's `rho_b`/`(rho_b,n)` class). But the well-side stiffness is `mu_eff ≈ 3.33e5/Mpc` against OSP2's `<= 1.00/Mpc` bound: violated by `5.41` decades (the record's constant `mu0` already violates it by `2.30`), i.e. the carrier is switched off in galaxies | NOT CLOSED; well bound violated | **VERIFIED (both the escape and its price)** |
| T2 BBN with `mu_eff(a) = mu0 a^-3/2` | `Omega_stiff,0 = 6.852053366514e-14`, `R_0 = 7.441845064433e-10`, `R(3e8) = 2.480615013209e-18`, `Delta N_eff = 1.847860892216e-17`; `R(z_rec) = 6.825e-13`, `R(z_eq) = 2.173e-13`; max `R` at `z=0` | lane `N1_T2_BBN.out`: same to the printed digits | **PASS (both paths)** |
| T3 N-a MW fixed point | converged (damped Picard, `w=0.6`, 14 it, rel `1.2e-6`, nonlinear residual `3.9e-6`): `mu_eff/mu0(R_sun,0) = 1161.3` (`lambda_eff = 4.3` pc), `mu_eff/mu0(2.3 kpc) = 1948`; `q_rho = 0.0932`, `K_z = 90.96` (11.16 err), `V_c = 214.4`, `M80 = 5.720e11`, `A* = 1.1345` | `q_rho 0.0932`, `K_z 90.96`, `V_c 214.4`, `4.3` pc (canonical); alt `0.0895 / 95.32 / 219.4` | **VERIFIED to the printed digits** |
| T3 N-a operator | my finite-volume operator equals `axi2d_common.smooth` at constant `mu` to `0.0`; the unit conversion `1 Msun/kpc^3 = 6.769642e-29 kg/m^3` (`rho_c0 = 33.557 Msun/kpc^3`) is the one the lane prints | lane line 9 | **VERIFIED** |
| T3 N-b | **the outer self-consistency `rho_* = rho_c(R_sun)` does NOT converge**: my damped run jumps `5.62e7 -> 1.95e4 -> 3.48e7 -> 2.61e5` (rel `1.0 / 1.8e3 / 0.99`); a 3-step snapshot gives `q_rho 0.9138`, `V_c 178.1`, `M80 -8.2 sigma`, `A* 3.12`, the lane's 6-step snapshot `0.3141` (canonical). The N-b numbers are snapshots of an oscillating map, not a fixed point | lane N-b `0.3141 / 0.2789` | **DEPARTURE: N-b non-convergent; no word may rest on it** |
| T4 SPARC baseline | binned RAR (committed export, 30 log bins, `>=5` points, median): `rms = 0.0560` dex (28 bins), inside the line `0.0660`; PD1's `0.0563/0.0558` quoted beside | lane's per-galaxy grader prints baseline `0.0713` > `0.0660`; the revised output grades only its *shift* `-1.197e-3 / -3.108e-3` | **MY STATISTIC PASSES the record line; the lane's grader does not reproduce it (DEPARTURES D6)** |
| T4 HUD retention | record bootstrap (seed 11, the join's own `sigma`, 4000 draws) reproduces `-0.284864 / -0.322896` exactly; at `rho_* = rho_c0` the N1 shift is **`0.0000`** on both footings (carrier off); scan: `+0.062` at `1e4 rho_c0`, `+0.142` at `2e4`, `+0.210` at `3e4`, `+0.297` at `5e4`; AGC 114905 (`V=23 km/s`, `r_t=3.22 kpc`) `-0.6581 -> -0.6581` at the primary, `-0.4803` at `2e4` | lane: `0.0000` at N-a; `+0.517` at its N-b snapshot (endpoint `+0.2321`, **past** the `-0.10` line); AGC row uses `Vflat_law = 76.93` (a W50), not `V ~ 23` | **N-a zero shift VERIFIED; the lane's N-b "PASS" is an overshoot at a non-convergent rho_*; AGC row mis-parameterised** |
| T4 cross-sector | the `rho_*` that lifts the HUD endpoint by `+0.15` is `~2.2e4 rho_c0`; at it SPARC rms `0.079` (R=10 kpc proxy) to `0.16` (R=5 kpc), both `> 0.0660`, and the MW `mu_eff/mu0 ~ 8-10` -> `q_rho ~ 0.2`, `K_z ~ 7-9` errors | lane: at its `1.71e-23` kg/m^3 crossing, MW `q_rho 0.2801`, `K_z 7.10` errors; SPARC shift not evaluated at that rho_* | **same structure, independently confirmed: no single rho_* passes T3 and T4** |
| Controls & twins | `twins/controls/check_n1.py` (final, 19:33): **21/21 PASS** — C0a `R(3e8) = 6.697661e7` (BBN blow-up compiles), C0b `|p|max 12.6665` at `2.2673 kpc`, C0c `q_rho 0.668248 / K_z 68.6772 / V_c 196.5064`, C1-C6; `twins/run_twins.py`: **4/4 fail as required**, exit 0 | lane: same (`controls.out` 21/21, `twins.out` 4/4) | **VERIFIED (final state; my 19:22 run gave 16/21 before the C1/C4/C5 fix)** |

## 2. Defects found in the lane's T4 / controls artifacts

1. **Controls: PASS in the final state (21/21), after a fix.** My run at 19:22 gave 16/21
   (`C1` `dF/deps` not decreasing, `C5` both footings median `-0.394479 / -0.432801` against the
   record `-0.422100 / -0.459000`, `C4` both footings comparing a 60-galaxy subsample to the lane's
   175-galaxy value). The lane fixed `C1` (normalised `|dF/deps|/F`, at the quadrature floor),
   `C5` (data median instead of bootstrap median) and `C4` (same-subsample comparison) at 19:33;
   the committed `twins/controls/controls.out` is **21/21 PASS**, exit 0. The earlier 16/21 is a
   run-history item, not a live defect.
2. **The 1D SPARC solver shifts the baseline by `+0.0447` dex even though the text says
   `rho_c = rho_ph` to machine level.** The two statements are inconsistent: if `rho_c = rho_ph`
   the shift is zero. The `+0.0447` is a solver artefact (boundary/source normalisation), not N1.
   The revised `N1_T4_SPARC_HUD.out` now quotes the differential shift `-1.197e-3 / -3.108e-3`,
   which is consistent with `rho_c ≈ rho_ph`; the earlier artefact is retained in the run history.
3. **The SPARC grader's baseline is `0.0713 > 0.0660`.** The lane's own frozen T4 gate is
   `rms <= 0.0660`; its grader fails that line with the *record's law* (no N1). The report
   acknowledges this (DEPARTURES D6) and grades only the shift. My binned RAR statistic (the
   committed export, 30 bins) gives `0.0560 <= 0.0660`, so the record's SPARC reading stands and
   N1 is invisible in SPARC — the stronger statement the report should quote beside its own.
4. **AGC 114905 uses `Vflat_law = 76.93 km/s`** — the FRD1 table's predicted **W50**, not the
   circular speed (~23 km/s, FRD1 §"AGC 114905"). With `V = 23` and `r_t = 3.22` kpc the
   object's `mu_eff/mu0 = 591` (not `328`) and `f_ret = 1.0000` (same conclusion, different
   numbers).
5. **The N-b HUD "PASS" overshoots the line**: endpoint `+0.2321` is `0.33` dex *past* `-0.10`;
   a model that over-suppresses the HUDs is not a fix. It also rests on the non-convergent T3 N-b
   `rho_* = 9.68e-22` kg/m^3 (the report's D5 acknowledges the divergence but still quotes the
   snapshot's `q_rho 0.3141` in the T3 table).
6. **T2's z = 0 constraint.** `REPORT.md` §3 says "BBN constrains `rho_*/rho_c0 <= 5.4117e15`"; the
   binding epoch is `z = 0`, where `R = R_0 (rho_*/rho_c0) <= R_max` gives `rho_*/rho_c0 <= 1.8e7`
   (`5.4e15` is the weaker `z = 3e8` row). The quoted N-b value `4.26e5` is below both, so no number
   moves; the constraint's binding epoch is mis-stated.
7. **T1's `p = 3/4` sentence.** An earlier T1 capture said the `-1/4` branch is "a kill" at BBN; the
   computed p-ladder (`R(3e8) = 1.288965e-5`) shows `p = 3/4` **passes**. The report and DEPARTURES
   D1 carry the corrected statement; the old sentence is retained in the earlier capture's history
   only. Flagged so the `-1/4` branch is not quoted as BBN-killed.

None of these changes the lane's overall direction: the primary reading N-a is verified, and the
primary T3 kill (`q_rho < 0.70`) fires independently of T4.

## 3. The four test numbers, consolidated

- **T1 — mapping:** DERIVED (continuity, inertia, `c_s^2 = mu_eff^2`, `rho_c ∝ a^-3`, `p = 3/2`,
  `n = -6+2p = -3`); strict `F[C,Q]` **degenerate** (`p = 0`, `C = Q`, no dark mass); `R_core`
  exponent `-1/2` (the brief's `-1/4` is not the law); OSP2 **NOT CLOSED** on `rho_c` (intervals
  `4.645` dex apart), but the KiDS/SPARC well-side stiffness `3.3e5/Mpc` violates the
  `<= 1.00/Mpc` bound by `5.41` decades.
- **T2 — BBN:** **PASS.** `R(3e8) = 2.480615013209e-18`, `Delta N_eff = 1.847860892216e-17`,
  `R(0) = 7.441845064433e-10`; the bound `0.1` is met with `5.4e15` margin. The exponent is the
  whole fix; the constant-`mu` baseline still blows up (`6.697660602640e7`).
- **T3 — MW:** **FAIL / NO-GO (K1 q_rho kill).** N-a: `q_rho 0.0932 / 0.0895`,
  `K_z 90.96 / 95.32` (11.16 / 13.14 errors), `V_c 214.4 / 219.4` (in band). The constant-`mu`
  ladder shows the demands are disjoint: `q_rho >= 0.70` needs `mu_eff/mu0 <= 0.7`;
  `K_z <= 2` errors needs `<= 1.0`; `V_c` in band needs `>= 10`; admissibility (`|p| < 1`) needs
  `>= 30`. No single stiffness, hence no single `rho_*` of this law, satisfies them.
- **T4 — SPARC + HUD:** SPARC control **PASS** at the record statistic (`0.0560 <= 0.0660`,
  carrier inactive at the primary; the lane's own grader `0.1160` is a different statistic,
  DEPARTURES D6, and its differential shift is `-1.2e-3 / -3.1e-3`); HUD shift at the primary
  **`0.0000`** (target `+0.15` **FAIL**); the `+0.15` crossing (`~2.2e4 rho_c0`) breaks SPARC
  (`0.079-0.16 > 0.0660`) and the MW (`q_rho ~ 0.2`, `K_z ~ 7-9` errors) -> **no normalisation
  passes T4 with T3.**

**Lane word (as the criteria define it): NO-GO**, kill K1/K3 (`q_rho < 0.70`), with T1 DERIVED
(and its strict-`F[C,Q]` content REFUTED) and T2 PASS. The lane's `REPORT.md` (19:24) reaches the
same verdict and the same four numbers; the remaining discrepancies are the T4 items in §2
(SPARC grader statistic, AGC 114905's W50, the N-b snapshot), none of which changes the word. The amplitude weighting does fix BBN; it does not restore the MW
carrier, does not lift the HUDs at any admissible normalisation, and its strict 1D functional has
no dark mass.

## 4. Files

`verify/verify_t1t2.py` -> `verify/verify_t1t2.out` (T1 algebra, T1b degeneracy, T2 mpmath);
`verify/verify_mw.py` -> `verify/verify_mw.out` (independent operator, N-a fixed point, N-b
non-convergence); `verify/verify_t4.py` -> `verify/verify_t4.out` (SPARC binned RAR, HCR1
bootstrap, AGC 114905, the `rho_*` scan). Run order: `python3 -B verify/verify_t1t2.py`,
`python3 -B verify/verify_mw.py`, `python3 -B verify/verify_t4.py`. `_scratch/` is untracked.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
