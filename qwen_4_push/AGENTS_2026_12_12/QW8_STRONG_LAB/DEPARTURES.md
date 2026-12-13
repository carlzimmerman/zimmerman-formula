# QW8_STRONG_LAB — DEPARTURES

D1..D12. Information only; adopts nothing; changes no gate word.
`kappa = 1/2`, `5.41` and `L*` FITTED; footings never pooled.

**D1 · B1913+16 provenance wrinkle (reported, not repaired).**
`covariant_push_2026_10_22/C8_instantaneous/c8_instantaneous.py` (l. 438–439) attributes
B1913+16 to Weisberg & Huang 2016 (`0.9983(16)`), while the committed
`c8_instantaneous_results.json` K7 `src` string attributes the same number to
Freire et al. 2012 (`Pbdot_int = -25.9(32)e-15 vs GR -27.7e-15`). Both give the fractional
precision `1.6e-3` used here. The lane uses the JSON's number and prints both attributions.
No conclusion depends on which citation is right.

**D2 · Frozen twin T2 was mis-specified (criteria error).**
`FROZEN_CRITERIA.md` §5 froze T2 as "shadow shifted by 1% (`db/b = 1e-2`) → must exceed the
EHT 1-sigma → tier FAIL". It does not: `1e-2 < 0.17`, so the twin is caught at **OPEN**, not
at FAIL. The twin still bites (the word is not PASS), but the frozen expectation was wrong.
By the frozen rule 1, this alone makes tier (b) **OPEN**; §3.3 of `REPORT.md` says so. The
correct mutation for a FAIL-level twin is `db/b = 0.5`.

**D3 · No QNM eigenvalue solver: C3 and C4 NOT EVALUATED.**
Two independent constructions were built. (i) Factored Chebyshev collocation on the SdS
patch: the regularised operator has a spurious near-null space (`sigma_min/sigma_max ~ 1e-19`
at every trial frequency), because with single-power regularisation the equation still has a
double pole at each horizon for symbolic exponents; the on-shell cancellation
`a^2 + q2 = 0` must be imposed by numerator subtraction, not by cancellation of large
numbers. (ii) Inward/outward shooting with an asymptotic series: the truncated series admits
spurious roots (`0.392574 - 0.058337 i` at `rmax = 60`), and the two-horizon SdS variant
gives an `Im omega` that drifts with `Lambda` (`-0.0653` at `Lambda M^2 = 0.02`,
`-0.0378` at `0.005`) instead of approaching the Schwarzschild `-0.088962`. Both failures are
committed as a rerunnable artifact (`scripts/qw8_qnm_attempt.py`). No QNM number is claimed.
The raw prototypes remain in `_scratch/` and are not committed.

**D4 · The sub-mm Eot-Wash / Casimir anchors are PROVISIONAL.**
No committed record file carries a sub-mm fifth-force exclusion curve. `alpha_EW = 1e-2` and
`alpha_Cas = 1e-3` at `lambda ~ 0.55 mm` are stated from memory, no network, and are flagged
as such in the criteria, the JSON and the report. The tier word is made independent of them
by the frozen robustness clause: the PASS line `alpha_lab <= 1e-5 alpha_bound` holds for every
`alpha_bound >= 5.771e-7`, and every published sub-mm bound is `>= 1e-4`.

**D5 · `alpha_lab` is a fractional acceleration anomaly, not a Yukawa amplitude at 0.5535 mm.**
The framework's extra acceleration in form B is `a0/2` — a constant, i.e. infinite range. It
has no `0.5535 mm` mode, so the projection onto a Yukawa of that range is `0` for the
framework's own sector; the conservative ceiling `alpha_lambda <= alpha_lab` is what is
compared. Both readings (form B and the exponential kernel) are printed. A reader who
insists on the Yukawa reading should read the ceiling column, not the projection.

**D6 · The dipole coefficient `5/96` is normalisation-dependent.**
It follows from `L_theta = -(1/8 pi G)(d theta)^2` and `q_i = alpha_i M_i`. A different
convention for the scalar's kinetic term multiplies the coefficient by a constant. Every
structural conclusion (the charge is zero; the ceiling is `<= 7.3e-23`) is independent of it;
the observational bound on `Delta_alpha` (`7.25e-5` / `2.57e-4`) is quoted with the
coefficient stated.

**D7 · Frozen neutron-star inputs.**
`M = 1.4 Msun`, `R = 12 km` are stated inputs, not fits; they fix `g_int = 1.2906e12 m/s^2`.
A 30% change in `R` moves `alpha_int` by 60% and `R_dip` by 120% — irrelevant against a
33-order margin.

**D8 · The shadow uses the series, not the closed form.**
At `Lambda M^2 ~ 1e-26`, `(1 - 9x)^{-1/2} - 1` evaluates to `0.0` in float64 (the `1` and the
`9x` cancel). The series `4.5x + 30.375x^2` is used; at `x = 1e-26` its truncation error is
`O(x^3) ~ 1e-78`, i.e. below `1e-50` relative. The exact closed form is printed in the
criteria and the report for the record.

**D9 · The record's PPN line is borrowed from the v3s branch's file.**
`QW5_GATE_PATHS` row G3 (pin `9364cf72fe`) prints `gamma - 1 <= 9.8e-14` (can) / `1.3e-13`
(alt), `beta - 1 <= 1.1e-12`, sourced in the record to
`rebuild_2026_10_22/V3W_v3s_weak_spots/README.md`. That is a different action branch (v3s, not
form B's action (A)). The lane uses it as the record's own PPN line, as the gate row does;
it is not re-derived here. If the form-B branch's PPN line differs, the SEP number scales
with `4(beta-1) - (gamma-1)` and the conclusion (6.6e7 inside the LLR bound) would survive
any `beta-1` up to `7.5e-5`.

**D10 · No Lean rebuild.**
The task says reuse the certified BHS1 / B7_LAMBDA numbers, no fresh fit. The Lean statements
and their axiom captures are cited with pins (`5d86eb3910`, `17265a3dda`), not rebuilt. No
Lean file, lakefile or build folder was touched.

**D11 · Scratch is not in the record.**
`_scratch/` holds the raw prototypes of the QNM attempts and is untracked/uncommitted, per the
wave brief. The committed artifact is the cleaned-up `scripts/qw8_qnm_attempt.py`, which
reproduces the two failures and prints the control-C3 target.

**D12 · Nothing adopted; no gate word.**
`kappa = 1/2` stays FITTED; `5.41` and `L*` are untouched; the footings are never pooled
(T5 rejects a pooled `a0`); no gate word of the record is changed or written by this lane.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
