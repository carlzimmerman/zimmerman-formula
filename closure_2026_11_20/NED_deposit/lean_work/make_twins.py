#!/usr/bin/env python3
"""Write each NED lane's mutation twin <LANE>_MUTATE.lean from <LANE>.lean: one change per theorem (a sign, a factor,
a constant or an inequality), so that every theorem must fail. kappa = 1/2 FITTED; not theory closed."""
import os, re
H = os.path.dirname(os.path.abspath(__file__))
C = os.path.abspath(os.path.join(H, "..", ".."))
MUT = {
 "NED2_second_law_mutation_search/NED2": [
  ("ned2_N1_floor_margin", "↔ line ≤ v", "↔ v ≤ line"),
  ("ned2_N2_ceiling_margin", "↔ v ≤ line", "↔ line ≤ v"),
  ("ned2_N3_soft_line", "S ≤ (Fs / mu) ^ 2", "S ≤ (Fs * mu) ^ 2"),
  ("ned2_N4_H1_line", "↔ x ≤ 1 / 99", "↔ x ≤ 1 / 100"),
  ("ned2_N5_H1_in_F", "≤ 4 * F ^ 2 := by", "≤ 2 * F ^ 2 := by"),
  ("ned2_N6_step_direction", "(hs : 0 < s)", "(hs : s < 0)"),
  ("ned2_N7_powers_add", "q ^ (a + b)", "q ^ (a * b)"),
  ("ned2_N8a_arity1", "= 360", "= 361"),
  ("ned2_N8b_arity2", "= 11520", "= 11521"),
  ("ned2_N8c_arity3", "= 215040", "= 215041"),
  ("ned2_N8d_total", "= 226920", "= 226921"),
  ("ned2_N9_assignments", "= 90", "= 89")],
 "NED3_native_layout_audit/NED3": [
  ("ned3_T1_own_line", "↔ line ≤ v", "↔ v ≤ line"),
  ("ned3_T2_weighted_mean", "lo ≤ (∑ i, w i * x i) / (∑ i, w i) ∧", "hi ≤ (∑ i, w i * x i) / (∑ i, w i) ∧"),
  ("ned3_T3_time_factor", "(rho / m) * (D / m)", "(rho / m) * (m / D)"),
  ("ned3_T4_threshold", "c * m0 * a / D ≤ db", "c * m0 * a * D ≤ db"),
  ("ned3_T5_survives_excludes_killed", "(∃ f, ∀ b, P f b) → ¬ (∀ f b, ¬ P f b)", "(∃ f, ∃ b, P f b) → (∀ f b, P f b)")],
 "NED4_overdensity_reaudit/NED4": [
  ("ned4_U1_trichotomy", "(hn : 0 ≤ n)", "(hn : n ≤ 0)"),
  ("ned4_U2_pass_robust", "(hp : n < mb)", "(hp : n ≤ mb)"),
  ("ned4_U3_fail_robust", "(hf : mb < -n)", "(hf : mb ≤ -n)"),
  ("ned4_U4_turnaround", "↔ Rs ≤ Rta", "↔ Rta ≤ Rs"),
  ("ned4_U5_turnaround_bracket", "↔ Rs ≤ k * Rta", "↔ k * Rs ≤ Rta"),
  ("ned4_U6_min_rows", "0 ≤ a ∧ 0 ≤ b ∧ 0 ≤ c", "0 ≤ a ∨ 0 ≤ b ∨ 0 ≤ c"),
  ("ned4_U7_max_bracket", "0 ≤ a ∨ 0 ≤ b ∨ 0 ≤ c", "0 ≤ a ∧ 0 ≤ b ∧ 0 ≤ c"),
  ("ned4_U8_grid_limited", "log (Rta / Rt) ≤ log (Rta / Rg)", "log (Rta / Rg) ≤ log (Rta / Rt)")],
 "NED5_formation_test/NED5": [
  ("ned5_V1_support_balance", "gh ^ 2 + gN * gh = a0 * gN", "gh ^ 2 + gN * gh = 2 * a0 * gN"),
  ("ned5_V2_law_root", "= a0 * gN := by", "= 2 * a0 * gN := by"),
  ("ned5_V3_halo_identity", "= 2 * x ^ 2 / (sqrt", "= x ^ 2 / (sqrt"),
  ("ned5_V4_w2_target", "< (11901 / 200 : ℝ)", "< (1189 / 20 : ℝ)"),
  ("ned5_V5_ledger_unit", "= Mb * sqrt (G * Mb * a0)", "= Mb * sqrt (G * Mb / a0)"),
  ("ned5_V6_dvir_over_eh", "ned5_Dvir X = ned5_EH X + (1 / 2) * (sqrt (X * (1 + X)) + arsinh (sqrt X)) ∧",
   "ned5_Dvir X = ned5_EH X + (1 / 3) * (sqrt (X * (1 + X)) + arsinh (sqrt X)) ∧"),
  ("ned5_V7_wall", "= a0 / 1.44", "= a0 / 1.2"),
  ("ned5_V8_flicker", "(h : T ≤ t1)", "(h : T ≤ t3)")],
}
for stem, muts in MUT.items():
    src = open(os.path.join(C, stem + ".lean")).read()
    out = src.replace("algebra certificate", "MUTATION TWIN of the algebra certificate (every theorem must FAIL)", 1)
    for name, a, b in muts:
        i = out.index(f"theorem {name} ")
        j = out.find("\ntheorem ", i + 1)
        j = len(out) if j < 0 else j
        blk = out[i:j]
        assert a in blk, (stem, name, a)
        out = out[:i] + blk.replace(a, b, 1) + out[j:]
    open(os.path.join(C, stem + "_MUTATE.lean"), "w").write(out)
    print(stem, len(muts), "mutants")
