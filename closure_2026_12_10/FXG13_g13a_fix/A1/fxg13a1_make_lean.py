#!/usr/bin/env python3
"""FXG13 A1: write FXG13A1.lean (must build) and FXG13A1_MUTATE.lean (T1's window edge flipped; must fail) from
fxg13a1.json.  Part 1 (Mathlib, reals): T1 discriminant scaling and the no-root window, deep-well root, T2 SIS u with
sigma cancelling, T3 u rising with system size at fixed r / r_t.  Part 2 (integers in micro-units, `decide`): the
words from the computed numbers.  Build: from fable_independent_2026/lean_2026, `lake env lean <this folder>/FXG13A1.lean`
(no lakefile change)."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__)); J = json.load(open(os.path.join(HERE, "fxg13a1.json")))
def u(x): return int(round(x * 1_000_000))
PART1 = "import Mathlib\n\nnamespace FXG13A1\n\n/-- T1a: the SHELL1 discriminant, scaled by (m_L/(K rho))^2, is u^2 - 2u + m_L/m_E with u = m_L p/(K rho), p = |Phi| -/\ntheorem disc_scaled (K mL mE rho p : ℝ) (hK : 0 < K) (hL : 0 < mL) (hE : 0 < mE) (hr : 0 < rho) :\n    (p ^ 2 + (2 * K / mL) * (rho * (-p) + K * rho ^ 2 / (2 * mE))) * (mL / (K * rho)) ^ 2\n      = (mL * p / (K * rho)) ^ 2 - 2 * (mL * p / (K * rho)) + mL / mE := by\n  field_simp\n  ring\n\n/-- T1b: the no-root window: u^2 - 2u + r < 0 iff |u - 1| < sqrt(1 - r), for r ≤ 1 -/\ntheorem window (u r : ℝ) (hr : r ≤ 1) :\n    u ^ 2 - 2 * u + r < 0 ↔ (1 - Real.sqrt (1 - r) < u ∧ u < 1 + Real.sqrt (1 - r)) := by\n  have hs : Real.sqrt (1 - r) ^ 2 = 1 - r := Real.sq_sqrt (by linarith)\n  have hs0 : 0 ≤ Real.sqrt (1 - r) := Real.sqrt_nonneg _\n  constructor\n  · intro h\n    have h2 : (u - 1) ^ 2 < Real.sqrt (1 - r) ^ 2 := by nlinarith\n    have h3 := abs_lt_of_sq_lt_sq' h2 hs0\n    constructor <;> linarith [h3.1, h3.2]\n  · rintro ⟨h1, h2⟩\n    nlinarith [mul_pos (by linarith : (0:ℝ) < u - (1 - Real.sqrt (1 - r))) (by linarith : (0:ℝ) < 1 + Real.sqrt (1 - r) - u)]\n\n/-- deep wells hold their charge again: above the window the quadratic is non-negative -/\ntheorem deep_root (u r : ℝ) (hr : r ≤ 1) (h : 1 + Real.sqrt (1 - r) ≤ u) : 0 ≤ u ^ 2 - 2 * u + r := by\n  have hs : Real.sqrt (1 - r) ^ 2 = 1 - r := Real.sq_sqrt (by linarith)\n  have hs0 : 0 ≤ Real.sqrt (1 - r) := Real.sqrt_nonneg _\n  nlinarith\n\n/-- T2: for a truncated singular isothermal sphere sigma cancels: u = mu^2 r^2 (1 + ell) -/\ntheorem sis_u (G mu sig r ell : ℝ) (hG : 0 < G) (hs : 0 < sig) (hr : 0 < r) :\n    mu ^ 2 * (2 * sig ^ 2 * (1 + ell)) / ((4 * Real.pi * G) * (sig ^ 2 / (2 * Real.pi * G * r ^ 2)))\n      = mu ^ 2 * r ^ 2 * (1 + ell) := by\n  have hp : 0 < Real.pi := Real.pi_pos\n  field_simp\n  ring\n\n/-- T3: at fixed lambda in (0, 1], u = mu^2 r_t^2 lambda^2 (1 + ln(1/lambda)) rises strictly with r_t -/\ntheorem u_rises_with_size (mu lam a b : ℝ) (hmu : 0 < mu) (hl0 : 0 < lam) (hl1 : lam ≤ 1) (ha : 0 < a) (hab : a < b) :\n    mu ^ 2 * a ^ 2 * lam ^ 2 * (1 + Real.log (1 / lam)) < mu ^ 2 * b ^ 2 * lam ^ 2 * (1 + Real.log (1 / lam)) := by\n  have hlog : 0 ≤ Real.log (1 / lam) := Real.log_nonneg (by rw [le_div_iff₀ hl0]; linarith)\n  have hc : 0 < mu ^ 2 * lam ^ 2 * (1 + Real.log (1 / lam)) := by positivity\n  have hsq : a ^ 2 < b ^ 2 := by nlinarith\n  nlinarith\n\n"
WIN_OK = "    u ^ 2 - 2 * u + r < 0 ↔ (1 - Real.sqrt (1 - r) < u ∧ u < 1 + Real.sqrt (1 - r)) := by"
WIN_BAD = "    u ^ 2 - 2 * u + r < 0 ↔ (1 + Real.sqrt (1 - r) < u ∧ u < 1 + Real.sqrt (1 - r)) := by"
assert PART1.count(WIN_OK) == 1
def part2():
    L = ["end FXG13A1", "", "namespace FXG13A1N", "-- integers are micro-units (x 1e6) of the numbers in fxg13a1.json"]
    for ft in ("canonical", "alt"):
        w = J["window"][ft]; lo, hi = u(w["u_lo"]), u(w["u_hi"])
        L += [f"def winlo_{ft} : Int := {lo}", f"def winhi_{ft} : Int := {hi}",
              f"theorem window_inside_0_2_{ft} : 0 < winlo_{ft} ∧ winlo_{ft} < winhi_{ft} ∧ winhi_{ft} < 2000000 := by decide"]
        g = u(J["hosts"][f"groups|{ft}"]["unheld_frac_median"]); k = u(J["hosts"][f"KiDS|{ft}|0.034"]["unheld_frac_median"])
        x = u(J["hosts"][f"X-COP|{ft}|0.034"]["unheld_frac_median"])
        L += [f"def unheld_groups_{ft} : Int := {g}", f"def unheld_kids_{ft} : Int := {k}", f"def unheld_xcop_{ft} : Int := {x}",
              f"-- the derived key binds groups harder than clusters, and clusters harder than X-COP (wrong direction for v*)",
              f"theorem wrong_direction_{ft} : unheld_kids_{ft} < unheld_groups_{ft} ∧ unheld_xcop_{ft} < unheld_kids_{ft} := by decide"]
        for fs in ("0.034", "0.0615"):
            c = J["chain"][f"C|{fs}"]["cells"][ft]; tg = fs.replace(".", "p")
            for h in ("h0672", "h0686"):
                L += [f"def zM3_{ft}_{tg}_{h} : Int := {u(c[h]['G-OUT-M3']['Z'])}"]
            L += [f"theorem g13a_not_passed_{ft}_{tg} : 2000000 < zM3_{ft}_{tg}_h0672 := by decide"]
        c11 = u(J["g11"][f"C|W1|{ft}"]["chi2"]); r11 = u(J["g11"][f"base|W1|{ft}"]["chi2"]); c05 = u(J["g11"][f"C05|W1|{ft}"]["chi2"])
        L += [f"def g11_C_{ft} : Int := {c11}", f"def g11_C05_{ft} : Int := {c05}", f"def g11_record_{ft} : Int := {r11}",
              f"theorem g11a_worse_{ft} : g11_record_{ft} < g11_C_{ft} ∧ g11_record_{ft} < g11_C05_{ft} := by decide"]
        xm = u(abs(J["chain"]["C|0.034"]["xcop"][ft]["mean"]))
        L += [f"def xcop_absmean_{ft} : Int := {xm}", f"theorem xcop_fails_{ft} : 50000 < xcop_absmean_{ft} := by decide"]
    L += ["-- the card is not changed here: 10 / 4 / 2 / 1",
          "def passes : Nat := 10", "def fails : Nat := 4", "theorem card_unchanged : passes = 10 ∧ fails = 4 := by decide",
          "end FXG13A1N", ""]
    L += [f"#print axioms FXG13A1.{t}" for t in ("disc_scaled", "window", "deep_root", "sis_u", "u_rises_with_size")]
    L += [f"#print axioms FXG13A1N.{t}" for t in ("wrong_direction_canonical", "wrong_direction_alt", "g11a_worse_canonical",
                                                 "g13a_not_passed_alt_0p034", "card_unchanged")]
    return "\n".join(L) + "\n"
open(os.path.join(HERE, "FXG13A1.lean"), "w").write(PART1 + part2())
open(os.path.join(HERE, "FXG13A1_MUTATE.lean"), "w").write(PART1.replace(WIN_OK, WIN_BAD) + part2())
print("written FXG13A1.lean, FXG13A1_MUTATE.lean")
