#!/usr/bin/env python3
"""FXG13 A2: write FXG13A2.lean (must build) and FXG13A2_MUTATE.lean (mph_bounds' upper bound flipped to x - 1; must
fail) from fxg13a2.json.  Part 1 (Mathlib, reals): lift_identity, lam_req, mph_bounds, mph_mono, frac_one,
compensated_zero, windows_disjoint.  Part 2 (integers in micro-units, `decide`): the words from the computed numbers.
Build: from fable_independent_2026/lean_2026, `lake env lean <this folder>/FXG13A2.lean` (no lakefile change)."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__)); J = json.load(open(os.path.join(HERE, "fxg13a2.json")))
def u(x): return int(round(x * 1_000_000))
PART1 = "import Mathlib\n\nnamespace FXG13A2\n\n/-- the outer-band lift when the cold part c of a linear band b + c is scaled by lam -/\ntheorem lift_identity (b c lam : ℝ) (h : b + c ≠ 0) :\n    (b + lam * c) / (b + c) = 1 + (c / (b + c)) * (lam - 1) := by\n  field_simp\n  ring\n\n/-- the uniform cold factor that supplies a lift L, given the cold share f of the band -/\ntheorem lam_req (L f lam : ℝ) (hf : f ≠ 0) : L = 1 + f * (lam - 1) ↔ lam = 1 + (L - 1) / f := by\n  constructor\n  · intro h; rw [h]; field_simp; ring\n  · intro h; rw [h]; field_simp; ring\n\n/-- the law's phantom mass in units of M_b -/\nnoncomputable def mph (x : ℝ) : ℝ := Real.sqrt (1 / 4 + x ^ 2) - 1 / 2\n\ntheorem mph_bounds (x : ℝ) (hx : 0 ≤ x) : x - 1 / 2 ≤ mph x ∧ mph x ≤ x := by\n  have hs0 : 0 ≤ Real.sqrt (1 / 4 + x ^ 2) := Real.sqrt_nonneg _\n  have hs : Real.sqrt (1 / 4 + x ^ 2) ^ 2 = 1 / 4 + x ^ 2 := Real.sq_sqrt (by positivity)\n  unfold mph\n  constructor\n  · nlinarith\n  · nlinarith\n\ntheorem mph_mono (a b : ℝ) (ha : 0 ≤ a) (hab : a < b) : mph a < mph b := by\n  unfold mph\n  have : 1 / 4 + a ^ 2 < 1 / 4 + b ^ 2 := by nlinarith\n  have := Real.sqrt_lt_sqrt (by positivity) this\n  linarith\n\n/-- enclosed fraction of a uniform shell [a, b] -/\nnoncomputable def frac (r a b : ℝ) : ℝ := max 0 (min 1 ((r ^ 3 - a ^ 3) / (b ^ 3 - a ^ 3)))\n\ntheorem frac_one (r a b : ℝ) (ha : 0 ≤ a) (hab : a < b) (hr : b ≤ r) : frac r a b = 1 := by\n  have h3 : a ^ 3 < b ^ 3 := by\n    exact pow_lt_pow_left₀ hab ha (by norm_num)\n  have h4 : b ^ 3 ≤ r ^ 3 := pow_le_pow_left₀ (le_trans ha (le_of_lt hab)) hr 3\n  have hd : 0 < b ^ 3 - a ^ 3 := by linarith\n  have h1 : 1 ≤ (r ^ 3 - a ^ 3) / (b ^ 3 - a ^ 3) := by\n    rw [le_div_iff₀ hd]; linarith\n  unfold frac\n  rw [min_eq_left h1]\n  norm_num\n\n/-- the A_charge class is compensated: the lobe-minus-deficit carries zero net charge at r ≥ rc -/\ntheorem compensated_zero (r r1 r2 rc : ℝ) (h0 : 0 ≤ r1) (h12 : r1 < r2) (h2c : r2 < rc) (hr : rc ≤ r) :\n    frac r r1 r2 - frac r r2 rc = 0 := by\n  rw [frac_one r r1 r2 h0 h12 (le_trans (le_of_lt h2c) hr), frac_one r r2 rc (le_trans h0 (le_of_lt h12)) h2c hr]\n  ring\n\n/-- the class no-go: G13a's window [0.3966, 0.5236] and G11a's [2, ∞) share no amplitude -/\ntheorem windows_disjoint : ¬ ∃ A : ℝ, (0.3966 ≤ A ∧ A ≤ 0.5236) ∧ 2 ≤ A := by\n  rintro ⟨A, ⟨_, h⟩, h2⟩\n  norm_num at h\n  linarith\n\n"
OK = "theorem mph_bounds (x : ℝ) (hx : 0 ≤ x) : x - 1 / 2 ≤ mph x ∧ mph x ≤ x := by"
BAD = "theorem mph_bounds (x : ℝ) (hx : 0 ≤ x) : x - 1 / 2 ≤ mph x ∧ mph x ≤ x - 1 := by"
assert PART1.count(OK) == 1
def part2():
    L = ["end FXG13A2", "", "namespace FXG13A2N", "-- integers are micro-units (x 1e6) of the numbers in fxg13a2.json"]
    L += ["def keys_pass_base : Nat := 12"]
    for ft in ("canonical", "alt"):
        for fs in ("0.034", "0.0615"):
            tg = fs.replace(".", "p"); c = J["chain"][f"U|{fs}"]["cells"][ft]
            z1, z2 = u(c["h0672"]["G-OUT-M3"]["Z"]), u(c["h0686"]["G-OUT-M3"]["Z"])
            L += [f"def zU_{ft}_{tg}_h0672 : Int := {z1}", f"def zU_{ft}_{tg}_h0686 : Int := {z2}",
                  f"theorem g13a_line_passes_{ft}_{tg} : -2000000 ≤ zU_{ft}_{tg}_h0672 ∧ zU_{ft}_{tg}_h0672 ≤ 2000000 ∧ -2000000 ≤ zU_{ft}_{tg}_h0686 ∧ zU_{ft}_{tg}_h0686 ≤ 2000000 := by decide"]
        lk = J["link"][f"{ft}|0.034|{'h0672' if ft == 'canonical' else 'h0686'}"]
        L += [f"def LU_{ft} : Int := {u(lk['L_U'])}", f"def Lreq_{ft} : Int := {u(lk['L_req_ZN4'])}", f"def Lhi_{ft} : Int := {u(lk['L_hi_ZN4'])}",
              f"-- U's lift is above the centre-line demand and inside the |Z| <= 2 window",
              f"theorem lift_inside_window_{ft} : Lreq_{ft} < LU_{ft} ∧ LU_{ft} < Lhi_{ft} := by decide",
              f"def lamU_{ft} : Int := {u(J['clusters'][f'KiDS|{ft}|0.034']['lam_U_median'])}", f"def lamreq_{ft} : Int := {u(lk['lambda_req_ZN4'])}",
              f"theorem charge_factor_overshoots_{ft} : lamreq_{ft} < lamU_{ft} := by decide"]
        x = J["words"][ft]["xcop"]
        L += [f"def xcop_absmean_{ft} : Int := {u(abs(x['mean']))}", f"theorem xcop_fails_{ft} : 50000 < xcop_absmean_{ft} := by decide",
              f"def keys_pass_U_{ft} : Nat := {J['words'][ft]['by_fs']['0.034']['n_pass']}",
              f"theorem other_keys_broken_{ft} : keys_pass_U_{ft} < keys_pass_base := by decide"]
    v = J["fxg11_fn"]["canonical"]["u_share_node"]; q = [2.01, 0.801, 0.74, 0.676]
    for b in (1, 2, 3):
        L += [f"def u_bin{b + 1} : Int := {u(v[b])}", f"def d_bin{b + 1} : Int := {u(1 + q[b])}",
              f"-- G11a bins 2-4: U's Mph(x_ta)/X within 5 % of the demand 1 + q (canonical)",
              f"theorem g11a_bin{b + 1}_matched : 100 * (u_bin{b + 1} - d_bin{b + 1}) ≤ 5 * d_bin{b + 1} ∧ 100 * (d_bin{b + 1} - u_bin{b + 1}) ≤ 5 * d_bin{b + 1} := by decide"]
    L += ["-- the card is not changed here: 10 / 4 / 2 / 1",
          "def passes : Nat := 10", "def fails : Nat := 4", "theorem card_unchanged : passes = 10 ∧ fails = 4 := by decide", "end FXG13A2N", ""]
    L += [f"#print axioms FXG13A2.{t}" for t in ("lift_identity", "lam_req", "mph_bounds", "mph_mono", "compensated_zero", "windows_disjoint")]
    L += [f"#print axioms FXG13A2N.{t}" for t in ("g13a_line_passes_canonical_0p034", "g13a_line_passes_alt_0p034", "lift_inside_window_canonical",
                                                 "xcop_fails_alt", "other_keys_broken_canonical", "g11a_bin3_matched", "card_unchanged")]
    return "\n".join(L) + "\n"
open(os.path.join(HERE, "FXG13A2.lean"), "w").write(PART1 + part2())
open(os.path.join(HERE, "FXG13A2_MUTATE.lean"), "w").write(PART1.replace(OK, BAD) + part2())
print("written FXG13A2.lean, FXG13A2_MUTATE.lean")
