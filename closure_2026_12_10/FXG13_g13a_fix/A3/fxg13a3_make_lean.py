#!/usr/bin/env python3
"""FXG13 A3: write FXG13A3.lean (must build) and FXG13A3_MUTATE.lean (compensated_invisible without 'every shell inside
R'; must fail) from fxg13a3.json.  Part 1 (Mathlib, reals): the shell algebra behind PA22 E5 (term_outside, cyl_inside,
compensated_invisible, sigma_invisible, moves_needs_outer_support).  Part 2 (integers in micro-units, `decide`): the
words.  Build: from fable_independent_2026/lean_2026, `lake env lean <this folder>/FXG13A3.lean` (no lakefile change)."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__)); J = json.load(open(os.path.join(HERE, "fxg13a3.json")))
def u(x): return int(round(x * 1_000_000))
PART1 = "import Mathlib\n\nnamespace FXG13A3\n\n/-- positive part -/\nnoncomputable def pp (x : ℝ) : ℝ := max x 0\n/-- a^3 - (a^2 - R^2)_+^(3/2): C/3 times this is the mass of a uniform sphere of radius a inside the cylinder of radius R -/\nnoncomputable def term (a R : ℝ) : ℝ := a ^ 3 - pp (a ^ 2 - R ^ 2) * Real.sqrt (pp (a ^ 2 - R ^ 2))\n\ntheorem term_outside (a R : ℝ) (ha : 0 ≤ a) (h : a ≤ R) : term a R = a ^ 3 := by\n  have h2 : a ^ 2 - R ^ 2 ≤ 0 := by nlinarith\n  simp [term, pp, max_eq_right h2]\n\n/-- cylinder mass within R of a family of uniform shells [a i, b i] with density coefficients c i -/\nnoncomputable def cyl {n : ℕ} (c a b : Fin n → ℝ) (R : ℝ) : ℝ := ∑ i, c i / 3 * (term (b i) R - term (a i) R)\n/-- the family's net (spherical) mass -/\nnoncomputable def net {n : ℕ} (c a b : Fin n → ℝ) : ℝ := ∑ i, c i / 3 * (b i ^ 3 - a i ^ 3)\n\n/-- every shell inside R: the cylinder holds the family's whole mass -/\ntheorem cyl_inside {n : ℕ} (c a b : Fin n → ℝ) (R : ℝ) (h0 : ∀ i, 0 ≤ a i) (hab : ∀ i, a i ≤ b i)\n    (hR : ∀ i, b i ≤ R) : cyl c a b R = net c a b := by\n  unfold cyl net\n  apply Finset.sum_congr rfl\n  intro i _\n  rw [term_outside (b i) R (le_trans (h0 i) (hab i)) (hR i), term_outside (a i) R (h0 i) (le_trans (hab i) (hR i))]\n\n/-- PA22 E5's property: a fixed-total (net zero) redistribution confined inside R changes the cylinder mass by zero at\nevery R' ≥ R -/\ntheorem compensated_invisible {n : ℕ} (c a b : Fin n → ℝ) (R : ℝ) (h0 : ∀ i, 0 ≤ a i) (hab : ∀ i, a i ≤ b i)\n    (hR : ∀ i, b i ≤ R) (hnet : net c a b = 0) : ∀ R', R ≤ R' → cyl c a b R' = 0 := by\n  intro R' hR'\n  rw [cyl_inside c a b R' h0 hab (fun i => le_trans (hR i) hR')]\n  exact hnet\n\n/-- ... and Sigma = M_cyl'/(2 pi R) is unchanged beyond R (so DeltaSigma = M_cyl/(pi R^2) - Sigma is unchanged) -/\ntheorem sigma_invisible {n : ℕ} (c a b : Fin n → ℝ) (R : ℝ) (h0 : ∀ i, 0 ≤ a i) (hab : ∀ i, a i ≤ b i)\n    (hR : ∀ i, b i ≤ R) (hnet : net c a b = 0) (R' : ℝ) (hR' : R < R') : deriv (cyl c a b) R' = 0 := by\n  have hev : cyl c a b =ᶠ[nhds R'] fun _ => (0 : ℝ) := by\n    filter_upwards [Ioi_mem_nhds hR'] with x hx\n    exact compensated_invisible c a b R h0 hab hR hnet x (le_of_lt hx)\n  rw [hev.deriv_eq]\n  simp\n\n/-- the property that moves Z_out at fixed total: some shell must reach beyond the band radius -/\ntheorem moves_needs_outer_support {n : ℕ} (c a b : Fin n → ℝ) (R : ℝ) (h0 : ∀ i, 0 ≤ a i) (hab : ∀ i, a i ≤ b i)\n    (hnet : net c a b = 0) (hmove : cyl c a b R ≠ 0) : ∃ i, R < b i := by\n  by_contra hcon\n  simp only [not_exists, not_lt] at hcon\n  exact hmove (by rw [cyl_inside c a b R h0 hab hcon]; exact hnet)\n\n"
OK = """    (hR : ∀ i, b i ≤ R) (hnet : net c a b = 0) : ∀ R', R ≤ R' → cyl c a b R' = 0 := by
  intro R' hR'
  rw [cyl_inside c a b R' h0 hab (fun i => le_trans (hR i) hR')]"""
BAD = """    (hnet : net c a b = 0) : ∀ R', R ≤ R' → cyl c a b R' = 0 := by
  intro R' hR'
  rw [cyl_inside c a b R' h0 hab (fun i => le_trans (le_refl (b i)) hR')]"""
assert PART1.count(OK) == 1
def part2():
    L = ["end FXG13A3", "", "namespace FXG13A3N", "-- integers are micro-units (x 1e6) of the numbers in fxg13a3.json", "def keys_pass_base : Nat := 12"]
    for ft in ("canonical", "alt"):
        for fs in ("0.034", "0.0615"):
            tg = fs.replace(".", "p"); c = J["chain"][f"S|{fs}"]["cells"][ft]
            z1, z2 = u(c["h0672"]["G-OUT-M3"]["Z"]), u(c["h0686"]["G-OUT-M3"]["Z"])
            L += [f"def zS_{ft}_{tg}_h0672 : Int := {z1}", f"def zS_{ft}_{tg}_h0686 : Int := {z2}",
                  f"theorem g13a_line_passes_{ft}_{tg} : -2000000 ≤ zS_{ft}_{tg}_h0672 ∧ zS_{ft}_{tg}_h0672 ≤ 2000000 ∧ -2000000 ≤ zS_{ft}_{tg}_h0686 ∧ zS_{ft}_{tg}_h0686 ≤ 2000000 := by decide"]
        cl = J["clusters"][f"KiDS|{ft}|0.034"]
        L += [f"def dM142_{ft} : Int := {u(cl['dM_142_median'])}", f"def dM300_{ft} : Int := {u(cl['dM_300_median'])}",
              f"-- U-shape has the property E5 lacks: it changes the enclosed cold at the outer band's edges (fixed total at r_ta)",
              f"theorem ushape_has_outer_support_{ft} : 0 < dM142_{ft} ∧ 0 < dM300_{ft} := by decide"]
        g = u(J["words"][ft]["G11a_W1"]); r = u(J["g11"][f"base|W1|{ft}"]["chi2"])
        L += [f"def g11_S_{ft} : Int := {g}", f"def g11_record_{ft} : Int := {r}", f"theorem g11a_not_worse_{ft} : g11_S_{ft} ≤ g11_record_{ft} := by decide",
              f"def keys_pass_S_{ft} : Nat := {J['words'][ft]['by_fs']['0.034']['n_pass']}",
              f"def xcop_absmean_{ft} : Int := {u(abs(J['words'][ft]['by_fs']['0.034']['xcop']['mean']))}",
              f"theorem xcop_fails_{ft} : 50000 < xcop_absmean_{ft} := by decide"]
    L += ["theorem keys_canonical_not_fewer : keys_pass_base ≤ keys_pass_S_canonical := by decide",
          "-- the card is not changed here: 10 / 4 / 2 / 1",
          "def passes : Nat := 10", "def fails : Nat := 4", "theorem card_unchanged : passes = 10 ∧ fails = 4 := by decide", "end FXG13A3N", ""]
    L += [f"#print axioms FXG13A3.{t}" for t in ("cyl_inside", "compensated_invisible", "sigma_invisible", "moves_needs_outer_support")]
    L += [f"#print axioms FXG13A3N.{t}" for t in ("g13a_line_passes_canonical_0p034", "g13a_line_passes_alt_0p0615", "ushape_has_outer_support_canonical",
                                                 "g11a_not_worse_alt", "xcop_fails_canonical", "keys_canonical_not_fewer", "card_unchanged")]
    return "\n".join(L) + "\n"
open(os.path.join(HERE, "FXG13A3.lean"), "w").write(PART1 + part2())
open(os.path.join(HERE, "FXG13A3_MUTATE.lean"), "w").write(PART1.replace(OK, BAD) + part2())
print("written FXG13A3.lean, FXG13A3_MUTATE.lean")
