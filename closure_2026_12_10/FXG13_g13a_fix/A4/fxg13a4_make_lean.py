#!/usr/bin/env python3
"""FXG13 A4: write FXG13A4.lean (physics + words from fxg13a4.json, per mille) and its MUTATE twin.
    python3 -I -B fxg13a4_make_lean.py ; then from fable_independent_2026/lean_2026: lake env lean <abs path>"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__)); J = json.load(open(os.path.join(HERE, "fxg13a4.json")))
PHYS = r'''import Mathlib

namespace FXG13A4

/-- the lock gives S_x = -(K/m) rho_x: S_x drives the cold inward (S_x < 0) exactly where the carrier rises outward. -/
theorem inward_drive_iff (K m ρx Sx : ℝ) (hK : 0 < K) (hm : 0 < m) (h : Sx = -(K / m) * ρx) :
    Sx < 0 ↔ 0 < ρx := by
  have hc : 0 < K / m := div_pos hK hm
  rw [h]; constructor
  · intro h1; by_contra h2; rw [not_lt] at h2; nlinarith [mul_nonpos_of_nonneg_of_nonpos hc.le h2]
  · intro h1; nlinarith [mul_pos hc h1]

/-- held zone (rho_x = -(m/K) Phi_x, Phi_x >= 0): S_x = Phi_x >= 0, no inward drive. -/
theorem held_no_inward_drive (K m ρx Φx Sx : ℝ) (hK : 0 < K) (hm : 0 < m)
    (hρ : ρx = -(m / K) * Φx) (hΦ : 0 ≤ Φx) (hS : Sx = -(K / m) * ρx) : 0 ≤ Sx := by
  have e : Sx = Φx := by rw [hS, hρ]; field_simp
  rw [e]; exact hΦ

/-- a_c - g = S_x (FDP1 A1 bernoulli) with S_x >= 0: the cold never falls faster than free fall. -/
theorem push_slows_infall (ac g Sx : ℝ) (hb : ac - g = Sx) (hS : 0 ≤ Sx) : g ≤ ac := by linarith

/-- enclosed cold charge at a fixed radius R grows iff the cold flows inward there (dC/dt = -4 pi R^2 N v). -/
theorem gain_iff_inflow (R N v dC : ℝ) (hR : 0 < R) (hN : 0 < N) (h : dC = -(4 * Real.pi * R ^ 2 * N) * v) :
    0 < dC ↔ v < 0 := by
  have hc : 0 < 4 * Real.pi * R ^ 2 * N := by positivity
  rw [h]; constructor
  · intro h1; by_contra h2; rw [not_lt] at h2; nlinarith [mul_nonneg hc.le h2]
  · intro h1; nlinarith [mul_pos hc (neg_pos.mpr h1)]

/-- the push is a Gamma = 2 pressure on the carrier: rho a_S = -dP/dx with P = (K / 2m) rho^2. -/
theorem push_is_gamma2_pressure (K m ρ ρx : ℝ) (hm : m ≠ 0) :
    ρ * (-(K / m) * ρx) = -((K / (2 * m)) * (2 * ρ * ρx)) := by
  field_simp

end FXG13A4
'''
MUTP = PHYS.replace("theorem inward_drive_iff (K m ρx Sx : ℝ) (hK : 0 < K) (hm : 0 < m) (h : Sx = -(K / m) * ρx) :",
                    "theorem inward_drive_iff (K m ρx Sx : ℝ) (hK : 0 < K) (hm : 0 < m) (h : Sx = (K / m) * ρx) :")
assert MUTP != PHYS
w = J["words"]; code = {"TRANSIENT REACHES U-SHAPE": 0, "FALLS SHORT": 1, "NOT DECIDED": 2}
pm = lambda x: int(round(1000 * x))
NUM = "\nnamespace FXG13A4N\n\n/-- words: 0 TRANSIENT REACHES U-SHAPE, 1 FALLS SHORT, 2 NOT DECIDED -/\n"
NUM += "def word (reach anyInvalid : Bool) : Nat := if reach then 0 else if anyInvalid then 2 else 1\n"
for ft in ("canonical", "alt"):
    ww = w[ft]; inval = ww["word"] == "NOT DECIDED"; reach = ww["word"] == "TRANSIENT REACHES U-SHAPE"
    NUM += f"theorem word_{ft} : word {str(reach).lower()} {str(inval).lower()} = {code[ww['word']]} := by decide\n"
    b0, b1 = (pm(x) for x in ww["best_lift_median"]); n0, n1 = (pm(x) for x in ww["need_median"])
    if not reach:
        NUM += (f"/-- {ft}: best lift (median of five, per mille of C_tot) {b0} / {b1} at 1.42 / 3.0 Mpc, below the needed {n0} / {n1} -/\n"
                f"theorem short_{ft} : ({b0} : Int) < {n0} ∧ ({b1} : Int) < {n1} := by decide\n")
NUM += "theorem card_unchanged : (10 : Nat) + 4 + 2 + 1 = 17 := by decide\n\nend FXG13A4N\n"
names = ["FXG13A4.inward_drive_iff", "FXG13A4.held_no_inward_drive", "FXG13A4.push_slows_infall", "FXG13A4.gain_iff_inflow",
         "FXG13A4.push_is_gamma2_pressure"] + [f"FXG13A4N.word_{ft}" for ft in ("canonical", "alt")] + \
        [f"FXG13A4N.short_{ft}" for ft in ("canonical", "alt") if w[ft]["word"] != "TRANSIENT REACHES U-SHAPE"]
AX = "\n" + "".join(f"#print axioms {n}\n" for n in names)
open(os.path.join(HERE, "FXG13A4.lean"), "w").write(PHYS + NUM + AX)
open(os.path.join(HERE, "FXG13A4_MUTATE.lean"), "w").write(MUTP + "\n#print axioms FXG13A4.inward_drive_iff\n")
print("written", names)
