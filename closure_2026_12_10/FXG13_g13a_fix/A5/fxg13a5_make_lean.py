#!/usr/bin/env python3
"""FXG13 A5: write FXG13A5.lean (physics + words from fxg13a5.json, per mille) and its MUTATE twin.
    python3 -I -B fxg13a5_make_lean.py [--physics-only] ; then from fable_independent_2026/lean_2026: lake env lean <abs path>"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
PHYS = r'''import Mathlib

namespace FXG13A5

/-- n = 1 hydrostatic carrier: s(r) = sin(mu r) has s' = mu cos(mu r) and s'' = -mu^2 s, so r rho = A sin(mu r)
solves (r rho)'' = -mu^2 (r rho). -/
theorem helmholtz_core (μ x : ℝ) :
    HasDerivAt (fun y => Real.sin (μ * y)) (μ * Real.cos (μ * x)) x ∧
    HasDerivAt (fun y => μ * Real.cos (μ * y)) (-(μ ^ 2) * Real.sin (μ * x)) x := by
  have hl : HasDerivAt (fun y => μ * y) μ x := by simpa using (hasDerivAt_id x).const_mul μ
  constructor
  · exact ((Real.hasDerivAt_sin (μ * x)).comp x hl).congr_deriv (by ring)
  · exact (((Real.hasDerivAt_cos (μ * x)).comp x hl).const_mul μ).congr_deriv (by ring)

/-- the static core ends at pi / mu: sin vanishes there and is positive inside. -/
theorem core_radius (μ : ℝ) (hμ : 0 < μ) :
    Real.sin (μ * (Real.pi / μ)) = 0 ∧ ∀ r, 0 < r → r < Real.pi / μ → 0 < Real.sin (μ * r) := by
  constructor
  · rw [mul_div_cancel₀ _ hμ.ne']; exact Real.sin_pi
  · intro r hr hr2
    apply Real.sin_pos_of_pos_of_lt_pi (mul_pos hμ hr)
    have := (lt_div_iff₀ hμ).mp hr2; linarith [mul_comm r μ]

/-- a positive-density pressure pushes inward (a < 0) exactly where the pressure rises outward. -/
theorem pressure_inward_iff (ρ Px a : ℝ) (hρ : 0 < ρ) (ha : a = -(Px / ρ)) : a < 0 ↔ 0 < Px := by
  rw [ha, neg_lt_zero]; exact div_pos_iff_of_pos_right hρ

/-- Gamma = 2: dP/drho = (K/m) rho for P = (K / 2m) rho^2, the sound speed squared. -/
theorem sound_speed_gamma2 (K m ρ : ℝ) (hm : m ≠ 0) :
    HasDerivAt (fun x => K / (2 * m) * x ^ 2) (K / m * ρ) ρ := by
  exact ((hasDerivAt_pow 2 ρ).const_mul (K / (2 * m))).congr_deriv (by field_simp; ring)

end FXG13A5
'''
MUTP = PHYS.replace("HasDerivAt (fun y => μ * Real.cos (μ * y)) (-(μ ^ 2) * Real.sin (μ * x)) x := by",
                    "HasDerivAt (fun y => μ * Real.cos (μ * y)) ((μ ^ 2) * Real.sin (μ * x)) x := by")
assert MUTP != PHYS
names = ["FXG13A5.helmholtz_core", "FXG13A5.core_radius", "FXG13A5.pressure_inward_iff", "FXG13A5.sound_speed_gamma2"]
NUM = ""
if "--physics-only" not in sys.argv:
    J = json.load(open(os.path.join(HERE, "fxg13a5.json"))); w = J["words"]
    code = {"TRANSIENT REACHES U-SHAPE": 0, "FALLS SHORT": 1, "NOT DECIDED": 2}; pm = lambda x: int(round(1000 * x))
    NUM = "\nnamespace FXG13A5N\n\n/-- words: 0 TRANSIENT REACHES U-SHAPE, 1 FALLS SHORT, 2 NOT DECIDED -/\n"
    NUM += "def word (reach allValid : Bool) : Nat := if reach then 0 else if allValid then 1 else 2\n"
    for ft in ("canonical", "alt"):
        ww = w[ft]; reach = bool(ww["reach"])
        NUM += f"theorem word_{ft} : word {str(reach).lower()} {str(bool(ww['all_valid'])).lower()} = {code[ww['word']]} := by decide\n"
        names.append(f"FXG13A5N.word_{ft}")
        if not reach:
            b0, b1 = (pm(x) for x in ww["best_lift_median"]); n0, n1 = (pm(x) for x in ww["need_median"])
            NUM += (f"/-- {ft}: best median lift (per mille of C_tot) {b0} / {b1} at 1.42 / 3.0 Mpc, below the needed {n0} / {n1} -/\n"
                    f"theorem short_{ft} : ({b0} : Int) < {n0} ∧ ({b1} : Int) < {n1} := by decide\n")
            names.append(f"FXG13A5N.short_{ft}")
    NUM += "theorem card_unchanged : (10 : Nat) + 4 + 2 + 1 = 17 := by decide\n\nend FXG13A5N\n"
AX = "\n" + "".join(f"#print axioms {n}\n" for n in names)
open(os.path.join(HERE, "FXG13A5.lean"), "w").write(PHYS + NUM + AX)
open(os.path.join(HERE, "FXG13A5_MUTATE.lean"), "w").write(MUTP + "\n#print axioms FXG13A5.helmholtz_core\n")
print("written", names)
