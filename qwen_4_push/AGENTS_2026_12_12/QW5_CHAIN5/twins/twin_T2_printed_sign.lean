import QW5Chain5Core

/-! TWIN T2 (must FAIL on content): the PRINTED `+2 C_u/u` restored inside a theorem that needs the
record's `-2` form. On the cubic zero-polarization family `C = Q = A + B u^3` the printed left side
is `12 B u != 0` while the right side is `0`, so the proof must fail. Control:
controls/control_T2_printed_sign.lean (the refined `-2` form, which holds). -/

namespace QW5Chain5

theorem twin_printed_holds {A B eta u : ℝ} (hB : B ≠ 0) (hu : u ≠ 0) :
    deriv (deriv (fun v : ℝ => A + B * v ^ 3)) u + 2 * deriv (fun v : ℝ => A + B * v ^ 3) u / u
      = -eta ^ 2 * ((A + B * u ^ 3) - (A + B * u ^ 3))
          / (1 - |((A + B * u ^ 3) - (A + B * u ^ 3)) / u ^ 2|) := by
  rw [deriv_deriv_cubic, deriv_cubic]
  simp only [sub_self, zero_div]
  field_simp
  ring

end QW5Chain5

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
