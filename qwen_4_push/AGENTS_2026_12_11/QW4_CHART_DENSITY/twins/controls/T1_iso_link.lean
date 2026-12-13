import QW4CD_Main

/-!
# Control for T1 — MUST COMPILE

Lane QW4_CHART_DENSITY, wave 2026-12-11. Carl's decision (2026-12-11). Information only; adopts nothing;
changes no gate word.

The mutation undone: the gauge-fixed value and the unfixed value at the same jet are DIFFERENT (the twin's
equality is refuted: -2894/39375 against 20276/30625), and on the slice R = r A they agree by construction
(`Rs_iso_link`).
-/

namespace QW4CD

/-- the gauge-fixed (R = r A) value at the G1 jet. -/
theorem t1_control_value :
    RsIso (3 / 2) (1 / 2) (-(1 / 3)) (5 / 2) (-(1 / 4)) (2 / 7) 1 = -(2894 / 39375) := by
  unfold RsIso RsU
  norm_num

/-- the honest control: at the G1 jet the gauge-fixed and unfixed values differ. -/
theorem t1_control_ne :
    RsIso (3 / 2) (1 / 2) (-(1 / 3)) (5 / 2) (-(1 / 4)) (2 / 7) 1 ≠
      RsU (3 / 2) (1 / 2) (-(1 / 3)) (5 / 2) (-(1 / 4)) (2 / 7) (7 / 4) (3 / 5) (-(2 / 9)) := by
  rw [t1_control_value, planted_G1]
  norm_num

/-- the slice identity the twin ignores: on R = r A the two Ricci scalars are the same object. -/
theorem t1_control_slice (n n1 n2 a a1 a2 r : ℝ) :
    RsU n n1 n2 a a1 a2 (r * a) (a + r * a1) (2 * a1 + r * a2) = RsIso n n1 n2 a a1 a2 r :=
  Rs_iso_link n n1 n2 a a1 a2 r

end QW4CD

/-! qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word. -/
