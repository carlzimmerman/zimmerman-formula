import ELV1.Witness6

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3

theorem contDiff_psiW_control {c : ℝ} (hc : 0 < c) : ContDiff ℝ 2 (psiW c) := by
  rw [contDiff_iff_contDiffAt]
  intro z
  by_cases hz : rsq z < c ^ 2
  · have hev : psiW c =ᶠ[𝓝 z] fun _ => 0 :=
      eventually_of_mem ((isOpen_axis c).mem_nhds hz) fun y hy => psiW_zero_near_axis hc hy
    exact contDiffAt_const.congr_of_eventuallyEq hev
  · have hpos : 0 < rsq z := lt_of_lt_of_le (by positivity) (not_lt.1 hz)
    exact ((contDiff_chiW (n := 2)).contDiffAt.comp z (contDiff_apply ℝ ℝ (0 : Fin 4)).contDiffAt).mul
      (contDiffAt_fW c hpos)

end ELV1.D3
