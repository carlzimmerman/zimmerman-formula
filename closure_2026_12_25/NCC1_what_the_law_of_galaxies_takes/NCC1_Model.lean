import NCC1_Statement
/-! The push a0 s/(a0 + s), used as an example. -/
open Set Filter Topology
namespace NCC1
lemma model_fluid {a0 : ℝ} (ha : 0 < a0) : Fluid fun s => a0 * s / (a0 + s) := by
  refine ⟨(continuousOn_const.mul continuousOn_id).div (continuousOn_const.add continuousOn_id) fun x hx => ?_, fun x hx y hy h => ?_, fun s hs => ?_⟩
  · have : (0 : ℝ) < x := hx
    exact (by positivity : (0 : ℝ) < a0 + x).ne'
  · have hx' : (0 : ℝ) < x := hx
    have hy' : (0 : ℝ) < y := hy
    show a0 * x / (a0 + x) ≤ a0 * y / (a0 + y)
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    nlinarith [mul_nonneg (sq_nonneg a0) (sub_nonneg.2 h)]
  · positivity
lemma model_less {a0 s : ℝ} (ha : 0 < a0) (hs : 0 < s) : 0 < a0 * s / (a0 + s) ∧ a0 * s / (a0 + s) < s := by
  refine ⟨by positivity, ?_⟩
  rw [div_lt_iff₀ (by positivity)]; nlinarith [mul_pos hs hs]
lemma model_equal {a0 : ℝ} (ha : 0 < a0) : Equal (fun s => a0 * s / (a0 + s)) a0 := by
  have t : Tendsto (fun s : ℝ => 1 / (a0 + s)) (𝓝[>] 0) (𝓝 (1 / a0)) := by
    have : ContinuousAt (fun s : ℝ => 1 / (a0 + s)) 0 := continuousAt_const.div (continuousAt_const.add continuousAt_id) (by simpa using ha.ne')
    have := this.tendsto.mono_left (nhdsWithin_le_nhds (s := Ioi 0))
    simpa using this
  refine t.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with s hs
  have : (0 : ℝ) < s := hs
  field_simp; ring
end NCC1
