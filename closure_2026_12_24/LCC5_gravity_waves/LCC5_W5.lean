import LCC5_Solo
import LCC5_W5b
/-! W5. Waves of one length. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC5
open LCC1 LCC2
open LCC3 hiding F1 F2 F3 F4 F5 not_f1 not_f2 not_f3 not_f4 not_f5
open LCC4 hiding F1 F2 F3 F4 F5 not_f1 not_f2 not_f3 not_f4 not_f5

lemma tone_cross {T : Set ℝ} {q : Space} {E : Fin 3 → Fin 3 → ℝ} {h : ℝ → ℝ} (hO : IsOpen T) (hE : Plain q E) (ch : Cn T h) : Cross T fun e i j => h (e 0) * Real.cos (phase q e) * E i j := by
  have c : Co T q h fun e => h (e 0) * Real.cos (phase q e) := fun e _ => rfl
  exact plain_cross hE (fun e he => (time_cd (ch _ he)).mul (Real.contDiff_cos.contDiffAt.comp e (ph_cd q).contDiffAt)) (fun e => -(h (e 0)) * Real.sin (phase q e)) fun e he i => by
    rw [c.x hO ch.sl i e he]; ring

lemma tone_waves {T : Set ℝ} {q : Space} {E : Fin 3 → Fin 3 → ℝ} {a h : ℝ → ℝ} (hO : IsOpen T) (h0 : E ≠ 0) (ch : Cn T h) :
    Waves T a (fun e i j => h (e 0) * Real.cos (phase q e) * E i j) ↔ Rings q T a h := by
  have c : Co T q h fun e => h (e 0) * Real.cos (phase q e) := fun e _ => rfl
  have c1 := c.t hO ch.sl
  have c2 := c1.t hO ch.d.sl
  have cl := c.lap hO ch.sl
  refine (plain_waves (φ := fun e => h (e 0) * Real.cos (phase q e)) (E := E) hO fun e he => (time_cd (ch _ he)).mul (Real.contDiff_cos.contDiffAt.comp e (ph_cd q).contDiffAt)).trans ?_
  constructor
  · intro H t ht
    obtain ⟨i, j, ne⟩ : ∃ i j, E i j ≠ 0 := by
      by_contra n; push Not at n; exact h0 (by funext i j; exact n i j)
    let e : Event := Fin.cons t fun _ => 0
    have he : e 0 ∈ T := ht
    have ph : phase q e = 0 := by simp [phase, e]
    have := (mul_eq_zero.1 (H e he i j)).resolve_right ne
    rw [c2 e he, c1 e he, cl e he, ph, Real.cos_zero, show e 0 = t from rfl] at this
    linear_combination this
  · intro H e he i j
    rw [c2 e he, c1 e he, cl e he]
    linear_combination Real.cos (phase q e) * E i j * H _ he

theorem w5 : W5 := by
  refine ⟨?_, ring_ex, fun T a h q t0 t1 _ ca pa up ch hR h01 hI => ring_fade T a h q t0 t1 ca pa up ch hR h01 hI⟩
  intro k w M m f T a nu mu q E h H hE h0 ch
  have C := tone_cross H.op hE ch
  exact ⟨C, (solo H C).trans (tone_waves H.op h0 ch)⟩
end LCC5
