import LCC5_W1
import LCC5_Cone
import LCC4_Main
/-! A gravity wave alone on the expanding universe, and waves that vary along one direction. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC5
open LCC1 LCC2
open LCC3 hiding F1 F2 F3 F4 F5 not_f1 not_f2 not_f3 not_f4 not_f5
open LCC4 hiding F1 F2 F3 F4 F5 not_f1 not_f2 not_f3 not_f4 not_f5

lemma calm_smooth (k : ℕ) (T : Set ℝ) : Smooth T (calm k) :=
  ⟨fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const,
    fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ _ => contDiffAt_const, fun _ _ _ => ⟨0, fun _ _ _ => by simp [calm]⟩⟩

lemma stir_calm {k : ℕ} (F : World k) (a : ℝ → ℝ) (r : ℝ) : stir F a (calm k) r = F := by
  have b : ∀ e, bend a (calm k).A (calm k).B (calm k).C e = 0 := fun e => by
    ext i j; simp only [bend, calm]; split_ifs <;> simp [D]
  have g : (fun e => F.g e + r • bend a (calm k).A (calm k).B (calm k).C e) = F.g := by funext e; rw [b]; simp
  unfold stir; rw [g]; simp [calm]

section
variable {k : ℕ} {w : Law} {M m f : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ}
/-- no ripple at all is a ripple the action allows -/
lemma calm_rides (h : Home w M m f T a nu mu) : Rides w (spread M m f) T (cosmos k a nu mu) a (calm k) := by
  have F : Fine T (fun _ => 1) a := ⟨fun _ _ => contDiffAt_const, fun t ht => (h.smooth t ht).of_le (by simp), fun _ _ => one_pos, h.pos⟩
  have c : ∀ (q : ℝ) (φ : ℝ → ℝ), (∀ t ∈ T, φ t = q / a t ^ 3) → ContinuousOn φ T := fun q φ hφ =>
    (continuousOn_const.div (ContinuousOn.pow (fun t ht => (h.smooth t ht).continuousAt.continuousWithinAt) 3) fun t ht => (pow_pos (h.pos t ht) 3).ne').congr hφ
  have S := (x4 k w M m f T _ _ _ _ _ _ h.op F continuousOn_const (c _ _ h.ex.nu) continuousOn_const (c _ _ h.ex.mu)).2 h.ex
  have one : ∀ g : ℝ → ℝ, HasDerivAt g 0 0 → First fun _ s => g s := fun g hg => ⟨fun _ => 0, Eventually.of_forall fun _ => hg, rfl, hasDerivAt_const _ _⟩
  refine ⟨fun H hs hH => ?_, fun f hf => ?_, fun f hf => ?_, fun f hf => ?_, fun f hf => ?_, fun V hV => ?_, fun V hV => ?_, fun V hV => ?_, fun V hV => ?_, fun j V hV => ?_⟩ <;> simp only [stir_calm]
  · exact one _ (S.metric H hs hH)
  · exact one _ (S.y f hf)
  · exact one _ (S.nu f hf)
  · exact one _ (S.kap f hf)
  · exact one _ (S.mu f hf)
  · exact one _ (S.P V hV)
  · exact one _ (S.Q V hV)
  · exact one _ (S.Z V hV)
  · exact one _ (S.Xi V hV)
  · exact one _ (S.v j V hV)

/-- a gravity wave alone -/
lemma solo (h : Home w M m f T a nu mu) {γ : Event → Fin 3 → Fin 3 → ℝ} (hγ : Cross T γ) : Allows w (spread M m f) T (sway (cosmos k a nu mu) a (calm k) γ) ↔ Waves T a γ :=
  (w1 k w M m f T a nu mu (calm k) γ h (calm_smooth k T) hγ).1 (calm_rides h)
end

/-! ### waves along one direction -/
section
variable {T : Set ℝ} {q : Space} {E : Fin 3 → Fin 3 → ℝ} {φ : Event → ℝ}
lemma plain_cross (hE : Plain q E) (cφ : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ φ e) (g : Event → ℝ) (s : ∀ e, e 0 ∈ T → ∀ i : Fin 3, D i.succ φ e = q i * g e) : Cross T fun e i j => φ e * E i j where
  smooth i j e he := (cφ e he).mul contDiffAt_const
  symm e _ i j := by rw [hE.symm i j]
  trace e _ := by rw [← Finset.mul_sum, hE.trace, mul_zero]
  even e he j := by
    have : ∀ i : Fin 3, D i.succ (fun z => φ z * E i j) e = g e * (q i * E i j) := fun i => by
      rw [D_mul ((cφ e he).differentiableAt (by simp)) (differentiableAt_const _), s e he i]; simp [D]; ring
    simp only [this]; rw [← Finset.mul_sum, hE.even, mul_zero]

lemma plain_waves (hO : IsOpen T) {a : ℝ → ℝ} (cφ : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ φ e) :
    Waves T a (fun e i j => φ e * E i j) ↔ ∀ e, e 0 ∈ T → ∀ i j, (D 0 (D 0 φ) e + 3 * hub a (e 0) * D 0 φ e - lap φ e / a (e 0) ^ 2) * E i j = 0 := by
  refine forall₂_congr fun e he => forall₂_congr fun i j => ?_
  have one : ∀ (c : Fin 4) (ψ : Event → ℝ) (z : Event), ContDiffAt ℝ ∞ ψ z → D c (fun z => ψ z * E i j) z = D c ψ z * E i j := fun c ψ z hz => by
    rw [D_mul (hz.differentiableAt (by simp)) (differentiableAt_const _)]; simp [D]
  have two : ∀ c : Fin 4, D c (D c fun z => φ z * E i j) e = D c (D c φ) e * E i j := fun c => by
    have n : D c (fun z => φ z * E i j) =ᶠ[𝓝 e] fun z => D c φ z * E i j := by filter_upwards [(slab hO).mem_nhds he] with z hz using one c φ z (cφ z hz)
    rw [D_near n c, one c _ e (cd_D (cφ e he) c)]
  unfold lap
  simp only [two, one 0 φ e (cφ e he)]
  rw [← Finset.sum_mul]
  constructor <;> intro h
  · linear_combination h
  · linear_combination h
end
end LCC5
