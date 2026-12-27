import LCC15_FamOf
import LCC15_State
import LCC15_Coer
/-! Near a given slice the same matter and the same box: tools. What is small far along a filter has one size o that goes to zero; one continuous round function is bounded. Helpers in the namespace LCC15.Beside. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
namespace Beside
/-- as small as one likes far along l: then at most o, for some o that goes to zero -/
lemma size_of {ι α : Type*} {l : Filter ι} {f : ι → α → ℝ} (h : ∀ ε : ℝ, 0 < ε → ∀ᶠ i in l, ∀ x, |f i x| ≤ ε) :
    ∃ o : ι → ℝ, (∀ i, 0 ≤ o i) ∧ Tendsto o l (𝓝 0) ∧ Od l o f := by
  let T : ι → Set ℝ := fun i => {ε | 0 ≤ ε ∧ ∀ x, |f i x| ≤ ε}
  have o0 : ∀ i, 0 ≤ sInf (T i) := fun i => Real.sInf_nonneg fun a ha => ha.1
  refine ⟨fun i => sInf (T i), o0, ?_, 1, zero_le_one, ?_⟩
  · rw [Metric.tendsto_nhds]
    intro ε hε
    filter_upwards [h (ε / 2) (by positivity)] with i hi
    have : sInf (T i) ≤ ε / 2 := csInf_le ⟨0, fun a ha => ha.1⟩ ⟨by positivity, hi⟩
    rw [Real.dist_eq, sub_zero, abs_of_nonneg (o0 i)]; linarith
  · filter_upwards [h 1 one_pos] with i hi x
    rw [one_mul, abs_of_nonneg (o0 i)]
    exact le_csInf ⟨1, zero_le_one, hi⟩ fun a ha => ha.2 x
/-- no jumps and round the circle: bounded -/
lemma sup_of {A : ℝ} (hA : 0 < A) {f : ℝ → ℝ} (c : Continuous f) (p : Function.Periodic f A) : ∃ C, 0 ≤ C ∧ ∀ x, |f x| ≤ C := by
  obtain ⟨C, h⟩ := (isCompact_Icc (a := (0 : ℝ)) (b := A)).exists_bound_of_continuousOn c.continuousOn
  refine ⟨|C|, abs_nonneg _, fun x => ?_⟩
  obtain ⟨y, hy, e⟩ := inbox hA p x
  rw [e]; exact (h y hy).trans (le_abs_self _)
lemma bd_of {ι : Type*} {l : Filter ι} {A : ℝ} (hA : 0 < A) {f : ℝ → ℝ} (c : Continuous f) (p : Function.Periodic f A) : Bd l fun _ => f := by
  obtain ⟨C, C0, h⟩ := sup_of hA c p; exact ⟨C, C0, .of_forall fun _ => h⟩
/-- and above zero everywhere: by a fixed number -/
lemma lo_of {ι : Type*} {l : Filter ι} {A : ℝ} (hA : 0 < A) {f : ℝ → ℝ} (c : Continuous f) (p : Function.Periodic f A) (h : ∀ x, 0 < f x) : Lo l fun _ => f := by
  obtain ⟨z, _, hz⟩ := (isCompact_Icc (a := (0 : ℝ)) (b := A)).exists_isMinOn (nonempty_Icc.2 hA.le) c.continuousOn
  refine ⟨f z, h z, .of_forall fun _ x => ?_⟩
  obtain ⟨y, hy, e⟩ := inbox hA p x
  exact (show f z ≤ f y from hz hy).trans_eq e.symm
lemma od_zero {ι α : Type*} {l : Filter ι} {e : ι → ℝ} {f : ι → α → ℝ} (h : ∀ i x, f i x = 0) : Od l e f := Od.zero.congr fun i x => (h i x).symm
lemma on_zero {ι : Type*} {l : Filter ι} {e f : ι → ℝ} (h : ∀ i, f i = 0) : On l e f := On.zero.congr fun i => (h i).symm
lemma od_back {ι α : Type*} {l : Filter ι} {f : ι → α → ℝ} (h : Od l (fun _ => 0) f) : ∀ᶠ i in l, ∀ x, f i x = 0 := by
  obtain ⟨C, _, h⟩ := h
  filter_upwards [h] with i hi x
  exact abs_nonpos_iff.1 ((hi x).trans_eq (by simp))
/-- a world of flat sheets is one on every shorter stretch of times -/
lemma flat_mono {k : ℕ} {K : Fin k → Kind} {I J : Set ℝ} {S : Story k} (h : I ⊆ J) (F : Flat K J S) : Flat K I S where
  stuff := F.stuff
  clock e he := F.clock e (h he)
  shape e he := F.shape e (h he)
  round e he := F.round e (h he)
  push e he := F.push e (h he)
  places j e he := F.places j e (h he)
/-- calm charge for rest mass -/
lemma charge_le {k : ℕ} {K : Fin k → Kind} {B : ℝ} (hC : Carried K B) (h0 : ∀ j q, 0 ≤ Km K j q) : ∃ B, 0 ≤ B ∧ ∀ j q, |Kh K j q| ≤ B * Km K j q := by
  refine ⟨|B| * ∑ j, |(K j).f|, by positivity, fun j q => ?_⟩
  have a : |Kc K j q| ≤ |B| * Km K j q := (hC j _).trans (mul_le_mul_of_nonneg_right (le_abs_self B) (h0 j q))
  have b : |(K j).f| ≤ ∑ j, |(K j).f| := Finset.single_le_sum (f := fun j => |(K j).f|) (fun _ _ => abs_nonneg _) (Finset.mem_univ j)
  unfold Kh; rw [abs_mul]
  calc _ ≤ |B| * Km K j q * ∑ j, |(K j).f| := mul_le_mul a b (abs_nonneg _) (mul_nonneg (abs_nonneg _) (h0 j q))
    _ = _ := by ring
section slice
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A B t : ℝ} {S S' : Story k}
lemma vol_pos (hA : 0 < A) (s : Slc A t S) : 0 < LV S A t := by
  have c : Continuous fun x => Lr S t x * Lb S t x ^ 3 := by
    have a := s.B.exp.cont; have b := s.r.1
    simp only [s.b.2] at a; fun_prop
  exact intervalIntegral.intervalIntegral_pos_of_pos (c.intervalIntegrable _ _) (fun x => mul_pos (s.r.2.2 x) (pow_pos (s.b.1 x) 3)) hA
/-- the even numbers are told by the moving data -/
lemma even_same (hA : 0 < A) (hK : Stuff K A) (oJ : IsOpen J) (ht : t ∈ J) (M : Motion w K J A S) (M' : Motion w K J A S') (F : Flat K J S) (F' : Flat K J S') (m : Mov K A t S S') :
    S'.F.mu (pt t 0) = S.F.mu (pt t 0) ∧ S'.F.nu (pt t 0) = S.F.nu (pt t 0) := by
  have p := (vol_pos hA (slc oJ hA hK M F ht)).ne'
  have a := flat_mu oJ hA hK M F ht; have a' := flat_mu oJ hA hK M' F' ht
  have b := flat_nu oJ hA hK M F ht; have b' := flat_nu oJ hA hK M' F' ht
  rw [m.V] at a' b'
  exact ⟨mul_right_cancel₀ p (a'.trans a.symm), mul_right_cancel₀ p (b'.trans b.symm)⟩
end slice
end Beside
end LCC15
