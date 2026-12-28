import LCC21_Sheet
/-! Sums over space-time that vanish for every change that is felt only in a bounded piece of it: by parts along the height; slopes in the other directions; and a kind that runs along the sheets against one at rest. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21
open LCC1 LCC2 LCC3 LCC13
open LCC4 (emb spot_emb)
open LCC19.Whole (TT Chg slo slo_of)

def Null (g : Event → ℝ) : Prop := Integrable g ∧ ∫ e, g e = 0
lemma Null.add {g h : Event → ℝ} (a : Null g) (b : Null h) : Null fun e => g e + h e := ⟨a.1.add b.1, by rw [integral_add a.1 b.1, a.2, b.2, add_zero]⟩
lemma Null.sum {ι : Type*} {t : Finset ι} {g : ι → Event → ℝ} (a : ∀ i ∈ t, Null (g i)) : Null fun e => ∑ i ∈ t, g i e :=
  ⟨integrable_finsetSum _ fun i hi => (a i hi).1, by rw [integral_finsetSum _ fun i hi => (a i hi).1]; exact Finset.sum_eq_zero fun i hi => (a i hi).2⟩
lemma Null.of {g h : Event → ℝ} (a : Null g) (e : ∀ x, h x = g x) : Null h := by rwa [show h = g from funext e]

section
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {J : Set ℝ} {f : Event → E} (hf : LCC3.Bump J f) (L : E →L[ℝ] ℝ)
include hf
lemma part_cd : ContDiff ℝ 1 (fun e => L (f e)) ∧ HasCompactSupport fun e => L (f e) := ⟨(L.contDiff.comp hf.1).of_le (by simp), hf.2.1.comp_left (map_zero L)⟩
lemma part_D (e : Event) (c : Fin 4) : D c (fun z => L (f z)) e = L (fderiv ℝ f e (Pi.single c 1)) :=
  congrArg (fun M => M (Pi.single c 1)) (L.hasFDerivAt.comp e ((hf.1.differentiable (by simp)) e).hasFDerivAt).fderiv
/-- by parts along the height -/
lemma null_high {b b' : ℝ → ℝ} (hb : ∀ x, HasDerivAt b (b' x) x) (cb : Continuous b') : Null fun e => b' (e 1) * L (f e) + b (e 1) * L (fderiv ℝ f e (Pi.single 1 1)) := by
  obtain ⟨a, c⟩ := part_cd hf L
  have cB : Continuous b := continuous_iff_continuousAt.2 fun x => (hb x).continuousAt
  have p := by_parts a c hb cb 1
  have i := whole_D a c cB 1
  simp only [part_D hf L, ite_true] at p i
  exact ⟨(whole a c cb).add i, by rw [integral_add (whole a c cb) i, p, add_neg_cancel]⟩
/-- slopes along the sheets, and in time -/
lemma null_side {b : ℝ → ℝ} (hb : ContDiff ℝ 1 b) {c : Fin 4} (hc : c ≠ 1) : Null fun e => b (e 1) * L (fderiv ℝ f e (Pi.single c 1)) := by
  obtain ⟨a, d⟩ := part_cd hf L
  have p := by_parts a d (fun x => ((hb.differentiable (by simp)) x).hasDerivAt) (hb.continuous_deriv (by simp)) c
  have i := whole_D a d hb.continuous c
  simp only [part_D hf L, hc, ite_false] at p i
  exact ⟨i, p⟩
/-- a kind that runs along the sheets against one at rest -/
lemma null_shift (r : ℝ) (j : Fin 5) {b : ℝ → ℝ} (cb : Continuous b) : Null fun e => b (e 1) * L (f e) - b (e 1) * L (f (spot (fun z : Event => z 0 • run r j) e)) := by
  obtain ⟨a, d⟩ := part_cd hf L
  have i := whole a d cb
  have cg : Continuous fun e : Event => b (e 1) * L (f e) := (cb.comp (continuous_apply 1)).mul a.continuous
  obtain ⟨l, hl, V, hV⟩ : ∃ l : Fin 3, l ≠ 0 ∧ ∃ V : ℝ, run r j = V • (EuclideanSpace.single l 1 : Space) := by
    fin_cases j
    · exact ⟨1, by decide, 0, by simp [run]⟩
    · exact ⟨1, by decide, r, rfl⟩
    · exact ⟨1, by decide, -r, by simp [run]⟩
    · exact ⟨2, by decide, r, rfl⟩
    · exact ⟨2, by decide, -r, by simp [run]⟩
  have h1 : ∀ e : Event, spot (fun z : Event => z 0 • run r j) e 1 = e 1 := fun e => by show e 1 + e 0 * run r j 0 = e 1; rw [run_flat]; ring
  have sh := by_shift l hl V cg
  have cs : Continuous fun e : Event => spot (fun z : Event => z 0 • run r j) e := by
    refine continuous_pi fun c => Fin.cases ?_ (fun i => ?_) c
    · exact continuous_apply 0
    · show Continuous fun e : Event => e i.succ + e 0 * run r j i; fun_prop
  have inv : ∀ e : Event, spot (fun z : Event => z 0 • (-run r j)) (spot (fun z : Event => z 0 • run r j) e) = e := fun e => by
    funext c; refine Fin.cases rfl (fun i => ?_) c
    show e i.succ + e 0 * run r j i + e 0 * (-run r j i) = e i.succ; ring
  have cs' : Continuous fun e : Event => spot (fun z : Event => z 0 • (-run r j)) e := by
    refine continuous_pi fun c => Fin.cases ?_ (fun i => ?_) c
    · exact continuous_apply 0
    · show Continuous fun e : Event => e i.succ + e 0 * (-run r j i); fun_prop
  have i' : Integrable fun e : Event => b (e 1) * L (f (spot (fun z : Event => z 0 • run r j) e)) := by
    refine (((cb.comp (continuous_apply 1)).mul (a.continuous.comp cs))).integrable_of_hasCompactSupport ?_
    refine HasCompactSupport.intro (d.isCompact.image cs') fun e he => ?_
    have : L (f (spot (fun z : Event => z 0 • run r j) e)) = 0 := image_eq_zero_of_notMem_tsupport (f := fun e => L (f e)) fun q => he ⟨_, q, inv e⟩
    show b (e 1) * L (f (spot (fun z : Event => z 0 • run r j) e)) = 0; rw [this, mul_zero]
  refine ⟨i.sub i', ?_⟩
  rw [integral_sub i i', sub_eq_zero, ← sh]
  refine integral_congr_ae (ae_of_all _ fun e => ?_)
  show b (spot (fun z : Event => z 0 • (V • (EuclideanSpace.single l 1 : Space))) e 1) * L (f (spot (fun z : Event => z 0 • (V • (EuclideanSpace.single l 1 : Space))) e)) = _
  rw [← hV, h1]
end
end LCC21
