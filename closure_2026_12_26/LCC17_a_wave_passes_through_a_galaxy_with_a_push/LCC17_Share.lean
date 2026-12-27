import LCC17_S1
/-! WHAT OF THE STORE IS IN THE GALAXY goes to zero, in the past and in the future. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
open LCC10 (Shape)
set_option synthInstance.maxHeartbeats 400000 in
set_option synthInstance.maxSize 2000 in
noncomputable instance iJ : ContinuousSMul ℝ (Jt 2) := inferInstance
/-- a reading that is the same at all places of a ball, and nothing outside, fades as one likes -/
lemma cut_fad (R : ℝ) (v : Jt 2) : Fad Z0 univ fun e => bx R (place e) • v := by
  have b := fun (m : ℕ) (c : ℝ) => ((bx_De (Z := Z0) (J := univ) R m).cmul c).congr (F' := fun e => bx R (place e) * c) fun e _ _ => mul_comm _ _
  have b2 := fun (R' : ℝ) (m : ℕ) (c : ℝ) => ((bx_De (Z := Z0) (J := univ) R' 0).mul (b m c)).mono (m' := m) (by omega)
  exact { a := b 1 _, d := b 1 _, s := fun i l => b 1 _, b := fun i => b 1 _, p := fun i => b 2 _, x := fun R' m g i => b2 R' m _, da := fun i => b 2 _, dd := fun i => b 2 _, du := fun i => b 2 _,
          st := fun i l => b 2 _, ds := fun m i l => b 2 _, db := fun i l => b 2 _, v := fun R' m g i => b2 R' m _ }
lemma stockD {j : Event → Jt 2} (h : Fad Z0 univ j) : De Z0 univ 4 fun e => stock cc gk gs (place e) (j e) := (((env0.q1_De h).add (env0.mat_De h).1).cmul 2).sub (env0.QQ_De h)
lemma stock_q {x : Space} (h : x ∉ Z0) : Quad fun j : Jt 2 => stock cc gk gs x j := by
  have a1 : Quad fun j : Jt 2 => q1 cc gs x j := (Quad.sum _ fun i => Quad.sum _ fun l => Quad.mul (ltw i l) (ltw i l)).cmul _
  have a2 : Quad fun j : Jt 2 => q2 gk gs x j := Quad.sum _ fun h => (Quad.sum _ fun i => Quad.mul (lga h i) (lga h i)).cmul _
  have t := two_diff home0 h
  exact ((a1.add a2).cmul 2).sub (QQ_quad cc gk gs t.1 t.2)
/-- each reading, at all places of the ball at once -/
lemma one_bd (R : ℝ) (v : Jt 2) : ∃ B, 0 ≤ B ∧ ∀ x ∉ Z0, ‖x‖ ≤ R → |stock cc gk gs x v| ≤ B := by
  obtain ⟨B, B0, b⟩ := (stockD (cut_fad (R + 1) v)).bd 0 0 (fun _ _ => trivial)
  refine ⟨B, B0, fun x hx hR => ?_⟩
  have := b (pt 0 x) (by simp [pt_time]) (by rwa [place_pt])
  rw [place_pt, show bx (R + 1) x = 1 from ite_eq_left (by linarith), one_smul] at this
  exact this.trans (div_le_self B0 (one_le_pow₀ (by linarith [norm_nonneg x])))
/-- so the store at a place of the ball is no more than C times the square of the reading -/
theorem all_bd (R : ℝ) : ∃ C, 0 ≤ C ∧ ∀ x ∉ Z0, ‖x‖ ≤ R → ∀ j : Jt 2, |stock cc gk gs x j| ≤ C * ‖j‖ ^ 2 := by
  classical
  let b := Module.finBasis ℝ (Jt 2)
  choose M M0 hM using fun v => one_bd R v
  let L := fun a => LinearMap.toContinuousLinearMap (b.coord a)
  refine ⟨∑ a, ∑ a', ‖L a‖ * ‖L a'‖ * ((M (b a + b a') + M (b a) + M (b a')) / 2), Finset.sum_nonneg fun a _ => Finset.sum_nonneg fun a' _ => ?_, fun x hx hR j => ?_⟩
  · have := M0 (b a + b a'); have := M0 (b a); have := M0 (b a'); positivity
  obtain ⟨B, sy, q'⟩ := stock_q hx
  have q : ∀ u : Jt 2, stock cc gk gs x u = B u u := q'
  have p : ∀ u v, B u v = (stock cc gk gs x (u + v) - stock cc gk gs x u - stock cc gk gs x v) / 2 := fun u v => by
    rw [q, q, q]; simp only [map_add, LinearMap.add_apply]; rw [sy v u]; ring
  have e : stock cc gk gs x j = ∑ a, ∑ a', b.coord a j * b.coord a' j * B (b a) (b a') := by
    rw [q]; conv_lhs => rw [← b.sum_repr j]
    simp only [map_sum, LinearMap.sum_apply, map_smul, LinearMap.smul_apply, smul_eq_mul, Finset.mul_sum, Module.Basis.coord_apply]
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun a' _ => by ring
  have cb : ∀ a, |b.coord a j| ≤ ‖L a‖ * ‖j‖ := fun a => (L a).le_opNorm j
  rw [e, Finset.sum_mul]
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun a _ => ?_)
  rw [Finset.sum_mul]; refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun a' _ => ?_)
  have k : |B (b a) (b a')| ≤ (M (b a + b a') + M (b a) + M (b a')) / 2 := by
    rw [p, abs_div, abs_two]; refine div_le_div_of_nonneg_right ?_ zero_le_two
    have := hM (b a + b a') x hx hR; have := hM (b a) x hx hR; have := hM (b a') x hx hR
    exact (abs_sub _ _).trans (add_le_add ((abs_sub _ _).trans (add_le_add ‹_› ‹_›)) ‹_›)
  rw [abs_mul, abs_mul]
  calc _ ≤ (‖L a‖ * ‖j‖) * (‖L a'‖ * ‖j‖) * ((M (b a + b a') + M (b a) + M (b a')) / 2) := by have := cb a; have := cb a'; gcongr
    _ = _ := by ring
/-! ### all that is read of the wave fades within a ball -/
def Go (F : Event → ℝ) : Prop := ∀ R q : ℝ, 0 < q → ∃ T : ℝ, ∀ e, ‖place e‖ ≤ R → place e ∉ Z0 → T ≤ |e 0| → |F e| ≤ q
lemma Go.of {F : Event → ℝ} (h : Leaves F) : Go F := fun R q q0 => by obtain ⟨T, k⟩ := h R q q0; exact ⟨T, fun e a _ b => k e a b⟩
lemma Go.zero {F : Event → ℝ} (h : ∀ e, F e = 0) : Go F := fun R q q0 => ⟨0, fun e _ _ _ => by rw [h, abs_zero]; exact q0.le⟩
lemma Go.pi {ι : Type*} [Fintype ι] {V : Type*} [SeminormedAddCommGroup V] {F : Event → ι → V} (h : ∀ i, Go fun e => ‖F e i‖) : Go fun e => ‖F e‖ := fun R q q0 => by
  choose T hT using fun i => h i R q q0
  refine ⟨∑ i, |T i|, fun e a b c => ?_⟩
  rw [abs_norm]
  refine (pi_norm_le_iff_of_nonneg q0.le).2 fun i => ?_
  have := hT i e a b ((le_abs_self _).trans ((Finset.single_le_sum (f := fun i => |T i|) (fun _ _ => abs_nonneg _) (Finset.mem_univ i)).trans c))
  rwa [abs_norm] at this
lemma Go.abs {F : Event → ℝ} (h : Go F) : Go fun e => ‖F e‖ := fun R q q0 => by obtain ⟨T, k⟩ := h R q q0; exact ⟨T, fun e a b c => by rw [abs_norm]; exact k e a b c⟩
lemma Go.pair {V W : Type*} [SeminormedAddCommGroup V] [SeminormedAddCommGroup W] {F : Event → V} {G : Event → W} (h : Go fun e => ‖F e‖) (h' : Go fun e => ‖G e‖) : Go fun e => ‖(F e, G e)‖ := fun R q q0 => by
  obtain ⟨T, k⟩ := h R q q0; obtain ⟨T', k'⟩ := h' R q q0
  refine ⟨max T T', fun e a b c => ?_⟩
  have := k e a b ((le_max_left _ _).trans c); have := k' e a b ((le_max_right _ _).trans c)
  rw [abs_norm] at *; exact max_le ‹_› ‹_›
/-- a vector, from its parts -/
lemma Go.vec {F : Event → Space} (h : ∀ i, Go fun e => F e i) : Go fun e => ‖F e‖ := fun R q q0 => by
  obtain ⟨T, k⟩ := Go.pi (F := fun e i => F e i) (fun i => (h i).abs) R (q / 3) (by positivity)
  refine ⟨T, fun e a b c => ?_⟩
  have := k e a b c; rw [abs_norm] at this ⊢
  have p := fun i => (pi_norm_le_iff_of_nonneg (by positivity)).1 this i
  rw [EuclideanSpace.norm_eq]; refine Real.sqrt_le_iff.2 ⟨q0.le, ?_⟩
  rw [Fin.sum_univ_three]
  have s := fun i => pow_le_pow_left₀ (norm_nonneg _) (p i) 2
  have := s 0; have := s 1; have := s 2; nlinarith
theorem jt_go : Go fun e => ‖jt (rip 0) e‖ := by
  obtain ⟨S, B, P, X⟩ := rip_leaves
  have z3 : Go fun e : Event => ‖(fun i : Fin 3 => D i.succ (fun _ : Event => (0 : ℝ)) e)‖ := .pi fun i => (Go.zero fun e => D00 _).abs
  refine .pair (.pair (.abs (.zero fun e => rfl)) (.pair (.abs (.zero fun e => rfl)) (.pair ?_ (.pair ?_ (.pair (.of P) ?_))))) (.pair (.pair z3 (.pair z3 z3)) (.pair (.pair ?_ (.pair ?_ ?_)) ?_))
  · exact .pi fun i => .pi fun j => (Go.of (S i j).1).abs
  · exact .vec fun i => .of (B i).1
  · exact .pi fun j => .of (X j).1
  · exact .pi fun i => .pi fun j => (Go.of ((S i j).2 0)).abs
  · exact .pi fun m => .pi fun i => .pi fun j => (Go.of ((S i j).2 m.succ)).abs
  · exact .pi fun i => .pi fun j => (Go.of ((B j).2 i)).abs
  · exact .pi fun j => .of (X j).2
end LCC17
