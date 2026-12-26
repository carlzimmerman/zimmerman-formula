import LCC14_Cloud
/-! The five altered statements are false. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb D_comm)
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix hmul)
set_option linter.unusedSectionVars false
variable {e : Event}

noncomputable def K0 : Fin 0 → Kind := fun j => j.elim0
/-- F1 is false: there is a gravity wave -/
theorem f1 : ¬F1 := fun h => s00_e1 (h exw K0 0 wave rfl exw_D (wave_around rfl exw_D) e1 0 0)
/-- F2 is false: it does not pass at twice light's speed -/
theorem f2 : ¬F2 := fun h => by
  have a := h exw K0 0 wave rfl exw_D (wave_around rfl exw_D) e1 0 0
  have b := congrFun (sh_wave 0 0) e1
  have a' : D 0 (D 0 fun z => sh g1 z 0 0) e1 = 2 ^ 2 * lap (fun z => sh g1 z 0 0) e1 := a
  exact lap_e1 (by linarith)

/-! F3: an even drift everywhere, which does not fade -/
lemma even_ok (v : Space) : Allowed exw K0 (empty 0) ∅ univ (Pb (k := 0) fun _ => v) ∧ Fair ∅ univ (Pb (k := 0) fun _ => v) ∧ Fair ∅ univ (rate (Pb (k := 0) fun _ => v)) := by
  have o := isOpen_univ (X := ℝ)
  have fa : Fair ∅ univ (Pb (k := 0) fun _ => v) := fPb o (Soft.sm o contDiff_const)
  have sb : ∀ e, spread (Pb (k := 0) fun _ => v).b e = 0 := fun e => Finset.sum_eq_zero fun i _ => (HasD.const (v i)).v
  have tw : ∀ i l, (fun z => twist (Pb (k := 0) fun _ => v) z i l) = fun _ => 0 := fun i l => funext fun z => by
    unfold twist; rw [sb, one0]; change D 0 (fun _ => (0 : ℝ)) z - D i.succ (fun _ => v l) z - D l.succ (fun _ => v i) z + _ = _
    rw [D00, (HasD.const (v l)).v, (HasD.const (v i)).v]; ring
  refine ⟨?_, fa, ?_⟩
  · refine flat_allowed rfl (home0 exw_D K0 0) (fun j => j.elim0) (fun j => j.elim0) fa (fun _ => rfl) (fun _ => rfl) (fun _ => rfl) (fun _ => rfl) (fun e l => Finset.sum_eq_zero fun i _ => D00 _) sb (fun e i l => ?_) (fun e l => ?_) (fun j => j.elim0) (fun e => Finset.sum_eq_zero fun i _ => D00 _) fun e => ?_
    · rw [tw, D00]; exact (Finset.sum_eq_zero fun m _ => by rw [show (D m.succ fun z => (Pb (k := 0) fun _ => v).s z i l) = fun _ => 0 from D_0 _]; exact D00 _).symm
    · rw [Finset.sum_eq_zero fun i _ => by rw [tw, D00]]; simp
    · simp only [Finset.univ_eq_empty (α := Fin 0), Finset.sum_empty]; exact Finset.sum_eq_zero fun i _ => D00 _
  · have : (fun e : Event => (WithLp.toLp 2 fun i => D 0 (fun _ : Event => v i) e : Space)) = fun _ => 0 := funext fun e => by ext i; exact (HasD.const _).v
    rw [rate_Pb, this]; exact fPb o (Soft.sm o contDiff_const)
/-- F3 is false: a ripple that need not fade may carry an even drift -/
theorem f3 : ¬F3 := fun h => by
  have q := h exw K0 0 (Pb fun _ => 0) (Pb fun _ => EuclideanSpace.single 0 1) rfl exw_D (fun H hH => by
    have key : ∀ v : Space, H = (Pb fun _ => v) → Allowed exw K0 (empty 0) ∅ univ H ∧ Fair ∅ univ H ∧ Fair ∅ univ (rate H) ∧ (∀ t : ℝ, Tendsto (fun x : Space => spread H.l (Fin.cons t fun i => x i)) (cocompact Space) (𝓝 0)) ∧ ∀ e j, ∑ i : Fin 3, D i.succ (fun z => H.s z i j) e = 0 := fun v q => by
      subst q; obtain ⟨a, b, c⟩ := even_ok v
      refine ⟨a, b, c, fun t => ?_, fun e j => Finset.sum_eq_zero fun i _ => D00 _⟩
      rw [show (fun x : Space => spread (Pb (k := 0) fun _ => v).l (Fin.cons t fun i => x i)) = fun _ => 0 from funext fun x => spread00 _]; exact tendsto_const_nhds
    rcases hH with r | r
    · exact key _ r
    · exact key _ r) (fun e _ => ⟨rfl, by rw [rate_Pb, rate_Pb]; rfl⟩) 0
  have := congrArg (fun v : Space => v 0) q
  change (EuclideanSpace.single 0 1 : Space) 0 = (0 : Space) 0 at this; simp at this

/-! F4: a flux that runs round and round -/
lemma round_ok {F : Event → ℝ} (h : Id' F) : Around exw K0 (empty 0) ∅ univ (Pp (k := 0) fun e => WithLp.toLp 2 fun i => U i F e) := by
  have o := isOpen_univ (X := ℝ)
  have ok : ∀ {F : Event → ℝ}, Id' F → Fair ∅ univ (Pp (k := 0) fun e => WithLp.toLp 2 fun i => U i F e) ∧ Far univ (Pp (k := 0) fun e => WithLp.toLp 2 fun i => U i F e) := fun h =>
    ⟨fPp o (jsm o (sm_vec fun i => (U_id h i).cd)), far_Pp (fun i => U_id h i) univ⟩
  have r : rate (Pp (k := 0) fun e => WithLp.toLp 2 fun i => U i F e) = Pp fun e => WithLp.toLp 2 fun i => U i (D 0 F) e := by
    rw [rate_Pp]; congr 1; funext e; ext i; exact congrFun (U_D h.cd i 0) e
  have sb : ∀ e, spread (Pp (k := 0) fun e => WithLp.toLp 2 fun i => U i F e).b e = 0 := spread00
  have tw : ∀ i l, (fun z => twist (Pp (k := 0) fun e => WithLp.toLp 2 fun i => U i F e) z i l) = fun _ => 0 := fun i l => funext fun z => by
    unfold twist; rw [sb, one0]; change D 0 (fun _ => (0 : ℝ)) z - D i.succ (fun _ => (0 : ℝ)) z - D l.succ (fun _ => (0 : ℝ)) z + _ = _
    rw [D00, D00, D00]; ring
  refine { allowed := ?_, fair := (ok h).1, fair' := by rw [r]; exact (ok (h.D 0)).1, far := (ok h).2, far' := by rw [r]; exact (ok (h.D 0)).2, helper := fun t _ => ?_, across := fun e _ l => Finset.sum_eq_zero fun i _ => D00 _ }
  · refine flat_allowed rfl (home0 exw_D K0 0) (fun j => j.elim0) (fun j => j.elim0) (ok h).1 (fun _ => rfl) (fun _ => rfl) (fun _ => rfl) (fun _ => rfl) (fun e l => Finset.sum_eq_zero fun i _ => D00 _) sb (fun e i l => ?_) (fun e l => ?_) (fun j => j.elim0) (U_div h.cd) fun e => ?_
    · rw [tw, D00]; exact (Finset.sum_eq_zero fun m _ => by rw [show (D m.succ fun z => (Pp (k := 0) fun e => WithLp.toLp 2 fun i => U i F e).s z i l) = fun _ => 0 from D_0 _]; exact D00 _).symm
    · rw [Finset.sum_eq_zero fun i _ => by rw [tw, D00]]; simp
    · simp only [Finset.univ_eq_empty (α := Fin 0), Finset.sum_empty]; exact Finset.sum_eq_zero fun i _ => D00 _
  · rw [show (fun x : Space => spread (Pp (k := 0) fun e => WithLp.toLp 2 fun i => U i F e).l (Fin.cons t fun i => x i)) = fun _ => 0 from funext fun x => spread00 _]; exact tendsto_const_nhds
/-- F4 is false: where there is no push the flux may run in rings -/
theorem f4 : ¬F4 := fun h => by
  have q := h exw K0 0 _ _ rfl exw_D (round_ok id0) (round_ok Id'.one) (fun e _ => ⟨rfl, by rw [rate_Pp, rate_Pp]; rfl⟩) e1
  have a : D 2 g1 e1 = D 2 (fun _ => (0 : ℝ)) e1 := congrArg (fun v : Space => v 0) q
  obtain ⟨z, _, c, _⟩ := e1_v
  rw [D00, d2_on e1 z, e1_ro, c] at a; norm_num at a
/-- F5 is false: matter that turns moves the drift, with no wave anywhere -/
theorem f5 : ¬F5 := fun h => by
  obtain ⟨e, he, b⟩ := lob_moves 0
  have q := h exw cloud (empty 0) ∅ hw (1 / 1000) 1 (spin fun _ => 0) (spin lob) rfl cloud_weak (spin_around .zero) (spin_around lob_Lu) (fun e _ => ⟨rfl, by rw [spin_rate Lu.zero, spin_rate lob_Lu]⟩) e he
  refine b (q.trans ?_)
  ext i; change U i (fun _ => (0 : ℝ)) e = 0
  fin_cases i; exacts [D00 _, by change -1 * D 1 (fun _ => (0 : ℝ)) e = 0; rw [D00, mul_zero], rfl]
end LCC14
