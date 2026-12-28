import LCC20_Even
import LCC15_World3
import LCC19_Proof
/-! F1 AND F5 ARE FALSE. LCC13's universe (one kind of matter, alike everywhere, no push), its slices numbered by some other clock. In F1 the pace of the numbers jumps at the moment 1, in F5 it has a corner there (LCC19's example). k_ij knows nothing of the numbers; and sqrt(h)/N is the same at all places of a slice, so that a change of the drift feels nothing either. So the action allows both at all times. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC20.Shut
open LCC1 LCC2 LCC3 LCC13 LCC13.World
open LCC9 (Glued cube)
open LCC10 (Shape Real3)
open LCC15 (Within)
open LCC19 (Apart Inside Passes)
open LCC19.Shut.Corner (off o_off)

abbrev K1 : Fin 1 → Kind := LCC3.spread M0 m0 m0
/-- LCC13's universe with clock's rate N, its own time being pp -/
noncomputable def ren (N pp : ℝ → ℝ) : Story 1 := uni 1 N (fun t => sz (pp t)) (fun t => (∑ j, m0 j * m0 j) / sz (pp t) ^ 3) (fun t => (∑ j, m0 j) / sz (pp t) ^ 3) fun _ => 0
/-- a numbering: smooth but at the moment 1, where the universe's own time has no jump -/
structure Num (N N' pp : ℝ → ℝ) : Prop where
  N2 : ∀ t ∈ off, ContDiffAt ℝ 2 N t
  p2 : ∀ t ∈ off, ContDiffAt ℝ 2 pp t
  dN : ∀ t ∈ off, HasDerivAt N (N' t) t
  dp : ∀ t ∈ off, HasDerivAt pp (N t) t
  one : ∀ t, 1 ≤ N t
  p0 : ∀ t, 0 < t → 0 < pp t
  cp : Continuous pp
lemma dsz_at {x : ℝ} (h : 0 < x) : ContinuousAt (deriv sz) x := by
  have c := ((fine0.a2 _ h).fderiv_right (m := 1) (by norm_num)).clm_apply (contDiffAt_const (c := (1 : ℝ)))
  have e : deriv sz = fun t => fderiv ℝ sz t 1 := funext fun t => (fderiv_apply_one_eq_deriv).symm
  rw [e]; exact c.continuousAt
section num
variable {N N' pp : ℝ → ℝ} (h : Num N N' pp)
include h
lemma Num.pos (t : ℝ) : 0 < N t := one_pos.trans_le (h.one t)
lemma Num.da {t : ℝ} (ht : t ∈ off) : HasDerivAt (fun t => sz (pp t)) (deriv sz (pp t) * N t) t := (fine0.da (h.p0 t ht.1)).comp t (h.dp t ht)
lemma Num.fine : LCC3.Fine off N fun t => sz (pp t) :=
  ⟨fun t ht => (h.N2 t ht).of_le (by norm_num), fun t ht => ContDiffAt.comp t (fine0.a2 _ (h.p0 t ht.1)) (h.p2 t ht), fun t _ => h.pos t, fun t ht => fine0.a0 _ (h.p0 t ht.1)⟩
lemma Num.ra {t : ℝ} (ht : t ∈ off) : rate N (fun t => sz (pp t)) t = rate (fun _ => 1) sz (pp t) := by
  unfold rate; rw [(h.da ht).deriv]; have := (fine0.a0 _ (h.p0 t ht.1)).ne'; have := (h.pos t).ne'; field_simp
lemma Num.ex : Expands w0 M0 m0 m0 off N (fun t => sz (pp t)) (fun _ => 0) (fun t => (∑ j, m0 j * m0 j) / sz (pp t) ^ 3) (fun _ => 0) fun t => (∑ j, m0 j) / sz (pp t) ^ 3 := by
  refine ⟨fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun t ht => ?_, fun t ht => ?_⟩
  · rw [h.ra ht]; exact ex0.first _ (h.p0 t ht.1)
  · have e : rate N (fun t => sz (pp t)) =ᶠ[𝓝 t] fun t => rate (fun _ => 1) sz (pp t) := Filter.eventuallyEq_of_mem (o_off.mem_nhds ht) fun t ht => h.ra ht
    have d2 := (fine0.drate (h.p0 t ht.1)).differentiableAt.hasDerivAt.comp t (h.dp t ht)
    have d3 : deriv (rate N fun t => sz (pp t)) t = deriv (rate (fun _ => 1) sz) (pp t) * N t := by rw [e.deriv_eq]; exact d2.deriv
    have s := ex0.second _ (h.p0 t ht.1)
    simp only [div_one] at s
    rw [d3, mul_div_cancel_right₀ _ (h.pos t).ne', ← s]
lemma Num.motion : LCC19.Motion w0 K1 off 1 (ren N pp) := LCC19.x0 1 w0 K1 off 1 _ (LCC15.Uni.motion_any rfl contDiff_const o_off h.N2 h.fine h.ex)
lemma Num.cs : ContinuousAt (fun t => sz (pp t)) 1 := ContinuousAt.comp (g := sz) (f := pp) (fine0.a2 _ (h.p0 1 one_pos)).continuousAt h.cp.continuousAt
lemma Num.cd : ContinuousAt (fun t => deriv sz (pp t)) 1 := ContinuousAt.comp (g := deriv sz) (f := pp) (dsz_at (h.p0 1 one_pos)) h.cp.continuousAt
/-- it is alike everywhere -/
lemma Num.alone : Alone (Ioi 0) 1 (ren N pp) N N' (fun t => (∑ j, m0 j * m0 j) / sz (pp t) ^ 3) (fun t => (∑ j, m0 j) / sz (pp t) ^ 3) (fun i j t => if i = j then sz (pp t) ^ 2 else 0)
    (fun i j t => if i = j then 2 * (sz (pp t) * (deriv sz (pp t) * N t)) else 0) (fun i j t => if i = j then sz (pp t) * deriv sz (pp t) else 0) (fun _ _ => 0) (fun _ _ _ => 0) fun _ _ _ => 0 where
  N _ := rfl
  h _ _ _ := rfl
  y _ := rfl
  P _ _ := rfl
  nu _ := rfl
  kap _ := rfl
  mu _ := rfl
  keep _ := ⟨rfl, rfl, rfl⟩
  v _ _ _ := rfl
  dn := h.dN
  dx i j t ht := by
    by_cases q : i = j
    · simp only [q, ite_true]; exact ((h.da ht).pow 2).congr_deriv (by push_cast; ring)
    · simp only [q, ite_false]; exact hasDerivAt_const _ _
  bend e he i j := by
    have := bend_uni (k := 1) (N := N) (a := fun t => sz (pp t)) (nu := fun t => (∑ j, m0 j * m0 j) / sz (pp t) ^ 3) (mu := fun t => (∑ j, m0 j) / sz (pp t) ^ 3) (l := fun _ => 0) (e := e)
      (h.da he).differentiableAt (space_div 0 e) (h.pos _).ne'
    unfold ren; rw [this, (h.da he).deriv]
    have n := (h.pos (e 0)).ne'
    by_cases q : i = j
    · simp only [q, ite_true]; field_simp
    · simp [q]
  dv _ _ _ _ := hasDerivAt_const _ _
lemma Num.cx (i j : Fin 3) : ContinuousAt (fun t => if i = j then sz (pp t) ^ 2 else 0) 1 := by
  by_cases q : i = j
  · simp only [q, ite_true]; exact h.cs.pow 2
  · simp only [q, ite_false]; exact continuousAt_const
lemma Num.cb (i j : Fin 3) : ContinuousAt (fun t => if i = j then sz (pp t) * deriv sz (pp t) else 0) 1 := by
  by_cases q : i = j
  · simp only [q, ite_true]; exact h.cs.mul h.cd
  · simp only [q, ite_false]; exact continuousAt_const
lemma Num.cq (x : ℝ) : ContinuousAt (fun t => x / sz (pp t) ^ 3) 1 := continuousAt_const.div (h.cs.pow 3) (pow_pos (fine0.a0 _ (h.p0 1 one_pos)) 3).ne'
lemma Num.halves (tn : Two 1 N) (tn' : Two 1 N') : Halves w0 K1 (Ioi 0) {1} 1 (ren N pp) := by
  refine h.alone.halves isOpen_Ioi h.motion tn tn' h.cx (fun e he => ?_) (fun i j => ?_) (fun i j => .of (h.cb i j)) (fun _ => .of continuousAt_const) (.of (h.cq _)) (.of (h.cq _)) (fun _ _ => continuousAt_const) (fun _ _ => .of continuousAt_const)
    ⟨1, one_pos, .of_forall h.one⟩ ⟨0, one_pos, .of_forall fun s j => by simp⟩ (mem_Ioi.2 one_pos) contDiff_const
  · change (Matrix.of fun i j : Fin 3 => if i = j then sz (pp (e 0)) ^ 2 else 0).PosDef
    rw [shape_diag]; exact Matrix.PosDef.diagonal fun _ => pow_pos (fine0.a0 _ (h.p0 _ (by rw [he]; exact one_pos))) 2
  · by_cases q : i = j
    · simp only [q, ite_true]; exact (Two.of continuousAt_const).mul ((Two.of h.cs).mul ((Two.of h.cd).mul tn))
    · simp only [q, ite_false]; exact .of continuousAt_const
lemma Num.now (l : Tendsto N (𝓝[<] 1) (𝓝 (N 1))) : Now (Ioi 0) {1} (ren N pp) := h.alone.now l (fun _ => tendsto_const_nhds) (h.cq _) (h.cq _)
lemma Num.still : Still w0 (Ioi 0) {1} (ren N pp) := h.alone.still fun _ => continuousAt_const
lemma Num.idle : Idle K1 (Ioi 0) {1} (ren N pp) := h.alone.idle isOpen_Ioi fun _ _ _ _ => rfl
lemma Num.within (s : ℝ) (hs : s ∈ Ioi (0 : ℝ) \ {1}) : Within w0 K1 1 s (ren N pp) := LCC15.Uni.within_any h.fine rfl le_rfl h.ex M0p one_pos hs
/-- at the moment 1 it is what LCC13's universe is at its own time pp 1 -/
lemma Num.inside (n1 : N 1 = 1) (s : ℝ) (hs : s ∈ Ioi (0 : ℝ) ∩ {1}) : Inside w0 K1 1 s (ren N pp) := by
  rw [show s = 1 from hs.2]
  have p := h.p0 1 one_pos
  obtain ⟨F, E, -⟩ := retold fine0 ex0 (b := 1) (c := pp 1 - 1) one_ne_zero (T := Ioi (1 - pp 1)) isOpen_Ioi fun t ht => by have := mem_Ioi.1 ht; linarith
  refine inside_same (S := uni 1 (fun _ => |1|) (fun t => sz (1 * t + (pp 1 - 1))) (fun t => (∑ j, m0 j * m0 j) / sz (1 * t + (pp 1 - 1)) ^ 3) (fun t => (∑ j, m0 j) / sz (1 * t + (pp 1 - 1)) ^ 3) fun _ => 0) (fun e he => ⟨?_, rfl, ?_⟩)
    (LCC15.Uni.within_any F rfl le_rfl E M0p one_pos (t := 1) (mem_Ioi.2 (by linarith)))
  · change N (e 0) = |1|; rw [he, n1, abs_one]
  · funext i j
    change (if i = j then sz (pp (e 0)) ^ 2 else 0) = if i = j then sz (1 * e 0 + (pp 1 - 1)) ^ 2 else 0
    rw [he, show (1 : ℝ) * 1 + (pp 1 - 1) = pp 1 by ring]
lemma Num.steady (tn : Two 1 N) (tn' : Two 1 N') : LCC12.Steady w0 K1 (Ioi 0) (ren N pp).F (ren N pp).l :=
  h.alone.steady isOpen_Ioi one_pos (st0 1) (h.halves tn tn') (fun i j => ⟨_, (h.cb i j).tendsto.mono_left nhdsWithin_le_nhds⟩) fun _ => .inr fun _ _ _ => rfl
end num

/-! ### F1: the pace of the numbers jumps -/
noncomputable def nj (t : ℝ) : ℝ := if t ≤ 1 then 1 else 2
noncomputable def pj (t : ℝ) : ℝ := if t ≤ 1 then t else 2 * t - 1
lemma nj_lo {t : ℝ} (h : t < 1) : nj =ᶠ[𝓝 t] fun _ => 1 := (eventually_lt_nhds h).mono fun _ hs => ite_eq_left (le_of_lt hs)
lemma nj_hi {t : ℝ} (h : 1 < t) : nj =ᶠ[𝓝 t] fun _ => 2 := (eventually_gt_nhds h).mono fun _ hs => ite_eq_right (not_le.2 hs)
lemma pj_lo {t : ℝ} (h : t < 1) : pj =ᶠ[𝓝 t] fun t => t := (eventually_lt_nhds h).mono fun _ hs => ite_eq_left (le_of_lt hs)
lemma pj_hi {t : ℝ} (h : 1 < t) : pj =ᶠ[𝓝 t] fun t => 2 * t - 1 := (eventually_gt_nhds h).mono fun _ hs => ite_eq_right (not_le.2 hs)
lemma jumps : Num nj (fun _ => 0) pj where
  N2 t ht := by
    rcases lt_or_gt_of_ne (show t ≠ 1 from ht.2) with h | h
    · exact contDiffAt_const.congr_of_eventuallyEq (nj_lo h)
    · exact contDiffAt_const.congr_of_eventuallyEq (nj_hi h)
  p2 t ht := by
    rcases lt_or_gt_of_ne (show t ≠ 1 from ht.2) with h | h
    · exact contDiffAt_id.congr_of_eventuallyEq (pj_lo h)
    · exact ((contDiffAt_const.mul contDiffAt_id).sub contDiffAt_const).congr_of_eventuallyEq (pj_hi h)
  dN t ht := by
    rcases lt_or_gt_of_ne (show t ≠ 1 from ht.2) with h | h
    · exact (hasDerivAt_const t (1 : ℝ)).congr_of_eventuallyEq (nj_lo h)
    · exact (hasDerivAt_const t (2 : ℝ)).congr_of_eventuallyEq (nj_hi h)
  dp t ht := by
    rcases lt_or_gt_of_ne (show t ≠ 1 from ht.2) with h | h
    · rw [(nj_lo h).eq_of_nhds]; exact (hasDerivAt_id t).congr_of_eventuallyEq (pj_lo h)
    · rw [(nj_hi h).eq_of_nhds]
      exact ((((hasDerivAt_id t).const_mul 2).sub_const 1).congr_deriv (mul_one 2)).congr_of_eventuallyEq (pj_hi h)
  one t := by unfold nj; split_ifs <;> norm_num
  p0 t ht := by unfold pj; split_ifs with h <;> linarith
  cp := continuous_id.if_le (by fun_prop) continuous_id continuous_const fun t h => by simp only [id]; rw [show t = 1 from h]; norm_num
lemma nj_two : Two 1 nj := .parts (a := fun _ => 1) (b := fun _ => 2) continuousAt_const continuousAt_const (fun _ h => (nj_lo h).eq_of_nhds) fun _ h => (nj_hi h).eq_of_nhds
lemma nj_one : nj 1 = 1 := ite_eq_left le_rfl
/-- a function of time that has no jump at an event has none at its time -/
lemma time_ca {φ : ℝ → ℝ} {t : ℝ} (h : ContinuousAt (fun e : Event => φ (e 0)) (Fin.cons t 0)) : ContinuousAt φ t := by
  have g : ContinuousAt (fun s : ℝ => (Fin.cons s 0 : Event)) t := continuousAt_pi.2 fun c => by
    refine Fin.cases ?_ (fun i => ?_) c
    · exact continuousAt_id
    · exact continuousAt_const
  exact ContinuousAt.comp (f := fun s : ℝ => (Fin.cons s 0 : Event)) (g := fun e : Event => φ (e 0)) h g
theorem _root_.LCC20.f1_false : ¬ LCC20.F1 := fun F => by
  have l : Tendsto nj (𝓝[<] 1) (𝓝 (nj 1)) := by
    rw [nj_one]; exact tendsto_const_nhds.congr' (by filter_upwards [self_mem_nhdsWithin] with t h using (nj_lo h).eq_of_nhds.symm)
  have P := F 1 w0 K1 (Ioi 0) {1} 1 (ren nj pj) isOpen_Ioi (one_apart _ _) one_pos (st0 1) (jumps.halves nj_two (.of continuousAt_const)) (jumps.now l) jumps.still jumps.idle jumps.within (jumps.inside nj_one) (jumps.steady nj_two (.of continuousAt_const))
  have c : ContinuousAt nj 1 := time_ca (P.N (Fin.cons 1 0) ⟨mem_Ioi.2 one_pos, rfl⟩).1
  have r : Tendsto nj (𝓝[>] 1) (𝓝 2) := tendsto_const_nhds.congr' (by filter_upwards [self_mem_nhdsWithin] with t h using (nj_hi h).eq_of_nhds.symm)
  have := tendsto_nhds_unique (c.tendsto.mono_left nhdsWithin_le_nhds) r
  rw [nj_one] at this; norm_num at this

/-! ### F5: the pace of the numbers has a corner -/
open LCC19.Shut.Corner (nn pp bent nn_c pp_c pp_d pp_p pp_ca nn_ca two_le no_slope)
noncomputable def nn' (t : ℝ) : ℝ := if t < 1 then -1 else 1
lemma nn_slope {t : ℝ} (h : t ≠ 1) : HasDerivAt nn (nn' t) t := by
  unfold nn nn'
  rcases lt_or_gt_of_ne h with q | q
  · rw [ite_eq_left q]
    have e : (fun s : ℝ => 1 + |s - 1|) =ᶠ[𝓝 t] fun s => 1 + -(s - 1) := (eventually_lt_nhds q).mono fun s hs => by show 1 + |s - 1| = _; rw [abs_of_neg (by linarith)]
    exact ((((hasDerivAt_id t).sub_const 1).fun_neg.const_add 1)).congr_of_eventuallyEq e
  · rw [ite_eq_right (not_lt.2 q.le)]
    have e : (fun s : ℝ => 1 + |s - 1|) =ᶠ[𝓝 t] fun s => 1 + (s - 1) := (eventually_gt_nhds q).mono fun s hs => by show 1 + |s - 1| = _; rw [abs_of_pos (by linarith)]
    exact ((((hasDerivAt_id t).sub_const 1).const_add 1)).congr_of_eventuallyEq e
lemma corner : Num nn nn' pp where
  N2 t ht := (nn_c ht.2).of_le two_le
  p2 t ht := (pp_c ht.2).of_le two_le
  dN t ht := nn_slope ht.2
  dp t _ := pp_d t
  one t := by unfold nn; have := abs_nonneg (t - 1); linarith
  p0 t ht := pp_p ht
  cp := pp_ca
lemma nn'_two : Two 1 nn' := .parts (a := fun _ => -1) (b := fun _ => 1) continuousAt_const continuousAt_const (fun _ h => ite_eq_left h) fun _ h => ite_eq_right (not_lt.2 (le_of_lt h))
theorem _root_.LCC20.f5_false : ¬ LCC20.F5 := fun F => by
  have t : Two 1 nn := .of nn_ca.continuousAt
  have n1 : nn 1 = 1 := by unfold nn; norm_num
  have M := F 1 w0 K1 (Ioi 0) {1} 1 (ren nn pp) isOpen_Ioi (one_apart _ _) one_pos (st0 1) (corner.halves t nn'_two) ⟨corner.now (nn_ca.continuousAt.tendsto.mono_left nhdsWithin_le_nhds), corner.alone.paced nn_ca.continuousAt corner.cx, corner.still, corner.idle⟩
    corner.within (corner.inside n1) (corner.steady t nn'_two)
  have h : ContDiffAt ℝ 1 (fun e : Event => nn (e 0)) (Fin.cons 1 0) := M.N.1 (Fin.cons 1 0) (show (0 : ℝ) < 1 from one_pos)
  have g : ContDiffAt ℝ 1 (fun t : ℝ => (Fin.cons t 0 : Event)) 1 := contDiffAt_pi.2 fun c => by
    refine Fin.cases ?_ (fun i => ?_) c
    · exact contDiffAt_id
    · exact contDiffAt_const
  exact no_slope ((ContDiffAt.comp (1 : ℝ) (f := fun t : ℝ => (Fin.cons t 0 : Event)) (g := fun e : Event => nn (e 0)) h g).differentiableAt (by norm_num))
end LCC20.Shut
#print axioms LCC20.f1_false
#print axioms LCC20.f5_false
