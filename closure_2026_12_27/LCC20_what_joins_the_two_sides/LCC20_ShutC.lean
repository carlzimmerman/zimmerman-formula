import LCC20_Even
import LCC15_World3
import LCC15_Relabel1
import LCC19_Proof
/-! F3 IS FALSE. LCC13's universe with a second kind of matter in it that has neither rest mass nor charge. Up to the moment 1 its bits are at rest, from then on they move, slower than light. The action does not know of them. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC20.Shut
open LCC1 LCC2 LCC3 LCC13 LCC13.World
open LCC9 (Glued cube)
open LCC10 (Shape Real3)
open LCC15 (Within)
open LCC19 (Apart Inside Passes)

def M2 : Fin 2 → ℝ := ![1, 0]
def n2 : Fin 2 → ℝ := fun _ => 0
abbrev K2 : Fin 2 → Kind := LCC3.spread M2 n2 n2
lemma M2p : 0 < ∑ j, M2 j := by simp [M2, Fin.sum_univ_two]
lemma st2 : Stuff K2 1 := stuff (fun j => ⟨by fin_cases j <;> simp [M2], by simp [n2]⟩) 1
noncomputable def sz2 : ℝ → ℝ := size w0 (∑ j, M2 j)
lemma eqs2 : LCC3.Fine (Ioi 0) (fun _ => 1) sz2 ∧ Expands w0 M2 n2 n2 (Ioi 0) (fun _ => 1) sz2 (fun _ => 0) (fun t => (∑ j, n2 j * n2 j) / sz2 t ^ 3) (fun _ => 0) fun t => (∑ j, n2 j) / sz2 t ^ 3 := LCC15.Uni.cosmos_eqs w0 M2 n2 n2 rfl one_pos M2p
noncomputable def base2 : Story 2 := uni 2 (fun _ => 1) sz2 (fun t => (∑ j, n2 j * n2 j) / sz2 t ^ 3) (fun t => (∑ j, n2 j) / sz2 t ^ 3) fun _ => 0
/-- the times at which the universe is less than twice as large as at the moment 1 -/
def JJ : Set ℝ := {t | 0 < t ∧ sz2 t < 2 * sz2 1}
lemma sz2_ca {t : ℝ} (h : 0 < t) : ContinuousAt sz2 t := (eqs2.1.a2 t h).continuousAt
lemma oJJ : IsOpen JJ := by
  have c : ContinuousOn sz2 (Ioi 0) := fun t ht => (sz2_ca ht).continuousWithinAt
  exact c.isOpen_inter_preimage isOpen_Ioi (isOpen_Iio (a := 2 * sz2 1))
lemma s1 : 0 < sz2 1 := eqs2.1.a0 1 (mem_Ioi.2 one_pos)
lemma one_JJ : (1 : ℝ) ∈ JJ := ⟨one_pos, by have := s1; linarith⟩
lemma oOff : IsOpen (JJ \ {1}) := oJJ.sdiff isClosed_singleton

/-- how far they have gone, and how fast -/
noncomputable def uu : ℝ := 1 / (2 * sz2 1)
noncomputable def far (t : ℝ) : ℝ := if t ≤ 1 then 0 else (t - 1) * uu
noncomputable def far' (t : ℝ) : ℝ := if t ≤ 1 then 0 else uu
noncomputable def walk (j : Fin 2) (i : Fin 3) (t : ℝ) : ℝ := if j = 1 ∧ i = 0 then far t else 0
noncomputable def walk' (j : Fin 2) (i : Fin 3) (t : ℝ) : ℝ := if j = 1 ∧ i = 0 then far' t else 0
lemma uu_pos : 0 < uu := by have := s1; unfold uu; positivity
lemma far_lo {t : ℝ} (h : t < 1) : far =ᶠ[𝓝 t] fun _ => 0 := (eventually_lt_nhds h).mono fun _ hs => ite_eq_left (le_of_lt hs)
lemma far_hi {t : ℝ} (h : 1 < t) : far =ᶠ[𝓝 t] fun t => (t - 1) * uu := (eventually_gt_nhds h).mono fun _ hs => ite_eq_right (not_le.2 hs)
lemma far'_lo {t : ℝ} (h : t < 1) : far' =ᶠ[𝓝 t] fun _ => 0 := (eventually_lt_nhds h).mono fun _ hs => ite_eq_left (le_of_lt hs)
lemma far'_hi {t : ℝ} (h : 1 < t) : far' =ᶠ[𝓝 t] fun _ => uu := (eventually_gt_nhds h).mono fun _ hs => ite_eq_right (not_le.2 hs)
lemma far_slope {t : ℝ} (h : t ≠ 1) : HasDerivAt far (far' t) t := by
  rcases lt_or_gt_of_ne h with q | q
  · rw [(far'_lo q).eq_of_nhds]; exact (hasDerivAt_const t (0 : ℝ)).congr_of_eventuallyEq (far_lo q)
  · rw [(far'_hi q).eq_of_nhds]; exact ((((hasDerivAt_id t).sub_const 1).mul_const uu).congr_deriv (one_mul _)).congr_of_eventuallyEq (far_hi q)
lemma far_soft {t : ℝ} (h : t ≠ 1) : ContDiffAt ℝ 1 far t := by
  rcases lt_or_gt_of_ne h with q | q
  · exact contDiffAt_const.congr_of_eventuallyEq (far_lo q)
  · exact ((contDiffAt_id.sub contDiffAt_const).mul contDiffAt_const).congr_of_eventuallyEq (far_hi q)
lemma far'_soft {t : ℝ} (h : t ≠ 1) : ContDiffAt ℝ 1 far' t := by
  rcases lt_or_gt_of_ne h with q | q
  · exact contDiffAt_const.congr_of_eventuallyEq (far'_lo q)
  · exact contDiffAt_const.congr_of_eventuallyEq (far'_hi q)
lemma far_ca : ContinuousAt far 1 := (Continuous.if_le continuous_const (by fun_prop) continuous_id continuous_const fun t h => by rw [show t = 1 from h]; ring).continuousAt
lemma far'_two : Two 1 far' := .parts (a := fun _ => 0) (b := fun _ => uu) continuousAt_const continuousAt_const (fun _ h => (far'_lo h).eq_of_nhds) fun _ h => (far'_hi h).eq_of_nhds
variable (j : Fin 2) (i : Fin 3)
lemma walk_slope {t : ℝ} (h : t ≠ 1) : HasDerivAt (walk j i) (walk' j i t) t := by
  unfold walk walk'
  by_cases q : j = 1 ∧ i = 0
  · simp only [q, and_self, ite_true]; exact far_slope h
  · simp only [q, ite_false]; exact hasDerivAt_const _ _
lemma walk_soft {t : ℝ} (h : t ≠ 1) : ContDiffAt ℝ 1 (walk j i) t := by
  unfold walk
  by_cases q : j = 1 ∧ i = 0
  · simp only [q, and_self, ite_true]; exact far_soft h
  · simp only [q, ite_false]; exact contDiffAt_const
lemma walk'_soft {t : ℝ} (h : t ≠ 1) : ContDiffAt ℝ 1 (walk' j i) t := by
  unfold walk'
  by_cases q : j = 1 ∧ i = 0
  · simp only [q, and_self, ite_true]; exact far'_soft h
  · simp only [q, ite_false]; exact contDiffAt_const
lemma walk_ca : ContinuousAt (walk j i) 1 := by
  unfold walk
  by_cases q : j = 1 ∧ i = 0
  · simp only [q, and_self, ite_true]; exact far_ca
  · simp only [q, ite_false]; exact continuousAt_const
lemma walk'_two : Two 1 (walk' j i) := by
  unfold walk'
  by_cases q : j = 1 ∧ i = 0
  · simp only [q, and_self, ite_true]; exact far'_two
  · simp only [q, ite_false]; exact .of continuousAt_const
/-- their speed squared -/
lemma walk_fast (s : ℝ) : ∑ i : Fin 3, ∑ l : Fin 3, (if i = l then sz2 s ^ 2 else 0) * walk' j i s * walk' j l s ≤ (sz2 s * uu) ^ 2 := by
  have p : ∑ i : Fin 3, ∑ l : Fin 3, (if i = l then sz2 s ^ 2 else 0) * walk' j i s * walk' j l s = sz2 s ^ 2 * walk' j 0 s ^ 2 := by
    have z : ∀ i : Fin 3, i ≠ 0 → walk' j i s = 0 := fun i h => ite_eq_right fun q => h q.2
    simp only [Fin.sum_univ_three, z 1 (by decide), z 2 (by decide)]; simp; ring
  rw [p, mul_pow]
  refine mul_le_mul_of_nonneg_left ?_ (sq_nonneg _)
  unfold walk' far'
  have := uu_pos
  split_ifs <;> first | exact le_rfl | (rw [zero_pow two_ne_zero]; positivity)

/-- the universe in which they set off -/
noncomputable def go : Story 2 := { base2 with F := { base2.F with v := fun j e => WithLp.toLp 2 fun i => walk j i (e 0) } }
lemma base_motion : LCC19.Motion w0 K2 (JJ \ {1}) 1 base2 := by
  have s : JJ \ {1} ⊆ Ioi (0 : ℝ) := fun t ht => ht.1.1
  exact LCC19.x0 2 w0 K2 (JJ \ {1}) 1 _ (LCC15.Uni.motion_any rfl contDiff_const oOff (fun _ _ => contDiffAt_const) (LCC15.Uni.fine_sub eqs2.1 s) (LCC15.Uni.expands_sub eqs2.2 s))
lemma go_v0 {e : Event} (h : e 0 ≠ 1) : D 0 (fun z => go.F.v j z i) e = walk' j i (e 0) := timeD (walk_slope j i h)
lemma go_motion : LCC19.Motion w0 K2 (JJ \ {1}) 1 go := by
  have M := base_motion
  exact
  { told := M.told, N := M.N, h := M.h, l := M.l, y := M.y, P := M.P, even := M.even, keep := M.keep, thr := M.thr
    v := fun j => ⟨fun e he => (contDiffAt_piLp 2).2 fun i => soft_time (walk_soft j i he.2), fun i e he => by
      have o : (D 0 fun z => go.F.v j z i) =ᶠ[𝓝 e] fun u => walk' j i (u 0) := by
        filter_upwards [time_cont.continuousAt.eventually (isOpen_compl_singleton.mem_nhds (show e 0 ∈ ({1} : Set ℝ)ᶜ from he.2))] with u hu using go_v0 j i hu
      exact (soft_time (walk'_soft j i he.2)).congr_of_eventuallyEq o⟩
    slow := fun j e he => by
      have t : (spot (go.F.v j) e) 0 = e 0 := spot_time _ e
      simp only [go_v0 _ _ (show e 0 ≠ 1 from he.2)]
      change ∑ a, ∑ b, (if a = b then sz2 ((spot (go.F.v j) e) 0) ^ 2 else 0) * walk' j a (e 0) * walk' j b (e 0) < 1 ^ 2
      rw [t]
      refine (walk_fast j (e 0)).trans_lt ?_
      have a := eqs2.1.a0 _ he.1.1
      have b : sz2 (e 0) * uu < 1 := by
        have := s1; unfold uu; rw [mul_one_div, div_lt_one (by positivity)]; exact he.1.2
      exact pow_lt_pow_left₀ b (mul_nonneg a.le uu_pos.le) two_ne_zero
    glued := ⟨M.glued.1, M.glued.2.1, M.glued.2.2.1, M.glued.2.2.2.1, M.glued.2.2.2.2.1, M.glued.2.2.2.2.2.1, M.glued.2.2.2.2.2.2.1, M.glued.2.2.2.2.2.2.2.1, M.glued.2.2.2.2.2.2.2.2.1, M.glued.2.2.2.2.2.2.2.2.2.1, M.glued.2.2.2.2.2.2.2.2.2.2.1,
      fun j => glued_time 1 fun t => (WithLp.toLp 2 fun i => walk j i t : Space)⟩
    obeys := LCC15.Relabel.steady_twin (F := base2.F) (fun j e => by
      fin_cases j
      · refine Or.inr (.of_forall fun u => ?_)
        ext i; show walk 0 i (u 0) = 0; simp [walk]
      · exact Or.inl ⟨rfl, rfl⟩) M.obeys }
lemma go_alone : Alone JJ 1 go (fun _ => 1) (fun _ => 0) (fun t => (∑ j, n2 j * n2 j) / sz2 t ^ 3) (fun t => (∑ j, n2 j) / sz2 t ^ 3) (fun i j t => if i = j then sz2 t ^ 2 else 0)
    (fun i j t => if i = j then 2 * (sz2 t * deriv sz2 t) else 0) (fun i j t => if i = j then sz2 t * deriv sz2 t else 0) (fun _ _ => 0) walk walk' where
  N _ := rfl
  h _ _ _ := rfl
  y _ := rfl
  P _ _ := rfl
  nu _ := rfl
  kap _ := rfl
  mu _ := rfl
  keep _ := ⟨rfl, rfl, rfl⟩
  v _ _ _ := rfl
  dn _ _ := hasDerivAt_const _ _
  dx i j t ht := by
    by_cases q : i = j
    · simp only [q, ite_true]; exact ((eqs2.1.da ht.1.1).pow 2).congr_deriv (by push_cast; ring)
    · simp only [q, ite_false]; exact hasDerivAt_const _ _
  bend e he i j := by
    have := bend_uni (k := 2) (N := fun _ => 1) (a := sz2) (nu := fun t => (∑ j, n2 j * n2 j) / sz2 t ^ 3) (mu := fun t => (∑ j, n2 j) / sz2 t ^ 3) (l := fun _ => 0) (e := e) (eqs2.1.da he.1.1).differentiableAt (space_div 0 e) one_ne_zero
    rw [show go.bend e = _ from this, div_one]
  dv j i t ht := walk_slope j i ht.2
lemma dsz2 : ContinuousAt (deriv sz2) 1 := by
  have c := ((eqs2.1.a2 1 (mem_Ioi.2 one_pos)).fderiv_right (m := 1) (by norm_num)).clm_apply (contDiffAt_const (c := (1 : ℝ)))
  rw [show deriv sz2 = fun t => fderiv ℝ sz2 t 1 from funext fun t => (fderiv_apply_one_eq_deriv).symm]; exact c.continuousAt
lemma go_cx (i j : Fin 3) : ContinuousAt (fun t => if i = j then sz2 t ^ 2 else 0) 1 := by
  by_cases q : i = j
  · simp only [q, ite_true]; exact (sz2_ca one_pos).pow 2
  · simp only [q, ite_false]; exact continuousAt_const
lemma go_cb (c : ℝ) (i j : Fin 3) : ContinuousAt (fun t => if i = j then c * (sz2 t * deriv sz2 t) else 0) 1 := by
  by_cases q : i = j
  · simp only [q, ite_true]; exact continuousAt_const.mul ((sz2_ca one_pos).mul dsz2)
  · simp only [q, ite_false]; exact continuousAt_const
lemma go_cb1 (i j : Fin 3) : ContinuousAt (fun t => if i = j then sz2 t * deriv sz2 t else 0) 1 := by have := go_cb 1 i j; simpa only [one_mul] using this
lemma go_cq (x : ℝ) : ContinuousAt (fun t => x / sz2 t ^ 3) 1 := continuousAt_const.div ((sz2_ca one_pos).pow 3) (pow_pos s1 3).ne'
lemma go_halves : Halves w0 K2 JJ {1} 1 go := by
  refine go_alone.halves oJJ go_motion (.of continuousAt_const) (.of continuousAt_const) go_cx (fun e he => ?_) (fun i j => .of (go_cb 2 i j)) (fun i j => .of (go_cb1 i j)) (fun _ => .of continuousAt_const) (.of (go_cq _)) (.of (go_cq _)) walk_ca walk'_two
    ⟨1, one_pos, .of_forall fun _ => le_rfl⟩ ⟨9 / 16, by norm_num, ?_⟩ one_JJ contDiff_const
  · change (Matrix.of fun i j : Fin 3 => if i = j then sz2 (e 0) ^ 2 else 0).PosDef
    rw [shape_diag, he]; exact Matrix.PosDef.diagonal fun _ => pow_pos s1 2
  · have a : ∀ᶠ s in 𝓝 (1 : ℝ), sz2 s < 3 / 2 * sz2 1 := (sz2_ca one_pos).eventually_lt continuousAt_const (by have := s1; linarith)
    filter_upwards [nhdsWithin_le_nhds a, nhdsWithin_le_nhds (isOpen_Ioi.mem_nhds (mem_Ioi.2 one_pos))] with s hs h0 j
    refine (walk_fast j s).trans ?_
    have p := eqs2.1.a0 s h0
    have b : sz2 s * uu ≤ 3 / 4 := by
      have := s1; unfold uu; rw [mul_one_div, div_le_iff₀ (by positivity)]; linarith
    have := pow_le_pow_left₀ (mul_nonneg p.le uu_pos.le) b 2
    norm_num at this ⊢; exact this
lemma base_within (s : ℝ) (hs : 0 < s) : Within w0 K2 1 s base2 := LCC15.Uni.within_any eqs2.1 rfl le_rfl eqs2.2 M2p one_pos hs
lemma go_within (s : ℝ) (hs : 0 < s) : Within w0 K2 1 s go := by
  have W := base_within s hs
  refine within_same (S := base2) (fun _ _ => ⟨rfl, rfl, rfl⟩) (fun e he => ?_) W
  obtain ⟨_, _, _, _, R, _⟩ := W
  exact R.grows e he
theorem _root_.LCC20.f3_false : ¬ LCC20.F3 := fun F => by
  have a := go_alone
  have P := F 2 w0 K2 JJ {1} 1 go oJJ (one_apart _ _) one_pos st2 go_halves (a.now tendsto_const_nhds (fun _ => tendsto_const_nhds) (go_cq _) (go_cq _)) (a.paced continuousAt_const go_cx) (a.still fun _ => continuousAt_const)
    (fun s hs => go_within s hs.1.1) (fun s hs => LCC19.Shut.within_inside (go_within s hs.1.1))
    (a.steady oJJ one_pos st2 go_halves (fun i j => ⟨_, (go_cb1 i j).tendsto.mono_left nhdsWithin_le_nhds⟩) fun j => by
      fin_cases j
      · refine Or.inr fun i t _ => ?_
        show walk' 0 i t = 0; simp [walk']
      · exact Or.inl fun _ => rfl)
  have h := (contDiffAt_piLp 2).1 (P.v 1 (Fin.cons 1 0) ⟨one_JJ, rfl⟩) 0
  have g : ContDiffAt ℝ 1 (fun t : ℝ => (Fin.cons t 0 : Event)) 1 := contDiffAt_pi.2 fun c => by
    refine Fin.cases ?_ (fun i => ?_) c
    · exact contDiffAt_id
    · exact contDiffAt_const
  have c : ContDiffAt ℝ 1 (fun t : ℝ => walk 1 0 t) 1 := ContDiffAt.comp (1 : ℝ) (f := fun t : ℝ => (Fin.cons t 0 : Event)) (g := fun e : Event => walk 1 0 (e 0)) h g
  have f : walk 1 0 = far := by funext t; simp [walk]
  rw [show (fun t : ℝ => walk 1 0 t) = far from f] at c
  have d := (c.differentiableAt (by norm_num)).hasDerivAt
  have l : HasDerivWithinAt far 0 (Iic 1) 1 := (hasDerivWithinAt_const (1 : ℝ) (Iic 1) (0 : ℝ)).congr (fun t ht => ite_eq_left ht) (ite_eq_left le_rfl)
  have r : HasDerivWithinAt far uu (Ici 1) 1 := by
    have q : HasDerivWithinAt (fun t : ℝ => (t - 1) * uu) uu (Ici 1) 1 := ((((hasDerivAt_id (1 : ℝ)).sub_const 1).mul_const uu).congr_deriv (one_mul _)).hasDerivWithinAt
    refine q.congr (fun t ht => ?_) ?_
    · rcases eq_or_lt_of_le (show (1 : ℝ) ≤ t from ht) with e | e
      · rw [← e]; unfold far; simp
      · exact ite_eq_right (not_le.2 e)
    · unfold far; simp
  have e1 := (uniqueDiffWithinAt_Iic (1 : ℝ)).eq_deriv _ d.hasDerivWithinAt l
  have e2 := (uniqueDiffWithinAt_Ici (1 : ℝ)).eq_deriv _ d.hasDerivWithinAt r
  exact uu_pos.ne' (e2.symm.trans e1)
end LCC20.Shut
#print axioms LCC20.f3_false
