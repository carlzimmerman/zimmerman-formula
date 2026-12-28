import LCC23_Parts
import LCC23_Prof
import LCC22_Shell
/-! THE WHOLE PROFILE: core, gap, halo and the empty outside joined. It obeys every relation in `Prof`. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC23
open LCC1 LCC3 LCC21 LCC22
open LCC2 hiding far
open LCC13 hiding far
/-- a joining that starts at a: continuous from a on -/
lemma glue_on {a b : ℝ} {i o : ℝ → ℝ} (ab : a ≤ b) (ci : ContinuousOn i (Ici a)) (co : Continuous o) (h : i b = o b) : ContinuousOn (glue b i o) (Ici a) := by
  have ci' : Continuous fun t => i (max t a) := ci.comp_continuous (continuous_id.max continuous_const) fun t => le_max_right t a
  have g : Continuous (glue b (fun t => i (max t a)) o) := glue_c ci' co.continuousOn (by rw [max_eq_left ab]; exact h)
  refine g.continuousOn.congr fun t ht => ?_
  have ht : a ≤ t := ht
  show (if t ≤ b then i t else o (max t b)) = if t ≤ b then i (max t a) else o (max t b)
  rw [max_eq_left ht]
section
variable (d e c1 c3 : ℝ) (Zc Zh : ℝ → ℝ) (t2 : ℝ)
/-- the flux times t^2 in the gap and outside; the slope at the core's and the halo's edge -/
noncomputable def Pa : ℝ := c1 ^ 2 * Op e (Zc c1)
noncomputable def Pb : ℝ := c3 ^ 2 * Op e (Zh c3)
noncomputable def Sa : ℝ := Sz d e 2 c1 (Zc c1)
noncomputable def Sb : ℝ := Sz d e 1 c3 (Zh c3)
noncomputable def wS : ℝ → ℝ := glue c1 (fun t => Sz d e 2 (kept 0 c1 t) (Zc t)) (glue t2 (Su d e c1 (Sa d e c1 Zc) (Pa e c1 Zc)) (glue c3 (fun t => Sz d e 1 (kept t2 c3 t) (Zh t)) (Su d e c3 (Sb d e c3 Zh) (Pb e c3 Zh))))
noncomputable def wX : ℝ → ℝ := glue c1 (fun t => Zc t / 2) (glue t2 (Xu d e c1 (Sa d e c1 Zc) (Pa e c1 Zc)) (glue c3 (fun t => Zh t / 1) (Xu d e c3 (Sb d e c3 Zh) (Pb e c3 Zh))))
noncomputable def wO : ℝ → ℝ := glue c1 (fun t => Op e (Zc t)) (glue t2 (fun t => Pa e c1 Zc / t ^ 2) (glue c3 (fun t => Op e (Zh t)) (fun t => Pb e c3 Zh / t ^ 2)))
noncomputable def wZ (t : ℝ) : ℝ := push d e (wO e c1 c3 Zc Zh t2 t)
/-- the matter's charge and its rest mass -/
noncomputable def wq (t : ℝ) : ℝ := if t ≤ c1 then qz d e 2 (kept 0 c1 t) (Zc t) else if t < t2 then 0 else if t ≤ c3 then qz d e 1 (kept t2 c3 t) (Zh t) else 0
noncomputable def wp (t : ℝ) : ℝ := (if t ≤ c1 then 2 else 1) * wq d e c1 c3 Zc Zh t2 t
noncomputable def ws (t : ℝ) : ℝ := 2 * (wS d e c1 c3 Zc Zh t2 t * wX d e c1 c3 Zc Zh t2 t + t * st d e (wO e c1 c3 Zc Zh t2 t)) / (1 + wS d e c1 c3 Zc Zh t2 t)
end
section
variable {d e c1 c3 : ℝ} {Zc Zh : ℝ → ℝ} {t2 : ℝ} (n : Nums e d) (h : Parts d e c1 c3 Zc Zh t2)
include h
lemma t20 : 0 < t2 := h.E.c0.trans h.c12
lemma c30 : 0 < c3 := (t20 h).trans h.t23
lemma Fc1 : Fine d e 2 c1 (Zc c1) := h.E.f
lemma Fh2 : Fine d e 1 t2 (Zh t2) := by have := h.Fh t2; rwa [kept_id ⟨le_rfl, h.t23.le⟩] at this
lemma Fh3 : Fine d e 1 c3 (Zh c3) := by have := h.Fh c3; rwa [kept_id ⟨h.t23.le, le_rfl⟩] at this
include n
lemma goc (t : ℝ) : push d e (Op e (Zc t)) = Zc t := push_law n (h.Fc t).Z0.le (h.Fc t).law
lemma goh (t : ℝ) : push d e (Op e (Zh t)) = Zh t := push_law n (h.Fh t).Z0.le (h.Fh t).law
lemma V1 : Void d e c1 (Sa d e c1 Zc) (Pa e c1 Zc) := gap_void n h.E
lemma Ob_eq : Pb e c3 Zh / c3 ^ 2 = Op e (Zh c3) := mul_div_cancel_left₀ _ (pow_ne_zero 2 (c30 h).ne')
lemma V3 : Void d e c3 (Sb d e c3 Zh) (Pb e c3 Zh) := by
  have f := Fh3 h; have c0 := c30 h; have c6 := t_small n h.c3d
  have o : 0 < Op e (Zh c3) := by have := f.Z0; have := n.e0; unfold Op; positivity
  refine ⟨c0, mul_pos (pow_pos c0 2) o, (S_bd n f).1, (S_bd n f).2, ?_⟩
  rw [Ob_eq n h, goh n h]
  have c2 : c3 ^ 2 ≤ 1 / 40000000 := by nlinarith
  calc Pb e c3 Zh * Zh c3 = c3 ^ 2 * (Zh c3 * Op e (Zh c3)) := by unfold Pb; ring
    _ ≤ 1 / 40000000 * (2706 / 1000) := mul_le_mul c2 (ZO_bd n f) (mul_nonneg f.Z0.le o.le) (by norm_num)
    _ ≤ _ := by norm_num
/-- at the place where the halo starts, both sides have one slope -/
lemma S_eq : Su d e c1 (Sa d e c1 Zc) (Pa e c1 Zc) t2 = Sz d e 1 t2 (Zh t2) := by
  have a := one_v n (V1 n h) h.c12.le
  have b := one_z n (Fh2 h)
  have s1 := (Su_bd n (V1 n h) h.c12.le).1; have s2 := (S_bd n (Fh2 h)).1
  have x : Xu d e c1 (Sa d e c1 Zc) (Pa e c1 Zc) t2 = Zh t2 / 1 := by rw [div_one, h.Zh2]; exact h.meets
  have o : Pa e c1 Zc / t2 ^ 2 = Op e (Zh t2) := h.O2
  rw [x, o] at a
  have x0 : 0 ≤ t2 * (Zh t2 / 1) := mul_nonneg (t20 h).le (X_sq (Fh2 h)).1
  generalize Su d e c1 (Sa d e c1 Zc) (Pa e c1 Zc) t2 = p at *; generalize Sz d e 1 t2 (Zh t2) = q at *
  have : (p - q) * (p + q + 2 * (t2 * (Zh t2 / 1))) = 0 := by linear_combination a - b
  exact sub_eq_zero.1 ((mul_eq_zero.1 this).resolve_right (by linarith))
/-! ### the values in the four pieces -/
lemma val1 {t : ℝ} (h1 : t ≤ c1) : wS d e c1 c3 Zc Zh t2 t = Sz d e 2 (kept 0 c1 t) (Zc t) ∧ wX d e c1 c3 Zc Zh t2 t = Zc t / 2 ∧ wO e c1 c3 Zc Zh t2 t = Op e (Zc t) ∧ wZ d e c1 c3 Zc Zh t2 t = Zc t := by
  have o : wO e c1 c3 Zc Zh t2 t = Op e (Zc t) := glue_lo h1
  exact ⟨glue_lo h1, glue_lo h1, o, by unfold wZ; rw [o]; exact goc n h t⟩
lemma val2 {t : ℝ} (h1 : c1 < t) (h2 : t ≤ t2) : wS d e c1 c3 Zc Zh t2 t = Su d e c1 (Sa d e c1 Zc) (Pa e c1 Zc) t ∧ wX d e c1 c3 Zc Zh t2 t = Xu d e c1 (Sa d e c1 Zc) (Pa e c1 Zc) t ∧ wO e c1 c3 Zc Zh t2 t = Pa e c1 Zc / t ^ 2 :=
  ⟨(glue_hi h1).trans (glue_lo h2), (glue_hi h1).trans (glue_lo h2), (glue_hi h1).trans (glue_lo h2)⟩
lemma val3 {t : ℝ} (h2 : t2 ≤ t) (h3 : t ≤ c3) : wS d e c1 c3 Zc Zh t2 t = Sz d e 1 (kept t2 c3 t) (Zh t) ∧ wX d e c1 c3 Zc Zh t2 t = Zh t / 1 ∧ wO e c1 c3 Zc Zh t2 t = Op e (Zh t) ∧ wZ d e c1 c3 Zc Zh t2 t = Zh t := by
  have key : wS d e c1 c3 Zc Zh t2 t = Sz d e 1 (kept t2 c3 t) (Zh t) ∧ wX d e c1 c3 Zc Zh t2 t = Zh t / 1 ∧ wO e c1 c3 Zc Zh t2 t = Op e (Zh t) := by
    rcases h2.eq_or_lt with q | q
    · subst q
      obtain ⟨a, b, c⟩ := val2 n h h.c12 le_rfl
      refine ⟨a.trans ?_, b.trans ?_, c.trans h.O2⟩
      · rw [kept_id ⟨le_rfl, h.t23.le⟩]; exact S_eq n h
      · rw [div_one, h.Zh2]; exact h.meets
    · exact ⟨(glue_hi (h.c12.trans q)).trans ((glue_hi q).trans (glue_lo h3)), (glue_hi (h.c12.trans q)).trans ((glue_hi q).trans (glue_lo h3)), (glue_hi (h.c12.trans q)).trans ((glue_hi q).trans (glue_lo h3))⟩
  exact ⟨key.1, key.2.1, key.2.2, by unfold wZ; rw [key.2.2]; exact goh n h t⟩
lemma val4 {t : ℝ} (h3 : c3 ≤ t) : wS d e c1 c3 Zc Zh t2 t = Su d e c3 (Sb d e c3 Zh) (Pb e c3 Zh) t ∧ wX d e c1 c3 Zc Zh t2 t = Xu d e c3 (Sb d e c3 Zh) (Pb e c3 Zh) t ∧ wO e c1 c3 Zc Zh t2 t = Pb e c3 Zh / t ^ 2 := by
  rcases h3.eq_or_lt with q | q
  · subst q
    obtain ⟨a, b, c, -⟩ := val3 n h h.t23.le le_rfl
    have p := at_a (V3 n h) (X := Zh c3 / 1) (by rw [Ob_eq n h]; exact one_z n (Fh3 h))
    exact ⟨a.trans (by rw [kept_id ⟨h.t23.le, le_rfl⟩, p.1]; rfl), b.trans p.2.symm, c.trans (Ob_eq n h).symm⟩
  · have q2 := h.t23.trans q; have q1 := h.c12.trans q2
    exact ⟨(glue_hi q1).trans ((glue_hi q2).trans (glue_hi q)), (glue_hi q1).trans ((glue_hi q2).trans (glue_hi q)), (glue_hi q1).trans ((glue_hi q2).trans (glue_hi q))⟩
/-! ### joined without a jump -/
lemma wS_c : Continuous (wS d e c1 c3 Zc Zh t2) := by
  have a2 : ContinuousOn (Su d e c1 (Sa d e c1 Zc) (Pa e c1 Zc)) (Ici c1) := fun t ht => (Su_D n (V1 n h) ht).continuousAt.continuousWithinAt
  have a4 : ContinuousOn (Su d e c3 (Sb d e c3 Zh) (Pb e c3 Zh)) (Ici c3) := fun t ht => (Su_D n (V3 n h) ht).continuousAt.continuousWithinAt
  have p := at_a (V3 n h) (X := Zh c3 / 1) (by rw [Ob_eq n h]; exact one_z n (Fh3 h))
  have q := at_a (V1 n h) (gap_one n h.E)
  have g3 : Continuous (glue c3 (fun t => Sz d e 1 (kept t2 c3 t) (Zh t)) (Su d e c3 (Sb d e c3 Zh) (Pb e c3 Zh))) := glue_c (Sz_c n h.cZh h.Fh) a4 (by rw [kept_id ⟨h.t23.le, le_rfl⟩, p.1]; rfl)
  have g2 : ContinuousOn (glue t2 (Su d e c1 (Sa d e c1 Zc) (Pa e c1 Zc)) (glue c3 (fun t => Sz d e 1 (kept t2 c3 t) (Zh t)) (Su d e c3 (Sb d e c3 Zh) (Pb e c3 Zh)))) (Ici c1) := glue_on h.c12.le a2 g3 (by rw [glue_lo h.t23.le, kept_id ⟨le_rfl, h.t23.le⟩]; exact S_eq n h)
  exact glue_c (Sz_c n h.cZc h.Fc) g2 (by rw [glue_lo h.c12.le, q.1, kept_id ⟨h.E.c0.le, le_rfl⟩]; rfl)
lemma wX_c : Continuous (wX d e c1 c3 Zc Zh t2) := by
  have a2 : ContinuousOn (Xu d e c1 (Sa d e c1 Zc) (Pa e c1 Zc)) (Ici c1) := fun t ht => (Xu_D n (V1 n h) ht).choose_spec.continuousAt.continuousWithinAt
  have a4 : ContinuousOn (Xu d e c3 (Sb d e c3 Zh) (Pb e c3 Zh)) (Ici c3) := fun t ht => (Xu_D n (V3 n h) ht).choose_spec.continuousAt.continuousWithinAt
  have p := at_a (V3 n h) (X := Zh c3 / 1) (by rw [Ob_eq n h]; exact one_z n (Fh3 h))
  have q := at_a (V1 n h) (gap_one n h.E)
  have g3 : Continuous (glue c3 (fun t => Zh t / 1) (Xu d e c3 (Sb d e c3 Zh) (Pb e c3 Zh))) := glue_c (h.cZh.div_const 1) a4 p.2.symm
  have g2 : ContinuousOn (glue t2 (Xu d e c1 (Sa d e c1 Zc) (Pa e c1 Zc)) (glue c3 (fun t => Zh t / 1) (Xu d e c3 (Sb d e c3 Zh) (Pb e c3 Zh)))) (Ici c1) := glue_on h.c12.le a2 g3 (by rw [glue_lo h.t23.le, div_one, h.Zh2]; exact h.meets)
  exact glue_c (h.cZc.div_const 2) g2 (by rw [glue_lo h.c12.le]; exact q.2.symm)
lemma wO_c : Continuous (wO e c1 c3 Zc Zh t2) := by
  have a2 : ContinuousOn (fun t => Pa e c1 Zc / t ^ 2) (Ici c1) := fun t ht => (Ov_D (V1 n h) ht).continuousAt.continuousWithinAt
  have a4 : ContinuousOn (fun t => Pb e c3 Zh / t ^ 2) (Ici c3) := fun t ht => (Ov_D (V3 n h) ht).continuousAt.continuousWithinAt
  have g3 : Continuous (glue c3 (fun t => Op e (Zh t)) (fun t => Pb e c3 Zh / t ^ 2)) := glue_c (Oz_c h.cZh h.Fh) a4 (Ob_eq n h).symm
  have g2 : ContinuousOn (glue t2 (fun t => Pa e c1 Zc / t ^ 2) (glue c3 (fun t => Op e (Zh t)) (fun t => Pb e c3 Zh / t ^ 2))) (Ici c1) := glue_on h.c12.le a2 g3 (by rw [glue_lo h.t23.le]; exact h.O2)
  exact glue_c (Oz_c h.cZc h.Fc) g2 (by rw [glue_lo h.c12.le]; exact (Phi_c h.E).symm)
lemma wZ_c : Continuous (wZ d e c1 c3 Zc Zh t2) := (pushc n).comp (wO_c n h)
lemma wS_bd (t : ℝ) : 98 / 100 ≤ wS d e c1 c3 Zc Zh t2 t ∧ wS d e c1 c3 Zc Zh t2 t ≤ 1 := by
  rcases le_or_gt t c1 with q | q
  · rw [(val1 n h q).1]; have := S_bd n (h.Fc t); exact ⟨by linarith [this.1], this.2⟩
  rcases le_or_gt t t2 with r | r
  · rw [(val2 n h q r).1]; exact Su_bd n (V1 n h) q.le
  rcases le_or_gt t c3 with s | s
  · rw [(val3 n h r.le s).1]; have := S_bd n (h.Fh t); exact ⟨by linarith [this.1], this.2⟩
  · rw [(val4 n h s.le).1]; exact Su_bd n (V3 n h) s.le
/-! ### the first relation, everywhere from the centre on -/
lemma w_one {t : ℝ} (t0 : 0 ≤ t) : wS d e c1 c3 Zc Zh t2 t ^ 2 + 2 * wS d e c1 c3 Zc Zh t2 t * t * wX d e c1 c3 Zc Zh t2 t + 2 * t ^ 2 * st d e (wO e c1 c3 Zc Zh t2 t) = 1 := by
  rcases le_or_gt t c1 with q | q
  · obtain ⟨a, b, c, -⟩ := val1 n h q
    have f := h.Fc t; rw [kept_id ⟨t0, q⟩] at f
    rw [a, b, c, kept_id ⟨t0, q⟩]; exact one_z n f
  rcases le_or_gt t t2 with r | r
  · obtain ⟨a, b, c⟩ := val2 n h q r; rw [a, b, c]; exact one_v n (V1 n h) q.le
  rcases le_or_gt t c3 with s | s
  · obtain ⟨a, b, c, -⟩ := val3 n h r.le s
    have f := h.Fh t; rw [kept_id ⟨r.le, s⟩] at f
    rw [a, b, c, kept_id ⟨r.le, s⟩]; exact one_z n f
  · obtain ⟨a, b, c⟩ := val4 n h s.le; rw [a, b, c]; exact one_v n (V3 n h) s.le
/-! ### the slopes off the three edges, and the matter -/
lemma w_slopes {t : ℝ} (t0 : 0 < t) (ht : t ∉ ({c1, t2, c3} : Set ℝ)) : ∃ S' X' O', HasDerivAt (wS d e c1 c3 Zc Zh t2) S' t ∧ HasDerivAt (wX d e c1 c3 Zc Zh t2) X' t ∧ HasDerivAt (wO e c1 c3 Zc Zh t2) O' t ∧
    wX d e c1 c3 Zc Zh t2 t - S' = wp d e c1 c3 Zc Zh t2 t ∧ 2 * wO e c1 c3 Zc Zh t2 t + t * O' = wq d e c1 c3 Zc Zh t2 t := by
  simp only [mem_insert_iff, mem_singleton_iff, not_or] at ht
  obtain ⟨n1, n2, n3⟩ := ht
  rcases lt_or_gt_of_ne n1 with q | q
  · obtain ⟨S', X', O', D1, D2, D3, e1, e2⟩ := slopes_m n h.Fc le_rfl ⟨t0, q⟩ (h.Dc t ⟨t0, q⟩)
    obtain ⟨a, b, c, -⟩ := val1 n h q.le
    have eq : wq d e c1 c3 Zc Zh t2 t = qz d e 2 (kept 0 c1 t) (Zc t) := ite_eq_left q.le
    refine ⟨S', X', O', glue_Dlo q D1, glue_Dlo q D2, glue_Dlo q D3, ?_, ?_⟩
    · unfold wp; rw [b, eq, ite_eq_left q.le]; exact e1
    · rw [c, eq]; exact e2
  rcases lt_or_gt_of_ne n2 with r | r
  · obtain ⟨a, b, c⟩ := val2 n h q r.le
    obtain ⟨X', D2⟩ := Xu_D n (V1 n h) q.le
    have eq : wq d e c1 c3 Zc Zh t2 t = 0 := by unfold wq; rw [ite_eq_right (not_le.2 q), ite_eq_left r]
    refine ⟨_, X', _, glue_Dhi q (glue_Dlo r (Su_D n (V1 n h) q.le)), glue_Dhi q (glue_Dlo r D2), glue_Dhi q (glue_Dlo r (Ov_D (V1 n h) q.le)), ?_, ?_⟩
    · unfold wp; rw [b, eq]; ring
    · rw [c, eq]; exact flux_v (V1 n h) q.le
  rcases lt_or_gt_of_ne n3 with s | s
  · obtain ⟨S', X', O', D1, D2, D3, e1, e2⟩ := slopes_m n h.Fh (t20 h).le ⟨r, s⟩ (h.Dh t ⟨r, s⟩)
    obtain ⟨a, b, c, -⟩ := val3 n h r.le s.le
    have eq : wq d e c1 c3 Zc Zh t2 t = qz d e 1 (kept t2 c3 t) (Zh t) := by unfold wq; rw [ite_eq_right (not_le.2 q), ite_eq_right (not_lt.2 r.le), ite_eq_left s.le]
    refine ⟨S', X', O', glue_Dhi q (glue_Dhi r (glue_Dlo s D1)), glue_Dhi q (glue_Dhi r (glue_Dlo s D2)), glue_Dhi q (glue_Dhi r (glue_Dlo s D3)), ?_, ?_⟩
    · unfold wp; rw [b, eq, ite_eq_right (not_le.2 q)]; exact e1
    · rw [c, eq]; exact e2
  · obtain ⟨a, b, c⟩ := val4 n h s.le
    obtain ⟨X', D2⟩ := Xu_D n (V3 n h) s.le
    have eq : wq d e c1 c3 Zc Zh t2 t = 0 := by unfold wq; rw [ite_eq_right (not_le.2 q), ite_eq_right (not_lt.2 r.le), ite_eq_right (not_le.2 s)]
    refine ⟨_, X', _, glue_Dhi q (glue_Dhi r (glue_Dhi s (Su_D n (V3 n h) s.le))), glue_Dhi q (glue_Dhi r (glue_Dhi s D2)), glue_Dhi q (glue_Dhi r (glue_Dhi s (Ov_D (V3 n h) s.le))), ?_, ?_⟩
    · unfold wp; rw [b, eq]; ring
    · rw [c, eq]; exact flux_v (V3 n h) s.le
/-- weight and push are equal everywhere -/
lemma w_rest (t : ℝ) : wp d e c1 c3 Zc Zh t2 t * wX d e c1 c3 Zc Zh t2 t = wq d e c1 c3 Zc Zh t2 t * wZ d e c1 c3 Zc Zh t2 t := by
  rcases le_or_gt t c1 with q | q
  · obtain ⟨-, b, -, z⟩ := val1 n h q; unfold wp; rw [b, z, ite_eq_left q]; ring
  rcases lt_or_ge t t2 with r | r
  · have eq : wq d e c1 c3 Zc Zh t2 t = 0 := by unfold wq; rw [ite_eq_right (not_le.2 q), ite_eq_left r]
    unfold wp; rw [eq]; ring
  rcases le_or_gt t c3 with s | s
  · obtain ⟨-, b, -, z⟩ := val3 n h r s; unfold wp; rw [b, z, ite_eq_right (not_le.2 q)]; ring
  · have eq : wq d e c1 c3 Zc Zh t2 t = 0 := by unfold wq; rw [ite_eq_right (not_le.2 q), ite_eq_right (not_lt.2 r), ite_eq_right (not_le.2 s)]
    unfold wp; rw [eq]; ring
lemma wO_pos (t : ℝ) (t0 : 0 < t) : 0 < wO e c1 c3 Zc Zh t2 t := by
  have op : ∀ {L u Z : ℝ}, Fine d e L u Z → 0 < Op e Z := fun f => by have := f.Z0; have := n.e0; unfold Op; positivity
  rcases le_or_gt t c1 with q | q
  · rw [(val1 n h q).2.2.1]; exact op (h.Fc t)
  rcases le_or_gt t t2 with r | r
  · rw [(val2 n h q r).2.2]; exact div_pos (V1 n h).P0 (pow_pos t0 2)
  rcases le_or_gt t c3 with s | s
  · rw [(val3 n h r.le s).2.2.1]; exact op (h.Fh t)
  · rw [(val4 n h s.le).2.2]; exact div_pos (V3 n h).P0 (pow_pos t0 2)
/-- THE PROFILE OBEYS EVERY RELATION -/
theorem prof_w : Prof d e {c1, t2, c3} (wS d e c1 c3 Zc Zh t2) (wX d e c1 c3 Zc Zh t2) (ws d e c1 c3 Zc Zh t2) (wZ d e c1 c3 Zc Zh t2) (wO e c1 c3 Zc Zh t2)
    (deriv (wS d e c1 c3 Zc Zh t2)) (deriv (wX d e c1 c3 Zc Zh t2)) (deriv (wO e c1 c3 Zc Zh t2)) (wp d e c1 c3 Zc Zh t2) (wq d e c1 c3 Zc Zh t2) := by
  have cS := wS_c n h; have cX := wX_c n h; have cO := wO_c n h
  have q1 := qz_c n h.cZc h.Fc; have q2 := qz_c n h.cZh h.Fh
  have s1 : ∀ t, 0 < 1 + wS d e c1 c3 Zc Zh t2 t := fun t => by linarith [(wS_bd n h t).1]
  have mq : Measurable (wq d e c1 c3 Zc Zh t2) := Measurable.ite measurableSet_Iic q1.measurable (Measurable.ite measurableSet_Iio measurable_const (Measurable.ite measurableSet_Iic q2.measurable measurable_const))
  have eS : ∀ t, 0 ≤ t → wS d e c1 c3 Zc Zh t2 t = 1 - t * ws d e c1 c3 Zc Zh t2 t := fun t t0 => by
    have o := w_one n h t0; have := (s1 t).ne'
    unfold ws; field_simp; linear_combination o
  refine ⟨(toFinite _).countable, cS, cX, ?_, wZ_c n h, cO, ⟨(Measurable.ite measurableSet_Iic measurable_const measurable_const).mul mq, mq⟩, fun A => ?_, fun t _ => by linarith [(wS_bd n h t).1], eS, fun t t0 => ?_, wO_pos n h, fun t t0 ht => ?_, fun t t0 => w_one n h t0.le, fun t t0 ht => ?_, fun _ _ => rfl, fun t t0 ht => ?_, fun t _ => w_rest n h t⟩
  · exact (continuous_const.mul ((cS.mul cX).add (continuous_id.mul ((st_c n).comp cO)))).div (continuous_const.add cS) fun t => (s1 t).ne'
  · obtain ⟨C1, C10, b1⟩ := flat q1 A; obtain ⟨C2, C20, b2⟩ := flat q2 A
    have bq : ∀ t, 0 < t → t ≤ A → |wq d e c1 c3 Zc Zh t2 t| ≤ C1 + C2 := fun t t0 tA => by
      have b1 := b1 t t0 tA; have b2 := b2 t t0 tA
      unfold wq; split_ifs <;> first | linarith | (rw [abs_zero]; linarith)
    refine ⟨2 * (C1 + C2), fun t t0 tA => ⟨?_, by linarith [bq t t0 tA]⟩⟩
    unfold wp; rw [abs_mul]
    have b := bq t t0 tA; have b0 := abs_nonneg (wq d e c1 c3 Zc Zh t2 t)
    split_ifs
    · rw [abs_of_pos two_pos]; linarith
    · rw [abs_one]; linarith
  · rcases t0.eq_or_lt with z | z
    · obtain ⟨a, b, -⟩ := val1 n h (t := t) (by rw [← z]; exact h.E.c0.le)
      have x0 := h.Zc3 t; have w0 := (wS_bd n h t).1
      unfold ws; refine div_nonneg ?_ (s1 t).le
      rw [← z] at *; rw [zero_mul, add_zero, b]; exact mul_nonneg two_pos.le (mul_nonneg (by linarith) (by linarith))
    · have a := eS t t0; have b := (wS_bd n h t).2
      exact nonneg_of_mul_nonneg_right (by linarith : 0 ≤ t * ws d e c1 c3 Zc Zh t2 t) z
  · obtain ⟨S', X', O', D1, D2, D3, -⟩ := w_slopes n h t0 ht
    exact ⟨D1.differentiableAt.hasDerivAt, D2.differentiableAt.hasDerivAt, D3.differentiableAt.hasDerivAt⟩
  · obtain ⟨S', X', O', D1, D2, D3, e1, e2⟩ := w_slopes n h t0 ht
    rw [D1.deriv, D2.deriv]
    refine two_of n D1 D2 D3 (by filter_upwards [Ioi_mem_nhds t0] with v hv using w_one n h (le_of_lt hv)) ?_
    rw [e1, e2]; exact w_rest n h t
  · obtain ⟨S', X', O', D1, D2, D3, e1, e2⟩ := w_slopes n h t0 ht
    rw [D1.deriv, D3.deriv]; exact ⟨e1, e2⟩
end
end LCC23
