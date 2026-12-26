import LCC11_Form
/-! What the action in the glass comes to, to second order, as height, length and pace go to their limits; evenly in place and time. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC11
open LCC1 LCC3
open LCC2 hiding one
open LCC4 (HasD D_near emb spot_emb)
open LCC9 (spread dir stiff carry calm door grad lap Fine)
open LCC10
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {S : Scene k} {z : Event} {R : ℝ} {b : Space} {v : Fin k → Space} {G G' : Rip k} {J : Set ℝ} {o f r : ℝ} {ξ e : Event}

/-! ### the part even in r -/
section even
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {Φ : E × ℝ → ℝ} {p : E}
omit [NormedSpace ℝ E] in
lemma flip_lim (p : E) : Tendsto (fun q : E × ℝ => (q.1, -q.2)) (𝓝 p ×ˢ 𝓝[≠] 0) (𝓝 p ×ˢ 𝓝[≠] 0) := by
  refine tendsto_fst.prodMk ((tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩ : Tendsto (fun r : ℝ => -r) (𝓝[≠] 0) (𝓝[≠] 0)).comp tendsto_snd)
  · have : Tendsto (fun r : ℝ => -r) (𝓝 0) (𝓝 (-0)) := continuous_neg.tendsto 0
    rw [neg_zero] at this; exact this.mono_left nhdsWithin_le_nhds
  · filter_upwards [self_mem_nhdsWithin] with r (hr : r ≠ 0); exact neg_ne_zero.2 hr
lemma evn (h : ContDiffAt ℝ 2 Φ (p, 0)) : Tendsto (fun q : E × ℝ => (Φ (q.1, q.2) + Φ (q.1, -q.2) - 2 * Φ (q.1, 0)) / (2 * q.2 ^ 2)) (𝓝 p ×ˢ 𝓝[≠] 0) (𝓝 (sec Φ p)) := by
  have a := tayp h
  have k := (a.add (a.comp (flip_lim p))).div_const 2
  rw [add_self_div_two] at k
  refine k.congr fun q => ?_
  simp only [Function.comp_apply]; rw [neg_sq]
  by_cases hq : q.2 = 0
  · simp [hq]
  · field_simp; ring
lemma odd1 (h : ContDiffAt ℝ 2 Φ (p, 0)) : Tendsto (fun q : E × ℝ => (Φ (q.1, q.2) - Φ (q.1, -q.2)) / (2 * q.2)) (𝓝 p ×ˢ 𝓝[≠] 0) (𝓝 (lin Φ p)) := by
  have a := tay1 h
  have k := (a.add (a.comp (flip_lim p))).div_const 2
  rw [add_self_div_two] at k
  refine k.congr fun q => ?_
  simp only [Function.comp_apply]
  by_cases hq : q.2 = 0
  · simp [hq]
  · field_simp; ring
end even

/-! ### what is read is continuous -/
lemma D_ca {F : Event → ℝ} (h : ContDiffAt ℝ ∞ F e) (c : Fin 4) : ContinuousAt (D c F) e := (D_cd' (n := 0) h c (by simp)).continuousAt
lemma ball_time (h : e ∈ Metric.ball z R) : e 0 ∈ Metric.ball (z 0) R := by
  rw [mem_ball_iff_norm] at h ⊢; exact (norm_le_pi_norm (e - z) 0).trans_lt h
lemma hv_ca' (A : Near w K S z R b v) (h : e ∈ Metric.ball z R) : ContinuousAt (hvS S) e := by
  have hh := fun i j => contDiffAt_pi.1 (contDiffAt_pi.1 (A.h _ h).1 i) j
  refine (A.N _ h).1.continuousAt.prodMk (ContinuousAt.prodMk (continuousAt_pi.2 fun i : Fin 3 => D_ca (A.N _ h).1 i.succ) ((A.h _ h).1.continuousAt.prodMk (ContinuousAt.prodMk
    (continuousAt_pi.2 fun m : Fin 3 => continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => D_ca (hh i j) m.succ) ((A.Y _ h).continuousAt.prodMk (ContinuousAt.prodMk (continuousAt_pi.2 fun i : Fin 3 => D_ca (A.Y _ h) i.succ) ?_)))))
  exact continuousAt_pi.2 fun i => ((contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (A.P _ h) i).continuousAt
lemma sp_ca {F : Event → Space} (h : ContDiffAt ℝ ∞ F e) : ContinuousAt (spread F) e := tendsto_finsetSum _ fun i _ => D_ca ((contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 h i) i.succ
lemma hw_ca (A : Near w K S z R b v) (h : e ∈ Metric.ball z R) : ContinuousAt (hwS S) e := by
  have hh := fun i j => contDiffAt_pi.1 (contDiffAt_pi.1 (A.h _ h).1 i) j
  have ev := A.even _ (ball_time h)
  have t : ContinuousAt (fun e : Event => e 0) e := (continuous_apply 0).continuousAt
  exact (hv_ca' A h).prodMk (ContinuousAt.prodMk (continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => D_ca (hh i j) 0) ((sp_ca (A.L _ h)).prodMk
    (ContinuousAt.prodMk (ContinuousAt.comp (g := S.nu) (f := fun e : Event => e 0) ev.1.continuousAt t) ((ContinuousAt.comp (g := S.kap) (f := fun e : Event => e 0) ev.2.1.continuousAt t).mul (ContinuousAt.comp (g := S.mu) (f := fun e : Event => e 0) ev.2.2.1.continuousAt t)))))
lemma jv_ca' (Sm : Smooth J G) (hJ : ξ 0 ∈ J) : ContinuousAt (jvG G) ξ := by
  have ss := fun i j => contDiffAt_pi.1 (contDiffAt_pi.1 (Sm.s ξ hJ) i) j
  have bb := fun i => (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (Sm.b ξ hJ) i
  have pp := fun i => (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (Sm.p ξ hJ) i
  exact (Sm.a ξ hJ).continuousAt.prodMk ((continuousAt_pi.2 fun i : Fin 3 => D_ca (Sm.a ξ hJ) i.succ).prodMk ((continuousAt_pi.2 fun i => (bb i).continuousAt).prodMk
    ((continuousAt_pi.2 fun i : Fin 3 => continuousAt_pi.2 fun j => D_ca (bb j) i.succ).prodMk ((Sm.s ξ hJ).continuousAt.prodMk ((continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => D_ca (ss i j) 0).prodMk
    ((continuousAt_pi.2 fun m : Fin 3 => continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => D_ca (ss i j) m.succ).prodMk ((Sm.u ξ hJ).continuousAt.prodMk ((continuousAt_pi.2 fun i : Fin 3 => D_ca (Sm.u ξ hJ) i.succ).prodMk (continuousAt_pi.2 fun i => (pp i).continuousAt)))))))))
lemma back_at (z : Event) (c : ℝ × ℝ) (ξ : Event) : ContinuousAt (fun q : (ℝ × ℝ) × Event => back z q.1.1 q.1.2 q.2) (c, ξ) := (back_cont z).continuousAt
lemma hw_bk (A : Near w K S z R b v) {c : ℝ × ℝ} (h : back z c.1 c.2 ξ ∈ Metric.ball z R) : ContinuousAt (fun q : (ℝ × ℝ) × Event => hwS S (back z q.1.1 q.1.2 q.2)) (c, ξ) := ContinuousAt.comp (g := hwS S) (f := fun q : (ℝ × ℝ) × Event => back z q.1.1 q.1.2 q.2) (hw_ca A h) (back_at z c ξ)
lemma hv_bk (A : Near w K S z R b v) {c : ℝ × ℝ} (h : back z c.1 c.2 ξ ∈ Metric.ball z R) : ContinuousAt (fun q : (ℝ × ℝ) × Event => hvS S (back z q.1.1 q.1.2 q.2)) (c, ξ) := ContinuousAt.comp (g := hvS S) (f := fun q : (ℝ × ℝ) × Event => back z q.1.1 q.1.2 q.2) (hv_ca' A h) (back_at z c ξ)
lemma jv_sd (Sm : Smooth J G) (hJ : ξ 0 ∈ J) (c : ℝ × ℝ) : ContinuousAt (fun q : (ℝ × ℝ) × Event => jvG G q.2) (c, ξ) := ContinuousAt.comp (g := jvG G) (f := fun q : (ℝ × ℝ) × Event => q.2) (jv_ca' Sm hJ) continuousAt_snd
lemma sl_sd (Sm : Smooth J G) (hJ : ξ 0 ∈ J) (c : ℝ × ℝ) : ContinuousAt (fun q : (ℝ × ℝ) × Event => spread G.l q.2) (c, ξ) := ContinuousAt.comp (g := spread G.l) (f := fun q : (ℝ × ℝ) × Event => q.2) (sp_ca (Sm.l ξ hJ)) continuousAt_snd
lemma pw_ca (A : Near w K S z R b v) (Sm : Smooth J G) {c : ℝ × ℝ} (h : back z c.1 c.2 ξ ∈ Metric.ball z R) (hJ : ξ 0 ∈ J) : ContinuousAt (fun q : (ℝ × ℝ) × Event => pw S z G q.1 q.2) (c, ξ) := by
  unfold pw; exact continuousAt_fst.prodMk ((hw_bk A h).prodMk ((jv_sd Sm hJ c).prodMk (sl_sd Sm hJ c)))
lemma pv_ca' (A : Near w K S z R b v) (Sm : Smooth J G) {c : ℝ × ℝ} (h : back z c.1 c.2 ξ ∈ Metric.ball z R) (hJ : ξ 0 ∈ J) : ContinuousAt (fun q : (ℝ × ℝ) × Event => pv S z G q.1 q.2) (c, ξ) := by
  have m : ContinuousAt (fun q : (ℝ × ℝ) × Event => q.1.1 * q.1.2) (c, ξ) := by fun_prop
  unfold pv; exact m.prodMk ((hv_bk A h).prodMk (jv_sd Sm hJ c))
lemma xt_ca (Sm : Smooth J G) (hJ : ξ 0 ∈ J) (j : Fin k) : ContinuousAt (fun ξ => fun i => D 0 (fun y => G.x j y i) ξ) ξ := continuousAt_pi.2 fun i => D_ca ((contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (Sm.x j ξ hJ) i) 0
lemma vt_ca (A : Near w K S z R b v) (h : e ∈ Metric.ball z R) (j : Fin k) : ContinuousAt (fun e => fun i => D 0 (fun y => S.v j y i) e) e := continuousAt_pi.2 fun i => D_ca ((contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 (A.moves j e h) i) 0
/-- at a given length and pace -/
lemma pb_ca (A : Near w K S z R b v) (Sm : Smooth J G) (j : Fin k) {c : ℝ × ℝ} (h : back z c.1 c.2 ξ ∈ Metric.ball z R) (hJ : ξ 0 ∈ J) : ContinuousAt (pb S z G j c) ξ := by
  have bk : ContinuousAt (back z c.1 c.2) ξ := (back_d z c.1 c.2 ξ).continuousAt
  have V : ContinuousAt (fun ξ => S.v j (back z c.1 c.2 ξ)) ξ := ContinuousAt.comp (g := S.v j) (f := back z c.1 c.2) (A.moves j _ h).continuousAt bk
  have a1 : ContinuousAt (fun ξ => back z c.1 c.2 ξ + emb (S.v j (back z c.1 c.2 ξ))) ξ := bk.add (emb.continuous.continuousAt.comp V)
  have a2 : ContinuousAt (fun ξ => ξ + emb ((c.1 * c.2)⁻¹ • S.v j (back z c.1 c.2 ξ))) ξ := continuousAt_id.add (ContinuousAt.comp (g := emb) (f := fun ξ => (c.1 * c.2)⁻¹ • S.v j (back z c.1 c.2 ξ)) emb.continuous.continuousAt (V.const_smul (c.1 * c.2)⁻¹))
  have a3 : ContinuousAt (fun ξ => fun i => D 0 (fun y => S.v j y i) (back z c.1 c.2 ξ)) ξ := ContinuousAt.comp (g := fun e => fun i => D 0 (fun y => S.v j y i) e) (f := back z c.1 c.2) (vt_ca A h j) bk
  unfold pb; exact continuousAt_const.prodMk (a1.prodMk (a2.prodMk (a3.prodMk ((Sm.x j ξ hJ).continuousAt.prodMk (xt_ca Sm hJ j)))))

/-! ### where the length goes to nothing -/
/-- length and pace, above zero, near (o, f) -/
abbrev Fp (o f : ℝ) : Filter (ℝ × ℝ) := 𝓝[Ioi 0 ×ˢ Ioi 0] (o, f)
lemma Fp_pos (o f : ℝ) : ∀ᶠ c in Fp o f, 0 < c.1 ∧ 0 < c.2 := self_mem_nhdsWithin
lemma zoom_none (of0 : o * f = 0) (c : Fin 4) : zoom o f c = 0 := by
  refine Fin.cases ?_ (fun i => ?_) c
  · rw [zoom0, sq, mul_assoc, of0, mul_zero]
  · rw [zooms, of0]
lemma back_none (of0 : o * f = 0) (z ξ : Event) : back z o f ξ = z := by funext c; simp [back, zoom_none of0 c]
lemma back_lim (of0 : o * f = 0) (z ξ : Event) : Tendsto (fun q : (ℝ × ℝ) × Event => back z q.1.1 q.1.2 q.2) (Fp o f ×ˢ 𝓝 ξ) (𝓝 z) := by
  have := (back_at z (o, f) ξ).tendsto
  rw [nhds_prod_eq (x := (o, f)) (y := ξ)] at this
  simp only [back_none of0] at this
  exact this.mono_left (prod_mono_left _ nhdsWithin_le_nhds)
lemma v_none (A : Near w K S z R b v) (j : Fin k) : S.v j z = 0 := by
  obtain ⟨B, hB⟩ := A.from_z j
  have := hB z (Metric.mem_ball_self A.R0)
  rw [sub_self, abs_zero, mul_zero] at this; exact norm_le_zero_iff.1 this
/-- how far a stream has gone in the ripple's time, over the ripple's length -/
lemma gone (A : Near w K S z R b v) (of0 : o * f = 0) (j : Fin k) (ξ : Event) : Tendsto (fun q : (ℝ × ℝ) × Event => (q.1.1 * q.1.2)⁻¹ • S.v j (back z q.1.1 q.1.2 q.2)) (Fp o f ×ˢ 𝓝 ξ) (𝓝 ((o * ξ 0) • v j)) := by
  set F := Fp o f ×ˢ 𝓝 ξ with hF
  have hz := Metric.mem_ball_self (x := z) A.R0
  have ds : HasStrictFDerivAt (S.v j) (fderiv ℝ (S.v j) z) z := (A.moves j z hz).hasStrictFDerivAt (by simp)
  have dv : fderiv ℝ (S.v j) z (Pi.single 0 1) = v j := by
    ext i; rw [← (A.speed j).1 i]
    have := ((ContinuousLinearMap.hasFDerivAt (EuclideanSpace.proj i : Space →L[ℝ] ℝ)).comp z ds.hasFDerivAt).fderiv
    exact (congrArg (fun L => L (Pi.single 0 1)) this).symm
  -- the same place at the time of z
  let e' : (ℝ × ℝ) × Event → Event := fun q => Function.update (back z q.1.1 q.1.2 q.2) 0 (z 0)
  have bl := back_lim of0 z ξ
  have bl' : Tendsto e' F (𝓝 z) := by
    have c : Continuous fun e : Event => Function.update e 0 (z 0) := continuous_id.update 0 continuous_const
    have := (c.tendsto z).comp bl
    rwa [Function.update_eq_self] at this
  have diff : ∀ q, back z q.1.1 q.1.2 q.2 - e' q = (q.1.1 ^ 2 * q.1.2 * q.2 0) • Pi.single 0 1 := fun q => by
    funext c; refine Fin.cases ?_ (fun i => ?_) c
    · simp [e', back]
    · simp [e', Fin.succ_ne_zero, Pi.single_apply]
  have T0 : Tendsto (fun q : (ℝ × ℝ) × Event => q.2 0) F (𝓝 (ξ 0)) := ((continuous_apply 0).tendsto ξ).comp tendsto_snd
  have O0 : Tendsto (fun q : (ℝ × ℝ) × Event => q.1.1) F (𝓝 o) := ((continuous_fst.tendsto (o, f)).mono_left nhdsWithin_le_nhds).comp tendsto_fst
  have pos : ∀ᶠ q : (ℝ × ℝ) × Event in F, 0 < q.1.1 ∧ 0 < q.1.2 := tendsto_fst.eventually (Fp_pos o f)
  have near : ∀ᶠ q in F, e' q ∈ Metric.ball z R := bl'.eventually (Metric.ball_mem_nhds z A.R0)
  obtain ⟨B, hB⟩ := A.from_z j
  have v0 : ∀ᶠ q in F, S.v j (e' q) = 0 := near.mono fun q hq => by
    have := hB _ (ball_time hq)
    rw [show e' q 0 = z 0 by simp [e'], sub_self, abs_zero, mul_zero] at this; exact norm_le_zero_iff.1 this
  have lit := (ds.isLittleO.comp_tendsto (bl.prodMk_nhds bl'))
  have main : Tendsto (fun q : (ℝ × ℝ) × Event => (q.1.1 * q.1.2)⁻¹ • S.v j (back z q.1.1 q.1.2 q.2) - (q.1.1 * q.2 0) • v j) F (𝓝 0) := by
    rw [tendsto_zero_iff_norm_tendsto_zero, Metric.tendsto_nhds]
    intro ε hε
    set M := |o * ξ 0| + 1 with hM
    have M0 : 0 < M := by positivity
    have bdd : ∀ᶠ q : (ℝ × ℝ) × Event in F, |q.1.1 * q.2 0| < M := ((O0.mul T0).abs).eventually (gt_mem_nhds (by rw [hM]; linarith))
    filter_upwards [pos, v0, bdd, lit.def (show 0 < ε / (2 * M) by positivity)] with q ⟨p1, p2⟩ hv hb hl
    simp only [Function.comp_apply, diff, map_smul, dv, hv, sub_zero] at hl
    rw [norm_smul, Real.norm_eq_abs] at hl
    have ns : ‖(Pi.single 0 1 : Event)‖ = 1 := by rw [Pi.norm_single]; simp
    rw [ns, mul_one] at hl
    have pq := mul_pos p1 p2
    have e1 : (q.1.1 * q.1.2)⁻¹ • S.v j (back z q.1.1 q.1.2 q.2) - (q.1.1 * q.2 0) • v j = (q.1.1 * q.1.2)⁻¹ • (S.v j (back z q.1.1 q.1.2 q.2) - (q.1.1 ^ 2 * q.1.2 * q.2 0) • v j) := by
      rw [smul_sub, smul_smul]; congr 2; field_simp
    rw [Real.dist_eq, sub_zero, abs_norm, e1, norm_smul, norm_inv, Real.norm_eq_abs, abs_of_pos pq]
    have e2 : |q.1.1 ^ 2 * q.1.2 * q.2 0| = (q.1.1 * q.1.2) * |q.1.1 * q.2 0| := by rw [show q.1.1 ^ 2 * q.1.2 * q.2 0 = (q.1.1 * q.1.2) * (q.1.1 * q.2 0) by ring, abs_mul, abs_of_pos pq]
    rw [e2] at hl
    calc (q.1.1 * q.1.2)⁻¹ * ‖S.v j (back z q.1.1 q.1.2 q.2) - (q.1.1 ^ 2 * q.1.2 * q.2 0) • v j‖ ≤ (q.1.1 * q.1.2)⁻¹ * (ε / (2 * M) * ((q.1.1 * q.1.2) * |q.1.1 * q.2 0|)) := by gcongr
      _ = ε / (2 * M) * |q.1.1 * q.2 0| := by field_simp
      _ ≤ ε / (2 * M) * M := by gcongr
      _ = ε / 2 := by field_simp
      _ < ε := by linarith
  have := main.add ((O0.mul T0).smul_const (v j))
  simpa using this

/-- what the bits come to read -/
noncomputable def pb0 (z : Event) (v : Fin k → Space) (G : Rip k) (j : Fin k) (o f : ℝ) (ξ : Event) : BW := ((o, f), z, ξ + emb ((o * ξ 0) • v j), fun i => v j i, G.x j ξ, fun i => D 0 (fun y => G.x j y i) ξ)
lemma pb_lim (A : Near w K S z R b v) (Sm : Smooth J G) (of0 : o * f = 0) (hJ : ξ 0 ∈ J) (j : Fin k) : Tendsto (fun q : (ℝ × ℝ) × Event => pb S z G j q.1 q.2) (Fp o f ×ˢ 𝓝 ξ) (𝓝 (pb0 z v G j o f ξ)) := by
  have hz := Metric.mem_ball_self (x := z) A.R0
  have bl := back_lim of0 z ξ
  have c1 : Tendsto (fun q : (ℝ × ℝ) × Event => q.1) (Fp o f ×ˢ 𝓝 ξ) (𝓝 (o, f)) := (tendsto_id.mono_left nhdsWithin_le_nhds).comp tendsto_fst
  have V : Tendsto (fun q : (ℝ × ℝ) × Event => S.v j (back z q.1.1 q.1.2 q.2)) (Fp o f ×ˢ 𝓝 ξ) (𝓝 0) := by
    have := (A.moves j z hz).continuousAt.tendsto.comp bl; rwa [v_none A j] at this
  have a1 := bl.add ((emb.continuous.tendsto 0).comp V)
  rw [map_zero, add_zero] at a1
  have a2 := (tendsto_snd (f := Fp o f) (g := 𝓝 ξ)).add ((emb.continuous.tendsto _).comp (gone A of0 j ξ))
  have a3 := (vt_ca A hz j).tendsto.comp bl
  simp only [(A.speed j).1] at a3
  have a4 := (Sm.x j ξ hJ).continuousAt.tendsto.comp (tendsto_snd (f := Fp o f) (g := 𝓝 ξ))
  have a5 := (xt_ca Sm hJ j).tendsto.comp (tendsto_snd (f := Fp o f) (g := 𝓝 ξ))
  exact c1.prodMk_nhds (a1.prodMk_nhds (a2.prodMk_nhds (a3.prodMk_nhds (a4.prodMk_nhds a5))))

/-! ### smooth at the limit -/
lemma here3 (A : Near w K S z R b v) : S.h z = id3 := A.here.2
lemma hvz (A : Near w K S z R b v) : hvS S z = (1, fun i : Fin 3 => D i.succ S.N z, id3, fun (m : Fin 3) i j => D m.succ (fun y => S.h y i j) z, S.Y z, fun i : Fin 3 => D i.succ S.Y z, fun i => S.P z i) := by unfold hvS; rw [A.here.1, here3 A]
lemma P_ok (A : Near w K S z R b v) (Sm : Smooth J G) (of0 : o * f = 0) (ξ : Event) : ContDiffAt ℝ 2 (Psi w (S.mu (z 0))) (pw S z G (o, f) ξ, 0) := by
  unfold pw; simp only [back_none of0]
  refine Psi_cd ?_ _
  have k := well (w := w) A.low (show Off (w.par (S.mu (z 0))) b (S.P z) from A.push)
  unfold hwS; simp only [hvz A]; exact k
lemma F_ok (A : Near w K S z R b v) (of0 : o * f = 0) (ξ : Event) : ContDiffAt ℝ 2 Phi2 (pv S z G (o, f) ξ, 0) := by
  unfold pv; simp only [back_none of0]
  refine Phi2_cd ?_ _
  simp only [hvz A, id3_det]; exact one_pos
lemma time0 (o : ℝ) (j : Fin k) (ξ : Event) : (ξ + emb ((o * ξ 0) • v j)) 0 = ξ 0 := by simp [LCC4.emb_zero]
lemma L_ok (A : Near w K S z R b v) (Sm : Smooth J G) (hJ : ξ 0 ∈ J) (j : Fin k) (o f : ℝ) : ContDiffAt ℝ 2 (lamb S G) (pb0 z v G j o f ξ, 0) := by
  have hz := Metric.mem_ball_self (x := z) A.R0
  refine lamb_cd Sm (p := pb0 z v G j o f ξ) (by simp only [pb0]; rw [time0]; exact hJ) (A.N z hz).1 (A.h z hz).1 ?_
  have := (A.speed j).2
  simp only [pb0, A.here.1, here3 A]; rw [id3_sum, vec_sum]; nlinarith [norm_nonneg (v j)]
lemma U_ok (A : Near w K S z R b v) (Sm : Smooth J G) (hJ : ξ 0 ∈ J) (j : Fin k) (o f : ℝ) : ContDiffAt ℝ 2 (ups S G) (pb0 z v G j o f ξ, 0) :=
  ups_cd Sm (p := pb0 z v G j o f ξ) (by simp only [pb0]; rw [time0]; exact hJ) (A.Y z (Metric.mem_ball_self A.R0))

/-- the second order is `soft` -/
lemma second_soft (A : Near w K S z R b v) (Sm : Smooth J G) (of0 : o * f = 0) (hJ : ξ 0 ∈ J) :
    sec (Psi w (S.mu (z 0))) (pw S z G (o, f) ξ) - lin Phi2 (pv S z G (o, f) ξ) / (16 * Real.pi * w.c.G)
      - ∑ j, ((K j).M (place z) * sec (lamb S G) (pb0 z v G j o f ξ) + (K j).m (place z) * ((K j).f * sec (ups S G) (pb0 z v G j o f ξ)))
    = soft (w.par (S.mu (z 0))) o f b (bend S z) (fun j => (K j).M (place z)) v G ξ := by
  have hz := Metric.mem_ball_self (x := z) A.R0
  have sd : ∀ c i j, D c (fun y => G.s y i j) ξ = D c (fun y => G.s y j i) ξ := fun c i j => by congr 1; funext y; exact Sm.sym y i j
  have hs : ∀ i j, D 0 (fun y => S.h y i j) z = D 0 (fun y => S.h y j i) z := fun i j => D_near (by
    filter_upwards [Metric.isOpen_ball.mem_nhds hz] with y hy
    have := congrFun (congrFun (A.h _ hy).2.1 j) i
    simpa only [Matrix.conjTranspose_apply, Matrix.of_apply, star_trivial] using this) 0
  have e1 := sec_Psi (w := w) (mu := S.mu (z 0)) (o := o) (f := f) (b := b) (P0 := S.P z) A.low of0 A.push (fun i : Fin 3 => D i.succ S.N z) (fun i : Fin 3 => D i.succ S.Y z) (fun (m : Fin 3) i j => D m.succ (fun y => S.h y i j) z) (S.Y z) (ht := fun i j => D 0 (fun y => S.h y i j) z) hs
    (spread S.L z) (S.nu (z 0)) (S.kap (z 0) * S.mu (z 0)) (G.a ξ) (fun i : Fin 3 => D i.succ G.a ξ) (fun i => G.b ξ i) (bb := fun (i : Fin 3) j => D i.succ (fun y => G.b y j) ξ) (s := G.s ξ) (st := fun i j => D 0 (fun y => G.s y i j) ξ) (sd 0)
    (s' := fun (m : Fin 3) i j => D m.succ (fun y => G.s y i j) ξ) (fun m => sd m.succ) (G.u ξ) (grad G.u ξ) (G.p ξ) (spread G.l ξ)
  have e2 := sec2 (fun i : Fin 3 => D i.succ S.N z) (fun i : Fin 3 => D i.succ S.Y z) (fun i => S.P z i) 1 (h' := fun (m : Fin 3) i j => D m.succ (fun y => S.h y i j) z) (s' := fun (m : Fin 3) i j => D m.succ (fun y => G.s y i j) ξ) (S.Y z) (G.a ξ) (fun i : Fin 3 => D i.succ G.a ξ) (fun i => G.b ξ i)
    (fun (i : Fin 3) j => D i.succ (fun y => G.b y j) ξ) (G.s ξ) (fun i j => D 0 (fun y => G.s y i j) ξ) (fun m => sd m.succ) (G.u ξ) (fun i : Fin 3 => D i.succ G.u ξ) (fun i => G.p ξ i)
  have f1 : pw S z G (o, f) ξ = ((o, f), ((1, fun i : Fin 3 => D i.succ S.N z, id3, fun (m : Fin 3) i j => D m.succ (fun y => S.h y i j) z, S.Y z, fun i : Fin 3 => D i.succ S.Y z, fun i => S.P z i), fun i j => D 0 (fun y => S.h y i j) z, spread S.L z, S.nu (z 0), S.kap (z 0) * S.mu (z 0)), jvG G ξ, spread G.l ξ) := by
    unfold pw hwS; simp only [back_none of0, hvz A]
  have f2 : pv S z G (o, f) ξ = (0, (1, fun i : Fin 3 => D i.succ S.N z, id3, fun (m : Fin 3) i j => D m.succ (fun y => S.h y i j) z, S.Y z, fun i : Fin 3 => D i.succ S.Y z, fun i => S.P z i), jvG G ξ) := by
    unfold pv; simp only [back_none of0, hvz A, of0]
  have e1' := (congrArg (sec (Psi w (S.mu (z 0)))) f1).trans e1
  have e2' := (congrArg (lin Phi2) f2).trans e2
  have e3 : ∀ j, sec (lamb S G) (pb0 z v G j o f ξ) = -heft (v j) (drag f v G j ξ) := fun j => by
    have q := sec_lamb Sm of0 (z := z) (ζ := ξ + emb ((o * ξ 0) • v j)) (by rw [time0]; exact hJ) (A.speed j).2 (A.N z hz).1 (A.h z hz).1 A.here.1 (here3 A) (G.x j ξ) (WithLp.toLp 2 fun i => D 0 (fun y => G.x j y i) ξ) (A := f * G.a ξ) (fun r => by
      rcases mul_eq_zero.1 of0 with h | h
      · rw [h]; simp
      · rw [h]; simp)
    exact q
  have e4 : ∀ j, sec (ups S G) (pb0 z v G j o f ξ) = 0 := fun j => sec_ups Sm of0 (by rw [time0]; exact hJ) (A.Y z hz) _ _ _
  have tr : ∀ n : Fin 3, D n.succ (fun y => ∑ i, G.s y i i) ξ = ∑ i, D n.succ (fun y => G.s y i i) ξ := fun n => (HasD.sum Finset.univ fun i => HasD.of (contDiffAt_pi.1 (contDiffAt_pi.1 (Sm.s ξ hJ) i) i)).v
  have wp : warpS (fun (m : Fin 3) i j => D m.succ (fun y => G.s y i j) ξ) = warp G ξ := by unfold warpS warp; simp only [tr]
  have td : (fun i j => (D 0 (fun y => G.s y i j) ξ - D i.succ (fun y => G.b y j) ξ - D j.succ (fun y => G.b y i) ξ) / 2 - LCC10.one i j (spread G.l ξ) - f * G.a ξ * (D 0 (fun y => S.h y i j) z / 2 - LCC10.one i j (spread S.L z))) = tied f (bend S z) G ξ := rfl
  rw [e1', e2', td, wp]
  have Gp : (w.par (S.mu (z 0))).G = w.c.G := rfl
  simp only [e3, e4, soft, tilt, Gp, mul_zero, add_zero]
  have ms : ∑ j, (K j).M (place z) * -heft (v j) (drag f v G j ξ) = -∑ j, (K j).M (place z) * heft (v j) (drag f v G j ξ) := by rw [← Finset.sum_neg_distrib]; exact Finset.sum_congr rfl fun j _ => by ring
  rw [ms]; ring
end LCC11
