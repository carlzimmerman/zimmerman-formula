import LCC11_Limit
/-! S2, put together: the change of the whole action, summed over space and time, comes to that of `soft`. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC11
open LCC1 LCC3
open LCC2 hiding one
open LCC4 (HasD D_near emb spot_emb)
open LCC9 (spread dir stiff carry calm door grad lap Fine)
open LCC10
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {S : Scene k} {z : Event} {R : ℝ} {b : Space} {v : Fin k → Space} {G G' : Rip k} {J : Set ℝ} {C : Set Event} {o f r ρ : ℝ} {ξ e : Event}

/-- heights, lengths and paces on their way -/
abbrev Fq (o f : ℝ) : Filter ((ℝ × ℝ) × ℝ) := Fp o f ×ˢ 𝓝[≠] 0
/-- the action's part even in r, less the state's own, over r^2 -/
noncomputable def evd (w : Law) (K : Fin k → Kind) (S : Scene k) (z : Event) (G : Rip k) (q : (ℝ × ℝ) × ℝ) (ξ : Event) : ℝ :=
  (dn w K S z G q.1 q.2 ξ + dn w K S z G q.1 (-q.2) ξ - 2 * dn w K S z G q.1 0 ξ) / (2 * q.2 ^ 2)
lemma dn_zero (G G' : Rip k) (c : ℝ × ℝ) (ξ : Event) : dn w K S z G c 0 ξ = dn w K S z G' c 0 ξ := by
  unfold dn
  have a : Psi w (S.mu (z 0)) (pw S z G c ξ, 0) = Psi w (S.mu (z 0)) (pw S z G' c ξ, 0) := Psi_zero _ _ _ _ _ _
  have l : ∀ j, lamb S G (pb S z G j c ξ, 0) = lamb S G' (pb S z G' j c ξ, 0) := fun j => lamb_zero _ _ _ _ _ _ _ _ _ _ _
  have u : ∀ j, ups S G (pb S z G j c ξ, 0) = ups S G' (pb S z G' j c ξ, 0) := fun j => ups_zero _ _ _ _ _ _ _ _ _ _ _
  rw [a]; simp only [l, u, zero_div, zero_mul]

section lim
variable (A : Near w K S z R b v) (Sm : Smooth J G) (of0 : o * f = 0) (hJ : ξ 0 ∈ J)
lemma cx (o f : ℝ) (ξ : Event) : Tendsto (fun q : ((ℝ × ℝ) × ℝ) × Event => (q.1.1, q.2)) (Fq o f ×ˢ 𝓝 ξ) (Fp o f ×ˢ 𝓝 ξ) := (tendsto_fst.comp tendsto_fst).prodMk tendsto_snd
lemma sr (o f : ℝ) (ξ : Event) : Tendsto (fun q : ((ℝ × ℝ) × ℝ) × Event => q.1.2) (Fq o f ×ˢ 𝓝 ξ) (𝓝[≠] 0) := tendsto_snd.comp tendsto_fst
lemma to_nhds (o f : ℝ) (ξ : Event) : Fp o f ×ˢ 𝓝 ξ ≤ 𝓝 ((o, f), ξ) := by rw [nhds_prod_eq (x := (o, f)) (y := ξ)]; exact prod_mono_left _ nhdsWithin_le_nhds
lemma oo (o f : ℝ) (ξ : Event) : Tendsto (fun q : ((ℝ × ℝ) × ℝ) × Event => q.1.1.1) (Fq o f ×ˢ 𝓝 ξ) (𝓝 o) := ((continuous_fst.tendsto (o, f)).mono_left nhdsWithin_le_nhds).comp (tendsto_fst.comp tendsto_fst)
lemma ff (o f : ℝ) (ξ : Event) : Tendsto (fun q : ((ℝ × ℝ) × ℝ) × Event => q.1.1.2) (Fq o f ×ˢ 𝓝 ξ) (𝓝 f) := ((continuous_snd.tendsto (o, f)).mono_left nhdsWithin_le_nhds).comp (tendsto_fst.comp tendsto_fst)
lemma sgn (o f : ℝ) (ξ : Event) : ∀ᶠ q : ((ℝ × ℝ) × ℝ) × Event in Fq o f ×ˢ 𝓝 ξ, 0 < q.1.1.1 ∧ 0 < q.1.1.2 ∧ q.1.2 ≠ 0 := by
  filter_upwards [(tendsto_fst.comp tendsto_fst).eventually (Fp_pos o f), (sr o f ξ).eventually self_mem_nhdsWithin] with q a b; exact ⟨a.1, a.2, b⟩
lemma ro (o f : ℝ) (ξ : Event) : Tendsto (fun q : ((ℝ × ℝ) × ℝ) × Event => q.1.2 * q.1.1.1) (Fq o f ×ˢ 𝓝 ξ) (𝓝[≠] 0) := by
  refine tendsto_nhdsWithin_iff.2 ⟨by simpa using ((sr o f ξ).mono_right nhdsWithin_le_nhds).mul (oo o f ξ), ?_⟩
  filter_upwards [sgn o f ξ] with q ⟨a, _, c⟩; exact mul_ne_zero c a.ne'
include A of0 in
lemma z_ball (ξ : Event) : back z (o, f).1 (o, f).2 ξ ∈ Metric.ball z R := by simp only [back_none of0]; exact Metric.mem_ball_self A.R0
include of0 in
lemma bk3 (z ξ : Event) : Tendsto (fun q : ((ℝ × ℝ) × ℝ) × Event => back z q.1.1.1 q.1.1.2 q.2) (Fq o f ×ˢ 𝓝 ξ) (𝓝 z) :=
  Filter.Tendsto.comp (g := fun q : (ℝ × ℝ) × Event => back z q.1.1 q.1.2 q.2) (f := fun q : ((ℝ × ℝ) × ℝ) × Event => (q.1.1, q.2)) (back_lim of0 z ξ) (cx o f ξ)
include A in
lemma M_at (j : Fin k) : ContinuousAt (fun e : Event => (K j).M (place e)) z ∧ ContinuousAt (fun e : Event => (K j).m (place e)) z :=
  ⟨ContinuousAt.comp (g := (K j).M) (f := place) ((A.M j).1.continuousAt (Metric.ball_mem_nhds _ A.R0)) place_cont.continuousAt, ContinuousAt.comp (g := (K j).m) (f := place) ((A.M j).2.continuousAt (Metric.ball_mem_nhds _ A.R0)) place_cont.continuousAt⟩
include A Sm of0 hJ in
lemma second : Tendsto (fun q : ((ℝ × ℝ) × ℝ) × Event => evd w K S z G q.1 q.2) (Fq o f ×ˢ 𝓝 ξ) (𝓝 (soft (w.par (S.mu (z 0))) o f b (bend S z) (fun j => (K j).M (place z)) v G ξ)) := by
  have sp : Tendsto (fun q : ((ℝ × ℝ) × ℝ) × Event => pw S z G q.1.1 q.2) (Fq o f ×ˢ 𝓝 ξ) (𝓝 (pw S z G (o, f) ξ)) := ((pw_ca A Sm (z_ball A of0 ξ) hJ).tendsto.mono_left (to_nhds o f ξ)).comp (cx o f ξ)
  have sv : Tendsto (fun q : ((ℝ × ℝ) × ℝ) × Event => pv S z G q.1.1 q.2) (Fq o f ×ˢ 𝓝 ξ) (𝓝 (pv S z G (o, f) ξ)) := ((pv_ca' A Sm (z_ball A of0 ξ) hJ).tendsto.mono_left (to_nhds o f ξ)).comp (cx o f ξ)
  have sb := fun j => (pb_lim A Sm of0 hJ j).comp (cx o f ξ)
  have t1 := (evn (P_ok A Sm of0 ξ)).comp (sp.prodMk (sr o f ξ))
  have t2 := (odd1 (F_ok (G := G) A of0 ξ)).comp (sv.prodMk (ro o f ξ))
  have t3 := fun j => (evn (L_ok A Sm hJ j o f)).comp ((sb j).prodMk (sr o f ξ))
  have t4 := fun j => (evn (U_ok A Sm hJ j o f)).comp ((sb j).prodMk (sr o f ξ))
  have m1 := fun j => (M_at A j).1.tendsto.comp (bk3 of0 z ξ)
  have m2 := fun j => (M_at A j).2.tendsto.comp (bk3 of0 z ξ)
  have q := (t1.sub (t2.div_const (16 * Real.pi * w.c.G))).sub (tendsto_finsetSum Finset.univ fun j _ => ((m1 j).mul (t3 j)).add ((m2 j).mul ((t4 j).const_mul (K j).f)))
  rw [second_soft A Sm of0 hJ] at q
  refine q.congr' ?_
  filter_upwards [sgn o f ξ] with q ⟨a, _, c⟩
  obtain ⟨⟨⟨o', f'⟩, r⟩, ξ'⟩ := q
  simp only at a c
  have a' := a.ne'
  have pg : 16 * Real.pi * w.c.G ≠ 0 := by have := w.c.hG; have := Real.pi_pos; positivity
  simp only [Function.comp_apply, evd, dn, zero_div, zero_mul, sub_zero, ← neg_mul]
  have sm : ∑ j, ((K j).M (place (back z o' f' ξ')) * ((lamb S G (pb S z G j (o', f') ξ', r) + lamb S G (pb S z G j (o', f') ξ', -r) - 2 * lamb S G (pb S z G j (o', f') ξ', 0)) / (2 * r ^ 2))
        + (K j).m (place (back z o' f' ξ')) * ((K j).f * ((ups S G (pb S z G j (o', f') ξ', r) + ups S G (pb S z G j (o', f') ξ', -r) - 2 * ups S G (pb S z G j (o', f') ξ', 0)) / (2 * r ^ 2))))
      = (∑ j, ((K j).M (place (back z o' f' ξ')) * lamb S G (pb S z G j (o', f') ξ', r) + (K j).m (place (back z o' f' ξ')) * ((K j).f * ups S G (pb S z G j (o', f') ξ', r) + S.kap (back z o' f' ξ' 0)))
        + ∑ j, ((K j).M (place (back z o' f' ξ')) * lamb S G (pb S z G j (o', f') ξ', -r) + (K j).m (place (back z o' f' ξ')) * ((K j).f * ups S G (pb S z G j (o', f') ξ', -r) + S.kap (back z o' f' ξ' 0)))
        - 2 * ∑ j, ((K j).M (place (back z o' f' ξ')) * lamb S G (pb S z G j (o', f') ξ', 0) + (K j).m (place (back z o' f' ξ')) * ((K j).f * ups S G (pb S z G j (o', f') ξ', 0) + S.kap (back z o' f' ξ' 0)))) / (2 * r ^ 2) := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib, Finset.sum_div]; exact Finset.sum_congr rfl fun j _ => by ring
  rw [sm]; field_simp; ring

include A Sm of0 in
/-- close to the limit all is well on a bounded piece -/
lemma start (oJ : IsOpen J) {Ks : Set Event} (hK : IsCompact Ks) (hKJ : Ks ⊆ {e | e 0 ∈ J}) : ∀ᶠ q in Fq o f, ∀ ξ ∈ Ks, Ok S z R G q.1.1 q.1.2 q.2 ξ ∧ ContinuousAt (dn w K S z G q.1 q.2) ξ := by
  have main := hK.mem_prod_nhdsSet_of_forall (l := Fq o f) (s := {q : ((ℝ × ℝ) × ℝ) × Event | Ok S z R G q.1.1.1 q.1.1.2 q.1.2 q.2 ∧ ContinuousAt (dn w K S z G q.1.1 q.1.2) q.2}) fun ξ hξ => ?_
  · have c : ∀ᶠ q in Fq o f, ∀ᶠ ξ in 𝓝ˢ Ks, Ok S z R G q.1.1 q.1.2 q.2 ξ ∧ ContinuousAt (dn w K S z G q.1 q.2) ξ := (Filter.eventually_iff.2 main).curry
    exact c.mono fun q h => h.self_of_nhdsSet
  have hJ : ξ 0 ∈ J := hKJ hξ
  have bk := bk3 of0 z ξ
  have r0 : Tendsto (fun q : ((ℝ × ℝ) × ℝ) × Event => q.1.2) (Fq o f ×ˢ 𝓝 ξ) (𝓝 0) := (sr o f ξ).mono_right nhdsWithin_le_nhds
  have sn : Tendsto (fun q : ((ℝ × ℝ) × ℝ) × Event => q.2) (Fq o f ×ˢ 𝓝 ξ) (𝓝 ξ) := tendsto_snd
  have hz := Metric.mem_ball_self (x := z) A.R0
  have sp : Tendsto (fun q : ((ℝ × ℝ) × ℝ) × Event => (pw S z G q.1.1 q.2, q.1.2)) (Fq o f ×ˢ 𝓝 ξ) (𝓝 (pw S z G (o, f) ξ, 0)) := (((pw_ca A Sm (z_ball A of0 ξ) hJ).tendsto.mono_left (to_nhds o f ξ)).comp (cx o f ξ)).prodMk_nhds r0
  have sv : Tendsto (fun q : ((ℝ × ℝ) × ℝ) × Event => (pv S z G q.1.1 q.2, q.1.2 * q.1.1.1)) (Fq o f ×ˢ 𝓝 ξ) (𝓝 (pv S z G (o, f) ξ, 0)) := (((pv_ca' A Sm (z_ball A of0 ξ) hJ).tendsto.mono_left (to_nhds o f ξ)).comp (cx o f ξ)).prodMk_nhds ((ro o f ξ).mono_right nhdsWithin_le_nhds)
  have sb : ∀ j, Tendsto (fun q : ((ℝ × ℝ) × ℝ) × Event => (pb S z G j q.1.1 q.2, q.1.2)) (Fq o f ×ˢ 𝓝 ξ) (𝓝 (pb0 z v G j o f ξ, 0)) := fun j => ((pb_lim A Sm of0 hJ j).comp (cx o f ξ)).prodMk_nhds r0
  have Jt : ∀ j : Fin k, (pb0 z v G j o f ξ).2.2.1 0 ∈ J := fun j => by simp only [pb0]; rw [time0]; exact hJ
  have e0 : ∀ᶠ q : ((ℝ × ℝ) × ℝ) × Event in Fq o f ×ˢ 𝓝 ξ, q.2 0 ∈ J := (((continuous_apply 0).tendsto ξ).comp sn).eventually (oJ.mem_nhds hJ)
  have e1 := bk.eventually (Metric.ball_mem_nhds z A.R0)
  have e1' := ((place_cont.tendsto z).comp bk).eventually (Metric.ball_mem_nhds (place z) A.R0)
  have e2 : ∀ᶠ q : ((ℝ × ℝ) × ℝ) × Event in Fq o f ×ˢ 𝓝 ξ, 0 < S.N (back z q.1.1.1 q.1.1.2 q.2) + q.1.2 * (q.1.1.2 * G.a q.2) := by
    have := ((A.N z hz).1.continuousAt.tendsto.comp bk).add (r0.mul ((ff o f ξ).mul ((Sm.a ξ hJ).continuousAt.tendsto.comp sn)))
    rw [zero_mul, add_zero, A.here.1] at this
    exact this.eventually (lt_mem_nhds one_pos)
  have e3 : ∀ᶠ q : ((ℝ × ℝ) × ℝ) × Event in Fq o f ×ˢ 𝓝 ξ, 0 < (Matrix.of fun i j => S.h (back z q.1.1.1 q.1.1.2 q.2) i j + q.1.2 * (q.1.1.1 ^ 2 * q.1.1.2) * G.s q.2 i j).det := by
    have t : Tendsto (fun q : ((ℝ × ℝ) × ℝ) × Event => (fun i j => S.h (back z q.1.1.1 q.1.1.2 q.2) i j + q.1.2 * (q.1.1.1 ^ 2 * q.1.1.2) * G.s q.2 i j : Shape)) (Fq o f ×ˢ 𝓝 ξ) (𝓝 id3) := by
      refine tendsto_pi_nhds.2 fun i => tendsto_pi_nhds.2 fun j => ?_
      have h1 := (contDiffAt_pi.1 (contDiffAt_pi.1 (A.h z hz).1 i) j).continuousAt.tendsto.comp bk
      have h2 := (contDiffAt_pi.1 (contDiffAt_pi.1 (Sm.s ξ hJ) i) j).continuousAt.tendsto.comp sn
      have := h1.add ((r0.mul (((oo o f ξ).pow 2).mul (ff o f ξ))).mul h2)
      rw [here3 A, zero_mul, zero_mul, add_zero] at this; exact this
    exact t.eventually (det_near (h := fun x : Shape => x) (x := id3) (fun i j => ((continuous_apply j).comp (continuous_apply i)).continuousAt) (by rw [id3_det]; exact one_pos))
  have e4 : ∀ j, ∀ᶠ q : ((ℝ × ℝ) × ℝ) × Event in Fq o f ×ˢ 𝓝 ξ, 0 < bN S G (pb S z G j q.1.1 q.2, q.1.2) := fun j => by
    have c := (bN_cd Sm (p := pb0 z v G j o f ξ) (Jt j) (A.N z hz).1).continuousAt
    have v1 : bN S G (pb0 z v G j o f ξ, 0) = 1 := by simp only [bN, standsE0, zero_mul, add_zero]; exact A.here.1
    exact (sb j).eventually (continuousAt_const.eventually_lt c (by rw [v1]; exact one_pos))
  have e5 : ∀ j, ∀ᶠ q : ((ℝ × ℝ) × ℝ) × Event in Fq o f ×ˢ 𝓝 ξ, 0 < (Matrix.of (bh S G (pb S z G j q.1.1 q.2, q.1.2))).det := fun j => by
    have v1 : bh S G (pb0 z v G j o f ξ, 0) = id3 := by funext i m; simp only [bh, standsE0, zero_mul, add_zero]; exact congrFun (congrFun (here3 A) i) m
    exact (sb j).eventually (det_near (h := bh S G) (fun i m => (bh_cd Sm (p := pb0 z v G j o f ξ) (Jt j) (A.h z hz).1 i m).continuousAt) (by rw [v1, id3_det]; exact one_pos))
  have e6 := sp.eventually (((P_ok A Sm of0 ξ).eventually (by simp)).mono fun q h => h.continuousAt)
  have e7 := sv.eventually (((F_ok (G := G) A of0 ξ).eventually (by simp)).mono fun q h => h.continuousAt)
  have e8 := fun j => (sb j).eventually (((L_ok A Sm hJ j o f).eventually (by simp)).mono fun q h => h.continuousAt)
  have e9 := fun j => (sb j).eventually (((U_ok A Sm hJ j o f).eventually (by simp)).mono fun q h => h.continuousAt)
  filter_upwards [e0, e1, e1', e2, e3, eventually_all.2 e4, eventually_all.2 e5, e6, e7, eventually_all.2 e8, eventually_all.2 e9] with q h0 h1 h1' h2 h3 h4 h5 h6 h7 h8 h9
  obtain ⟨⟨c, r⟩, ζ⟩ := q
  refine ⟨⟨h1, h2, h3, h4, h5⟩, ?_⟩
  simp only at h0 h1 h1' h6 h7 h8 h9 ⊢
  have li : ContinuousAt (fun ζ : Event => ((c, ζ) : (ℝ × ℝ) × Event)) ζ := by fun_prop
  have bc : ContinuousAt (back z c.1 c.2) ζ := (back_d z c.1 c.2 ζ).continuousAt
  have P1 : ContinuousAt (fun ζ => pw S z G c ζ) ζ := ContinuousAt.comp (g := fun q : (ℝ × ℝ) × Event => pw S z G q.1 q.2) (f := fun ζ : Event => ((c, ζ) : (ℝ × ℝ) × Event)) (pw_ca A Sm h1 h0) li
  have P2 : ContinuousAt (fun ζ => pv S z G c ζ) ζ := ContinuousAt.comp (g := fun q : (ℝ × ℝ) × Event => pv S z G q.1 q.2) (f := fun ζ : Event => ((c, ζ) : (ℝ × ℝ) × Event)) (pv_ca' A Sm h1 h0) li
  have c1 : ContinuousAt (fun ζ => Psi w (S.mu (z 0)) (pw S z G c ζ, r)) ζ := ContinuousAt.comp (g := Psi w (S.mu (z 0))) (f := fun ζ => (pw S z G c ζ, r)) h6 (P1.prodMk continuousAt_const)
  have c2 : ContinuousAt (fun ζ => Phi2 (pv S z G c ζ, r * c.1)) ζ := ContinuousAt.comp (g := Phi2) (f := fun ζ => (pv S z G c ζ, r * c.1)) h7 (P2.prodMk continuousAt_const)
  have c3 : ∀ j, ContinuousAt (fun ζ => lamb S G (pb S z G j c ζ, r)) ζ := fun j => ContinuousAt.comp (g := lamb S G) (f := fun ζ => (pb S z G j c ζ, r)) (h8 j) ((pb_ca A Sm j h1 h0).prodMk continuousAt_const)
  have c4 : ∀ j, ContinuousAt (fun ζ => ups S G (pb S z G j c ζ, r)) ζ := fun j => ContinuousAt.comp (g := ups S G) (f := fun ζ => (pb S z G j c ζ, r)) (h9 j) ((pb_ca A Sm j h1 h0).prodMk continuousAt_const)
  have pc : ContinuousAt (fun ζ => place (back z c.1 c.2 ζ)) ζ := place_cont.continuousAt.comp bc
  have c5 : ∀ j, ContinuousAt (fun ζ => (K j).M (place (back z c.1 c.2 ζ))) ζ := fun j => ContinuousAt.comp (g := (K j).M) (f := fun ζ => place (back z c.1 c.2 ζ)) ((A.M j).1.continuousAt (Metric.isOpen_ball.mem_nhds h1')) pc
  have c6 : ∀ j, ContinuousAt (fun ζ => (K j).m (place (back z c.1 c.2 ζ))) ζ := fun j => ContinuousAt.comp (g := (K j).m) (f := fun ζ => place (back z c.1 c.2 ζ)) ((A.M j).2.continuousAt (Metric.isOpen_ball.mem_nhds h1')) pc
  have c7 : ContinuousAt (fun ζ => S.kap (back z c.1 c.2 ζ 0)) ζ := ContinuousAt.comp (g := S.kap) (f := fun ζ => back z c.1 c.2 ζ 0) (A.even _ (ball_time h1)).2.1.continuousAt ((continuous_apply 0).continuousAt.comp bc)
  exact (c1.sub ((continuousAt_const.mul c2).div_const _)).sub (tendsto_finsetSum _ fun j _ => ((c5 j).mul (c3 j)).add ((c6 j).mul ((continuousAt_const.mul (c4 j)).add c7)))
end lim
end LCC11
