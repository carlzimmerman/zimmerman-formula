import LCC12_Expand
import LCC6_Total
import LCC8_Clock
/-! What the action on record has beyond RFM3's at lam = 0, with any ripple and any change in it: the falling push gives nothing to second order, the helper gives one term. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC12
open LCC1 LCC2 LCC3 LCC4 LCC5 LCC6

/-- the helper's part with ripple and change: l the ripple of the helper, V its change -/
noncomputable def helpB {k : ℕ} (G : ℝ) (a : ℝ → ℝ) (β : Event → Tab) (t : Test k) (l V : Event → Space) (z : Z) : ℝ :=
  (4 * Theta (gatB a β t z z.2.2) (katB a β t z) * two (LCC4.div l) (LCC4.div V) z z.2.2 - 6 * two (LCC4.div l) (LCC4.div V) z z.2.2 ^ 2 / vol (gatB a β t z z.2.2)) / (16 * Real.pi * G)
/-- the falling push's part with ripple and change -/
noncomputable def fallB {k : ℕ} (a : ℝ → ℝ) (G : Ripple k) (β : Event → Tab) (t : Test k) (z : Z) : ℝ :=
  ∑ i : Fin 3, vol (gatB a β t z z.2.2) * lapse (gatB a β t z z.2.2) ^ 2 / 2 * dinv (gatB a β t z z.2.2) (katB a β t z) i.succ 0 0 *
    (two G.y t.y z z.2.2 * two (fun x => G.P x i) (fun x => t.P x i) z z.2.2 + two G.kap t.kap z z.2.2 * two (fun x => G.Q x i) (fun x => t.Q x i) z z.2.2)
/-- how a change of the metric changes theta, on a universe of size a, a' = b -/
noncomputable def lean1 (a b : ℝ) (H : Tab) (K : Slopes) : ℝ :=
  (K 0 1 1 + K 0 2 2 + K 0 3 3) / (2 * 1 * a ^ 2) - (K 1 0 1 + K 2 0 2 + K 3 0 3) / (1 * a ^ 2) - b * (H 1 1 + H 2 2 + H 3 3) / (1 * a ^ 3) + 3 * b * H 0 0 / (2 * 1 ^ 3 * a)
/-- the helper's part of the second change -/
noncomputable def mixH {k : ℕ} (G : ℝ) (a : ℝ → ℝ) (β : Event → Tab) (t : Test k) (l V : Event → Space) (e : Event) : ℝ :=
  (lean1 (a (e 0)) (deriv a (e 0)) (β e) (slopes β e) * LCC4.div V e + lean1 (a (e 0)) (deriv a (e 0)) (t.H e) (slopes t.H e) * LCC4.div l e - 3 * LCC4.div l e * LCC4.div V e / a (e 0) ^ 3) / (4 * Real.pi * G)

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {G : Ripple k} {β : Event → Tab} {t : Test k} {l V : Event → Space}

/-- the slopes of the changed metric -/
lemma slopesB (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (hβ : ∀ i j e, e 0 ∈ T → ContDiffAt ℝ ∞ (fun z => β z i j) e) (ht : LCC4.Good T t) {e : Event} (he : e 0 ∈ T) (r s : ℝ) :
    slopes (nudge (layer (base k a nu mu) a G β r) t s).g e = katB a β t (r, s, e) := by
  have dif : ∀ {F : Event → ℝ}, ContDiffAt ℝ ∞ F e → DifferentiableAt ℝ F e := fun h => h.differentiableAt (by simp)
  have da := ((hT _ he).differentiableAt (by simp)).hasDerivAt
  funext c i j
  have h0 := time_at (even_time (N := fun _ => 1) (hasDerivAt_const _ _) da i j)
  have h1 : D c (fun z : Event => even 1 (a (z 0)) i j) e = evk 1 (a (e 0)) 0 (deriv a (e 0)) c i j := congrFun (congrFun (congrFun (even_slopes (N := fun _ => 1) (hasDerivAt_const _ _) da) c) i) j
  have h2 := D_line h0.differentiableAt (dif (hβ i j e he)) (dif ((ht.H i j).1.contDiffAt)) r s c
  rw [h1] at h2
  refine Eq.trans ?_ h2
  unfold slopes; congr 1

lemma atB (e : Event) (r s : ℝ) : (nudge (layer (base k a nu mu) a G β r) t s).g e = gatB a β t (r, s, e) e := by simp only [nudge, layer_g]; rfl

/-- what is beyond RFM3's action, written out -/
lemma dens_more (h : w.lam = 0) (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (hβ : ∀ i j e, e 0 ∈ T → ContDiffAt ℝ ∞ (fun z => β z i j) e) (ht : LCC4.Good T t)
    (hl : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ l e) (hV : ContDiff ℝ ∞ V) {e : Event} (he : e 0 ∈ T) (r s : ℝ) (hd : (gatB a β t (r, s, e) e).det < 0) (hi : (gatB a β t (r, s, e) e)⁻¹ 0 0 < 0) :
    LCC11.dens w (spread M m st) (nudge (layer (base k a nu mu) a G β r) t s) (fun e => r • l e + s • V e) e =
      LCC3.dens w (spread M m st) (nudge (layer (base k a nu mu) a G β r) t s) e + fallB a G β t (r, s, e) + helpB w.c.G a β t l V (r, s, e) := by
  have sl := slopesB (nu := nu) (mu := mu) (G := G) hT hβ ht he r s
  have ga := atB (nu := nu) (mu := mu) (G := G) (β := β) (a := a) (t := t) e r s
  have cg : ∀ i j, ContDiffAt ℝ 1 (fun z => (nudge (layer (base k a nu mu) a G β r) t s).g z i j) e := fun i j => by
    have e1 : (fun z => (nudge (layer (base k a nu mu) a G β r) t s).g z i j) = fun z => even 1 (a (z 0)) i j + r * β z i j + s * t.H z i j := by
      funext z; simp only [nudge, layer_g, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul]; rfl
    rw [e1]
    exact (((even_cd hT he i j).add (contDiffAt_const.mul (hβ i j e he))).add (contDiffAt_const.mul (ht.H i j).1.contDiffAt)).of_le (by simp)
  have ys : (nudge (layer (base k a nu mu) a G β r) t s).y e = two G.y t.y (r, s, e) e := by simp [nudge, layer, stir, uniform, two]
  have ks : (nudge (layer (base k a nu mu) a G β r) t s).kap e = two G.kap t.kap (r, s, e) e := by simp [nudge, layer, stir, uniform, two]
  have Ps : ∀ i : Fin 3, (nudge (layer (base k a nu mu) a G β r) t s).P e i = two (fun x => G.P x i) (fun x => t.P x i) (r, s, e) e := fun i => by simp [nudge, layer, stir, uniform, two]
  have Qs : ∀ i : Fin 3, (nudge (layer (base k a nu mu) a G β r) t s).Q e i = two (fun x => G.Q x i) (fun x => t.Q x i) (r, s, e) e := fun i => by simp [nudge, layer, stir, uniform, two]
  have L : ∀ i : Fin 3, D i.succ (fun z => lapse ((nudge (layer (base k a nu mu) a G β r) t s).g z)) e = lapse (gatB a β t (r, s, e) e) ^ 3 / 2 * dinv (gatB a β t (r, s, e) e) (katB a β t (r, s, e)) i.succ 0 0 := fun i => by
    rw [LCC8.lapse_slope cg (by rw [ga]; exact hd.ne) (by rw [ga]; exact hi), sl, ga]
  have lp := (LCC8.lapse_pos hi).ne'
  have dv : LCC4.div (fun e => r • l e + s • V e) e = two (LCC4.div l) (LCC4.div V) (r, s, e) e := by
    have a1 := (hl e he).differentiableAt (by simp)
    have a2 := hV.differentiable (by simp) e
    rw [div_add (L := fun e => r • l e) (a1.const_smul r) a2]
    have := div_add (L := fun _ => 0) (V := l) (e := e) (differentiableAt_const _) a1 r
    simp only [zero_add, div_zero'] at this
    rw [this]; rfl
  rw [dens_parts h]
  congr 1
  · congr 1
    unfold falls fallB LCC9.lift along
    simp only [L, Ps, Qs, ys, ks, ga, Fin.sum_univ_three]
    field_simp; ring
  · have rt := root_lapse hd hi
    have v0 := (vol_pos hd).ne'
    unfold part LCC11.lift helpB
    rw [show LCC9.spread (fun e => r • l e + s • V e) e = LCC4.div (fun e => r • l e + s • V e) e from rfl, dv, sl, ga, rt]
    field_simp

lemma div_cd {l : Event → Space} {e : Event} (h : ContDiffAt ℝ ∞ l e) : ContDiffAt ℝ ∞ (LCC4.div l) e := ContDiffAt.sum fun i _ => cd_D (at_coord h i) i.succ

/-- the metric with ripple and change is smooth, and at first it is the uniform one -/
lemma gatB_cd (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (hβ : ∀ i j e, e 0 ∈ T → ContDiffAt ℝ ∞ (fun z => β z i j) e) (ht : LCC4.Good T t) {e : Event} (he : e 0 ∈ T) :
    (∀ i j, ContDiffAt ℝ 2 (fun z : Z => gatB a β t z z.2.2 i j) (0, 0, e)) ∧ (∀ c i j, ContDiffAt ℝ 2 (fun z => katB a β t z c i j) (0, 0, e)) ∧ gatB a β t (0, 0, e) e = even 1 (a (e 0)) := by
  have tH := fun i j => (ht.H i j).1.contDiffAt (x := e)
  exact ⟨fun i j => ((lift_cd (even_cd hT he i j)).add (r_cd.mul (lift_cd (hβ i j e he)))).add (s_cd.mul (lift_cd (tH i j))),
    fun c i j => ((lift_cd (evk_cd hT he c i j)).add (r_cd.mul (lift_cd (cd_D (hβ i j e he) c)))).add (s_cd.mul (lift_cd (cd_D (tH i j) c))), by simp [gatB, met]⟩

lemma more_cd (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (pa : ∀ s ∈ T, 0 < a s) (hG : LCC4.Smooth T G) (hβ : ∀ i j e, e 0 ∈ T → ContDiffAt ℝ ∞ (fun z => β z i j) e) (ht : LCC4.Good T t)
    (hl : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ l e) (hV : ContDiff ℝ ∞ V) (g : ℝ) {e : Event} (he : e 0 ∈ T) :
    ContDiffAt ℝ 2 (fun z => fallB a G β t z + helpB g a β t l V z) (0, 0, e) := by
  have p := pa _ he
  obtain ⟨g1, k1, g2⟩ := gatB_cd (a := a) (β := β) (t := t) hT hβ ht he
  have d1 : (gatB a β t (0, 0, e) e).det < 0 := by rw [g2]; exact even_neg one_pos p
  have d2 : (gatB a β t (0, 0, e) e)⁻¹ 0 0 < 0 := by rw [g2]; exact even_i00 one_pos p
  have V' := LCC3.cd_vol (g := fun z : Z => gatB a β t z z.2.2) g1 d1
  have Θ := cd_theta (g := fun z : Z => gatB a β t z z.2.2) g1 d1.ne d2 k1
  have I := LCC2.cd_inv (g := fun z : Z => gatB a β t z z.2.2) g1 d1.ne
  have L := LCC3.cd_lapse (g := fun z : Z => gatB a β t z z.2.2) g1 d1.ne d2
  have two' := fun {φ ψ : Event → ℝ} (h1 : ContDiffAt ℝ ∞ φ e) (h2 : ContDiffAt ℝ ∞ ψ e) => two_cd (X := fun z => z.2.2) (lift_cd h1) (lift_cd h2)
  have S := two' (div_cd (hl e he)) (div_cd (hV.contDiffAt (x := e)))
  have J : ∀ c i j, ContDiffAt ℝ 2 (fun z : Z => dinv (gatB a β t z z.2.2) (katB a β t z) c i j) (0, 0, e) := fun c i j => by
    unfold dinv; exact (ContDiffAt.sum fun p _ => ContDiffAt.sum fun q _ => ((I i p).mul (k1 c p q)).mul (I q j)).neg
  refine ContDiffAt.add ?_ ?_
  · unfold fallB
    exact ContDiffAt.sum fun i _ => (((V'.mul (L.pow 2)).div_const _).mul (J _ _ _)).mul (((two' (hG.y e he) ht.y.1.contDiffAt).mul (two' (at_coord (hG.P e he) i) (at_coord ht.P.1.contDiffAt i))).add
      ((two' (hG.kap e he) ht.kap.1.contDiffAt).mul (two' (at_coord (hG.Q e he) i) (at_coord ht.Q.1.contDiffAt i))))
  · unfold helpB
    exact (((contDiffAt_const.mul Θ).mul S).sub ((contDiffAt_const.mul (S.pow 2)).div V' (vol_pos d1).ne')).div_const _

/-- theta with ripple and change, to second order -/
lemma theta_jet {a b : ℝ} (pa : 0 < a) {B H : Tab} {K K' : Slopes} (hB : ∀ i j, B i j = B j i) (hK : ∀ c i j, K c i j = K c j i) (hH : ∀ i j, H i j = H j i) (hK' : ∀ c i j, K' c i j = K' c j i) :
    ∃ x c, Jet (fun r s => Theta (met a B H r s) (slo a b K K' r s)) x (lean1 a b B K) (lean1 a b H K') c := by
  have g1 : ∀ i j, ContDiffAt ℝ 2 (fun x : Spots → ℝ => tabOf x i j) (pack (even 1 a) (evk 1 a 0 b)) := fun i j => (contDiff_apply ℝ ℝ (Sum.inl (i, j) : Spots)).contDiffAt
  have k1 : ∀ c i j, ContDiffAt ℝ 2 (fun x : Spots → ℝ => sloOf x c i j) (pack (even 1 a) (evk 1 a 0 b)) := fun c i j => (contDiff_apply ℝ ℝ (Sum.inr (c, i, j) : Spots)).contDiffAt
  have d1 : (tabOf (pack (even 1 a) (evk 1 a 0 b))).det < 0 := by rw [tab_pack]; exact even_neg one_pos pa
  have d2 : (tabOf (pack (even 1 a) (evk 1 a 0 b)))⁻¹ 0 0 < 0 := by rw [tab_pack]; exact even_i00 one_pos pa
  have C := cd_theta (g := tabOf) g1 d1.ne d2 k1
  have J := jet_lines C (pack B K) (pack H K')
  have J' : Jet (fun r s => Theta (met a B H r s) (slo a b K K' r s)) _ _ _ _ := J.same fun r s => rfl
  obtain ⟨d, d1, d2, -⟩ := J'.col
  have r1 := J'.row
  have r2 := d1.self_of_nhds
  have t1 := theta_line one_pos pa (n' := 0) (r' := b) hB hK
  have t2 := theta_line one_pos pa (n' := 0) (r' := b) hH hK'
  have e1 : (fun r => Theta (met a B H r 0) (slo a b K K' r 0)) = fun s : ℝ => Theta (even 1 a + s • B) (evk 1 a 0 b + s • K) := by
    funext r; simp only [met, slo, zero_smul, add_zero]
  have e2 : (fun s => Theta (met a B H 0 s) (slo a b K K' 0 s)) = fun s : ℝ => Theta (even 1 a + s • H) (evk 1 a 0 b + s • K') := by
    funext r; simp only [met, slo, zero_smul, add_zero]
  rw [e1] at r1
  rw [e2, d2] at r2
  exact ⟨_, _, J'.vals rfl (r1.unique t1) (r2.unique t2) rfl⟩

/-- the second change of what is beyond RFM3's action -/
lemma more_jet (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (pa : ∀ s ∈ T, 0 < a s) (sβ : ∀ e, e 0 ∈ T → ∀ i j, β e i j = β e j i) (hO : IsOpen T) (hβ : ∀ i j e, e 0 ∈ T → ContDiffAt ℝ ∞ (fun z => β z i j) e) (ht : LCC4.Good T t)
    (l V : Event → Space) (g : ℝ) {e : Event} (he : e 0 ∈ T) :
    ∃ x y z, Jet (fun r s => fallB a G β t (r, s, e) + helpB g a β t l V (r, s, e)) x y z (mixH g a β t l V e) := by
  have p := pa _ he
  have hH : ∀ i j, t.H e i j = t.H e j i := fun i j => (ht.symm e).apply j i
  have hK : ∀ c i j, slopes t.H e c i j = slopes t.H e c j i := fun c i j => by unfold slopes D; congr 3; funext z; exact (ht.symm z).apply j i
  have hK' : ∀ c i j, slopes β e c i j = slopes β e c j i := fun c i j => D_near ((LCC6.near hO he).mono fun z hz => sβ z hz i j) c
  -- the falling push
  have F : ∃ x y z, Jet (fun r s => fallB a G β t (r, s, e)) x y z 0 := by
    have g1 : ∀ i j, ContDiffAt ℝ 2 (fun x : Spots → ℝ => tabOf x i j) (pack (even 1 (a (e 0))) (evk 1 (a (e 0)) 0 (deriv a (e 0)))) := fun i j => (contDiff_apply ℝ ℝ (Sum.inl (i, j) : Spots)).contDiffAt
    have k1 : ∀ c i j, ContDiffAt ℝ 2 (fun x : Spots → ℝ => sloOf x c i j) (pack (even 1 (a (e 0))) (evk 1 (a (e 0)) 0 (deriv a (e 0)))) := fun c i j => (contDiff_apply ℝ ℝ (Sum.inr (c, i, j) : Spots)).contDiffAt
    have d1 : (tabOf (pack (even 1 (a (e 0))) (evk 1 (a (e 0)) 0 (deriv a (e 0))))).det < 0 := by rw [tab_pack]; exact even_neg one_pos p
    have d2 : (tabOf (pack (even 1 (a (e 0))) (evk 1 (a (e 0)) 0 (deriv a (e 0)))))⁻¹ 0 0 < 0 := by rw [tab_pack]; exact even_i00 one_pos p
    have I := LCC2.cd_inv (g := tabOf) g1 d1.ne
    have C : ∀ i : Fin 3, ContDiffAt ℝ 2 (fun x : Spots → ℝ => vol (tabOf x) * lapse (tabOf x) ^ 2 / 2 * dinv (tabOf x) (sloOf x) i.succ 0 0) (pack (even 1 (a (e 0))) (evk 1 (a (e 0)) 0 (deriv a (e 0)))) := fun i => by
      refine (((LCC3.cd_vol (g := tabOf) g1 d1).mul ((LCC3.cd_lapse (g := tabOf) g1 d1.ne d2).pow 2)).div_const _).mul ?_
      unfold dinv; exact (ContDiffAt.sum fun p _ => ContDiffAt.sum fun q _ => ((I 0 p).mul (k1 _ p q)).mul (I q 0)).neg
    have z0 : ∀ i : Fin 3, vol (tabOf (pack (even 1 (a (e 0))) (evk 1 (a (e 0)) 0 (deriv a (e 0))))) * lapse (tabOf (pack (even 1 (a (e 0))) (evk 1 (a (e 0)) 0 (deriv a (e 0))))) ^ 2 / 2 *
        dinv (tabOf (pack (even 1 (a (e 0))) (evk 1 (a (e 0)) 0 (deriv a (e 0))))) (sloOf (pack (even 1 (a (e 0))) (evk 1 (a (e 0)) 0 (deriv a (e 0))))) i.succ 0 0 = 0 := fun i => by
      rw [tab_pack, slo_pack, dinv_diag one_pos p]; simp [evk, Fin.succ_ne_zero]
    have J := fun i : Fin 3 => ((jet_lines (C i) (pack (β e) (slopes β e)) (pack (t.H e) (slopes t.H e))).mul (((two_jet G.y t.y e).mul (two_jet (fun x => G.P x i) (fun x => t.P x i) e)).add
      ((two_jet G.kap t.kap e).mul (two_jet (fun x => G.Q x i) (fun x => t.Q x i) e))))
    refine ⟨_, _, _, ((Jet.sum Finset.univ fun i _ => J i).vals rfl rfl rfl ?_).same fun r s => rfl⟩
    refine Finset.sum_eq_zero fun i _ => ?_
    rw [z0]; ring
  obtain ⟨x1, y1, z1, J1⟩ := F
  -- the helper
  obtain ⟨x, c, Θ⟩ := theta_jet (b := deriv a (e 0)) p (fun i j => sβ e he i j) hK' hH hK
  have S := two_jet (LCC4.div l) (LCC4.div V) e
  have Iv : ∃ y z c, Jet (fun r s => (vol (met (a (e 0)) (β e) (t.H e) r s))⁻¹) (a (e 0) ^ 3)⁻¹ y z c := by
    have g1 : ∀ i j, ContDiffAt ℝ 2 (fun x : Spots → ℝ => tabOf x i j) (pack (even 1 (a (e 0))) 0) := fun i j => (contDiff_apply ℝ ℝ (Sum.inl (i, j) : Spots)).contDiffAt
    have d1 : (tabOf (pack (even 1 (a (e 0))) 0)).det < 0 := by rw [tab_pack]; exact even_neg one_pos p
    have C := (LCC3.cd_vol (g := tabOf) g1 d1).inv (vol_pos d1).ne'
    have J := jet_lines C (pack (β e) 0) (pack (t.H e) 0)
    exact ⟨_, _, _, (J.vals (by change (vol (tabOf (pack (even 1 (a (e 0))) 0)))⁻¹ = _; rw [tab_pack, even_vol one_pos p, one_mul]) rfl rfl rfl).same fun r s => rfl⟩
  obtain ⟨y2, z2, c2, J2⟩ := Iv
  have J3 := (((Θ.scale 4).mul S).sub (((S.mul S).scale 6).mul J2)).scale (1 / (16 * Real.pi * g))
  refine ⟨_, _, _, ((J1.add J3).vals rfl rfl rfl ?_).same fun r s => ?_⟩
  · unfold mixH
    ring
  · unfold helpB
    change _ + (4 * Theta (met (a (e 0)) (β e) (t.H e) r s) (slo (a (e 0)) (deriv a (e 0)) (slopes β e) (slopes t.H e) r s) * two (LCC4.div l) (LCC4.div V) (r, s, e) e - 6 * two (LCC4.div l) (LCC4.div V) (r, s, e) e ^ 2 / vol (met (a (e 0)) (β e) (t.H e) r s)) / _ = _
    ring
end
end LCC12
