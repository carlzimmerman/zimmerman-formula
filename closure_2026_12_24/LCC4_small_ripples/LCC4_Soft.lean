import LCC4_Nudge
import LCC4_Grav
/-! The explicit density is smooth, and its jet: the second change of the whole action, once by the ripple, once by any change of the fields. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC4
open LCC1 LCC2 LCC3

/-- a smooth function of numbers that have jets has a jet -/
lemma Jet.comp_cd {ι : Type*} [Fintype ι] {Φ : (ι → ℝ) → ℝ} {γ : ℝ → ℝ → ι → ℝ} {x a b c : ι → ℝ} (h : ∀ i, Jet (fun r s => γ r s i) (x i) (a i) (b i) (c i)) (hΦ : ContDiffAt ℝ 2 Φ x) :
    ∃ m, Jet (fun r s => Φ (γ r s)) (Φ x) (fderiv ℝ Φ x a) (fderiv ℝ Φ x b) m := by
  have h0 := fun i => (h i).at0
  have h1 := fun i => (h i).row
  choose d h2 h3 h4 using fun i => (h i).col
  have g0 : γ 0 0 = x := funext h0
  have g1 : HasDerivAt (fun r => γ r 0) a 0 := hasDerivAt_pi.2 h1
  have g4 : HasDerivAt (fun r i => d i r) c 0 := hasDerivAt_pi.2 h4
  have g3 : (fun i => d i 0) = b := funext h3
  have near : ∀ᶠ r in 𝓝 (0 : ℝ), ContDiffAt ℝ 2 Φ (γ r 0) := g1.continuousAt.eventually (by simp only [g0]; exact hΦ.eventually (by simp))
  have dF := ((hΦ.fderiv_right (m := 1) (by norm_num)).differentiableAt (by simp)).hasFDerivAt
  have k1 : HasDerivAt (fun r => fderiv ℝ Φ (γ r 0)) (fderiv ℝ (fderiv ℝ Φ) x a) 0 := by
    have := HasFDerivAt.comp_hasDerivAt (f := fun r => γ r 0) (0 : ℝ) (by rw [g0]; exact dF) g1; exact this
  refine ⟨_, by simp only [g0], ?_, fun r => fderiv ℝ Φ (γ r 0) fun i => d i r, ?_, by simp only [g0, g3], k1.clm_apply g4⟩
  · have := HasFDerivAt.comp_hasDerivAt (f := fun r => γ r 0) (0 : ℝ) (by rw [g0]; exact (hΦ.differentiableAt (by simp)).hasFDerivAt) g1; exact this
  · filter_upwards [near, eventually_all.2 h2] with r u v
    have g2 : HasDerivAt (γ r) (fun i => d i r) 0 := hasDerivAt_pi.2 v
    exact HasFDerivAt.comp_hasDerivAt (f := γ r) (0 : ℝ) (u.differentiableAt (by simp)).hasFDerivAt g2

/-- a table as one list of numbers -/
def tab (x : Fin 4 × Fin 4 → ℝ) : Tab := Matrix.of fun i j => x (i, j)

section
variable {a : ℝ} (ha : 0 < a) {X : ℝ → ℝ → Tab} {β h κ : Tab} (hX : ∀ i j, Jet (fun r s => X r s i j) (even 1 a i j) (β i j) (h i j) (κ i j))
include ha hX

/-- the lapse where a bit stands -/
lemma lapse_there : ∃ m, Jet (fun r s => lapse (X r s)) 1 (-(β 0 0) / 2) (-(h 0 0) / 2) m := by
  let x0 : Fin 4 × Fin 4 → ℝ := fun q => even 1 a q.1 q.2
  have t0 : tab x0 = even 1 a := by ext i j; rfl
  have c : ContDiffAt ℝ 2 (fun x => lapse (tab x)) x0 := by
    refine cd_lapse (g := tab) (x := x0) (fun i j => ?_) (by rw [t0]; exact (even_neg one_pos ha).ne) (by rw [t0]; exact even_i00 one_pos ha)
    exact (contDiff_apply ℝ ℝ (i, j)).contDiffAt
  have v : ∀ G : Tab, fderiv ℝ (fun x => lapse (tab x)) x0 (fun q => G q.1 q.2) = -(G 0 0) / 2 := fun G => by
    have l := lapse_line one_pos ha (H := G)
    have e : HasDerivAt (fun s : ℝ => x0 + s • fun q : Fin 4 × Fin 4 => G q.1 q.2) (fun q => G q.1 q.2) 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (fun q : Fin 4 × Fin 4 => G q.1 q.2)).const_add x0
    have k := HasFDerivAt.comp_hasDerivAt (f := fun s : ℝ => x0 + s • fun q : Fin 4 × Fin 4 => G q.1 q.2) (0 : ℝ) (by simp only [zero_smul, add_zero]; exact (c.differentiableAt (by simp)).hasFDerivAt) e
    have : (fun x => lapse (tab x)) ∘ (fun s : ℝ => x0 + s • fun q : Fin 4 × Fin 4 => G q.1 q.2) = fun s : ℝ => lapse (even 1 a + s • G) := by
      funext s; rfl
    rw [this] at k
    rw [k.unique l]; simp
  obtain ⟨m, J⟩ := Jet.comp_cd (ι := Fin 4 × Fin 4) (Φ := fun x => lapse (tab x)) (γ := fun r s q => X r s q.1 q.2) (x := x0) (a := fun q => β q.1 q.2) (b := fun q => h q.1 q.2) (c := fun q => κ q.1 q.2) (fun q => hX q.1 q.2) c
  refine ⟨m, (J.vals (by rw [t0, even_lapse one_pos ha]) (v β) (v h) rfl).same fun r s => rfl⟩

/-- the length of a bit's path per time, where it stands -/
lemma root_there (v V : Fin 3 → ℝ) : Jet (fun r s => √(-pair (X r s) (Fin.cons 1 fun i : Fin 3 => r * v i + s * V i) (Fin.cons 1 fun i : Fin 3 => r * v i + s * V i))) 1 (-(β 0 0) / 2) (-(h 0 0) / 2)
    (-(κ 0 0) / 2 - (∑ i : Fin 3, ((β 0 i.succ + β i.succ 0) * V i + (h 0 i.succ + h i.succ 0) * v i)) / 2 - a ^ 2 * (∑ i : Fin 3, v i * V i) - β 0 0 * h 0 0 / 4) := by
  have U : ∀ c : Fin 4, Jet (fun r s => (Fin.cons 1 fun i : Fin 3 => r * v i + s * V i : Fin 4 → ℝ) c) ((Pi.single 0 1 : Fin 4 → ℝ) c) ((Fin.cons 0 v : Fin 4 → ℝ) c) ((Fin.cons 0 V : Fin 4 → ℝ) c) 0 := fun c => by
    refine Fin.cases ?_ (fun i => ?_) c
    · exact (Jet.fixed 1).vals (by simp) rfl rfl rfl
    · exact ((Jet.line 0 (v i) (V i)).vals (by simp [Fin.succ_ne_zero]) rfl rfl rfl).same fun r s => by simp
  have J := (Jet.sum Finset.univ fun i _ => Jet.sum Finset.univ fun j _ => ((hX i j).mul (U i)).mul (U j)).neg
  have J' := J.vals (x' := 1) (a' := -(β 0 0)) (b' := -(h 0 0)) (c' := -(κ 0 0) - (∑ i : Fin 3, ((β 0 i.succ + β i.succ 0) * V i + (h 0 i.succ + h i.succ 0) * v i)) - 2 * a ^ 2 * (∑ i : Fin 3, v i * V i))
    (by simp only [Fin.sum_univ_four]; simp [ev_apply]) (by simp only [Fin.sum_univ_four]; simp [ev_apply]) (by simp only [Fin.sum_univ_four]; simp [ev_apply])
    (by
      have w : ∀ u : Fin 3 → ℝ, (Fin.cons 0 u : Fin 4 → ℝ) 1 = u 0 ∧ (Fin.cons 0 u : Fin 4 → ℝ) 2 = u 1 ∧ (Fin.cons 0 u : Fin 4 → ℝ) 3 = u 2 := fun u => ⟨rfl, rfl, rfl⟩
      simp only [Fin.sum_univ_four, Fin.sum_univ_three, (w _).1, (w _).2.1, (w _).2.2]; simp [ev_apply]; ring)
  exact ((J'.sqrt one_pos).vals (by simp) (by simp) (by simp) (by simp; ring)).same fun r s => rfl
end

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {G : Ripple k} {t : Test k}

/-! ### smooth -/

lemma lift_cd {F : Event → ℝ} {e : Event} (h : ContDiffAt ℝ ∞ F e) : ContDiffAt ℝ 2 (fun z : Z => F z.2.2) (0, 0, e) :=
  (h.of_le (by simp)).comp (0, 0, e) (f := fun z : Z => z.2.2) (by fun_prop)

lemma vec_cd {V : Event → Space} {e : Event} (h : ContDiffAt ℝ ∞ V e) : ContDiffAt ℝ 2 (fun z : Z => emb (V z.2.2)) (0, 0, e) :=
  emb.contDiff.contDiffAt.comp (0, 0, e) ((h.of_le (n := ∞) (m := 2) (by simp)).comp (0, 0, e) (f := fun z : Z => z.2.2) (by fun_prop))

lemma there_cd {v V : Event → Space} {e : Event} (hv : ContDiffAt ℝ ∞ v e) (hV : ContDiffAt ℝ ∞ V e) : ContDiffAt ℝ 2 (there v V) (0, 0, e) := by
  unfold there
  exact ((contDiff_snd.snd.contDiffAt).add ((contDiff_fst.contDiffAt).smul (vec_cd hv))).add ((contDiff_snd.fst.contDiffAt).smul (vec_cd hV))
lemma there_zero (v V : Event → Space) (e : Event) : there v V (0, 0, e) = e := by simp [there]
lemma at_there {F : Event → ℝ} {v V : Event → Space} {e : Event} (hv : ContDiffAt ℝ ∞ v e) (hV : ContDiffAt ℝ ∞ V e) (h : ContDiffAt ℝ ∞ F e) : ContDiffAt ℝ 2 (fun z => F (there v V z)) (0, 0, e) :=
  ContDiffAt.comp (0, 0, e) (g := F) (by rw [there_zero]; exact h.of_le (by simp)) (there_cd hv hV)

lemma r_cd {e : Event} : ContDiffAt ℝ 2 (fun z : Z => z.1) (0, 0, e) := contDiff_fst.contDiffAt
lemma s_cd {e : Event} : ContDiffAt ℝ 2 (fun z : Z => z.2.1) (0, 0, e) := contDiff_snd.fst.contDiffAt

lemma even_cd (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) {e : Event} (he : e 0 ∈ T) (i j : Fin 4) : ContDiffAt ℝ ∞ (fun x : Event => even 1 (a (x 0)) i j) e := by
  simp only [ev_apply]
  by_cases h : i = j
  · simp only [h, ite_true]
    have b := time_cd (hT _ he)
    fin_cases j
    · exact contDiffAt_const
    all_goals exact b.pow 2
  · simp only [h, ite_false]; exact contDiffAt_const

lemma evk_cd (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) {e : Event} (he : e 0 ∈ T) (c i j : Fin 4) : ContDiffAt ℝ ∞ (fun x : Event => evk 1 (a (x 0)) 0 (deriv a (x 0)) c i j) e := by
  have b := time_cd (hT _ he)
  have b' : ContDiffAt ℝ ∞ (fun x : Event => deriv a (x 0)) e := time_cd (by
    have : ContDiffAt ℝ ∞ (fun t => fderiv ℝ a t 1) (e 0) := ((hT _ he).fderiv_right (m := ∞) (by simp)).clm_apply contDiffAt_const
    exact this)
  simp only [evk]
  by_cases h : c = 0 ∧ i = j
  · simp only [h, and_self, ite_true]; fin_cases j
    · exact contDiffAt_const
    all_goals exact (contDiffAt_const.mul b).mul b'
  · simp only [h, ite_false]; exact contDiffAt_const

lemma two_cd {φ ψ : Event → ℝ} {X : Z → Event} {e : Event} (h1 : ContDiffAt ℝ 2 (fun z => φ (X z)) (0, 0, e)) (h2 : ContDiffAt ℝ 2 (fun z => ψ (X z)) (0, 0, e)) : ContDiffAt ℝ 2 (fun z => two φ ψ z (X z)) (0, 0, e) :=
  (r_cd.mul h1).add (s_cd.mul h2)

lemma drift_cd {P P' : Event → Space} {φ ψ : Event → ℝ} {e : Event} (h1 : ContDiffAt ℝ ∞ P e) (h2 : ContDiffAt ℝ ∞ P' e) (h3 : ContDiffAt ℝ ∞ φ e) (h4 : ContDiffAt ℝ ∞ ψ e) :
    ContDiffAt ℝ 2 (drift P P' φ ψ) (0, 0, e) := by
  unfold drift
  exact ContDiffAt.sum fun i _ => ((r_cd.mul (lift_cd (at_coord h1 i))).add (s_cd.mul (lift_cd (at_coord h2 i)))).mul ((r_cd.mul (lift_cd (cd_D h3 _))).add (s_cd.mul (lift_cd (cd_D h4 _))))

lemma model_cd (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (pa : ∀ s ∈ T, 0 < a s) (hn : ∀ s ∈ T, ContDiffAt ℝ ∞ nu s) (hm : ∀ s ∈ T, ContDiffAt ℝ ∞ mu s) (hG : Smooth T G) (ht : Good T t) {e : Event} (he : e 0 ∈ T) :
    ContDiffAt ℝ 2 (model w M m st a nu mu G t) (0, 0, e) := by
  have p := pa _ he
  have tH := fun i j => (ht.H i j).1.contDiffAt (x := e)
  have gX : ∀ {X : Z → Event}, X (0, 0, e) = e → (∀ i j, ContDiffAt ℝ 2 (fun z => bend a G.A G.B G.C (X z) i j) (0, 0, e)) → (∀ i j, ContDiffAt ℝ 2 (fun z => t.H (X z) i j) (0, 0, e)) →
      (∀ i j, ContDiffAt ℝ 2 (fun z => gat a G t z (X z) i j) (0, 0, e)) ∧ gat a G t (0, 0, e) (X (0, 0, e)) = even 1 (a (e 0)) := fun {X} _ h1 h2 =>
    ⟨fun i j => ((lift_cd (even_cd hT he i j)).add (r_cd.mul (h1 i j))).add (s_cd.mul (h2 i j)), by simp [gat, met]⟩
  obtain ⟨g1, g2⟩ := gX (X := fun z => z.2.2) rfl (fun i j => lift_cd (bend_cd hT hG he i j)) (fun i j => lift_cd (tH i j))
  have d1 : (gat a G t (0, 0, e) e).det < 0 := by rw [g2]; exact even_neg one_pos p
  have d2 : (gat a G t (0, 0, e) e)⁻¹ 0 0 < 0 := by rw [g2]; exact even_i00 one_pos p
  have k1 : ∀ c i j, ContDiffAt ℝ 2 (fun z => kat a G t z c i j) (0, 0, e) := fun c i j =>
    ((lift_cd (evk_cd hT he c i j)).add (r_cd.mul (lift_cd (cd_D (bend_cd hT hG he i j) c)))).add (s_cd.mul (lift_cd (cd_D (tH i j) c)))
  have V := cd_vol (g := fun z => gat a G t z z.2.2) g1 d1
  have Θ := cd_theta (g := fun z => gat a G t z z.2.2) g1 d1.ne d2 k1
  have Λ := cd_lag (g := fun z => gat a G t z z.2.2) g1 d1 k1
  have hP : ContDiffAt ℝ 2 (pushes nu mu G t) (0, 0, e) := by
    unfold pushes
    have two' := fun {φ ψ : Event → ℝ} (h1 : ContDiffAt ℝ ∞ φ e) (h2 : ContDiffAt ℝ ∞ ψ e) => two_cd (X := fun z => z.2.2) (lift_cd h1) (lift_cd h2)
    exact ((((((drift_cd (hG.P e he) ht.P.1.contDiffAt (hG.y e he) ht.y.1.contDiffAt).add ((two' (hG.y e he) ht.y.1.contDiffAt).mul ((lift_cd (time_cd (hn _ he))).add (two' (hG.nu e he) ht.nu.1.contDiffAt)))).add
      ((two' (hG.kap e he) ht.kap.1.contDiffAt).mul ((lift_cd (time_cd (hm _ he))).add (two' (hG.mu e he) ht.mu.1.contDiffAt)))).add (drift_cd (hG.Q e he) ht.Q.1.contDiffAt (hG.kap e he) ht.kap.1.contDiffAt)).add
      (drift_cd (hG.Z e he) ht.Z.1.contDiffAt (hG.nu e he) ht.nu.1.contDiffAt)).add (drift_cd (hG.Xi e he) ht.Xi.1.contDiffAt (hG.mu e he) ht.mu.1.contDiffAt))
  have hB : ∀ j, ContDiffAt ℝ 2 (bitz (M j) (m j) (st j) a G t j) (0, 0, e) := fun j => by
    have hv := hG.v j e he
    have hV := (ht.V j).1.contDiffAt (x := e)
    have A := fun {F : Event → ℝ} (h : ContDiffAt ℝ ∞ F e) => at_there hv hV h
    obtain ⟨b1, b2⟩ := gX (X := there (G.v j) (t.V j)) (there_zero _ _ e) (fun i l => A (bend_cd hT hG he i l)) (fun i l => A (tH i l))
    have U : ∀ c : Fin 4, ContDiffAt ℝ 2 (fun z => speed (G.v j) (t.V j) z c) (0, 0, e) := fun c => by
      refine Fin.cases ?_ (fun i => ?_) c
      · exact contDiffAt_const
      · exact (r_cd.mul (lift_cd (cd_D (at_coord hv i) 0))).add (s_cd.mul (lift_cd (cd_D (at_coord hV i) 0)))
    have U0 : speed (G.v j) (t.V j) (0, 0, e) = Pi.single 0 1 := by
      funext c; refine Fin.cases (by simp [speed]) (fun i => ?_) c; simp [speed, Fin.succ_ne_zero]
    have pr : ContDiffAt ℝ 2 (fun z => -pair (gat a G t z (there (G.v j) (t.V j) z)) (speed (G.v j) (t.V j) z) (speed (G.v j) (t.V j) z)) (0, 0, e) := by
      unfold pair
      exact (ContDiffAt.sum fun i _ => ContDiffAt.sum fun l _ => ((b1 i l).mul (U i)).mul (U l)).neg
    have pr0 : -pair (gat a G t (0, 0, e) (there (G.v j) (t.V j) (0, 0, e))) (speed (G.v j) (t.V j) (0, 0, e)) (speed (G.v j) (t.V j) (0, 0, e)) = 1 := by
      rw [b2, U0]; simp [pair, ev_apply, Fin.sum_univ_four, Pi.single_apply]
    have L := cd_lapse (g := fun z => gat a G t z (there (G.v j) (t.V j) z)) b1 (by rw [b2]; exact (even_neg one_pos p).ne) (by rw [b2]; exact even_i00 one_pos p)
    unfold bitz
    exact (contDiffAt_const.mul (pr.sqrt (by rw [pr0]; norm_num))).add
      ((contDiffAt_const.mul ((contDiffAt_const.mul (two_cd (A (hG.y e he)) (A ht.y.1.contDiffAt))).add (two_cd (A (hG.kap e he)) (A ht.kap.1.contDiffAt)))).mul L)
  unfold model
  exact ((((Λ.sub (contDiffAt_const.mul (V.mul (Θ.pow 2)))).sub (contDiffAt_const.mul V)).div_const _).add (V.mul hP)).sub (ContDiffAt.sum fun j _ => hB j)

/-! ### the second change -/

/-- slopes of the ripple's bending -/
lemma bend_slopes (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (hG : Smooth T G) {e : Event} (he : e 0 ∈ T) :
    slopes (bend a G.A G.B G.C) e = rk (a (e 0)) (deriv a (e 0)) (G.C e) (fun c => D c G.A e) (fun c => D c G.C e) (fun c j => D c (D j G.B) e) := by
  have da := ((hT _ he).differentiableAt (by simp)).hasDerivAt
  have dA := ((hG.A e he).differentiableAt (by simp)).hasFDerivAt
  have dC := ((hG.C e he).differentiableAt (by simp)).hasFDerivAt
  funext c i j
  unfold slopes bend rk
  by_cases hi : i = 0
  · by_cases hj : j = 0
    · simp only [hi, hj, ite_true]
      unfold D; rw [((dA.const_mul 2).fun_neg).fderiv]; simp
    · simp only [hi, hj, ite_true, ite_false]
  · by_cases hj : j = 0
    · simp only [hi, hj, ite_true, ite_false]
    · by_cases hij : i = j
      · simp only [hi, hj, hij, ite_true, ite_false]
        have := ((time_at (φ := fun t => 2 * a t ^ 2) ((da.fun_pow 2).const_mul 2)).fun_mul dC).fderiv
        unfold D; rw [this]
        by_cases hc : c = 0
        · subst hc; simp; ring
        · simp [hc]
      · simp only [hi, hj, hij, ite_false]; simp [D]

/-- the second change of the push's part, uniform density of volume taken out -/
noncomputable def pushRS (nu mu : ℝ → ℝ) (a : ℝ → ℝ) (G : Ripple k) (t : Test k) (e : Event) : ℝ :=
  a (e 0) ^ 3 * ((∑ i : Fin 3, (G.P e i * D i.succ t.y e + t.P e i * D i.succ G.y e)) + (G.y e * t.nu e + t.y e * G.nu e) + (G.kap e * t.mu e + t.kap e * G.mu e)
    + (∑ i : Fin 3, (G.Q e i * D i.succ t.kap e + t.Q e i * D i.succ G.kap e)) + (∑ i : Fin 3, (G.Z e i * D i.succ t.nu e + t.Z e i * D i.succ G.nu e)) + (∑ i : Fin 3, (G.Xi e i * D i.succ t.mu e + t.Xi e i * D i.succ G.mu e))
    + (G.A e + 3 * G.C e) * (nu (e 0) * t.y e + mu (e 0) * t.kap e)
    + (-(t.H e 0 0) + (t.H e 1 1 + t.H e 2 2 + t.H e 3 3) / a (e 0) ^ 2) / 2 * (nu (e 0) * G.y e + mu (e 0) * G.kap e))
/-- the second change of one bit -/
noncomputable def bitRS (M m st : ℝ) (a : ℝ → ℝ) (G : Ripple k) (t : Test k) (j : Fin k) (e : Event) : ℝ :=
  M * ((∑ i : Fin 3, t.V j e i * D i.succ G.A e) - (∑ i : Fin 3, G.v j e i * D i.succ (fun z => t.H z 0 0) e) / 2
      - (∑ i : Fin 3, (D i.succ G.B e * D 0 (fun x => t.V j x i) e + t.H e 0 i.succ * D 0 (fun x => G.v j x i) e))
      - a (e 0) ^ 2 * (∑ i : Fin 3, D 0 (fun x => G.v j x i) e * D 0 (fun x => t.V j x i) e) + G.A e * t.H e 0 0 / 2)
    + m * (st * ((∑ i : Fin 3, t.V j e i * D i.succ G.y e) + ∑ i : Fin 3, G.v j e i * D i.succ t.y e) + ((∑ i : Fin 3, t.V j e i * D i.succ G.kap e) + ∑ i : Fin 3, G.v j e i * D i.succ t.kap e)
      + (st * t.y e + t.kap e) * G.A e - (st * G.y e + G.kap e) * t.H e 0 0 / 2)
/-- the second change of the whole action per volume and time -/
noncomputable def mix (w : Law) (M m st : Fin k → ℝ) (a nu mu : ℝ → ℝ) (G : Ripple k) (t : Test k) (e : Event) : ℝ :=
  gravRS w.lam w.Lam (a (e 0)) (deriv a (e 0)) (G.A e) (G.C e) (fun j => D j G.B e) (fun c => D c G.A e) (fun c => D c G.C e) (fun c j => D c (D j G.B) e) (t.H e) (slopes t.H e) / (16 * Real.pi * w.c.G)
  + pushRS nu mu a G t e - ∑ j, bitRS (M j) (m j) (st j) a G t j e

lemma two_jet (φ ψ : Event → ℝ) (e : Event) : Jet (fun r s => two φ ψ (r, s, e) e) 0 (φ e) (ψ e) 0 := (Jet.line 0 (φ e) (ψ e)).same fun r s => by simp [two]
lemma drift_jet (P P' : Event → Space) (φ ψ : Event → ℝ) (e : Event) : Jet (fun r s => drift P P' φ ψ (r, s, e)) 0 0 0 (∑ i : Fin 3, (P e i * D i.succ ψ e + P' e i * D i.succ φ e)) :=
  ((Jet.sum Finset.univ fun (i : Fin 3) _ => ((Jet.line 0 (P e i) (P' e i)).mul (Jet.line 0 (D i.succ φ e) (D i.succ ψ e)))).vals (by simp) (by simp) (by simp) (Finset.sum_congr rfl fun i _ => by ring)).same fun r s => by
    simp [drift]
lemma two_there {φ ψ : Event → ℝ} {v V : Event → Space} {e : Event} (h1 : ContDiffAt ℝ ∞ φ e) (h2 : ContDiffAt ℝ ∞ ψ e) :
    Jet (fun r s => two φ ψ (r, s, e) (there v V (r, s, e))) 0 (φ e) (ψ e) ((∑ i : Fin 3, V e i * D i.succ φ e) + ∑ i : Fin 3, v e i * D i.succ ψ e) :=
  (((jet_ripple (h1.of_le (by simp)) (emb (v e)) (emb (V e))).add (jet_change (h2.of_le (by simp)) (emb (v e)) (emb (V e)))).vals (by simp) (by simp) (by simp) (by rw [along_emb, along_emb])).same fun r s => rfl

lemma model_jet (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (pa : ∀ s ∈ T, 0 < a s) (hG : Smooth T G) (ht : Good T t) {e : Event} (he : e 0 ∈ T) :
    ∃ x y z, Jet (fun r s => model w M m st a nu mu G t (r, s, e)) x y z (mix w M m st a nu mu G t e) := by
  have p := pa _ he
  have hH : ∀ i j, t.H e i j = t.H e j i := fun i j => (ht.symm e).apply j i
  have hK : ∀ c i j, slopes t.H e c i j = slopes t.H e c j i := fun c i j => by unfold slopes D; congr 3; funext z; exact (ht.symm z).apply j i
  have b0 : bend a G.A G.B G.C e = rp (a (e 0)) (G.A e) (G.C e) fun j => D j G.B e := rfl
  obtain ⟨x1, y1, z1, J1⟩ := grav_jet p (deriv a (e 0)) (G.A e) (G.C e) (fun j => D j G.B e) (fun c => D c G.A e) (fun c => D c G.C e) (fun c j => D c (D j G.B) e) hH hK w.lam w.Lam
  have J2 := (vol_jet p (bend a G.A G.B G.C e) (t.H e)).mul (((((((drift_jet G.P t.P G.y t.y e).add ((two_jet G.y t.y e).mul ((Jet.fixed (nu (e 0))).add (two_jet G.nu t.nu e)))).add
    ((two_jet G.kap t.kap e).mul ((Jet.fixed (mu (e 0))).add (two_jet G.mu t.mu e)))).add (drift_jet G.Q t.Q G.kap t.kap e)).add (drift_jet G.Z t.Z G.nu t.nu e)).add (drift_jet G.Xi t.Xi G.mu t.mu e)))
  have J3 : ∀ j, ∃ x y z, Jet (fun r s => bitz (M j) (m j) (st j) a G t j (r, s, e)) x y z (bitRS (M j) (m j) (st j) a G t j e) := fun j => by
    have hX : ∀ i l, Jet (fun r s => gat a G t (r, s, e) (there (G.v j) (t.V j) (r, s, e)) i l) (even 1 (a (e 0)) i l) (bend a G.A G.B G.C e i l) (t.H e i l)
        ((∑ c : Fin 3, t.V j e c * D c.succ (fun z => bend a G.A G.B G.C z i l) e) + ∑ c : Fin 3, G.v j e c * D c.succ (fun z => t.H z i l) e) := fun i l =>
      (((Jet.fixed (even 1 (a (e 0)) i l)).add (two_there (v := G.v j) (V := t.V j) (bend_cd hT hG he i l) ((ht.H i l).1.contDiffAt))).vals (by simp) (by simp) (by simp) (by simp)).same fun r s => by
        simp [gat, met, two, add_assoc]
    obtain ⟨n, N⟩ := lapse_there p (β := bend a G.A G.B G.C e) (h := t.H e) (κ := Matrix.of fun i l => (∑ c : Fin 3, t.V j e c * D c.succ (fun z => bend a G.A G.B G.C z i l) e) + ∑ c : Fin 3, G.v j e c * D c.succ (fun z => t.H z i l) e) hX
    have R := root_there p (β := bend a G.A G.B G.C e) (h := t.H e) (κ := Matrix.of fun i l => (∑ c : Fin 3, t.V j e c * D c.succ (fun z => bend a G.A G.B G.C z i l) e) + ∑ c : Fin 3, G.v j e c * D c.succ (fun z => t.H z i l) e) hX
      (fun i => D 0 (fun x => G.v j x i) e) (fun i => D 0 (fun x => t.V j x i) e)
    have Y := ((two_there (v := G.v j) (V := t.V j) (hG.y e he) ht.y.1.contDiffAt).scale (st j)).add (two_there (v := G.v j) (V := t.V j) (hG.kap e he) ht.kap.1.contDiffAt)
    refine ⟨_, _, _, (((R.scale (M j)).add ((Y.scale (m j)).mul N)).vals rfl rfl rfl ?_).same fun r s => ?_⟩
    · have b00 : ∀ c : Fin 3, D c.succ (fun z => bend a G.A G.B G.C z 0 0) e = -(2 * D c.succ G.A e) := fun c => by
        have := congrFun (congrFun (congrFun (bend_slopes hT hG he) c.succ) 0) 0
        unfold slopes at this; rw [this]; simp [rk]
      have b01 : ∀ i : Fin 3, bend a G.A G.B G.C e 0 i.succ = D i.succ G.B e ∧ bend a G.A G.B G.C e i.succ 0 = D i.succ G.B e := fun i => by simp [bend, Fin.succ_ne_zero]
      have b02 : bend a G.A G.B G.C e 0 0 = -(2 * G.A e) := by simp [bend]
      have h01 : ∀ i : Fin 3, t.H e i.succ 0 = t.H e 0 i.succ := fun i => hH _ _
      simp only [Matrix.of_apply, b00, (b01 _).1, (b01 _).2, b02, h01, bitRS, Fin.sum_univ_three]
      ring
    · simp only [bitz, speed]
  choose x3 y3 z3 J3 using J3
  refine ⟨_, _, _, ((((J1.scale (1 / (16 * Real.pi * w.c.G))).add J2).sub (Jet.sum Finset.univ fun j _ => J3 j)).vals rfl rfl rfl ?_).same fun r s => ?_⟩
  · unfold mix pushRS
    congr 1
    refine congrArg₂ (· + ·) (by ring) ?_
    rw [b0]
    simp only [Fin.sum_univ_four]
    simp [rp, ev]
    field_simp; ring
  · unfold model pushes
    simp only [gat, kat, bend_slopes hT hG he, b0]
    ring
end

end LCC4
