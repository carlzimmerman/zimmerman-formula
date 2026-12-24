import LCC5_Sway
import LCC5_GravW
/-! The explicit density with the wave in it is smooth, and its second change is LCC4's plus the wave's own. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC5
open LCC1 LCC2 LCC3 LCC4

/-- a bending of space alone with trace 0; divergence 0 is not asked -/
structure Bent (T : Set ℝ) (γ : Event → Fin 3 → Fin 3 → ℝ) : Prop where
  smooth : ∀ i j e, e 0 ∈ T → ContDiffAt ℝ ∞ (fun z => γ z i j) e
  symm : ∀ e, e 0 ∈ T → ∀ i j, γ e i j = γ e j i
  trace : ∀ e, e 0 ∈ T → ∑ i, γ e i i = 0
lemma _root_.LCC5.Cross.bent {T : Set ℝ} {γ : Event → Fin 3 → Fin 3 → ℝ} (h : Cross T γ) : Bent T γ := ⟨h.smooth, h.symm, h.trace⟩

/-- the wave as a table with time's row empty, and its slopes -/
def g4 (γ : Event → Fin 3 → Fin 3 → ℝ) (e : Event) (i j : Fin 4) : ℝ := Fin.cases (motive := fun _ => ℝ) 0 (fun i => Fin.cases (motive := fun _ => ℝ) 0 (fun j => γ e i j) j) i
noncomputable def d4 (γ : Event → Fin 3 → Fin 3 → ℝ) (e : Event) (c i j : Fin 4) : ℝ := D c (fun z => g4 γ z i j) e
section
variable (γ : Event → Fin 3 → Fin 3 → ℝ) (e : Event)
lemma g4_0 (j : Fin 4) : g4 γ e 0 j = 0 := rfl
lemma g4_1 (i : Fin 4) : g4 γ e i 0 = 0 := by refine Fin.cases rfl (fun _ => rfl) i
lemma g4_s (i j : Fin 3) : g4 γ e i.succ j.succ = γ e i j := rfl
lemma d4_0 (c j : Fin 4) : d4 γ e c 0 j = 0 := by simp only [d4, g4_0]; simp [D]
lemma d4_1 (c i : Fin 4) : d4 γ e c i 0 = 0 := by simp only [d4, g4_1]; simp [D]
lemma d4_s (c : Fin 4) (i j : Fin 3) : d4 γ e c i.succ j.succ = D c (fun z => γ z i j) e := rfl
lemma tilt_wp (a : ℝ → ℝ) : tilt a γ e = wp (a (e 0)) (g4 γ e) := by
  ext i j
  refine Fin.cases ?_ (fun i => ?_) i
  · simp [tilt_0, wp, g4_0]
  · refine Fin.cases ?_ (fun j => ?_) j
    · simp [tilt_1, wp, g4_1]
    · rfl
end

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {G : Ripple k} {γ : Event → Fin 3 → Fin 3 → ℝ} {t : Test k}

lemma Bent.flat (h : Bent T γ) (hO : IsOpen T) {e : Event} (he : e 0 ∈ T) : Flat (g4 γ e) (d4 γ e) := by
  have near : ∀ᶠ z : Event in 𝓝 e, z 0 ∈ T := (continuous_apply (0 : Fin 4)).continuousAt.eventually (hO.mem_nhds he)
  have df := fun i j => (h.smooth i j e he).differentiableAt (by simp)
  refine ⟨g4_0 γ e, g4_1 γ e, fun i j => ?_, ?_, d4_0 γ e, d4_1 γ e, fun c i j => ?_, fun c => ?_⟩
  · refine Fin.cases ?_ (fun i => ?_) i
    · rw [g4_0, g4_1]
    · refine Fin.cases ?_ (fun j => ?_) j
      · rw [g4_0, g4_1]
      · exact h.symm e he i j
  · have := h.trace e he
    rw [Fin.sum_univ_three] at this
    change γ e 2 2 = -γ e 0 0 - γ e 1 1
    linarith
  · refine Fin.cases ?_ (fun i => ?_) i
    · rw [d4_0, d4_1]
    · refine Fin.cases ?_ (fun j => ?_) j
      · rw [d4_0, d4_1]
      · rw [d4_s, d4_s]; exact D_near (near.mono fun z hz => h.symm z hz i j) c
  · change D c (fun z => γ z 2 2) e = -D c (fun z => γ z 0 0) e - D c (fun z => γ z 1 1) e
    have q : D c (fun z => γ z 2 2) e = D c (fun z => -γ z 0 0 - γ z 1 1) e := D_near (near.mono fun z hz => by
      have := h.trace z hz
      rw [Fin.sum_univ_three] at this; linarith) c
    rw [q]
    unfold D
    rw [((df 0 0).hasFDerivAt.fun_neg.fun_sub (df 1 1).hasFDerivAt).fderiv]; simp

/-- slopes of ripple and wave together -/
lemma rip_slopes (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (hG : Smooth T G) (hγ : Bent T γ) {e : Event} (he : e 0 ∈ T) :
    slopes (rip a G γ) e = rk (a (e 0)) (deriv a (e 0)) (G.C e) (fun c => D c G.A e) (fun c => D c G.C e) (fun c j => D c (D j G.B) e) + wk (a (e 0)) (deriv a (e 0)) (g4 γ e) (d4 γ e) := by
  rw [← bend_slopes hT hG he]
  have da := ((hT _ he).differentiableAt (by simp)).hasDerivAt
  funext c; ext i j
  have h1 := ((bend_cd hT hG he i j).differentiableAt (by simp)).hasFDerivAt
  have h2 := ((tilt_cd hT hγ.smooth he i j).differentiableAt (by simp)).hasFDerivAt
  have : slopes (rip a G γ) e c i j = slopes (bend a G.A G.B G.C) e c i j + D c (fun z => tilt a γ z i j) e := by
    unfold slopes D; rw [show (fun z => rip a G γ z i j) = fun z => bend a G.A G.B G.C z i j + tilt a γ z i j from rfl, (h1.fun_add h2).fderiv]; rfl
  rw [this]
  change _ = slopes (bend a G.A G.B G.C) e c i j + wk (a (e 0)) (deriv a (e 0)) (g4 γ e) (d4 γ e) c i j
  congr 1
  unfold wk
  refine Fin.cases ?_ (fun i => ?_) i
  · simp only [tilt_0, g4_0, d4_0]; simp [D]
  · refine Fin.cases ?_ (fun j => ?_) j
    · simp only [tilt_1, g4_1, d4_1]; simp [D]
    · have := ((HasD.of (c := c) (hγ.smooth i j e he)).tm (da.fun_pow 2)).v
      simp only [tilt_s, g4_s, d4_s]
      rw [this]
      split_ifs <;> (push_cast; ring)

lemma model_cdW (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (pa : ∀ s ∈ T, 0 < a s) (hn : ∀ s ∈ T, ContDiffAt ℝ ∞ nu s) (hm : ∀ s ∈ T, ContDiffAt ℝ ∞ mu s) (hG : Smooth T G) (hγ : Bent T γ) (ht : Good T t) {e : Event} (he : e 0 ∈ T) :
    ContDiffAt ℝ 2 (modelW w M m st a nu mu G γ t) (0, 0, e) := by
  have p := pa _ he
  have tH := fun i j => (ht.H i j).1.contDiffAt (x := e)
  have gX : ∀ {X : Z → Event}, X (0, 0, e) = e → (∀ i j, ContDiffAt ℝ 2 (fun z => rip a G γ (X z) i j) (0, 0, e)) → (∀ i j, ContDiffAt ℝ 2 (fun z => t.H (X z) i j) (0, 0, e)) →
      (∀ i j, ContDiffAt ℝ 2 (fun z => gatW a G γ t z (X z) i j) (0, 0, e)) ∧ gatW a G γ t (0, 0, e) (X (0, 0, e)) = even 1 (a (e 0)) := fun {X} _ h1 h2 =>
    ⟨fun i j => ((lift_cd (even_cd hT he i j)).add (r_cd.mul (h1 i j))).add (s_cd.mul (h2 i j)), by simp [gatW, met]⟩
  obtain ⟨g1, g2⟩ := gX (X := fun z => z.2.2) rfl (fun i j => lift_cd (rip_cd hT hG hγ.smooth he i j)) (fun i j => lift_cd (tH i j))
  have d1 : (gatW a G γ t (0, 0, e) e).det < 0 := by rw [g2]; exact even_neg one_pos p
  have d2 : (gatW a G γ t (0, 0, e) e)⁻¹ 0 0 < 0 := by rw [g2]; exact even_i00 one_pos p
  have k1 : ∀ c i j, ContDiffAt ℝ 2 (fun z => katW a G γ t z c i j) (0, 0, e) := fun c i j =>
    ((lift_cd (evk_cd hT he c i j)).add (r_cd.mul (lift_cd (cd_D (rip_cd hT hG hγ.smooth he i j) c)))).add (s_cd.mul (lift_cd (cd_D (tH i j) c)))
  have V := cd_vol (g := fun z => gatW a G γ t z z.2.2) g1 d1
  have Θ := cd_theta (g := fun z => gatW a G γ t z z.2.2) g1 d1.ne d2 k1
  have Λ := cd_lag (g := fun z => gatW a G γ t z z.2.2) g1 d1 k1
  have hP : ContDiffAt ℝ 2 (pushes nu mu G t) (0, 0, e) := by
    unfold pushes
    have two' := fun {φ ψ : Event → ℝ} (h1 : ContDiffAt ℝ ∞ φ e) (h2 : ContDiffAt ℝ ∞ ψ e) => two_cd (X := fun z => z.2.2) (lift_cd h1) (lift_cd h2)
    exact ((((((drift_cd (hG.P e he) ht.P.1.contDiffAt (hG.y e he) ht.y.1.contDiffAt).add ((two' (hG.y e he) ht.y.1.contDiffAt).mul ((lift_cd (time_cd (hn _ he))).add (two' (hG.nu e he) ht.nu.1.contDiffAt)))).add
      ((two' (hG.kap e he) ht.kap.1.contDiffAt).mul ((lift_cd (time_cd (hm _ he))).add (two' (hG.mu e he) ht.mu.1.contDiffAt)))).add (drift_cd (hG.Q e he) ht.Q.1.contDiffAt (hG.kap e he) ht.kap.1.contDiffAt)).add
      (drift_cd (hG.Z e he) ht.Z.1.contDiffAt (hG.nu e he) ht.nu.1.contDiffAt)).add (drift_cd (hG.Xi e he) ht.Xi.1.contDiffAt (hG.mu e he) ht.mu.1.contDiffAt))
  have hB : ∀ j, ContDiffAt ℝ 2 (bitzW (M j) (m j) (st j) a G γ t j) (0, 0, e) := fun j => by
    have hv := hG.v j e he
    have hV := (ht.V j).1.contDiffAt (x := e)
    have A := fun {F : Event → ℝ} (h : ContDiffAt ℝ ∞ F e) => at_there hv hV h
    obtain ⟨b1, b2⟩ := gX (X := there (G.v j) (t.V j)) (there_zero _ _ e) (fun i l => A (rip_cd hT hG hγ.smooth he i l)) (fun i l => A (tH i l))
    have U : ∀ c : Fin 4, ContDiffAt ℝ 2 (fun z => speed (G.v j) (t.V j) z c) (0, 0, e) := fun c => by
      refine Fin.cases ?_ (fun i => ?_) c
      · exact contDiffAt_const
      · exact (r_cd.mul (lift_cd (cd_D (at_coord hv i) 0))).add (s_cd.mul (lift_cd (cd_D (at_coord hV i) 0)))
    have U0 : speed (G.v j) (t.V j) (0, 0, e) = Pi.single 0 1 := by
      funext c; refine Fin.cases (by simp [speed]) (fun i => ?_) c; simp [speed, Fin.succ_ne_zero]
    have pr : ContDiffAt ℝ 2 (fun z => -pair (gatW a G γ t z (there (G.v j) (t.V j) z)) (speed (G.v j) (t.V j) z) (speed (G.v j) (t.V j) z)) (0, 0, e) := by
      unfold pair
      exact (ContDiffAt.sum fun i _ => ContDiffAt.sum fun l _ => ((b1 i l).mul (U i)).mul (U l)).neg
    have pr0 : -pair (gatW a G γ t (0, 0, e) (there (G.v j) (t.V j) (0, 0, e))) (speed (G.v j) (t.V j) (0, 0, e)) (speed (G.v j) (t.V j) (0, 0, e)) = 1 := by
      rw [b2, U0]; simp [pair, ev_apply, Fin.sum_univ_four, Pi.single_apply]
    have L := cd_lapse (g := fun z => gatW a G γ t z (there (G.v j) (t.V j) z)) b1 (by rw [b2]; exact (even_neg one_pos p).ne) (by rw [b2]; exact even_i00 one_pos p)
    unfold bitzW
    exact (contDiffAt_const.mul (pr.sqrt (by rw [pr0]; norm_num))).add
      ((contDiffAt_const.mul ((contDiffAt_const.mul (two_cd (A (hG.y e he)) (A ht.y.1.contDiffAt))).add (two_cd (A (hG.kap e he)) (A ht.kap.1.contDiffAt)))).mul L)
  unfold modelW
  exact ((((Λ.sub (contDiffAt_const.mul (V.mul (Θ.pow 2)))).sub (contDiffAt_const.mul V)).div_const _).add (V.mul hP)).sub (ContDiffAt.sum fun j _ => hB j)

/-- the second change of the whole action per volume and time: LCC4's, and the wave's -/
noncomputable def mixW (w : Law) (M m st : Fin k → ℝ) (a nu mu : ℝ → ℝ) (G : Ripple k) (γ : Event → Fin 3 → Fin 3 → ℝ) (t : Test k) (e : Event) : ℝ :=
  mix w M m st a nu mu G t e + gravW (a (e 0)) (deriv a (e 0)) (g4 γ e) (d4 γ e) (t.H e) (slopes t.H e) w.lam w.Lam / (16 * Real.pi * w.c.G)

lemma model_jetW (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (pa : ∀ s ∈ T, 0 < a s) (hG : Smooth T G) (hγ : Bent T γ) (ht : Good T t) (hO : IsOpen T) {e : Event} (he : e 0 ∈ T) :
    ∃ x y z, Jet (fun r s => modelW w M m st a nu mu G γ t (r, s, e)) x y z (mixW w M m st a nu mu G γ t e) := by
  have p := pa _ he
  have hH : ∀ i j, t.H e i j = t.H e j i := fun i j => (ht.symm e).apply j i
  have hK : ∀ c i j, slopes t.H e c i j = slopes t.H e c j i := fun c i j => by unfold slopes D; congr 3; funext z; exact (ht.symm z).apply j i
  have b0 : rip a G γ e = rp (a (e 0)) (G.A e) (G.C e) (fun j => D j G.B e) + wp (a (e 0)) (g4 γ e) := by unfold rip; rw [tilt_wp]; rfl
  have fl := hγ.flat hO he
  obtain ⟨xa, ya, za, Ja⟩ := grav_jet p (deriv a (e 0)) (G.A e) (G.C e) (fun j => D j G.B e) (fun c => D c G.A e) (fun c => D c G.C e) (fun c j => D c (D j G.B) e) hH hK w.lam w.Lam
  obtain ⟨xb, yb, zb, Jb⟩ := gravW_jet p (deriv a (e 0)) fl hH hK w.lam w.Lam
  obtain ⟨x1, y1, z1, J1⟩ := gra_both w.lam w.Lam p (deriv a (e 0)) (Ja.same (g := fun r s => gra w.lam w.Lam (met (a (e 0)) (rp (a (e 0)) (G.A e) (G.C e) fun j => D j G.B e) (t.H e) r s)
    (slo (a (e 0)) (deriv a (e 0)) (rk (a (e 0)) (deriv a (e 0)) (G.C e) (fun c => D c G.A e) (fun c => D c G.C e) fun c j => D c (D j G.B) e) (slopes t.H e) r s)) fun r s => rfl) Jb
  have J2 := (vol_jet p (rip a G γ e) (t.H e)).mul (((((((drift_jet G.P t.P G.y t.y e).add ((two_jet G.y t.y e).mul ((Jet.fixed (nu (e 0))).add (two_jet G.nu t.nu e)))).add
    ((two_jet G.kap t.kap e).mul ((Jet.fixed (mu (e 0))).add (two_jet G.mu t.mu e)))).add (drift_jet G.Q t.Q G.kap t.kap e)).add (drift_jet G.Z t.Z G.nu t.nu e)).add (drift_jet G.Xi t.Xi G.mu t.mu e)))
  have J3 : ∀ j, ∃ x y z, Jet (fun r s => bitzW (M j) (m j) (st j) a G γ t j (r, s, e)) x y z (bitRS (M j) (m j) (st j) a G t j e) := fun j => by
    have hX : ∀ i l, Jet (fun r s => gatW a G γ t (r, s, e) (there (G.v j) (t.V j) (r, s, e)) i l) (even 1 (a (e 0)) i l) (rip a G γ e i l) (t.H e i l)
        ((∑ c : Fin 3, t.V j e c * D c.succ (fun z => rip a G γ z i l) e) + ∑ c : Fin 3, G.v j e c * D c.succ (fun z => t.H z i l) e) := fun i l =>
      (((Jet.fixed (even 1 (a (e 0)) i l)).add (two_there (v := G.v j) (V := t.V j) (rip_cd hT hG hγ.smooth he i l) ((ht.H i l).1.contDiffAt))).vals (by simp) (by simp) (by simp) (by simp)).same fun r s => by
        simp [gatW, met, two, add_assoc]
    obtain ⟨n, N⟩ := lapse_there p (β := rip a G γ e) (h := t.H e) (κ := Matrix.of fun i l => (∑ c : Fin 3, t.V j e c * D c.succ (fun z => rip a G γ z i l) e) + ∑ c : Fin 3, G.v j e c * D c.succ (fun z => t.H z i l) e) hX
    have R := root_there p (β := rip a G γ e) (h := t.H e) (κ := Matrix.of fun i l => (∑ c : Fin 3, t.V j e c * D c.succ (fun z => rip a G γ z i l) e) + ∑ c : Fin 3, G.v j e c * D c.succ (fun z => t.H z i l) e) hX
      (fun i => D 0 (fun x => G.v j x i) e) (fun i => D 0 (fun x => t.V j x i) e)
    have Y := ((two_there (v := G.v j) (V := t.V j) (hG.y e he) ht.y.1.contDiffAt).scale (st j)).add (two_there (v := G.v j) (V := t.V j) (hG.kap e he) ht.kap.1.contDiffAt)
    refine ⟨_, _, _, (((R.scale (M j)).add ((Y.scale (m j)).mul N)).vals rfl rfl rfl ?_).same fun r s => ?_⟩
    · have b00 : ∀ c : Fin 3, D c.succ (fun z => rip a G γ z 0 0) e = -(2 * D c.succ G.A e) := fun c => by
        have r00 : (fun z => rip a G γ z 0 0) = fun z => bend a G.A G.B G.C z 0 0 := by funext z; simp [rip, tilt_0]
        have := congrFun (congrFun (congrFun (bend_slopes hT hG he) c.succ) 0) 0
        unfold slopes at this; rw [r00, this]; simp [rk]
      have b01 : ∀ i : Fin 3, rip a G γ e 0 i.succ = D i.succ G.B e ∧ rip a G γ e i.succ 0 = D i.succ G.B e := fun i => by simp [rip, tilt_0, tilt_1, bend, Fin.succ_ne_zero]
      have b02 : rip a G γ e 0 0 = -(2 * G.A e) := by simp [rip, tilt_0, bend]
      have h01 : ∀ i : Fin 3, t.H e i.succ 0 = t.H e 0 i.succ := fun i => hH _ _
      simp only [Matrix.of_apply, b00, (b01 _).1, (b01 _).2, b02, h01, bitRS, Fin.sum_univ_three]
      ring
    · simp only [bitzW, speed]
  choose x3 y3 z3 J3 using J3
  have J2' := J2.vals rfl rfl rfl (c' := pushRS nu mu a G t e) (by
    unfold pushRS
    rw [b0]
    simp only [Fin.sum_univ_four]
    simp [rp, wp, ev, fl.g0, fl.gt]
    field_simp; ring)
  refine ⟨_, _, _, ((((J1.scale (1 / (16 * Real.pi * w.c.G))).add J2').sub (Jet.sum Finset.univ fun j _ => J3 j)).vals rfl rfl rfl ?_).same fun r s => ?_⟩
  · unfold mixW mix; ring
  · unfold modelW pushes gra
    simp only [gatW, katW, rip_slopes hT hG hγ he, b0]
    ring
end

end LCC5
