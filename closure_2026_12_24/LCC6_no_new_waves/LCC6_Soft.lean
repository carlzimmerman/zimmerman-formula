import LCC6_Lay
/-! The explicit density with any ripple in it is smooth, and its second change: LCC4's for what is even, the shift's own, and LCC5's for the bending of shape. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC6
open LCC1 LCC2 LCC3 LCC4 LCC5

/-- the bending of shape as LCC5 writes a wave -/
noncomputable def bent {k : ℕ} (a : ℝ → ℝ) (R : Small k) (e : Event) (i j : Fin 3) : ℝ := skew a R i j e

section
variable {k : ℕ} {T : Set ℝ} {a : ℝ → ℝ} {R : Small k}

lemma near {T : Set ℝ} (hO : IsOpen T) {e : Event} (he : e 0 ∈ T) : ∀ᶠ z : Event in 𝓝 e, z 0 ∈ T := (continuous_apply (0 : Fin 4)).continuousAt.eventually (hO.mem_nhds he)

lemma tick_cd (h : Kept T R) {e : Event} (he : e 0 ∈ T) : ContDiffAt ℝ ∞ (tick R) e := ((h.h 0 0 e he).neg).div_const 2
lemma swell_cd (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (pa : ∀ s ∈ T, 0 < a s) (h : Kept T R) {e : Event} (he : e 0 ∈ T) : ContDiffAt ℝ ∞ (swell a R) e :=
  (ContDiffAt.sum fun i _ => h.h i.succ i.succ e he).div (contDiffAt_const.mul ((time_cd (hT _ he)).pow 2)) (by have := pa _ he; positivity)
lemma skew_cd (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (pa : ∀ s ∈ T, 0 < a s) (h : Kept T R) {e : Event} (he : e 0 ∈ T) (i j : Fin 3) : ContDiffAt ℝ ∞ (skew a R i j) e := by
  have q : ContDiffAt ℝ ∞ (fun z : Event => R.h z i.succ j.succ / a (z 0) ^ 2) e := (h.h i.succ j.succ e he).div ((time_cd (hT _ he)).pow 2) (by have := pa _ he; positivity)
  unfold skew
  split_ifs
  · exact q.sub (contDiffAt_const.mul (swell_cd hT pa h he))
  · exact q.sub contDiffAt_const

lemma core_smooth (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (pa : ∀ s ∈ T, 0 < a s) (h : Kept T R) : Smooth T (core a R) :=
  ⟨fun _ he => tick_cd h he, fun _ _ => contDiffAt_const, fun _ he => swell_cd hT pa h he, h.y, h.nu, h.kap, h.mu, h.P, h.Q, h.Z, h.Xi, h.v, h.bound⟩

lemma skew_trace (pa : ∀ s ∈ T, 0 < a s) {e : Event} (he : e 0 ∈ T) : ∑ i, skew a R i i e = 0 := by
  have p := pa _ he
  simp only [skew, swell, Fin.sum_univ_three, ite_true]; field_simp; ring

lemma bent_ok (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (pa : ∀ s ∈ T, 0 < a s) (h : Kept T R) : Bent T (bent a R) := by
  refine ⟨fun i j e he => skew_cd hT pa h he i j, fun e he i j => ?_, fun e he => skew_trace pa he⟩
  simp only [bent, skew, h.symm e he i.succ j.succ, eq_comm (a := i)]

/-- a space part put together again -/
lemma part_s (pa : ∀ s ∈ T, 0 < a s) {e : Event} (he : e 0 ∈ T) (i j : Fin 3) : R.h e i.succ j.succ = a (e 0) ^ 2 * (skew a R i j e + if i = j then 2 * swell a R e else 0) := by
  have p := pa _ he
  unfold skew; field_simp; ring

/-- the ten parts put together again -/
lemma whole (pa : ∀ s ∈ T, 0 < a s) (h : Kept T R) {e : Event} (he : e 0 ∈ T) : R.h e = rp (a (e 0)) (tick R e) (swell a R e) (fun j => R.h e 0 j) + wp (a (e 0)) (g4 (bent a R) e) := by
  ext i j
  refine Fin.cases ?_ (fun i => ?_) i
  · refine Fin.cases ?_ (fun j => ?_) j
    · simp [rp, wp, g4_0, tick]; ring
    · simp [rp, wp, g4_0, Fin.succ_ne_zero]
  · refine Fin.cases ?_ (fun j => ?_) j
    · simp [rp, wp, g4_1, Fin.succ_ne_zero, h.symm e he i.succ 0]
    · simp only [Matrix.add_apply, rp, wp, g4_s, Fin.succ_ne_zero, ite_false, Fin.succ_inj, bent]
      rw [part_s pa he]; split_ifs <;> ring

/-- and their slopes -/
lemma whole_slopes (hO : IsOpen T) (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (pa : ∀ s ∈ T, 0 < a s) (h : Kept T R) {e : Event} (he : e 0 ∈ T) :
    slopes R.h e = rk (a (e 0)) (deriv a (e 0)) (swell a R e) (fun c => D c (tick R) e) (fun c => D c (swell a R) e) (fun c j => D c (fun z => R.h z 0 j) e) + wk (a (e 0)) (deriv a (e 0)) (g4 (bent a R) e) (d4 (bent a R) e) := by
  have da := ((hT _ he).differentiableAt (by simp)).hasDerivAt
  funext c; ext i j
  change D c (fun z => R.h z i j) e = rk (a (e 0)) (deriv a (e 0)) (swell a R e) (fun c => D c (tick R) e) (fun c => D c (swell a R) e) (fun c j => D c (fun z => R.h z 0 j) e) c i j + wk (a (e 0)) (deriv a (e 0)) (g4 (bent a R) e) (d4 (bent a R) e) c i j
  refine Fin.cases ?_ (fun i => ?_) i
  · refine Fin.cases ?_ (fun j => ?_) j
    · have : (fun z => R.h z 0 0) = fun z => (-2) * tick R z := by funext z; unfold tick; ring
      rw [this, ((HasD.of (c := c) (tick_cd h he)).cmul (-2)).v]
      simp [rk, wk, g4_0, d4_0]
    · simp [rk, wk, g4_0, d4_0, Fin.succ_ne_zero]
  · refine Fin.cases ?_ (fun j => ?_) j
    · rw [D_near (F := fun z => R.h z 0 i.succ) ((near hO he).mono fun z hz => h.symm z hz i.succ 0) c]
      simp [rk, wk, g4_1, d4_1, Fin.succ_ne_zero]
    · rw [D_near (F := fun z => a (z 0) ^ 2 * (skew a R i j z + if i = j then 2 * swell a R z else 0)) ((near hO he).mono fun z hz => part_s pa hz i j) c]
      have s1 := HasD.of (c := c) (skew_cd hT pa h he i j)
      have s2 : HasD c (fun z => if i = j then 2 * swell a R z else 0) (if i = j then 2 * D c (swell a R) e else 0) e := by
        split_ifs
        · exact (HasD.of (c := c) (swell_cd hT pa h he)).cmul 2
        · exact HasD.const 0
      rw [((s1.add s2).tm (da.fun_pow 2)).v]
      simp only [rk, wk, g4_s, d4_s, Fin.succ_ne_zero, ite_false, Fin.succ_inj]
      change _ = _ + (a (e 0) ^ 2 * D c (skew a R i j) e + if c = 0 then 2 * a (e 0) * deriv a (e 0) * skew a R i j e else 0)
      split_ifs <;> (push_cast; ring)
end

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {G : Ripple k} {β : Event → Tab} {t : Test k}
lemma model_cdB (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (pa : ∀ s ∈ T, 0 < a s) (hn : ∀ s ∈ T, ContDiffAt ℝ ∞ nu s) (hm : ∀ s ∈ T, ContDiffAt ℝ ∞ mu s) (hG : Smooth T G) (hβ : ∀ i j e, e 0 ∈ T → ContDiffAt ℝ ∞ (fun z => β z i j) e) (ht : Good T t) {e : Event} (he : e 0 ∈ T) :
    ContDiffAt ℝ 2 (modelB w M m st a nu mu G β t) (0, 0, e) := by
  have p := pa _ he
  have tH := fun i j => (ht.H i j).1.contDiffAt (x := e)
  have gX : ∀ {X : Z → Event}, X (0, 0, e) = e → (∀ i j, ContDiffAt ℝ 2 (fun z => β (X z) i j) (0, 0, e)) → (∀ i j, ContDiffAt ℝ 2 (fun z => t.H (X z) i j) (0, 0, e)) →
      (∀ i j, ContDiffAt ℝ 2 (fun z => gatB a β t z (X z) i j) (0, 0, e)) ∧ gatB a β t (0, 0, e) (X (0, 0, e)) = even 1 (a (e 0)) := fun {X} _ h1 h2 =>
    ⟨fun i j => ((lift_cd (even_cd hT he i j)).add (r_cd.mul (h1 i j))).add (s_cd.mul (h2 i j)), by simp [gatB, met]⟩
  obtain ⟨g1, g2⟩ := gX (X := fun z => z.2.2) rfl (fun i j => lift_cd (hβ i j e he)) (fun i j => lift_cd (tH i j))
  have d1 : (gatB a β t (0, 0, e) e).det < 0 := by rw [g2]; exact even_neg one_pos p
  have d2 : (gatB a β t (0, 0, e) e)⁻¹ 0 0 < 0 := by rw [g2]; exact even_i00 one_pos p
  have k1 : ∀ c i j, ContDiffAt ℝ 2 (fun z => katB a β t z c i j) (0, 0, e) := fun c i j =>
    ((lift_cd (evk_cd hT he c i j)).add (r_cd.mul (lift_cd (cd_D (hβ i j e he) c)))).add (s_cd.mul (lift_cd (cd_D (tH i j) c)))
  have V := cd_vol (g := fun z => gatB a β t z z.2.2) g1 d1
  have Θ := cd_theta (g := fun z => gatB a β t z z.2.2) g1 d1.ne d2 k1
  have Λ := cd_lag (g := fun z => gatB a β t z z.2.2) g1 d1 k1
  have hP : ContDiffAt ℝ 2 (pushes nu mu G t) (0, 0, e) := by
    unfold pushes
    have two' := fun {φ ψ : Event → ℝ} (h1 : ContDiffAt ℝ ∞ φ e) (h2 : ContDiffAt ℝ ∞ ψ e) => two_cd (X := fun z => z.2.2) (lift_cd h1) (lift_cd h2)
    exact ((((((drift_cd (hG.P e he) ht.P.1.contDiffAt (hG.y e he) ht.y.1.contDiffAt).add ((two' (hG.y e he) ht.y.1.contDiffAt).mul ((lift_cd (time_cd (hn _ he))).add (two' (hG.nu e he) ht.nu.1.contDiffAt)))).add
      ((two' (hG.kap e he) ht.kap.1.contDiffAt).mul ((lift_cd (time_cd (hm _ he))).add (two' (hG.mu e he) ht.mu.1.contDiffAt)))).add (drift_cd (hG.Q e he) ht.Q.1.contDiffAt (hG.kap e he) ht.kap.1.contDiffAt)).add
      (drift_cd (hG.Z e he) ht.Z.1.contDiffAt (hG.nu e he) ht.nu.1.contDiffAt)).add (drift_cd (hG.Xi e he) ht.Xi.1.contDiffAt (hG.mu e he) ht.mu.1.contDiffAt))
  have hB : ∀ j, ContDiffAt ℝ 2 (bitzB (M j) (m j) (st j) a G β t j) (0, 0, e) := fun j => by
    have hv := hG.v j e he
    have hV := (ht.V j).1.contDiffAt (x := e)
    have A := fun {F : Event → ℝ} (h : ContDiffAt ℝ ∞ F e) => at_there hv hV h
    obtain ⟨b1, b2⟩ := gX (X := there (G.v j) (t.V j)) (there_zero _ _ e) (fun i l => A (hβ i l e he)) (fun i l => A (tH i l))
    have U : ∀ c : Fin 4, ContDiffAt ℝ 2 (fun z => speed (G.v j) (t.V j) z c) (0, 0, e) := fun c => by
      refine Fin.cases ?_ (fun i => ?_) c
      · exact contDiffAt_const
      · exact (r_cd.mul (lift_cd (cd_D (at_coord hv i) 0))).add (s_cd.mul (lift_cd (cd_D (at_coord hV i) 0)))
    have U0 : speed (G.v j) (t.V j) (0, 0, e) = Pi.single 0 1 := by
      funext c; refine Fin.cases (by simp [speed]) (fun i => ?_) c; simp [speed, Fin.succ_ne_zero]
    have pr : ContDiffAt ℝ 2 (fun z => -pair (gatB a β t z (there (G.v j) (t.V j) z)) (speed (G.v j) (t.V j) z) (speed (G.v j) (t.V j) z)) (0, 0, e) := by
      unfold pair
      exact (ContDiffAt.sum fun i _ => ContDiffAt.sum fun l _ => ((b1 i l).mul (U i)).mul (U l)).neg
    have pr0 : -pair (gatB a β t (0, 0, e) (there (G.v j) (t.V j) (0, 0, e))) (speed (G.v j) (t.V j) (0, 0, e)) (speed (G.v j) (t.V j) (0, 0, e)) = 1 := by
      rw [b2, U0]; simp [pair, ev_apply, Fin.sum_univ_four, Pi.single_apply]
    have L := cd_lapse (g := fun z => gatB a β t z (there (G.v j) (t.V j) z)) b1 (by rw [b2]; exact (even_neg one_pos p).ne) (by rw [b2]; exact even_i00 one_pos p)
    unfold bitzB
    exact (contDiffAt_const.mul (pr.sqrt (by rw [pr0]; norm_num))).add
      ((contDiffAt_const.mul ((contDiffAt_const.mul (two_cd (A (hG.y e he)) (A ht.y.1.contDiffAt))).add (two_cd (A (hG.kap e he)) (A ht.kap.1.contDiffAt)))).mul L)
  unfold modelB
  exact ((((Λ.sub (contDiffAt_const.mul (V.mul (Θ.pow 2)))).sub (contDiffAt_const.mul V)).div_const _).add (V.mul hP)).sub (ContDiffAt.sum fun j _ => hB j)

end
end LCC6
