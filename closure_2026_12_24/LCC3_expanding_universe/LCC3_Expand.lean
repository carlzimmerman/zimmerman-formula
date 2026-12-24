import LCC3_Others
import LCC3_Gravity
/-! X4, the expansion, and X6, its history. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC3
open LCC1 LCC2

lemma bump_mul {T : Set ℝ} {g : Event → ℝ} (h : Bump T g) (c : ℝ) : Bump T fun e => g e * c :=
  ⟨h.1.mul contDiff_const, h.2.1.mul_right, fun e he => h.2.2 e (tsupport_mul_subset_left he)⟩

section
variable {k : ℕ} {w : Law} {M m f : Fin k → ℝ} {T : Set ℝ} {N a y nu kap mu : ℝ → ℝ} (hT : IsOpen T) (hF : Fine T N a)
include hF

lemma vary_slopes {H : Event → Tab} (hH : ∀ i j, Differentiable ℝ fun e => H e i j) {e : Event} (he : e 0 ∈ T) (s : ℝ) :
    slopes (fun e => even (N (e 0)) (a (e 0)) + s • H e) e = evk (N (e 0)) (a (e 0)) (deriv N (e 0)) (deriv a (e 0)) + s • slopes H e := by
  have dN := hF.dN he
  have da := hF.da he
  funext c i j
  have h1 := time_at (even_time dN da i j)
  have h2 := ((hH i j) e).hasFDerivAt.const_mul s
  have h3 : fderiv ℝ (fun z : Event => (even (N (z 0)) (a (z 0)) + s • H z) i j) e = _ := (h1.fun_add h2).fderiv
  have h4 : fderiv ℝ (fun z : Event => even (N (z 0)) (a (z 0)) i j) e (Pi.single c 1) = _ := congrFun (congrFun (congrFun (even_slopes dN da) c) i) j
  change fderiv ℝ (fun z : Event => (even (N (z 0)) (a (z 0)) + s • H z) i j) e (Pi.single c 1) = evk (N (e 0)) (a (e 0)) (deriv N (e 0)) (deriv a (e 0)) c i j + s * slopes H e c i j
  rw [h3, ← h4, h1.fderiv]; rfl

/-- the first variation of the whole action under a change of all ten parts of the metric -/
lemma metric_start (hy : ∀ t ∈ T, y t = 0) (hk : ∀ t ∈ T, kap t = 0) {H : Event → Tab} (hs : ∀ e, (H e).IsSymm) (hb : ∀ i j, Bump T fun e => H e i j) :
    HasDerivAt (fun s : ℝ => change w (spread M m f) (uniform k N a y nu kap mu) { uniform k N a y nu kap mu with g := fun e => (uniform k N a y nu kap mu).g e + s • H e })
      (∫ e, (E0 w (∑ j, M j) N a (e 0) * H e 0 0 + E1 w (∑ j, M j) N a (e 0) * (H e 1 1 + H e 2 2 + H e 3 3))) 0 := by
  let A := ∑ j, M j
  let K : Set Event := ⋃ i, ⋃ j, tsupport fun e => H e i j
  have hK : IsCompact K := isCompact_iUnion fun i => isCompact_iUnion fun j => (hb i j).2.1
  have hKT : ∀ e ∈ K, e 0 ∈ T := fun e he => by
    obtain ⟨i, j, h⟩ : ∃ i j, e ∈ tsupport fun e => H e i j := by simpa [K] using he
    exact (hb i j).2.2 e h
  have nK : ∀ e ∉ K, ∀ i j, e ∉ tsupport fun e => H e i j := fun e he i j h => he (mem_iUnion.2 ⟨i, mem_iUnion.2 ⟨j, h⟩⟩)
  have zH : ∀ e ∉ K, H e = 0 := fun e he => by ext i j; exact image_eq_zero_of_notMem_tsupport (f := fun e => H e i j) (nK e he i j)
  have zD : ∀ e ∉ K, ∀ c i j, D c (fun z => H z i j) e = 0 := fun e he c i j =>
    image_eq_zero_of_notMem_tsupport fun z => nK e he i j (tsupport_fderiv_apply_subset ℝ _ z)
  have dH : ∀ i j, Differentiable ℝ fun e => H e i j := fun i j => (hb i j).1.differentiable (by simp)
  have cD : ∀ c i j, Continuous (fun e => D c (fun z => H z i j) e) := fun c i j => ((hb i j).1.continuous_fderiv (by simp)).clm_apply continuous_const
  obtain ⟨c1, c2, c3, c4, -⟩ := cont_all hF
  obtain ⟨k0, k1, ka, kc⟩ := E_cont (w := w) (A := A) hF
  have tc : ∀ {φ : ℝ → ℝ}, ContinuousOn φ T → ContinuousOn (fun e : Event => φ (e 0)) K := fun h => h.comp (continuous_apply 0).continuousOn hKT
  let q : Event → QQ := fun e => (fun i j => even (N (e 0)) (a (e 0)) i j, fun c i j => evk (N (e 0)) (a (e 0)) (deriv N (e 0)) (deriv a (e 0)) c i j, fun i j => H e i j, fun c i j => slopes H e c i j)
  have cq : ContinuousOn q K := by
    refine ContinuousOn.prodMk ?_ (ContinuousOn.prodMk ?_ (ContinuousOn.prodMk ?_ ?_))
    · refine continuousOn_pi.2 fun i => continuousOn_pi.2 fun j => ?_
      simp only [ev_apply]
      by_cases h : i = j
      · simp only [h, ite_true]; fin_cases j
        · exact ((tc c1).pow 2).neg
        all_goals exact (tc c2).pow 2
      · simp only [h, ite_false]; exact continuousOn_const
    · refine continuousOn_pi.2 fun c => continuousOn_pi.2 fun i => continuousOn_pi.2 fun j => ?_
      simp only [evk]
      by_cases h : c = 0 ∧ i = j
      · simp only [h, and_self, ite_true]; fin_cases j
        · exact ((continuousOn_const.mul (tc c1)).mul (tc c3)).neg
        all_goals exact (continuousOn_const.mul (tc c2)).mul (tc c4)
      · simp only [h, ite_false]; exact continuousOn_const
    · exact continuousOn_pi.2 fun i => continuousOn_pi.2 fun j => (hb i j).1.continuous.continuousOn
    · exact continuousOn_pi.2 fun c => continuousOn_pi.2 fun i => continuousOn_pi.2 fun j => (cD c i j).continuousOn
  have gq : ∀ (s : ℝ) e, gz (s, q e) = even (N (e 0)) (a (e 0)) + s • H e := fun s e => rfl
  have kq : ∀ (s : ℝ) e, kz (s, q e) = evk (N (e 0)) (a (e 0)) (deriv N (e 0)) (deriv a (e 0)) + s • slopes H e := fun s e => rfl
  let S : Event → ℝ := fun e => H e 1 1 + H e 2 2 + H e 3 3
  let cc : Event → ℝ := fun e => E0 w A N a (e 0) * H e 0 0 + Ea w N a (e 0) * S e + Eb w N a (e 0) * (slopes H e 0 1 1 + slopes H e 0 2 2 + slopes H e 0 3 3)
    + Ec w N a (e 0) * (slopes H e 1 0 1 + slopes H e 2 0 2 + slopes H e 3 0 3)
  have U : ∀ (s : ℝ) e, dens w (spread M m f) { uniform k N a y nu kap mu with g := fun e => (uniform k N a y nu kap mu).g e + s • H e } e - dens w (spread M m f) (uniform k N a y nu kap mu) e =
      dens w (spread M m f) { uniform k N a y nu kap mu with g := fun e => even (N (e 0)) (a (e 0)) + s • H e } e
      - dens w (spread M m f) { uniform k N a y nu kap mu with g := fun e => even (N (e 0)) (a (e 0)) + (0 : ℝ) • H e } e := fun s e => by
    have : (uniform k N a y nu kap mu) = { uniform k N a y nu kap mu with g := fun e => even (N (e 0)) (a (e 0)) + (0 : ℝ) • H e } := by
      simp only [zero_smul, add_zero]; rfl
    conv_lhs => rw [show dens w (spread M m f) (uniform k N a y nu kap mu) e = dens w (spread M m f) { uniform k N a y nu kap mu with g := fun e => even (N (e 0)) (a (e 0)) + (0 : ℝ) • H e } e from by rw [← this]]
    rfl
  have at_e : ∀ (s : ℝ) e, e 0 ∈ T → dens w (spread M m f) { uniform k N a y nu kap mu with g := fun e => even (N (e 0)) (a (e 0)) + s • H e } e = grav w A (gz (s, q e)) (kz (s, q e)) := fun s e he => by
    rw [dens_rest _ rfl]
    simp only [uniform, along_zero, len_zero, Par.W_zero, hy _ he, hk _ he, vary_slopes hF dH he s, gq, kq, grav]
    ring
  have key := under (μ := volume) (G := fun z => grav w A (gz z) (kz z)) (q := q) hK
    (f := fun s e => dens w (spread M m f) { uniform k N a y nu kap mu with g := fun e => (uniform k N a y nu kap mu).g e + s • H e } e - dens w (spread M m f) (uniform k N a y nu kap mu) e)
    (c := cc) cq
    (fun e he => by
      have pN := hF.N0 _ (hKT e he)
      have pa := hF.a0 _ (hKT e he)
      have z : gz (0, q e) = even (N (e 0)) (a (e 0)) := by rw [gq, zero_smul, add_zero]
      refine grav_cd w A (by rw [z]; exact even_neg pN pa) (by rw [z]; exact even_i00 pN pa) ?_
      rw [z]; simp only [ev_apply, ite_true, Matrix.cons_val_zero]; linarith [pow_pos pN 2])
    (fun s e he => by rw [U s e, at_e s e (hKT e he), at_e 0 e (hKT e he)])
    (fun s e he => by
      have o : (fun z => (uniform k N a y nu kap mu).g z + s • H z) =ᶠ[𝓝 e] (uniform k N a y nu kap mu).g := by
        filter_upwards [hK.isClosed.isOpen_compl.mem_nhds he] with z hz; rw [zH z hz, smul_zero, add_zero]
      have o' : slopes (fun z => (uniform k N a y nu kap mu).g z + s • H z) e = slopes (uniform k N a y nu kap mu).g e := by
        funext c i j; unfold slopes D
        have : (fun z => ((uniform k N a y nu kap mu).g z + s • H z) i j) =ᶠ[𝓝 e] fun z => (uniform k N a y nu kap mu).g z i j := o.mono fun z hz => by simp only [hz]
        rw [this.fderiv_eq]
      rw [dens_rest _ rfl, dens_rest _ rfl]
      simp only [o', zH e he, smul_zero, add_zero]
      ring)
    (fun e he => by
      have pN := hF.N0 _ (hKT e he)
      have pa := hF.a0 _ (hKT e he)
      have h1 : ∀ i j, H e i j = H e j i := fun i j => (hs e).apply j i
      have h2 : ∀ c i j, slopes H e c i j = slopes H e c j i := fun c i j => by unfold slopes D; congr 3; funext z; exact (hs z).apply j i
      have g := grav_line w A pN pa (n' := deriv N (e 0)) (r' := deriv a (e 0)) h1 h2
      simp only [gq, kq]
      refine g.congr_deriv ?_
      simp only [cc, E0, Ea, Eb, Ec, rate, S])
  refine key.congr_deriv ?_
  rw [setIntegral_eq_integral_of_forall_compl_eq_zero fun e he => by simp only [cc, S, zH e he, slopes, zD e he]; simp]
  -- by parts
  have sS : ContDiff ℝ ∞ S := ((hb 1 1).1.add (hb 2 2).1).add (hb 3 3).1
  have zS : ∀ e ∉ K, S e = 0 := fun e he => by simp [S, zH e he]
  let Φ : Event → ℝ := fun e => Eb w N a (e 0) * S e
  have cEb : ∀ t ∈ T, ContDiffAt ℝ 1 (Eb w N a) t := fun t ht => contDiffAt_const.mul ((cd_deriv (hF.a2 t ht)).div (hF.N1 t ht) (hF.N0 t ht).ne')
  obtain ⟨p1, p2⟩ := glue (f := Φ) (n := 1) (U := {e : Event | e 0 ∈ T}) hK hKT (fun e he => (time_cd (cEb _ he)).mul (sS.of_le (by simp)).contDiffAt) (fun e he => by simp [Φ, zS e he])
  have pΦ : Integrable (fun e => D 0 Φ e) ∧ ∫ e, D 0 Φ e = 0 := no_net (μ := volume) p1 p2 (Pi.single 0 1)
  have dS : ∀ e, D 0 S e = slopes H e 0 1 1 + slopes H e 0 2 2 + slopes H e 0 3 3 := fun e => by
    have := (((dH 1 1 e).hasFDerivAt.fun_add (dH 2 2 e).hasFDerivAt).fun_add (dH 3 3 e).hasFDerivAt).fderiv
    unfold slopes D; rw [show S = fun e => H e 1 1 + H e 2 2 + H e 3 3 from rfl, this]; rfl
  have dΦ : ∀ e, D 0 Φ e = (Ea w N a (e 0) - E1 w A N a (e 0)) * S e + Eb w N a (e 0) * (slopes H e 0 1 1 + slopes H e 0 2 2 + slopes H e 0 3 3) := fun e => by
    by_cases he : e ∈ K
    · have d := Eb_deriv (w := w) (A := A) hF (hKT e he)
      have := D_mul (time_at d).differentiableAt ((sS.differentiable (by simp)) e) 0
      rw [show D 0 Φ e = _ from this, timeD d, dS]; ring
    · have o : Φ =ᶠ[𝓝 e] fun _ => 0 := by
        filter_upwards [hK.isClosed.isOpen_compl.mem_nhds he] with z hz; simp only [Φ, zS z hz, mul_zero]
      have : D 0 Φ e = 0 := by unfold D; rw [o.fderiv_eq]; simp
      rw [this, zS e he, ← dS]
      have : D 0 S e = 0 := by rw [dS]; simp only [slopes, zD e he, add_zero]
      rw [this]; ring
  have j1 : Integrable (fun e => Ec w N a (e 0) * D 1 (fun z => H z 0 1) e) ∧ ∫ e, Ec w N a (e 0) * D 1 (fun z => H z 0 1) e = 0 := no_side kc (hb 0 1) 0
  have j2 : Integrable (fun e => Ec w N a (e 0) * D 2 (fun z => H z 0 2) e) ∧ ∫ e, Ec w N a (e 0) * D 2 (fun z => H z 0 2) e = 0 := no_side kc (hb 0 2) 1
  have j3 : Integrable (fun e => Ec w N a (e 0) * D 3 (fun z => H z 0 3) e) ∧ ∫ e, Ec w N a (e 0) * D 3 (fun z => H z 0 3) e = 0 := no_side kc (hb 0 3) 2
  have i0 := slab_int k0 (φ := fun e => H e 0 0) hK hKT (hb 0 0).1.continuous (fun e he => by simp [zH e he])
  have i1 := slab_int k1 (φ := S) hK hKT sS.continuous zS
  have e1 : ∀ e, cc e = (E0 w A N a (e 0) * H e 0 0 + E1 w A N a (e 0) * S e) + (D 0 Φ e + (Ec w N a (e 0) * D 1 (fun z => H z 0 1) e + Ec w N a (e 0) * D 2 (fun z => H z 0 2) e
      + Ec w N a (e 0) * D 3 (fun z => H z 0 3) e)) := fun e => by
    rw [dΦ]; simp only [cc, slopes]; ring
  have I1 : Integrable fun e => E0 w A N a (e 0) * H e 0 0 + E1 w A N a (e 0) * S e := i0.add i1
  have I3 : Integrable fun e => Ec w N a (e 0) * D 1 (fun z => H z 0 1) e + Ec w N a (e 0) * D 2 (fun z => H z 0 2) e := j1.1.add j2.1
  have I4 : Integrable fun e => Ec w N a (e 0) * D 1 (fun z => H z 0 1) e + Ec w N a (e 0) * D 2 (fun z => H z 0 2) e + Ec w N a (e 0) * D 3 (fun z => H z 0 3) e := I3.add j3.1
  have I5 : Integrable fun e => D 0 Φ e + (Ec w N a (e 0) * D 1 (fun z => H z 0 1) e + Ec w N a (e 0) * D 2 (fun z => H z 0 2) e + Ec w N a (e 0) * D 3 (fun z => H z 0 3) e) := pΦ.1.add I4
  simp only [e1]
  rw [integral_add I1 I5, integral_add pΦ.1 I4, integral_add I3 j3.1, integral_add j1.1 j2.1,
    pΦ.2, j1.2, j2.2, j3.2]
  simp only [add_zero]; rfl

end

theorem x4 : X4 := by
  intro k w M m f T N a y nu kap mu hT hF hy hnu hkap hmu
  have G := w.c.hG
  have pi := Real.pi_pos
  have v : ∀ t ∈ T, 0 < N t * a t ^ 3 := fun t ht => mul_pos (hF.N0 t ht) (pow_pos (hF.a0 t ht) 3)
  constructor
  · intro S
    have y0 : ∀ t ∈ T, y t = 0 := fun t ht => (mul_eq_zero.1 ((vary_nu hT hF hy).1 S.nu t ht)).resolve_left (v t ht).ne'
    have k0 : ∀ t ∈ T, kap t = 0 := fun t ht => (mul_eq_zero.1 ((vary_mu hT hF hkap).1 S.mu t ht)).resolve_left (v t ht).ne'
    obtain ⟨c0, c1, -, -⟩ := E_cont (w := w) (A := ∑ j, M j) hF
    have e0 : ∀ t ∈ T, E0 w (∑ j, M j) N a t = 0 := found hT c0 fun g hg => by
      let H : Event → Tab := fun e => Matrix.of fun i j => g e * (if i = 0 ∧ j = 0 then 1 else 0)
      have h1 : ∀ e, (H e).IsSymm := fun e => by ext i j; simp only [H, Matrix.transpose_apply, Matrix.of_apply, and_comm]
      have h2 : ∀ i j, Bump T fun e => H e i j := fun i j => bump_mul hg _
      have := (metric_start hF y0 k0 h1 h2).unique (S.metric H h1 h2)
      rw [← this]; refine integral_congr_ae (ae_of_all _ fun e => ?_); simp [H]
    have e1 : ∀ t ∈ T, E1 w (∑ j, M j) N a t = 0 := found hT c1 fun g hg => by
      let H : Event → Tab := fun e => Matrix.of fun i j => g e * (if i = 1 ∧ j = 1 then 1 else 0)
      have h1 : ∀ e, (H e).IsSymm := fun e => by ext i j; simp only [H, Matrix.transpose_apply, Matrix.of_apply, and_comm]
      have h2 : ∀ i j, Bump T fun e => H e i j := fun i j => bump_mul hg _
      have := (metric_start hF y0 k0 h1 h2).unique (S.metric H h1 h2)
      rw [← this]; refine integral_congr_ae (ae_of_all _ fun e => ?_); simp [H]
    have f1 : ∀ t ∈ T, (1 + 3 * w.lam / 2) * rate N a t ^ 2 - (8 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) + w.Lam) / 3 = 0 := fun t ht => by
      have p : 0 < 3 * a t ^ 3 / (16 * Real.pi * w.c.G * N t) := by have := hF.a0 t ht; have := hF.N0 t ht; positivity
      exact (mul_eq_zero.1 (e0 t ht)).resolve_left (neg_ne_zero.2 p.ne')
    refine ⟨y0, k0, fun t ht => ?_, fun t ht => ?_, fun t ht => by linarith [f1 t ht], fun t ht => ?_⟩
    · have := (vary_y hT hF hnu).1 S.y t ht
      have pa := hF.a0 t ht
      have pN := hF.N0 t ht
      rw [eq_div_iff (pow_pos pa 3).ne']
      exact mul_left_cancel₀ pN.ne' (by linarith)
    · have := (vary_kap hT hF hmu).1 S.kap t ht
      have pa := hF.a0 t ht
      have pN := hF.N0 t ht
      rw [eq_div_iff (pow_pos pa 3).ne']
      exact mul_left_cancel₀ pN.ne' (by linarith)
    · have p : 0 < N t * a t / (16 * Real.pi * w.c.G) := by have := hF.a0 t ht; have := hF.N0 t ht; positivity
      have := (mul_eq_zero.1 (e1 t ht)).resolve_left p.ne'
      rw [f1 t ht] at this; linarith
  · intro E
    refine ⟨fun H h1 h2 => ?_, (vary_y hT hF hnu).2 fun t ht => ?_, (vary_nu hT hF hy).2 fun t ht => by rw [E.y t ht, mul_zero], (vary_kap hT hF hmu).2 fun t ht => ?_,
      (vary_mu hT hF hkap).2 fun t ht => by rw [E.kap t ht, mul_zero], fun V hV => vary_P hF hV, fun V _ => vary_Q V, fun V _ => vary_Z V, fun V _ => vary_Xi V, fun j V hV => vary_v hF j hV⟩
    · refine (metric_start hF E.y E.kap h1 h2).congr_deriv (integral_eq_zero_of_ae (ae_of_all _ fun e => ?_))
      change _ = (0 : ℝ)
      by_cases he : e 0 ∈ T
      · have a1 := E.first _ he
        have a2 := E.second _ he
        have b0 : E0 w (∑ j, M j) N a (e 0) = 0 := by unfold E0; rw [a1]; ring
        have b1 : E1 w (∑ j, M j) N a (e 0) = 0 := by unfold E1; rw [a1, a2]; ring
        simp only [b0, b1]; ring
      · have z : ∀ i j, H e i j = 0 := fun i j => bump_zero (h2 i j) he
        simp only [z]; ring
    · have pa := hF.a0 t ht
      rw [E.nu t ht]; field_simp; ring
    · have pa := hF.a0 t ht
      rw [E.mu t ht]; field_simp; ring

theorem x6 : X6 := by
  intro k w M m f hk hL hA
  have G := w.c.hG
  constructor
  · have hF := size_fine (w := w) hk hL hA
    have ca : ContinuousOn (size w (∑ j, M j)) (Ioi 0) := fun t ht => (hF.a2 t ht).continuousAt.continuousWithinAt
    have c3 : ∀ c : ℝ, ContinuousOn (fun t => c / size w (∑ j, M j) t ^ 3) (Ioi 0) := fun c => continuousOn_const.div (ca.pow 3) fun t ht => (pow_pos (hF.a0 t ht) 3).ne'
    refine (x4 k w M m f (Ioi 0) _ _ _ _ _ _ isOpen_Ioi hF continuousOn_const (c3 _) continuousOn_const (c3 _)).2 ⟨fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl,
      fun t ht => size_first hk hL hA ht, fun t ht => ?_⟩
    have e : ∀ t ∈ Ioi (0 : ℝ), (1 + 3 * w.lam / 2) * rate (fun _ => 1) (size w (∑ j, M j)) t ^ 2 = (8 * Real.pi * (w.c.G * (∑ j, M j) / size w (∑ j, M j) t ^ 3) + w.Lam) / 3 := fun t ht => by
      rw [size_first hk hL hA ht]; ring
    have up : deriv (size w (∑ j, M j)) t ≠ 0 := by
      rw [(size_deriv hk hL ht).deriv]
      have := size_pos hk hL hA ht
      have := tempo_pos hk hL
      have := sinh_pos hk hL ht
      have := Real.cosh_pos (3 / 2 * tempo w * t)
      positivity
    rw [second_of isOpen_Ioi hF e ht up]; ring
  · intro t0 t1 a y nu kap mu h01 hF hy hnu hkap hmu up S
    exact size_only hk hL hA h01 hF up ((x4 k w M m f _ _ _ _ _ _ _ isOpen_Ioo hF hy hnu hkap hmu).1 S).first

end LCC3
