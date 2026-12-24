import LCC3_Tools
/-! X7: one bit in uniform space. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC3
open LCC1 LCC2

lemma even_apply (N a : ℝ) (i j : Fin 4) : even N a i j = if i = j then ![-N ^ 2, a ^ 2, a ^ 2, a ^ 2] i else 0 := by simp [even, Matrix.diagonal]

lemma norm3' (u : Space) : ‖u‖ ^ 2 = u 0 ^ 2 + u 1 ^ 2 + u 2 ^ 2 := by
  rw [EuclideanSpace.norm_sq_eq]; simp [Fin.sum_univ_three]

/-- minus g(V,V) for a bit in uniform space -/
lemma pair_step (N a : ℝ) (X : ℝ → Space) (t : ℝ) : -pair (even N a) (step X t) (step X t) = N ^ 2 - a ^ 2 * ‖deriv X t‖ ^ 2 := by
  have w0 : step X t 0 = 1 := rfl
  have w1 : step X t 1 = deriv X t 0 := rfl
  have w2 : step X t 2 = deriv X t 1 := rfl
  have w3 : step X t 3 = deriv X t 2 := rfl
  simp only [pair, even_apply, Fin.sum_univ_four, w0, w1, w2, w3, norm3']
  simp
  ring

/-- the action of the bit: numbers N, a, the speed x and its change v -/
noncomputable def bitG (M : ℝ) (z : ℝ × (ℝ × ℝ × Space × Space)) : ℝ := M * √(z.2.1 ^ 2 - z.2.2.1 ^ 2 * ‖z.2.2.2.1 + z.1 • z.2.2.2.2‖ ^ 2)

section
variable {M m f t0 t1 : ℝ} {N a y kap : ℝ → ℝ} {X : ℝ → Space}

/-- what stays the same -/
noncomputable def own (N a : ℝ → ℝ) (X : ℝ → Space) (t : ℝ) : Space := (a t ^ 2 / √(N t ^ 2 - a t ^ 2 * ‖deriv X t‖ ^ 2)) • deriv X t

variable (hF : Fine (Ioo t0 t1) N a) (hX : ContDiffOn ℝ 2 X (Ioo t0 t1)) (sl : ∀ t ∈ Ioo t0 t1, a t * ‖deriv X t‖ < N t)
include hF sl
lemma room {t : ℝ} (ht : t ∈ Ioo t0 t1) : 0 < N t ^ 2 - a t ^ 2 * ‖deriv X t‖ ^ 2 := by
  have h1 := sl t ht
  have h2 : 0 ≤ a t * ‖deriv X t‖ := mul_nonneg (hF.a0 t ht).le (norm_nonneg _)
  have := mul_self_lt_mul_self h2 h1
  nlinarith
include hX

omit hF sl in
lemma X_at {t : ℝ} (ht : t ∈ Ioo t0 t1) : ContDiffAt ℝ 2 X t := hX.contDiffAt (isOpen_Ioo.mem_nhds ht)

lemma own_c1 {t : ℝ} (ht : t ∈ Ioo t0 t1) : ContDiffAt ℝ 1 (own N a X) t := by
  have p := room hF sl ht
  have dX := cd_deriv (X_at hX ht)
  have a1 := (hF.a2 t ht).of_le (m := 1) (by norm_num)
  exact ((a1.pow 2).div ((((hF.N1 t ht).pow 2).sub ((a1.pow 2).mul (dX.norm_sq ℝ))).sqrt p.ne') (Real.sqrt_pos.2 p).ne').smul dX

lemma bit_start {V : ℝ → Space} (hV : ContDiff ℝ ∞ V) (hc : HasCompactSupport V) (hs : tsupport V ⊆ Ioo t0 t1) :
    HasDerivAt (fun s : ℝ => ∫ t in Ioo t0 t1, (bit M m f (even (N t) (a t)) (y t) (kap t) (step (fun t => X t + s • V t) t) - bit M m f (even (N t) (a t)) (y t) (kap t) (step X t)))
      (∫ t in tsupport V, -(M * ⟪own N a X t, deriv V t⟫)) 0 := by
  have hK : IsCompact (tsupport V) := hc
  have dV : ∀ t, HasDerivAt V (deriv V t) t := fun t => ((hV.differentiable (by simp)) t).hasDerivAt
  have cdV : Continuous (deriv V) := hV.continuous_deriv (by simp)
  have zV : ∀ t ∉ tsupport V, deriv V t = 0 := fun t ht => image_eq_zero_of_notMem_tsupport fun z => ht (tsupport_deriv_subset (𝕜 := ℝ) z)
  have dXV : ∀ t ∈ Ioo t0 t1, ∀ s : ℝ, deriv (fun t => X t + s • V t) t = deriv X t + s • deriv V t := fun t ht s => by
    have h1 := ((X_at hX ht).differentiableAt (by norm_num)).hasDerivAt
    have h2 : HasDerivAt (fun t => s • V t) (s • deriv V t) t := (dV t).const_smul s
    exact (h1.add h2).deriv
  let q : ℝ → ℝ × ℝ × Space × Space := fun t => (N t, a t, deriv X t, deriv V t)
  have b : ∀ t ∈ Ioo t0 t1, ∀ s : ℝ, bit M m f (even (N t) (a t)) (y t) (kap t) (step (fun t => X t + s • V t) t) - bit M m f (even (N t) (a t)) (y t) (kap t) (step X t)
      = bitG M (s, q t) - bitG M (0, q t) := fun t ht s => by
    simp only [bit, pair_step, bitG, q, dXV t ht s, zero_smul, add_zero]; ring
  have key := under (μ := volume) (G := bitG M) (q := q) hK (f := fun s t => (Ioo t0 t1).indicator (fun t => bit M m f (even (N t) (a t)) (y t) (kap t) (step (fun t => X t + s • V t) t) - bit M m f (even (N t) (a t)) (y t) (kap t) (step X t)) t)
    (c := fun t => -(M * ⟪own N a X t, deriv V t⟫))
    (fun t ht => ((hF.N1 t (hs ht)).continuousAt.prodMk ((hF.a2 t (hs ht)).continuousAt.prodMk ((cd_deriv (X_at hX (hs ht))).continuousAt.prodMk cdV.continuousAt))).continuousWithinAt)
    (fun t ht => by
      have p := room hF sl (hs ht)
      refine contDiffAt_const.mul (ContDiffAt.sqrt ?_ (by simpa [q] using p.ne'))
      have l : ContDiff ℝ 1 fun z : ℝ × (ℝ × ℝ × Space × Space) => z.2.2.2.1 + z.1 • z.2.2.2.2 := by fun_prop
      have l' := l.norm_sq ℝ
      have : ContDiff ℝ 1 fun z : ℝ × (ℝ × ℝ × Space × Space) => z.2.1 ^ 2 - z.2.2.1 ^ 2 * ‖z.2.2.2.1 + z.1 • z.2.2.2.2‖ ^ 2 := by fun_prop
      exact this.contDiffAt)
    (fun s t ht => by simp only [indicator_of_mem (hs ht)]; exact b t (hs ht) s)
    (fun s t ht => by
      by_cases h : t ∈ Ioo t0 t1
      · simp only [indicator_of_mem h]; rw [b t h s]; simp [bitG, q, zV t ht]
      · simp only [indicator_of_notMem h])
    (fun t ht => by
      have p := room hF sl (hs ht)
      have l : HasDerivAt (fun s : ℝ => deriv X t + s • deriv V t) (deriv V t) 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (deriv V t)).const_add (deriv X t)
      have d := (((l.norm_sq.const_mul (a t ^ 2)).const_sub (N t ^ 2)).sqrt (by simpa using p.ne')).const_mul M
      refine d.congr_deriv ?_
      simp only [zero_smul, add_zero, own, real_inner_smul_left]
      have := (Real.sqrt_pos.2 p).ne'
      field_simp)
  have e : ∀ s : ℝ, ∫ t in Ioo t0 t1, (bit M m f (even (N t) (a t)) (y t) (kap t) (step (fun t => X t + s • V t) t) - bit M m f (even (N t) (a t)) (y t) (kap t) (step X t))
      = ∫ t, (Ioo t0 t1).indicator (fun t => bit M m f (even (N t) (a t)) (y t) (kap t) (step (fun t => X t + s • V t) t) - bit M m f (even (N t) (a t)) (y t) (kap t) (step X t)) t :=
    fun s => (integral_indicator measurableSet_Ioo).symm
  simp only [e]
  exact key

/-- by parts -/
lemma own_parts {V : ℝ → Space} (hV : ContDiff ℝ ∞ V) (hc : HasCompactSupport V) (hs : tsupport V ⊆ Ioo t0 t1) :
    ∫ t in tsupport V, ⟪own N a X t, deriv V t⟫ = -∫ t, ⟪deriv (own N a X) t, V t⟫ := by
  have hK : IsCompact (tsupport V) := hc
  have zV : ∀ t ∉ tsupport V, V t = 0 := fun t ht => image_eq_zero_of_notMem_tsupport ht
  have zV' : ∀ t ∉ tsupport V, deriv V t = 0 := fun t ht => image_eq_zero_of_notMem_tsupport fun z => ht (tsupport_deriv_subset (𝕜 := ℝ) z)
  have dV : ∀ t, HasDerivAt V (deriv V t) t := fun t => ((hV.differentiable (by simp)) t).hasDerivAt
  have cdV : ContDiff ℝ 0 (deriv V) := contDiff_zero.2 (hV.continuous_deriv (by simp))
  obtain ⟨c1, s1⟩ := glue (f := fun t => ⟪own N a X t, V t⟫) (n := 1) hK hs (fun t ht => (own_c1 hF hX sl ht).inner ℝ (hV.of_le (by simp)).contDiffAt) (fun t ht => by simp [zV t ht])
  obtain ⟨c2, s2⟩ := glue (f := fun t => ⟪own N a X t, deriv V t⟫) (n := 0) hK hs (fun t ht => ((own_c1 hF hX sl ht).of_le (by simp)).inner ℝ cdV.contDiffAt) (fun t ht => by simp [zV' t ht])
  have d : ∀ t, fderiv ℝ (fun t => ⟪own N a X t, V t⟫) t 1 = ⟪own N a X t, deriv V t⟫ + ⟪deriv (own N a X) t, V t⟫ := fun t => by
    by_cases ht : t ∈ tsupport V
    · have := (((own_c1 hF hX sl (hs ht)).differentiableAt (by simp)).hasDerivAt.inner ℝ (dV t)).deriv
      exact this
    · have o : (fun t => ⟪own N a X t, V t⟫) =ᶠ[𝓝 t] fun _ => 0 := by
        filter_upwards [(isClosed_tsupport V).isOpen_compl.mem_nhds ht] with z hz; rw [zV z hz, inner_zero_right]
      rw [o.fderiv_eq, zV t ht, zV' t ht]; simp
  obtain ⟨i1, z1⟩ := no_net (μ := volume) c1 s1 1
  have i2 := c2.continuous.integrable_of_hasCompactSupport (μ := volume) s2
  have i3 : Integrable fun t => ⟪deriv (own N a X) t, V t⟫ := (i1.sub i2).congr (ae_of_all _ fun t => by simp only [Pi.sub_apply, d]; ring)
  simp only [d] at z1
  rw [integral_add i2 i3] at z1
  rw [setIntegral_eq_integral_of_forall_compl_eq_zero fun t ht => by rw [zV' t ht, inner_zero_right]]
  linarith
end

theorem x7 : X7 := by
  intro M m f t0 t1 N a y kap X hM h01 hF hX sl
  have red : ∀ V : ℝ → Space, ContDiff ℝ ∞ V → HasCompactSupport V → tsupport V ⊆ Ioo t0 t1 →
      (HasDerivAt (fun s : ℝ => ∫ t in Ioo t0 t1, (bit M m f (even (N t) (a t)) (y t) (kap t) (step (fun t => X t + s • V t) t) - bit M m f (even (N t) (a t)) (y t) (kap t) (step X t))) 0 0 ↔
        ∫ t, ⟪deriv (own N a X) t, V t⟫ = 0) := fun V h1 h2 h3 => by
    have k := bit_start (M := M) (m := m) (f := f) (y := y) (kap := kap) hF hX sl h1 h2 h3
    have e : ∫ t in tsupport V, -(M * ⟪own N a X t, deriv V t⟫) = M * ∫ t, ⟪deriv (own N a X) t, V t⟫ := by
      rw [integral_neg, integral_const_mul, own_parts hF hX sl h1 h2 h3]; ring
    rw [e] at k
    refine ⟨fun h => (mul_eq_zero.1 (k.unique h)).resolve_left hM.ne', fun h => ?_⟩
    rw [h, mul_zero] at k; exact k
  have cO : ContinuousOn (deriv (own N a X)) (Ioo t0 t1) := fun t ht => by
    have : ContDiffAt ℝ 0 (fun t => fderiv ℝ (own N a X) t 1) t := ((own_c1 hF hX sl ht).fderiv_right (m := 0) (by simp)).clm_apply contDiffAt_const
    exact this.continuousAt.continuousWithinAt
  have dO : ∀ t ∈ Ioo t0 t1, HasDerivAt (own N a X) (deriv (own N a X) t) t := fun t ht => ((own_c1 hF hX sl ht).differentiableAt (by simp)).hasDerivAt
  constructor
  · intro h
    have z : ∀ᵐ t, t ∈ Ioo t0 t1 → deriv (own N a X) t = 0 := by
      refine isOpen_Ioo.ae_eq_zero_of_integral_contDiff_smul_eq_zero (cO.locallyIntegrableOn measurableSet_Ioo) fun g g1 g2 g3 => ?_
      obtain ⟨c1, s1⟩ := glue (f := fun t => g t • deriv (own N a X) t) (n := 0) (C := tsupport g) g2 g3
        (fun t ht => ((g1.of_le (by simp)).contDiffAt).smul (((own_c1 hF hX sl ht).fderiv_right (m := 0) (by simp)).clm_apply contDiffAt_const))
        (fun t ht => by rw [image_eq_zero_of_notMem_tsupport ht, zero_smul])
      have hi := c1.continuous.integrable_of_hasCompactSupport (μ := volume) s1
      refine ext_inner_left ℝ fun e => ?_
      have s : tsupport (fun t => g t • e) ⊆ Ioo t0 t1 := (closure_mono fun t ht => by
        intro z; apply ht; simp only [z, zero_smul]).trans g3
      have := (red (fun t => g t • e) (g1.smul contDiff_const) g2.smul_right s).1 (h _ (g1.smul contDiff_const) g2.smul_right s)
      rw [← integral_inner hi, inner_zero_right, ← this]
      refine integral_congr_ae (ae_of_all _ fun t => ?_)
      simp only [real_inner_smul_right, real_inner_comm e]
    have z' : deriv (own N a X) =ᵐ[volume.restrict (Ioo t0 t1)] fun _ => 0 := (ae_restrict_iff' measurableSet_Ioo).2 z
    have z2 := Measure.eqOn_open_of_ae_eq z' isOpen_Ioo cO continuousOn_const
    refine ⟨own N a X ((t0 + t1) / 2), fun t ht => ?_⟩
    exact isOpen_Ioo.is_const_of_deriv_eq_zero isPreconnected_Ioo (fun s hs => (dO s hs).differentiableAt.differentiableWithinAt) z2 ht ⟨by linarith, by linarith⟩
  · rintro ⟨p, hp⟩ V h1 h2 h3
    rw [red V h1 h2 h3]
    refine integral_eq_zero_of_ae (ae_of_all _ fun t => ?_)
    by_cases ht : t ∈ Ioo t0 t1
    · have : own N a X =ᶠ[𝓝 t] fun _ => p := by filter_upwards [isOpen_Ioo.mem_nhds ht] with s hs using hp s hs
      simp [this.deriv_eq]
    · simp [image_eq_zero_of_notMem_tsupport fun z => ht (h3 z)]

end LCC3
