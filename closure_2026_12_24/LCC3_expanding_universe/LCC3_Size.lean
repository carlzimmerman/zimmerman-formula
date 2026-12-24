import LCC3_Tools
/-! X5, and the size of a universe of cold matter and Lambda: it solves the first equation, and nothing else that grows does. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC3
open LCC1 LCC2

section
variable {T : Set ℝ} {N a : ℝ → ℝ}

lemma Fine.da (h : Fine T N a) {t : ℝ} (ht : t ∈ T) : HasDerivAt a (deriv a t) t := ((h.a2 t ht).differentiableAt (by norm_num)).hasDerivAt
lemma Fine.dN (h : Fine T N a) {t : ℝ} (ht : t ∈ T) : HasDerivAt N (deriv N t) t := ((h.N1 t ht).differentiableAt (by norm_num)).hasDerivAt
lemma Fine.dda (h : Fine T N a) {t : ℝ} (ht : t ∈ T) : HasDerivAt (deriv a) (deriv (deriv a) t) t := ((cd_deriv (h.a2 t ht)).differentiableAt (by norm_num)).hasDerivAt

lemma Fine.drate (h : Fine T N a) {t : ℝ} (ht : t ∈ T) :
    HasDerivAt (rate N a) ((deriv (deriv a) t * (a t * N t) - deriv a t * (deriv a t * N t + a t * deriv N t)) / (a t * N t) ^ 2) t :=
  (h.dda ht).fun_div ((h.da ht).fun_mul (h.dN ht)) (mul_pos (h.a0 t ht) (h.N0 t ht)).ne'

lemma second_of {k A Lam : ℝ} (hT : IsOpen T) (h : Fine T N a) (e : ∀ t ∈ T, k * rate N a t ^ 2 = (8 * Real.pi * (A / a t ^ 3) + Lam) / 3)
    {t : ℝ} (ht : t ∈ T) (h0 : deriv a t ≠ 0) : k * (deriv (rate N a) t / N t) = -(4 * Real.pi * (A / a t ^ 3)) := by
  have pa := h.a0 t ht
  have pN := h.N0 t ht
  have d1 := (((h.drate ht).differentiableAt.hasDerivAt).fun_pow 2).const_mul k
  have d2 := ((((hasDerivAt_const t A).fun_div ((h.da ht).fun_pow 3) (pow_pos pa 3).ne').const_mul (8 * Real.pi)).add_const Lam).div_const 3
  have q := d1.unique (d2.congr_of_eventuallyEq (by filter_upwards [hT.mem_nhds ht] with s hs using e s hs))
  have r : deriv a t = rate N a t * (a t * N t) := by unfold rate; field_simp
  have r0 : rate N a t ≠ 0 := fun z => h0 (by rw [r, z, zero_mul])
  rw [r] at q
  generalize rate N a t = H at *
  generalize deriv (rate N a) t = H' at *
  have q' : H * (k * H' * a t ^ 3 + 4 * Real.pi * A * N t) = 0 := by
    simp only [zero_mul, zero_sub] at q
    field_simp at q
    push_cast at q
    have : H * (k * H' * a t ^ 3 + 4 * Real.pi * A * N t) * (a t ^ 2 * 6) = 0 := by linear_combination q
    exact (mul_eq_zero.1 this).resolve_right (by positivity)
  have := (mul_eq_zero.1 q').resolve_left r0
  field_simp; linear_combination this
end

theorem x5 : X5 := by
  refine ⟨fun lam A Lam T N a hT hF e t ht h0 => second_of hT hF e ht h0, ?_⟩
  intro k w M m f T N a y nu kap mu hF hE hk hM hL hm t0 h0 t ht Om
  have p := pow_pos (hF.a0 t ht) 3
  have p0 := pow_pos (hF.a0 t0 h0) 3
  have G := w.c.hG
  have pi := Real.pi_pos
  have e := hE.first t ht
  have e0 := hE.first t0 h0
  have mm : mu t / mu t0 = a t0 ^ 3 / a t ^ 3 := by rw [hE.mu t ht, hE.mu t0 h0]; field_simp
  simp only [Om]
  rw [mm]
  generalize a t ^ 3 = x at *
  generalize a t0 ^ 3 = x0 at *
  generalize ∑ j, M j = A at *
  generalize rate N a t ^ 2 = H at *
  generalize rate N a t0 ^ 2 = H0 at *
  have D : 0 < 8 * Real.pi * w.c.G * (A / x0) + w.Lam := by positivity
  have h1 : H0 = (8 * Real.pi * w.c.G * (A / x0) + w.Lam) / 3 / (1 + 3 * w.lam / 2) := by rw [eq_div_iff hk.ne']; linarith
  have h2 : H = (8 * Real.pi * w.c.G * (A / x) + w.Lam) / 3 / (1 + 3 * w.lam / 2) := by rw [eq_div_iff hk.ne']; linarith
  have h3 : H / H0 = (8 * Real.pi * w.c.G * (A / x) + w.Lam) / (8 * Real.pi * w.c.G * (A / x0) + w.Lam) := by
    rw [h1, h2]; generalize 1 + 3 * w.lam / 2 = k' at *; field_simp
  rw [h3]
  have s : 8 * Real.pi * w.c.G * (A / x) = 8 * Real.pi * w.c.G * (A / x0) * (x0 / x) := by field_simp
  rw [s]
  generalize 8 * Real.pi * w.c.G * (A / x0) = B at *
  field_simp; ring

/-! ### the history -/
section history
variable {w : Law} {A : ℝ} (hk : 0 < 1 + 3 * w.lam / 2) (hL : 0 < w.Lam) (hA : 0 < A)

noncomputable def tempo (w : Law) : ℝ := √(w.Lam / (3 * (1 + 3 * w.lam / 2)))
include hk hL
lemma tempo_pos : 0 < tempo w := Real.sqrt_pos.2 (by positivity)
lemma tempo_sq : (1 + 3 * w.lam / 2) * tempo w ^ 2 = w.Lam / 3 := by
  unfold tempo; rw [Real.sq_sqrt (by positivity)]; generalize 1 + 3 * w.lam / 2 = k' at *; field_simp
lemma sinh_pos {t : ℝ} (ht : 0 < t) : 0 < Real.sinh (3 / 2 * tempo w * t) := Real.sinh_pos_iff.2 (by have := tempo_pos hk hL; positivity)
include hA
lemma size_pos {t : ℝ} (ht : 0 < t) : 0 < size w A t := by
  have G := w.c.hG
  exact mul_pos (Real.rpow_pos_of_pos (by positivity) _) (Real.rpow_pos_of_pos (sinh_pos hk hL ht) _)

lemma size_cube {t : ℝ} (ht : 0 < t) : size w A t ^ 3 = 8 * Real.pi * w.c.G * A / w.Lam * Real.sinh (3 / 2 * tempo w * t) ^ 2 := by
  have G := w.c.hG
  have c0 : 0 < 8 * Real.pi * w.c.G * A / w.Lam := by positivity
  have s := sinh_pos hk hL ht
  change ((8 * Real.pi * w.c.G * A / w.Lam) ^ (1 / 3 : ℝ) * Real.sinh (3 / 2 * tempo w * t) ^ (2 / 3 : ℝ)) ^ 3 = _
  rw [mul_pow]
  congr 1
  · rw [← Real.rpow_natCast, ← Real.rpow_mul c0.le]; norm_num
  · rw [← Real.rpow_natCast, ← Real.rpow_mul s.le, ← Real.rpow_natCast]; norm_num

omit hA in
lemma size_deriv {t : ℝ} (ht : 0 < t) :
    HasDerivAt (size w A) (size w A t * (tempo w * (Real.cosh (3 / 2 * tempo w * t) / Real.sinh (3 / 2 * tempo w * t)))) t := by
  have s := sinh_pos hk hL ht
  have l : HasDerivAt (fun t : ℝ => 3 / 2 * tempo w * t) (3 / 2 * tempo w) t := by simpa using (hasDerivAt_id t).const_mul (3 / 2 * tempo w)
  have d := ((l.sinh).rpow_const (p := 2 / 3) (Or.inl s.ne')).const_mul ((8 * Real.pi * w.c.G * A / w.Lam) ^ (1 / 3 : ℝ))
  refine d.congr_deriv ?_
  rw [Real.rpow_sub_one s.ne']
  change _ = (8 * Real.pi * w.c.G * A / w.Lam) ^ (1 / 3 : ℝ) * Real.sinh (3 / 2 * tempo w * t) ^ (2 / 3 : ℝ) * _
  field_simp

lemma size_fine : Fine (Ioi 0) (fun _ => 1) (size w A) where
  N1 _ _ := contDiffAt_const
  a2 t ht := by
    have s := sinh_pos hk hL ht
    have l : ContDiffAt ℝ 2 (fun t : ℝ => Real.sinh (3 / 2 * tempo w * t)) t := (contDiffAt_const.mul contDiffAt_id).sinh
    exact contDiffAt_const.mul (l.rpow_const_of_ne s.ne')
  N0 _ _ := one_pos
  a0 _ ht := size_pos hk hL hA ht

lemma size_first {t : ℝ} (ht : 0 < t) : (1 + 3 * w.lam / 2) * rate (fun _ => 1) (size w A) t ^ 2 = (8 * Real.pi * w.c.G * (A / size w A t ^ 3) + w.Lam) / 3 := by
  have s := sinh_pos hk hL ht
  have G := w.c.hG
  have S := size_pos hk hL hA ht
  have r : rate (fun _ => 1) (size w A) t = tempo w * (Real.cosh (3 / 2 * tempo w * t) / Real.sinh (3 / 2 * tempo w * t)) := by
    unfold rate; rw [(size_deriv hk hL ht).deriv]; field_simp
  rw [r, size_cube hk hL hA ht, mul_pow, ← mul_assoc, tempo_sq hk hL, div_pow, Real.cosh_sq]
  generalize Real.sinh (3 / 2 * tempo w * t) = z at *
  field_simp; ring

/-- nothing else that grows solves the first equation -/
lemma size_only {t0 t1 : ℝ} {a : ℝ → ℝ} (h01 : t0 < t1) (hF : Fine (Ioo t0 t1) (fun _ => 1) a) (up : ∀ t ∈ Ioo t0 t1, 0 < deriv a t)
    (e : ∀ t ∈ Ioo t0 t1, (1 + 3 * w.lam / 2) * rate (fun _ => 1) a t ^ 2 = (8 * Real.pi * w.c.G * (A / a t ^ 3) + w.Lam) / 3) :
    ∃ b ≤ t0, ∀ t ∈ Ioo t0 t1, a t = size w A (t - b) := by
  have G := w.c.hG
  have sp := tempo_pos hk hL
  have sq := tempo_sq hk hL
  let c := 8 * Real.pi * w.c.G * A / w.Lam
  have c0 : 0 < c := by positivity
  let u : ℝ → ℝ := fun t => √(a t ^ 3 / c)
  let τ : ℝ → ℝ := fun t => Real.arsinh (u t) / (3 / 2 * tempo w)
  have a3 : ∀ t ∈ Ioo t0 t1, 0 < a t ^ 3 / c := fun t ht => div_pos (pow_pos (hF.a0 t ht) 3) c0
  have u0 : ∀ t ∈ Ioo t0 t1, 0 < u t := fun t ht => Real.sqrt_pos.2 (a3 t ht)
  have u2 : ∀ t ∈ Ioo t0 t1, u t ^ 2 = a t ^ 3 / c := fun t ht => Real.sq_sqrt (a3 t ht).le
  have dτ : ∀ t ∈ Ioo t0 t1, HasDerivAt (fun t => τ t - t) 0 t := fun t ht => by
    have pa := hF.a0 t ht
    have pu := u0 t ht
    have d := ((((((hF.da ht).fun_pow 3).div_const c).sqrt (a3 t ht).ne').arsinh).div_const (3 / 2 * tempo w)).fun_sub (hasDerivAt_id t)
    refine d.congr_deriv ?_
    -- a' = a tempo sqrt(1 + u^2) / u
    have q0 : 0 < √(1 + u t ^ 2) := Real.sqrt_pos.2 (by positivity)
    have da : deriv a t = a t * tempo w * (√(1 + u t ^ 2) / u t) := by
      have e1 := e t ht
      have r : rate (fun _ => 1) a t = deriv a t / a t := by simp [rate]
      rw [r] at e1
      have e2 : (deriv a t / a t) ^ 2 = (tempo w * (√(1 + u t ^ 2) / u t)) ^ 2 := by
        have e3 : (1 + 3 * w.lam / 2) * (tempo w * (√(1 + u t ^ 2) / u t)) ^ 2 = (8 * Real.pi * w.c.G * (A / a t ^ 3) + w.Lam) / 3 := by
          rw [mul_pow, ← mul_assoc, sq, div_pow, Real.sq_sqrt (by positivity), u2 t ht]
          simp only [c]; field_simp
        exact mul_left_cancel₀ hk.ne' (e1.trans e3.symm)
      have e4 := (sq_eq_sq₀ (div_pos (up t ht) pa).le (by positivity)).1 e2
      rw [div_eq_iff pa.ne'] at e4; rw [e4]; ring
    have cu : a t ^ 3 = c * u t ^ 2 := by rw [u2 t ht]; field_simp
    change (√(1 + u t ^ 2))⁻¹ • ((((3 : ℕ) : ℝ) * a t ^ (3 - 1) * deriv a t) / c / (2 * u t)) / (3 / 2 * tempo w) - 1 = 0
    rw [da]
    have : ((3 : ℕ) : ℝ) * a t ^ (3 - 1) * (a t * tempo w * (√(1 + u t ^ 2) / u t)) = 3 * a t ^ 3 * tempo w * (√(1 + u t ^ 2) / u t) := by push_cast; ring
    rw [this, cu, smul_eq_mul]
    field_simp; try ring
  let tm := (t0 + t1) / 2
  have hm : tm ∈ Ioo t0 t1 := ⟨by simp only [tm]; linarith, by simp only [tm]; linarith⟩
  let b := -(τ tm - tm)
  have cst : ∀ t ∈ Ioo t0 t1, τ t = t - b := fun t ht => by
    have := isOpen_Ioo.is_const_of_deriv_eq_zero (isPreconnected_Ioo) (fun s hs => (dτ s hs).differentiableAt.differentiableWithinAt) (fun s hs => (dτ s hs).deriv) ht hm
    simp only [b]; linarith
  have pos : ∀ t ∈ Ioo t0 t1, 0 < t - b := fun t ht => by
    rw [← cst t ht]; exact div_pos (Real.arsinh_pos_iff.2 (u0 t ht)) (by positivity)
  refine ⟨b, ?_, fun t ht => ?_⟩
  · by_contra h
    push Not at h
    have h2 : (t0 + min b t1) / 2 ∈ Ioo t0 t1 := ⟨by linarith [lt_min h h01], by linarith [min_le_right b t1]⟩
    have := pos _ h2
    linarith [min_le_left b t1]
  · have p := pos t ht
    have S := size_pos hk hL hA p
    have v : Real.sinh (3 / 2 * tempo w * (t - b)) = u t := by
      rw [← cst t ht]; simp only [τ]; rw [mul_div_cancel₀ _ (by positivity : (3 / 2 * tempo w) ≠ 0), Real.sinh_arsinh]
    have e1 : a t ^ 3 = size w A (t - b) ^ 3 := by
      rw [size_cube hk hL hA p, v, u2 t ht]; simp only [c]; field_simp
    exact (pow_left_inj₀ (hF.a0 t ht).le S.le (by norm_num)).1 e1
end history

end LCC3
