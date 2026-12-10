import SOB1.Complete

/-!
# SOB1.Bases — A1-T2: the Dirichlet sine basis phi and the mixed bases chi^(i) are Hilbert bases of L^2(Q)

* `phiB`: phi_k (all coordinates sine) is a Hilbert basis (`sigma_complete` with sigma = all sine; raw modes with a
  zero index vanish).
* `chiB i`: chi^(i)_m = c0f(m_i)(x_i) prod_{j != i} sf(m_j + 1)(x_j), with c0f(0) = 1/sqrt(L) (the constant) and
  c0f(m) = sqrt(2/L) cos(m pi t / L), is a Hilbert basis (`sigma_complete` with sigma = cosine in i, sine elsewhere).
-/

open MeasureTheory Real Set

namespace SOB1

namespace Box

variable {n : ℕ} (B : Box n)

theorem inner_toLp_left {φ : Pt n → ℝ} (hφ : Continuous φ) (f : B.L2Q) :
    inner ℝ ((B.memLp_of_continuous hφ 2).toLp φ) f = ∫ x, φ x * f x ∂B.μ := by
  rw [L2.inner_def]
  refine integral_congr_ae ?_
  filter_upwards [(B.memLp_of_continuous hφ 2).coeFn_toLp] with x h
  rw [h, inner_real]

theorem T_true (t : ℝ) : T true t = sin t := by simp [T]
theorem T_false (t : ℝ) : T false t = cos t := by simp [T]

theorem sqrt2L_ne {L : ℝ} (hL : 0 < L) : sqrt (2 / L) ≠ 0 := Real.sqrt_ne_zero'.2 (by positivity)

theorem sin_scale {L : ℝ} (hL : 0 < L) (j : ℕ) (t : ℝ) :
    sin ((j : ℝ) * (π * t / L)) = (sqrt (2 / L))⁻¹ * sf L j t := by
  unfold sf
  rw [← mul_assoc, inv_mul_cancel₀ (sqrt2L_ne hL), one_mul]
  congr 1; ring

/-- the cosine factor including the constant -/
noncomputable def c0f (L : ℝ) (m : ℕ) (t : ℝ) : ℝ := if m = 0 then 1 / sqrt L else sqrt (2 / L) * cos (m * π * t / L)

theorem cos_scale {L : ℝ} (hL : 0 < L) (j : ℕ) (hj : j ≠ 0) (t : ℝ) :
    cos ((j : ℝ) * (π * t / L)) = (sqrt (2 / L))⁻¹ * c0f L j t := by
  unfold c0f
  rw [if_neg hj, ← mul_assoc, inv_mul_cancel₀ (sqrt2L_ne hL), one_mul]
  congr 1; ring

theorem c0f_zero (L t : ℝ) : c0f L 0 t = 1 / sqrt L := by simp [c0f]

theorem c0f_pos (L : ℝ) {m : ℕ} (hm : m ≠ 0) (t : ℝ) : c0f L m t = sqrt (2 / L) * cos (m * π * t / L) := by
  simp [c0f, hm]

theorem cos_scale0 {L : ℝ} (hL : 0 < L) (t : ℝ) :
    cos (((0 : ℕ) : ℝ) * (π * t / L)) = sqrt L * c0f L 0 t := by
  rw [c0f_zero, mul_one_div_cancel (Real.sqrt_ne_zero'.2 hL)]
  simp

theorem c0f_continuous (L : ℝ) (m : ℕ) : Continuous (c0f L m) := by
  unfold c0f; split_ifs
  · exact continuous_const
  · fun_prop

theorem c0f_c0f {L : ℝ} (hL : 0 < L) (m l : ℕ) :
    ∫ t in Ioo 0 L, c0f L m t * c0f L l t = if m = l then 1 else 0 := by
  have hs : sqrt L ≠ 0 := Real.sqrt_ne_zero'.2 hL
  have hcos : ∀ j : ℕ, j ≠ 0 → ∫ t in (0:ℝ)..L, cos (j * π * t / L) = 0 := by
    intro j hj
    have := integral_cos_int hL (j : ℤ)
    rw [if_neg (by exact_mod_cast hj)] at this
    simpa using this
  rcases Nat.eq_zero_or_pos m with hm | hm <;> rcases Nat.eq_zero_or_pos l with hl | hl
  · subst hm; subst hl
    simp_rw [c0f_zero]
    rw [setInt_eq_interval hL, intervalIntegral.integral_const, smul_eq_mul, if_pos trivial, sub_zero]
    field_simp
    rw [Real.sq_sqrt hL.le]
  · subst hm
    rw [if_neg (by omega)]
    simp_rw [c0f_zero, c0f_pos L (Nat.pos_iff_ne_zero.1 hl), ← mul_assoc]
    rw [setInt_eq_interval hL, intervalIntegral.integral_const_mul, hcos l (by omega), mul_zero]
  · subst hl
    rw [if_neg (by omega)]
    simp_rw [c0f_zero, c0f_pos L (Nat.pos_iff_ne_zero.1 hm), mul_comm _ (1 / sqrt L), ← mul_assoc]
    rw [setInt_eq_interval hL, intervalIntegral.integral_const_mul, hcos m (by omega), mul_zero]
  · have e : ∀ t, c0f L m t * c0f L l t = cf L m t * cf L l t := by
      intro t; rw [c0f_pos L (Nat.pos_iff_ne_zero.1 hm), c0f_pos L (Nat.pos_iff_ne_zero.1 hl)]; rfl
    simp_rw [e]
    exact cf_cf hL m l hm hl

theorem prod_ite_eq' (k m : Mode n) :
    (∏ i, if k i = m i then (1 : ℝ) else 0) = if k = m then 1 else 0 := by
  split_ifs with h
  · subst h; simp
  · have : ∃ i, k i ≠ m i := by
      by_contra hc; push Not at hc; exact h (funext hc)
    obtain ⟨i, hi⟩ := this
    exact Finset.prod_eq_zero (Finset.mem_univ i) (ite_eq_right_iff.mpr fun h => absurd h hi)

/-- a raw mode that is a scaled product -/
theorem rawMode_orth_of_scale (σ : Fin (n + 1) → Bool) (k : Mode n) (h : Fin (n + 1) → ℝ → ℝ)
    (α : Fin (n + 1) → ℝ) (hα : ∀ j t, T (σ j) ((k j : ℝ) * (π * t / B.L j)) = α j * h j t) (f : B.L2Q)
    (hf : ∫ x, (∏ j, h j (x j)) * f x ∂B.μ = 0) : ∫ x, B.rawMode σ k x * f x ∂B.μ = 0 := by
  have e : ∀ x, B.rawMode σ k x = (∏ j, α j) * ∏ j, h j (x j) := by
    intro x; unfold rawMode th
    rw [← Finset.prod_mul_distrib]
    exact Finset.prod_congr rfl fun j _ => hα j (x j)
  simp_rw [e, mul_assoc]
  rw [integral_const_mul, hf, mul_zero]

theorem rawMode_zero (σ : Fin (n + 1) → Bool) (k : Mode n) (j : Fin (n + 1)) (hσ : σ j = true) (hk : k j = 0)
    (x : Pt n) : B.rawMode σ k x = 0 := by
  unfold rawMode
  refine Finset.prod_eq_zero (Finset.mem_univ j) ?_
  rw [hσ, hk, T_true]; simp

/-! ## phi -/

theorem phi_complete (f : B.L2Q) (h : ∀ k, inner ℝ (B.phiL k) f = 0) : f = 0 := by
  refine B.sigma_complete (fun _ => true) f fun k => ?_
  by_cases hz : ∃ j, k j = 0
  · obtain ⟨j, hj⟩ := hz
    simp [B.rawMode_zero (fun _ => true) k j rfl hj]
  · push Not at hz
    set k' : Mode n := fun j => k j - 1
    have e : ∀ j, kk k' j = k j := fun j => by have := hz j; simp only [kk, k']; omega
    refine B.rawMode_orth_of_scale _ k (fun j t => sf (B.L j) (kk k' j) t) (fun j => (sqrt (2 / B.L j))⁻¹)
      (fun j t => ?_) f ?_
    · rw [T_true, e j, sin_scale (B.L_pos j)]
    · have := h k'
      unfold phiL at this
      rw [B.inner_toLp_left (B.phi_continuous k')] at this
      exact this

/-- A1-T2a: the Dirichlet sine modes are a Hilbert basis of L^2(Q) -/
noncomputable def phiB : HilbertBasis (Mode n) ℝ B.L2Q :=
  HilbertBasis.mkOfOrthogonalEqBot B.phi_orthonormal (by
    rw [Submodule.eq_bot_iff]
    intro f hf
    exact B.phi_complete f fun k => Submodule.inner_right_of_mem_orthogonal (Submodule.subset_span (Set.mem_range_self k)) hf)

theorem phiB_coe : ⇑B.phiB = B.phiL := HilbertBasis.coe_mkOfOrthogonalEqBot _ _

/-! ## chi^(i) -/

/-- the j-th factor of chi^(i)_m -/
noncomputable def chiF (i : Fin (n + 1)) (m : Mode n) (j : Fin (n + 1)) (t : ℝ) : ℝ :=
  if j = i then c0f (B.L j) (m j) t else sf (B.L j) (m j + 1) t

/-- the mixed mode chi^(i)_m -/
noncomputable def chi (i : Fin (n + 1)) (m : Mode n) (x : Pt n) : ℝ := ∏ j, B.chiF i m j (x j)

theorem chiF_continuous (i : Fin (n + 1)) (m : Mode n) (j : Fin (n + 1)) : Continuous (B.chiF i m j) := by
  unfold chiF; split_ifs
  · exact c0f_continuous _ _
  · unfold sf; fun_prop

theorem chi_continuous (i : Fin (n + 1)) (m : Mode n) : Continuous (B.chi i m) :=
  continuous_finsetProd _ fun j _ => (B.chiF_continuous i m j).comp (continuous_apply j)

theorem chiF_int (i : Fin (n + 1)) (m l : Mode n) (j : Fin (n + 1)) :
    ∫ t in Ioo 0 (B.L j), B.chiF i m j t * B.chiF i l j t = if m j = l j then 1 else 0 := by
  unfold chiF
  by_cases h : j = i
  · simp only [if_pos h]; exact c0f_c0f (B.L_pos j) _ _
  · simp only [if_neg h]
    rw [sf_sf (B.L_pos j) _ _ (by omega) (by omega)]
    simp only [add_left_inj]

theorem chi_inner (i : Fin (n + 1)) (m l : Mode n) :
    ∫ x, B.chi i m x * B.chi i l x ∂B.μ = if m = l then 1 else 0 := by
  have e : (fun x => B.chi i m x * B.chi i l x)
      = fun x => ∏ j, (fun j t => B.chiF i m j t * B.chiF i l j t) j (x j) := by
    funext x; unfold chi; rw [← Finset.prod_mul_distrib]
  rw [e]
  refine (B.integral_prod (fun j t => B.chiF i m j t * B.chiF i l j t)).trans ?_
  rw [← prod_ite_eq']
  exact Finset.prod_congr rfl fun j _ => B.chiF_int i m l j

noncomputable def chiL (i : Fin (n + 1)) (m : Mode n) : B.L2Q :=
  (B.memLp_of_continuous (B.chi_continuous i m) 2).toLp _

theorem chi_orthonormal (i : Fin (n + 1)) : Orthonormal ℝ (B.chiL i) := by
  rw [orthonormal_iff_ite]
  intro m l
  unfold chiL
  rw [B.inner_toLp (B.chi_continuous i m) (B.chi_continuous i l)]
  simp only [inner_real]
  exact B.chi_inner i m l

theorem chi_complete (i : Fin (n + 1)) (f : B.L2Q) (h : ∀ m, inner ℝ (B.chiL i m) f = 0) : f = 0 := by
  refine B.sigma_complete (fun j => decide (j ≠ i)) f fun k => ?_
  by_cases hz : ∃ j, j ≠ i ∧ k j = 0
  · obtain ⟨j, hji, hj⟩ := hz
    have hz0 := B.rawMode_zero (fun j => decide (j ≠ i)) k j (by simp [hji]) hj
    simp only [hz0, zero_mul, integral_zero]
  · push Not at hz
    set m : Mode n := fun j => if j = i then k j else k j - 1
    refine B.rawMode_orth_of_scale _ k (B.chiF i m)
      (fun j => if j = i then (if k i = 0 then sqrt (B.L i) else (sqrt (2 / B.L i))⁻¹) else (sqrt (2 / B.L j))⁻¹)
      (fun j t => ?_) f ?_
    · by_cases hj : j = i
      · subst hj
        simp only [ne_eq, not_true_eq_false, decide_false, T_false, ↓reduceIte, chiF, m]
        by_cases hk : k j = 0
        · rw [if_pos hk, hk, cos_scale0 (B.L_pos j)]
        · rw [if_neg hk, cos_scale (B.L_pos j) _ hk]
      · have hk := hz j hj
        simp only [ne_eq, hj, not_false_eq_true, decide_true, T_true, ↓reduceIte, chiF, m]
        rw [show k j - 1 + 1 = k j by omega, sin_scale (B.L_pos j)]
    · have := h m
      unfold chiL at this
      rw [B.inner_toLp_left (B.chi_continuous i m)] at this
      exact this

/-- A1-T2b: for each direction i, the mixed modes chi^(i) are a Hilbert basis of L^2(Q) -/
noncomputable def chiB (i : Fin (n + 1)) : HilbertBasis (Mode n) ℝ B.L2Q :=
  HilbertBasis.mkOfOrthogonalEqBot (B.chi_orthonormal i) (by
    rw [Submodule.eq_bot_iff]
    intro f hf
    exact B.chi_complete i f fun m => Submodule.inner_right_of_mem_orthogonal (Submodule.subset_span (Set.mem_range_self m)) hf)

theorem chiB_coe (i : Fin (n + 1)) : ⇑(B.chiB i) = B.chiL i := HilbertBasis.coe_mkOfOrthogonalEqBot _ _

/-! ## MUTATE M-K witness: without the constant the cosine system is NOT complete -/

/-- the constant function is nonzero in L^2(Q) and orthogonal to every all-cosine mode with every index >= 1 -/
theorem mk_witness : ∃ f : B.L2Q, f ≠ 0 ∧
    ∀ k : Mode n, (∀ j, 1 ≤ k j) → ∫ x, B.rawMode (fun _ => false) k x * f x ∂B.μ = 0 := by
  have hc : Continuous fun _ : Pt n => (1 : ℝ) := continuous_const
  refine ⟨(B.memLp_of_continuous hc 2).toLp _, ?_, ?_⟩
  · intro hf
    have h := B.inner_toLp hc hc
    simp only [inner_real] at h
    rw [hf, inner_zero_left] at h
    have e : (fun _ : Pt n => (1 : ℝ) * 1) = fun x => ∏ j, (fun (_ : Fin (n + 1)) (_ : ℝ) => (1 : ℝ)) j (x j) := by
      funext x; simp
    rw [e, B.integral_prod (fun (_ : Fin (n + 1)) (_ : ℝ) => (1 : ℝ))] at h
    have hpos : 0 < ∏ j : Fin (n + 1), ∫ _ in Ioo 0 (B.L j), (1 : ℝ) := by
      refine Finset.prod_pos fun j _ => ?_
      rw [setInt_eq_interval (B.L_pos j), intervalIntegral.integral_const, smul_eq_mul, mul_one, sub_zero]
      exact B.L_pos j
    linarith
  · intro k hk
    have h1 : ∫ x, B.rawMode (fun _ => false) k x * ((B.memLp_of_continuous hc 2).toLp _ : Pt n → ℝ) x ∂B.μ
        = ∫ x, B.rawMode (fun _ => false) k x ∂B.μ := by
      refine integral_congr_ae ?_
      filter_upwards [(B.memLp_of_continuous hc 2).coeFn_toLp] with x hx
      rw [hx, mul_one]
    rw [h1]
    refine (B.integral_prod (fun j t => T false ((k j : ℝ) * (π * t / B.L j)))).trans ?_
    refine Finset.prod_eq_zero (Finset.mem_univ 0) ?_
    rw [setInt_eq_interval (B.L_pos 0)]
    have e : (fun t => T false ((k 0 : ℝ) * (π * t / B.L 0))) = fun t => cos (((k 0 : ℤ) : ℝ) * π * t / B.L 0) := by
      funext t; rw [T_false]; push_cast; ring_nf
    rw [e, integral_cos_int (B.L_pos 0), if_neg (by have := hk 0; omega)]

end Box

end SOB1
