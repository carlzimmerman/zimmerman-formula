import SOB1.Functional
import DRV1.MassShift

/-!
# DRV1 A14: form B's own flux with mu_K != 0 on SOB1's boxes (FROZEN_CRITERIA_A14.md, item 2)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, X = 5.41 and L*
stay FITTED.

E_m(a) = int_Q c fB(|Grad a|/a0) - (m/2) ||U a||^2 + <rho, U a> on H^1_0(Q) (Dirichlet data 0). The flux is
K.Df(w) = kappa_K muB(|w|/a0) w with kappa_K = 2c/a0^2, so the EL is div(mu grad u) + (m/kappa_K) u = 4 pi G rho:
mu_K^2 = m/kappa_K, and the window m < kappa_K lambda_min is mu_K^2 < lambda_1.

* T1 `exists_min_mass`: the direct method with a compact mass term (weights with finite sublevel sets).
* T2 `formB_mass_exists`, `formB_mass_weak_EL`: for 0 <= m < kappa_K lambda_min a minimiser exists and solves the weak
  EL int <K.Df(Grad u), Grad z> - m <U u, U z> + <rho, U z> = 0.
* T3 `formB_mass_unbounded`: for m > kappa_K lambda_min, E_m is unbounded below (no minimiser).
* T4 `formB_mass_not_unique`: for every m > 0 and rho = 0, E_m never has exactly one minimiser
  (E_m is even and E_m(t e1) < 0 = E_m(0) for small t, since fB(s) <= (2/3) s^3).
-/

namespace DRV1.FBM

open SOB1 MeasureTheory Real Filter Topology Set

/-! ## T1: the direct method with a compact mass term -/

section Abstract

variable {ι : Type*}

theorem Jsq_coord (W : Weights ι) (x : L2 ι) (k : ι) : (W.J x) k = W.m k * x k := rfl

theorem m_sq (W : Weights ι) (k : ι) : W.m k ^ 2 = 1 / W.lam k := by
  unfold Weights.m
  rw [div_pow, one_pow, Real.sq_sqrt (W.lam_pos k).le]

/-- W.J sends bounded sequences with vanishing coordinates to norm-null sequences -/
theorem J_null [DecidableEq ι] (W : Weights ι) (hfin : ∀ M : ℝ, {k | W.lam k ≤ M}.Finite) (x : ℕ → L2 ι) {R : ℝ}
    (hR : 0 ≤ R) (hx : ∀ n, ‖x n‖ ≤ R) (hco : ∀ k, Tendsto (fun n => x n k) atTop (𝓝 0)) :
    Tendsto (fun n => ‖W.J (x n)‖) atTop (𝓝 0) := by
  rw [Metric.tendsto_atTop]
  intro ε hε
  set M : ℝ := (2 * (R + 1) / ε) ^ 2 with hM
  have hMpos : 0 < M := by positivity
  set s := (hfin M).toFinset
  set H : ℕ → ℝ := fun n => ∑ k ∈ s, (W.m k * x n k) ^ 2
  have hH : Tendsto H atTop (𝓝 0) := by
    have := tendsto_finsetSum s fun k _ => ((hco k).const_mul (W.m k)).pow 2
    simpa [H] using this
  obtain ⟨N, hN⟩ := (Metric.tendsto_atTop.mp hH) (ε ^ 2 / 2) (by positivity)
  refine ⟨N, fun n hn => ?_⟩
  have h1 := hN n hn
  rw [Real.dist_eq, sub_zero] at h1
  have hH0 : 0 ≤ H n := Finset.sum_nonneg fun k _ => sq_nonneg _
  rw [abs_of_nonneg hH0] at h1
  have htail : R ^ 2 / M < ε ^ 2 / 4 := by
    rw [hM, div_lt_div_iff₀ (by positivity) (by norm_num)]
    have : (2 * (R + 1) / ε) ^ 2 = 4 * (R + 1) ^ 2 / ε ^ 2 := by field_simp; ring
    rw [this, mul_div_assoc', lt_div_iff₀ (by positivity)]
    nlinarith [sq_nonneg R, sq_nonneg ε, pow_pos hε 2, pow_pos hε 4]
  have hb : ‖W.J (x n)‖ ≤ Real.sqrt (H n + R ^ 2 / M) := by
    refine lp.norm_le_of_forall_sum_le (by norm_num) (Real.sqrt_nonneg _) fun t => ?_
    simp only [sq_toReal, Real.norm_eq_abs, sq_abs, Jsq_coord]
    rw [Real.sq_sqrt (by positivity)]
    rw [← Finset.sum_filter_add_sum_filter_not t (· ∈ s)]
    have hA : ∑ k ∈ t.filter (· ∈ s), (W.m k * x n k) ^ 2 ≤ H n :=
      Finset.sum_le_sum_of_subset_of_nonneg (fun k hk => (Finset.mem_filter.mp hk).2)
        fun k _ _ => sq_nonneg _
    have hB : ∑ k ∈ t.filter (· ∉ s), (W.m k * x n k) ^ 2 ≤ R ^ 2 / M := by
      have hk : ∀ k ∈ t.filter (· ∉ s), (W.m k * x n k) ^ 2 ≤ x n k ^ 2 / M := by
        intro k hk
        have hks : k ∉ s := (Finset.mem_filter.mp hk).2
        have hlam : M < W.lam k := by
          by_contra hle; push_neg at hle
          exact hks ((hfin M).mem_toFinset.mpr hle)
        rw [mul_pow, m_sq, div_mul_eq_mul_div, one_mul]
        exact div_le_div_of_nonneg_left (sq_nonneg _) hMpos hlam.le
      refine (Finset.sum_le_sum hk).trans ?_
      rw [← Finset.sum_div]
      refine div_le_div_of_nonneg_right ?_ hMpos.le
      have h := lp.sum_rpow_le_norm_rpow (by norm_num : 0 < (2 : ENNReal).toReal) (x n) (t.filter (· ∉ s))
      simp only [sq_toReal, Real.norm_eq_abs, sq_abs] at h
      exact h.trans (pow_le_pow_left₀ (norm_nonneg _) (hx n) 2)
    linarith
  rw [Real.dist_eq, sub_zero, abs_of_nonneg (norm_nonneg _)]
  refine lt_of_le_of_lt hb ?_
  rw [Real.sqrt_lt' hε]
  linarith

/-- the shifted functional S_m(a) = Phi(G a) - (m/2) ||J a||^2 + <r, a> -/
noncomputable def Sm {Y : Type*} [NormedAddCommGroup Y] [InnerProductSpace ℝ Y] (W : Weights ι)
    (G : L2 ι →L[ℝ] Y) (Φ : Y → ℝ) (m : ℝ) (r : L2 ι) (a : L2 ι) : ℝ :=
  Φ (G a) - m / 2 * ‖W.J a‖ ^ 2 + inner ℝ r a

/-- T1: THE DIRECT METHOD WITH A COMPACT MASS TERM -/
theorem exists_min_mass [Countable ι] {Y : Type*} [NormedAddCommGroup Y] [InnerProductSpace ℝ Y]
    (W : Weights ι) (hfin : ∀ M : ℝ, {k | W.lam k ≤ M}.Finite) (G : L2 ι →L[ℝ] Y) (Φ : Y → ℝ) (m : ℝ)
    (r : L2 ι) (hsub : HasSubgrad Φ) {α β : ℝ} (hα : 0 < α)
    (hcoer : ∀ a, α * ‖a‖ ^ 2 - β ≤ Φ (G a) - m / 2 * ‖W.J a‖ ^ 2) :
    ∃ a, ∀ b, Sm W G Φ m r a ≤ Sm W G Φ m r b := by
  classical
  set S := Sm W G Φ m r
  have hlow : ∀ a, α * ‖a‖ ^ 2 - ‖r‖ * ‖a‖ - β ≤ S a := by
    intro a
    have h1 := hcoer a
    have h2 : -(‖r‖ * ‖a‖) ≤ inner ℝ r a := (abs_le.mp (abs_real_inner_le_norm r a)).1
    simp only [S, Sm]; linarith
  have hbdd : BddBelow (Set.range S) := by
    refine ⟨-β - ‖r‖ ^ 2 / (4 * α), ?_⟩
    rintro _ ⟨a, rfl⟩
    have := hlow a
    have h3 : -(‖r‖ ^ 2 / (4 * α)) ≤ α * ‖a‖ ^ 2 - ‖r‖ * ‖a‖ := by
      have e : α * ‖a‖ ^ 2 - ‖r‖ * ‖a‖ + ‖r‖ ^ 2 / (4 * α) = (2 * α * ‖a‖ - ‖r‖) ^ 2 / (4 * α) := by
        field_simp; ring
      have : 0 ≤ (2 * α * ‖a‖ - ‖r‖) ^ 2 / (4 * α) := by positivity
      linarith
    linarith
  set mm := ⨅ a, S a
  have hm : ∀ b, mm ≤ S b := fun b => ciInf_le hbdd b
  have hseq : ∀ n : ℕ, ∃ a, S a < mm + 1 / ((n : ℝ) + 1) := fun n =>
    exists_lt_of_ciInf_lt (by have : (0:ℝ) < 1 / ((n:ℝ) + 1) := by positivity
                              linarith)
  choose a ha using hseq
  set R := (‖r‖ + |β + mm + 1| + α) / α
  have hR : ∀ n, ‖a n‖ ≤ R := by
    intro n
    refine radius_bound hα (norm_nonneg r) (norm_nonneg _) ?_
    have h1 := hlow (a n)
    have h2 := ha n
    have h3 : 1 / ((n : ℝ) + 1) ≤ 1 := by
      rw [div_le_one (by positivity)]; linarith [(Nat.cast_nonneg n : (0:ℝ) ≤ n)]
    linarith
  have hR0 : 0 ≤ R := (norm_nonneg _).trans (hR 0)
  obtain ⟨b, φ, hφ, hbR, hw⟩ := weak_extract a hR0 hR
  obtain ⟨ℓ, hℓ⟩ := hsub (G b)
  set z0 : L2 ι := (InnerProductSpace.toDual ℝ (L2 ι)).symm (ℓ.comp G)
  have hz0 : ∀ x, inner ℝ z0 x = ℓ (G x) := fun x => by
    simp [z0, InnerProductSpace.toDual_symm_apply]
  -- the mass term converges along the subsequence (compactness of J)
  have hJ : Tendsto (fun n => ‖W.J (a (φ n))‖ ^ 2) atTop (𝓝 (‖W.J b‖ ^ 2)) := by
    have hco : ∀ k, Tendsto (fun n => (a (φ n) - b) k) atTop (𝓝 0) := by
      intro k
      have h := hw (lp.single 2 k 1)
      have e : ∀ c : L2 ι, inner ℝ c (lp.single 2 k (1 : ℝ)) = c k := fun c => by
        rw [lp.inner_single_right]; simp
      simp only [e] at h
      have := h.sub_const (b k)
      simpa using this
    have hnull := J_null W hfin (fun n => a (φ n) - b) (by linarith : 0 ≤ R + R)
      (fun n => (norm_sub_le _ _).trans (add_le_add (hR _) hbR)) hco
    have hconv : Tendsto (fun n => W.J (a (φ n))) atTop (𝓝 (W.J b)) := by
      rw [tendsto_iff_norm_sub_tendsto_zero]
      simpa [map_sub] using hnull
    exact (hconv.norm).pow 2
  have hkey : ∀ n, S b ≤ S (a (φ n)) - inner ℝ (z0 + r) (a (φ n) - b)
      + m / 2 * (‖W.J (a (φ n))‖ ^ 2 - ‖W.J b‖ ^ 2) := by
    intro n
    have h := hℓ (G (a (φ n)))
    rw [← map_sub, ← hz0] at h
    simp only [S, Sm, inner_add_left, inner_sub_right]
    rw [inner_sub_right] at h
    linarith
  have hlim1 : Tendsto (fun n => S (a (φ n))) atTop (𝓝 mm) := by
    have hup : Tendsto (fun n => mm + 1 / ((φ n : ℝ) + 1)) atTop (𝓝 mm) := by
      have : Tendsto (fun n => 1 / ((φ n : ℝ) + 1)) atTop (𝓝 0) :=
        (tendsto_one_div_add_atTop_nhds_zero_nat).comp hφ.tendsto_atTop
      simpa using this.const_add mm
    exact tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds hup (fun n => hm _)
      (fun n => (ha (φ n)).le)
  have hlim2 : Tendsto (fun n => inner ℝ (z0 + r) (a (φ n) - b)) atTop (𝓝 0) := by
    have h := hw (z0 + r)
    have e : ∀ n, inner ℝ (z0 + r) (a (φ n) - b) = inner ℝ (a (φ n)) (z0 + r) - inner ℝ b (z0 + r) := by
      intro n; rw [inner_sub_right, real_inner_comm (a (φ n)), real_inner_comm b]
    simp only [e]
    simpa using h.sub_const (inner ℝ b (z0 + r))
  have hlim3 : Tendsto (fun n => m / 2 * (‖W.J (a (φ n))‖ ^ 2 - ‖W.J b‖ ^ 2)) atTop (𝓝 0) := by
    have := (hJ.sub_const (‖W.J b‖ ^ 2)).const_mul (m / 2)
    simpa using this
  have hSb : S b ≤ mm := by
    have := (hlim1.sub hlim2).add hlim3
    rw [sub_zero, add_zero] at this
    exact ge_of_tendsto' this hkey
  exact ⟨b, fun c => hSb.trans (hm c)⟩

end Abstract

/-! ## Pointwise bounds on form B's profile -/

theorem fB_ge_eps {t ε : ℝ} (ht : 0 ≤ t) (hε : 0 < ε) : (1 - ε) * t ^ 2 - 1 / ε ≤ DRV1.LAT.fB t := by
  unfold DRV1.LAT.fB
  have : 0 ≤ Real.log (1 + t) := Real.log_nonneg (by linarith)
  have h : 0 ≤ (ε * t - 1) ^ 2 / ε := by positivity
  have e : (ε * t - 1) ^ 2 / ε = ε * t ^ 2 - 2 * t + 1 / ε := by field_simp; ring
  linarith

/-- fB(s) <= (2/3) s^3 for s >= 0 -/
theorem fB_le_cube {s : ℝ} (hs : 0 ≤ s) : DRV1.LAT.fB s ≤ 2 / 3 * s ^ 3 := by
  set g : ℝ → ℝ := fun x => 2 * x - x ^ 2 + 2 / 3 * x ^ 3 - 2 * Real.log (1 + x)
  have hd : ∀ x, 0 ≤ x → HasDerivAt g (2 * x ^ 3 / (1 + x)) x := by
    intro x hx
    have h1 : HasDerivAt (fun x : ℝ => Real.log (1 + x)) (1 / (1 + x)) x := by
      have := ((hasDerivAt_id x).const_add 1).log (by simp; linarith)
      simpa using this
    have h2 := ((((hasDerivAt_id x).const_mul 2).sub ((hasDerivAt_id x).pow 2)).add
      (((hasDerivAt_id x).pow 3).const_mul (2 / 3))).sub (h1.const_mul 2)
    have hx1 : (1 + x) ≠ 0 := by linarith
    refine h2.congr_deriv ?_
    simp only [id]
    field_simp
    ring
  have hmono : MonotoneOn g (Ici 0) := by
    refine monotoneOn_of_hasDerivWithinAt_nonneg (f' := fun x => 2 * x ^ 3 / (1 + x)) (convex_Ici 0) ?_ ?_ ?_
    · intro x hx; exact (hd x hx).continuousAt.continuousWithinAt
    · intro x hx
      rw [interior_Ici] at hx
      exact (hd x (le_of_lt hx)).hasDerivWithinAt
    · intro x hx
      rw [interior_Ici] at hx
      have : (0 : ℝ) < x := hx
      positivity
  have h := hmono (self_mem_Ici) hs hs
  have h0 : g 0 = 0 := by simp [g]
  unfold DRV1.LAT.fB
  simp only [g] at h h0
  rw [h0] at h
  linarith

section Box

open SOB1.Box

variable {n : ℕ} (B : SOB1.Box n) (K : Coef)

theorem Pf_ge_eps {ε : ℝ} (hε : 0 < ε) {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] (w : E) :
    K.c / K.a0 ^ 2 * (1 - ε) * ‖w‖ ^ 2 - K.c / ε ≤ K.Pf w := by
  unfold Coef.Pf
  rw [K.norm_scale]
  have h := fB_ge_eps (div_nonneg (norm_nonneg w) K.a0_pos.le) hε
  have hc := K.c_pos
  have ha := K.a0_pos
  have e : K.c / K.a0 ^ 2 * (1 - ε) * ‖w‖ ^ 2 - K.c / ε = K.c * ((1 - ε) * (‖w‖ / K.a0) ^ 2 - 1 / ε) := by
    field_simp
  rw [e]
  exact mul_le_mul_of_nonneg_left h hc.le

theorem Pf_le_cube {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] (w : E) :
    K.Pf w ≤ K.c * (2 / 3) * (‖w‖ / K.a0) ^ 3 := by
  unfold Coef.Pf
  rw [K.norm_scale]
  have := fB_le_cube (div_nonneg (norm_nonneg w) K.a0_pos.le)
  have hc := K.c_pos
  nlinarith

theorem Pf_neg {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] (w : E) : K.Pf (-w) = K.Pf w := by
  unfold Coef.Pf; rw [smul_neg, norm_neg]

theorem Pf_zero {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] : K.Pf (0 : E) = 0 := by
  unfold Coef.Pf; simp [DRV1.LAT.fB]

theorem Phi0_lower_eps {ε : ℝ} (hε : 0 < ε) (y : B.Y) :
    K.c / K.a0 ^ 2 * (1 - ε) * ‖y‖ ^ 2 - K.c / ε * B.μ.real univ ≤ B.Phi0 K y := by
  unfold Phi0
  have hi : Integrable (fun x => K.c / K.a0 ^ 2 * (1 - ε) * ‖y x‖ ^ 2 - K.c / ε) B.μ :=
    ((B.integrable_normsq y).const_mul _).sub (integrable_const _)
  have h := integral_mono hi (B.Pf_comp_integrable K y) fun x => Pf_ge_eps K hε (y x)
  rw [integral_sub ((B.integrable_normsq y).const_mul _) (integrable_const _), integral_const_mul,
    ← B.norm_sq_eq_integral, integral_const, smul_eq_mul] at h
  linarith

theorem Phi0_upper (y : B.Y) : B.Phi0 K y ≤ K.c / K.a0 ^ 2 * ‖y‖ ^ 2 := by
  unfold Phi0
  have h := integral_mono (B.Pf_comp_integrable K y) ((B.integrable_normsq y).const_mul (K.c / K.a0 ^ 2))
    fun x => K.Pf_le (y x)
  rw [integral_const_mul, ← B.norm_sq_eq_integral] at h
  exact h

theorem Phi0_neg (y : B.Y) : B.Phi0 K (-y) = B.Phi0 K y := by
  unfold Phi0
  refine integral_congr_ae ?_
  filter_upwards [Lp.coeFn_neg y] with x hx
  rw [hx, Pi.neg_apply, Pf_neg]

theorem Phi0_zero : B.Phi0 K 0 = 0 := by
  unfold Phi0
  have : (fun x => K.Pf ((0 : B.Y) x)) =ᵐ[B.μ] fun _ => (0 : ℝ) := by
    filter_upwards [Lp.coeFn_zero (Vec n) 2 B.μ] with x hx
    rw [hx, Pi.zero_apply, Pf_zero]
  rw [integral_congr_ae this, integral_zero]

/-- the form-B energy with the mass term on H^1_0(Q) (Dirichlet data 0) -/
noncomputable def Em (m : ℝ) (ρ : B.L2Q) (a : V n) : ℝ :=
  B.Phi0 K (B.Grad a) - m / 2 * ‖B.U a‖ ^ 2 + inner ℝ ρ (B.U a)

/-- E_m is SOB1's continuum AQUAL functional (g = 0) minus the mass term -/
theorem Em_eq_Saq (m : ℝ) (ρ : B.L2Q) (a : V n) : Em B K m ρ a = B.Saq K 0 ρ a - m / 2 * ‖B.U a‖ ^ 2 := by
  unfold Em Saq
  have : ∫ x, K.Pf ((B.Grad a + 0) x) ∂B.μ = B.Phi0 K (B.Grad a) := by rw [add_zero]; rfl
  rw [this]; ring

/-- the large-gradient modulus kappa_K = 2c/a0^2 -/
noncomputable def kap : ℝ := 2 * K.c / K.a0 ^ 2

theorem kap_pos : 0 < kap K := by unfold kap; have := K.c_pos; have := K.a0_pos; positivity

theorem Em_eq_Sm (m : ℝ) (ρ : B.L2Q) (a : V n) :
    Em B K m ρ a = Sm B.W B.Grad (B.Phi K 0) m (B.rvec ρ) a := by
  unfold Em Sm Phi
  rw [B.rvec_inner, B.U_norm, add_zero]

/-- T2: EXISTENCE for form B's own flux with the mass term, 0 <= m < kappa_K lambda_min (mu_K^2 < lambda_1) -/
theorem formB_mass_exists {m : ℝ} (hm : 0 ≤ m) (hwin : m < kap K * B.lmin) (ρ : B.L2Q) :
    ∃ a, ∀ b, Em B K m ρ a ≤ Em B K m ρ b := by
  have hl := B.lmin_pos
  have hk := kap_pos K
  set δ := kap K - m / B.lmin with hδ
  have hδp : 0 < δ := by
    have : m / B.lmin < kap K := by rw [div_lt_iff₀ hl]; linarith
    linarith
  set ε := δ / (2 * kap K) with hεd
  have hε : 0 < ε := by positivity
  have hcoer : ∀ a, δ / 4 * ‖a‖ ^ 2 - K.c / ε * B.μ.real univ
      ≤ B.Phi K 0 (B.Grad a) - m / 2 * ‖B.W.J a‖ ^ 2 := by
    intro a
    have h1 := Phi0_lower_eps B K hε (B.Grad a)
    rw [B.Grad_norm] at h1
    have h2 := poincare_l2 B.W a
    have h3 : m / 2 * ‖B.W.J a‖ ^ 2 ≤ m / 2 * (B.lmin⁻¹ * ‖a‖ ^ 2) :=
      mul_le_mul_of_nonneg_left h2 (by linarith)
    have hc0 := K.c_pos.ne'
    have ha0 := K.a0_pos.ne'
    have e1 : K.c / K.a0 ^ 2 * (1 - ε) = kap K / 2 - δ / 4 := by
      simp only [hεd, kap]; field_simp; ring
    have e2 : m / 2 * (B.lmin⁻¹ * ‖a‖ ^ 2) = (kap K - δ) / 2 * ‖a‖ ^ 2 := by
      simp only [hδ]; field_simp; ring
    have hP : B.Phi K 0 (B.Grad a) = B.Phi0 K (B.Grad a) := by unfold Phi; rw [add_zero]
    rw [hP]
    rw [e1] at h1
    nlinarith
  obtain ⟨a, ha⟩ := exists_min_mass B.W B.lam_sublevel_finite B.Grad (B.Phi K 0) m (B.rvec ρ)
    (B.Phi_subgrad K 0) (by positivity : 0 < δ / 4) hcoer
  exact ⟨a, fun b => by rw [Em_eq_Sm, Em_eq_Sm]; exact ha b⟩

/-- T2: the weak EL of a minimiser:
    int <K.Df(Grad u), Grad z> - m <U u, U z> + <rho, U z> = 0 for every z in H^1_0(Q) -/
theorem formB_mass_weak_EL {m : ℝ} (ρ : B.L2Q) {u : V n} (hu : ∀ b, Em B K m ρ u ≤ Em B K m ρ b) (z : V n) :
    ∫ x, inner ℝ (K.Df ((B.Grad u) x)) ((B.Grad z) x) ∂B.μ - m * inner ℝ (B.U u) (B.U z)
      + inner ℝ ρ (B.U z) = 0 := by
  set Φ' : V n → ℝ := fun a => B.Phi0 K (B.Grad a)
  have hE : ∀ a, Em B K m ρ a = DRV1.MS.Esh Φ' B.U m (DRV1.MS.load B ρ) a := fun a => by
    simp [Em, DRV1.MS.Esh, DRV1.MS.load, Φ']
  have hu' : ∀ b, DRV1.MS.Esh Φ' B.U m (DRV1.MS.load B ρ) u ≤ DRV1.MS.Esh Φ' B.U m (DRV1.MS.load B ρ) b :=
    fun b => by rw [← hE, ← hE]; exact hu b
  have hD0 := B.Phi_line K 0 (B.Grad u) (B.Grad z)
  have hD : HasDerivAt (fun t : ℝ => Φ' (u + t • z)) (inner ℝ (B.Dfield K (B.Grad u + 0)) (B.Grad z)) 0 := by
    have e : (fun t : ℝ => Φ' (u + t • z)) = fun t : ℝ => B.Phi K 0 (B.Grad u + t • B.Grad z) := by
      funext t; simp [Φ', Phi, map_add, map_smul]
    rw [e]; exact hD0
  have h := DRV1.MS.shifted_weak_EL hu' z hD
  have hint : inner ℝ (B.Dfield K (B.Grad u + 0)) (B.Grad z)
      = ∫ x, inner ℝ (K.Df ((B.Grad u) x)) ((B.Grad z) x) ∂B.μ := by
    rw [add_zero, L2.inner_def]
    refine integral_congr_ae ?_
    filter_upwards [B.Dfield_ae K (B.Grad u)] with x hx
    rw [hx]
  rw [hint] at h
  simpa [DRV1.MS.load] using h

/-- the first sine mode: ||Grad e1|| = 1, ||U e1||^2 = 1/lambda_min -/
theorem Ue1_sq : ‖B.U DRV1.MS.e1‖ ^ 2 = 1 / B.lmin := by
  have h := DRV1.MS.e1_eig B DRV1.MS.e1
  rw [real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq] at h
  have hn : ‖(DRV1.MS.e1 : V n)‖ = 1 := by simp [DRV1.MS.e1]
  rw [hn] at h
  have hl := B.lmin_pos
  field_simp; linarith

theorem quad_unbounded {α β C : ℝ} (hα : 0 < α) : ∃ t : ℝ, -α * t ^ 2 + β * t < C := by
  set s := (|β| + |C| + 1) / α + 1 with hsd
  have hX : 0 ≤ (|β| + |C| + 1) / α := by positivity
  have hs1 : 1 ≤ s := by rw [hsd]; linarith
  have hαs : |β| + |C| + 1 ≤ α * s := by
    rw [hsd, mul_add, mul_div_cancel₀ _ hα.ne', mul_one]; linarith
  refine ⟨s, ?_⟩
  have hb : β * s ≤ |β| * s := mul_le_mul_of_nonneg_right (le_abs_self β) (by linarith)
  have hC : -|C| ≤ C := neg_abs_le C
  have k1 : s * (|β| + |C| + 1) ≤ α * s ^ 2 := by
    have := mul_le_mul_of_nonneg_left hαs (by linarith : (0 : ℝ) ≤ s); nlinarith
  have k2 : |C| + 1 ≤ s * (|C| + 1) := by nlinarith [abs_nonneg C]
  nlinarith

/-- T3: above the window (m > kappa_K lambda_min) E_m is unbounded below: no minimiser -/
theorem formB_mass_unbounded {m : ℝ} (hgt : kap K * B.lmin < m) (ρ : B.L2Q) (C : ℝ) :
    ∃ a, Em B K m ρ a < C := by
  have hl := B.lmin_pos
  set α := (m / B.lmin - kap K) / 2 with hα
  have hαp : 0 < α := by
    have : kap K < m / B.lmin := by rw [lt_div_iff₀ hl]; linarith
    rw [hα]; linarith
  obtain ⟨t, ht⟩ := quad_unbounded (β := inner ℝ ρ (B.U DRV1.MS.e1)) (C := C) hαp
  refine ⟨t • DRV1.MS.e1, lt_of_le_of_lt ?_ ht⟩
  have hn : ‖(DRV1.MS.e1 : V n)‖ = 1 := by simp [DRV1.MS.e1]
  have hG : B.Grad (t • DRV1.MS.e1) = t • B.Grad DRV1.MS.e1 := map_smul _ _ _
  have hU : B.U (t • DRV1.MS.e1) = t • B.U DRV1.MS.e1 := map_smul _ _ _
  have h1 := Phi0_upper B K (t • B.Grad DRV1.MS.e1)
  have hnG : ‖t • B.Grad DRV1.MS.e1‖ ^ 2 = t ^ 2 := by
    rw [norm_smul, B.Grad_norm, hn, mul_one, Real.norm_eq_abs, sq_abs]
  have hnU : ‖t • B.U DRV1.MS.e1‖ ^ 2 = t ^ 2 * (1 / B.lmin) := by
    rw [norm_smul, mul_pow, Ue1_sq B, Real.norm_eq_abs, sq_abs]
  rw [hnG] at h1
  unfold Em
  rw [hG, hU, hnU, inner_smul_right]
  have e : K.c / K.a0 ^ 2 = kap K / 2 := by unfold kap; ring
  rw [e] at h1
  have e2 : m / 2 * (t ^ 2 * (1 / B.lmin)) = (m / B.lmin) / 2 * t ^ 2 := by field_simp
  rw [e2, hα]
  nlinarith

theorem Em_neg (m : ℝ) (a : V n) : Em B K m 0 (-a) = Em B K m 0 a := by
  unfold Em
  rw [map_neg, Phi0_neg, map_neg, norm_neg]
  simp

theorem Em_zero (m : ℝ) : Em B K m 0 0 = 0 := by
  unfold Em; rw [map_zero, Phi0_zero, map_zero]; simp

/-- along t e1 the gradient energy is o(t^2) (dominated convergence) -/
theorem Phi0_small (y : B.Y) {η : ℝ} (hη : 0 < η) : ∃ t : ℝ, 0 < t ∧ B.Phi0 K (t • y) < η * t ^ 2 := by
  set F : ℝ → Pt n → ℝ := fun t x => K.Pf (t • y x) / t ^ 2
  have hlim : Tendsto (fun t => ∫ x, F t x ∂B.μ) (𝓝[>] 0) (𝓝 (∫ _ : Pt n, (0 : ℝ) ∂B.μ)) := by
    refine tendsto_integral_filter_of_dominated_convergence (fun x => K.c / K.a0 ^ 2 * ‖y x‖ ^ 2) ?_ ?_
      ((B.integrable_normsq y).const_mul _) ?_
    · refine Eventually.of_forall fun t => ?_
      have h : AEStronglyMeasurable (fun x => K.Pf (t • y x)) B.μ :=
        K.Pf_continuous.comp_aestronglyMeasurable ((Lp.aestronglyMeasurable y).const_smul t)
      simpa only [F, div_eq_mul_inv] using h.mul_const ((t ^ 2)⁻¹)
    · filter_upwards [self_mem_nhdsWithin] with t ht
      refine Eventually.of_forall fun x => ?_
      have ht' : (0 : ℝ) < t := ht
      simp only [F]
      rw [Real.norm_eq_abs, abs_of_nonneg (div_nonneg (K.Pf_nonneg _) (by positivity)),
        div_le_iff₀ (by positivity)]
      have h := K.Pf_le (t • y x)
      rw [norm_smul, Real.norm_eq_abs, abs_of_pos ht', mul_pow] at h
      linarith
    · refine Eventually.of_forall fun x => ?_
      have hup : Tendsto (fun t : ℝ => K.c * (2 / 3) * (‖y x‖ / K.a0) ^ 3 * t) (𝓝[>] 0) (𝓝 0) := by
        have h0 : Tendsto (fun t : ℝ => K.c * (2 / 3) * (‖y x‖ / K.a0) ^ 3 * t) (𝓝 0) (𝓝 0) := by
          have := (tendsto_id (x := 𝓝 (0 : ℝ))).const_mul (K.c * (2 / 3) * (‖y x‖ / K.a0) ^ 3)
          simpa using this
        exact h0.mono_left nhdsWithin_le_nhds
      refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hup ?_ ?_
      · filter_upwards [self_mem_nhdsWithin] with t ht
        have ht' : (0 : ℝ) < t := ht
        exact div_nonneg (K.Pf_nonneg _) (by positivity)
      · filter_upwards [self_mem_nhdsWithin] with t ht
        have ht' : (0 : ℝ) < t := ht
        simp only [F]
        rw [div_le_iff₀ (by positivity)]
        have h := Pf_le_cube K (t • y x)
        rw [norm_smul, Real.norm_eq_abs, abs_of_pos ht'] at h
        calc K.Pf (t • y x) ≤ K.c * (2 / 3) * (t * ‖y x‖ / K.a0) ^ 3 := h
          _ = K.c * (2 / 3) * (‖y x‖ / K.a0) ^ 3 * t * t ^ 2 := by ring
  rw [integral_zero] at hlim
  have hev : ∀ᶠ t in 𝓝[>] (0 : ℝ), (∫ x, F t x ∂B.μ) < η ∧ 0 < t := by
    have h1 := (hlim.eventually (gt_mem_nhds hη))
    exact h1.and self_mem_nhdsWithin
  obtain ⟨t, ht, htp⟩ := hev.exists
  refine ⟨t, htp, ?_⟩
  have e : B.Phi0 K (t • y) = (∫ x, F t x ∂B.μ) * t ^ 2 := by
    unfold Phi0
    rw [← integral_mul_const]
    refine integral_congr_ae ?_
    filter_upwards [Lp.coeFn_smul t y] with x hx
    simp only [F]
    rw [hx, Pi.smul_apply]
    field_simp
  rw [e]
  exact mul_lt_mul_of_pos_right ht (by positivity)

/-- T4: for every m > 0 and rho = 0, E_m never has exactly one minimiser -/
theorem formB_mass_not_unique {m : ℝ} (hm : 0 < m) : ¬ ∃! u, ∀ b, Em B K m 0 u ≤ Em B K m 0 b := by
  rintro ⟨u, hu, huniq⟩
  have hneg : ∀ b, Em B K m 0 (-u) ≤ Em B K m 0 b := fun b => by rw [Em_neg]; exact hu b
  have hu0 : u = 0 := by
    have h := huniq (-u) hneg
    have : u + u = 0 := by nth_rewrite 1 [← h]; exact neg_add_cancel u
    have h2 : (2 : ℝ) • u = 0 := by rw [two_smul]; exact this
    exact (smul_eq_zero.mp h2).resolve_left two_ne_zero
  have hl := B.lmin_pos
  obtain ⟨t, htp, ht⟩ := Phi0_small B K (B.Grad DRV1.MS.e1) (η := m / (2 * B.lmin)) (by positivity)
  have h := hu (t • DRV1.MS.e1)
  rw [hu0, Em_zero] at h
  have hval : Em B K m 0 (t • DRV1.MS.e1) < 0 := by
    unfold Em
    rw [map_smul, map_smul, norm_smul, mul_pow, Ue1_sq, Real.norm_eq_abs, sq_abs, inner_zero_left, add_zero]
    have e : m / 2 * (t ^ 2 * (1 / B.lmin)) = m / (2 * B.lmin) * t ^ 2 := by field_simp
    rw [e]
    linarith
  linarith

end Box

end DRV1.FBM
