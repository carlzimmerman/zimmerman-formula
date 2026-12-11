import SOB1.Space
import Mathlib.Analysis.InnerProductSpace.l2Space

/-!
# DRV1 A13: the mu_K != 0 static sector of action (A) (FROZEN_CRITERIA_A13.md section 1)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, X = 5.41 and L*
stay FITTED.

(A)'s static weak limit is div[mu grad u] + mu_K^2 u = 4 pi G rho, the EL of
E(u) = Phi(u) - (mu_K^2/2) ||T u||^2 + l(u), with Phi the gradient energy and T the embedding into L^2.

* (a) `MS.shifted_existsUnique`, `MS.shifted_weak_EL`: on any real Hilbert space (boxes, lattices), if Phi is
  continuous, midpoint strongly convex with modulus mu > 0 and quadratically bounded below, and T obeys Poincare
  ||T a||^2 <= lambda_1^-1 ||a||^2, then for 0 <= m2 < mu lambda_1 the shifted energy has exactly one minimiser, and
  it solves the weak EL.
* (b) `MS.unbounded_above_window`, `MS.flat_at_window`, `MS.not_unique_at_window`: with Phi = (mu/2)||.||^2 and a mode
  e attaining Poincare, m2 > mu lambda_1 makes E unbounded below and m2 = mu lambda_1 (with l(e) = 0) makes E constant
  along e, so minimisers are never unique.
* (c) `MS.box_existsUnique`, `MS.box_weak_EL`, `MS.box_unbounded`, `MS.box_not_unique`: on SOB1's boxes
  (lambda_1 = pi^2 sum 1/L_i^2, the first sine mode): the Helmholtz problem -mu Lap u - mu_K^2 u = 4 pi G rho is well
  posed iff mu_K^2 < mu lambda_1.
-/

namespace DRV1.MS

open Real Filter Topology

section Abstract

variable {V H : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
  [NormedAddCommGroup H] [InnerProductSpace ℝ H]

/-- the shifted energy E(a) = Phi(a) - (m2/2) ||T a||^2 + l(a) -/
noncomputable def Esh (Φ : V → ℝ) (T : V →L[ℝ] H) (m2 : ℝ) (l : V →L[ℝ] ℝ) (a : V) : ℝ :=
  Φ a - m2 / 2 * ‖T a‖ ^ 2 + l a

/-- midpoint strong convexity with modulus mu -/
def MidSC (Φ : V → ℝ) (μ : ℝ) : Prop :=
  ∀ a b, Φ ((1 / 2 : ℝ) • (a + b)) ≤ (Φ a + Φ b) / 2 - μ / 8 * ‖a - b‖ ^ 2

theorem mid_norm_sq (x y : V) :
    ‖(1 / 2 : ℝ) • (x + y)‖ ^ 2 = (‖x‖ ^ 2 + ‖y‖ ^ 2) / 2 - ‖x - y‖ ^ 2 / 4 := by
  rw [norm_smul, mul_pow, norm_add_sq_real, norm_sub_sq_real]
  norm_num; ring

theorem Esh_midSC {Φ : V → ℝ} {T : V →L[ℝ] H} {m2 μ lam : ℝ} (l : V →L[ℝ] ℝ) (hm : 0 ≤ m2) (hlam : 0 < lam)
    (hP : ∀ a, ‖T a‖ ^ 2 ≤ lam⁻¹ * ‖a‖ ^ 2) (hΦ : MidSC Φ μ) :
    MidSC (Esh Φ T m2 l) (μ - m2 / lam) := by
  intro a b
  have h1 := hΦ a b
  have hT : T ((1 / 2 : ℝ) • (a + b)) = (1 / 2 : ℝ) • (T a + T b) := by simp [map_add, map_smul]
  have h2 := mid_norm_sq (T a) (T b)
  have h3 := hP (a - b)
  have hl : l ((1 / 2 : ℝ) • (a + b)) = (l a + l b) / 2 := by simp [map_add, map_smul]; ring
  have hTd : T (a - b) = T a - T b := map_sub T a b
  rw [hTd] at h3
  unfold Esh
  rw [hT, h2, hl]
  have : m2 / lam * ‖a - b‖ ^ 2 = m2 * (lam⁻¹ * ‖a - b‖ ^ 2) := by field_simp
  nlinarith [mul_le_mul_of_nonneg_left h3 hm]

/-- a continuous, midpoint strongly convex function bounded below has exactly one minimiser -/
theorem exists_min_of_midSC [CompleteSpace V] {E : V → ℝ} (hc : Continuous E) {σ : ℝ} (hσ : 0 < σ)
    (hs : MidSC E σ) {B : ℝ} (hB : ∀ a, B ≤ E a) : ∃ u, ∀ b, E u ≤ E b := by
  have hbdd : BddBelow (Set.range E) := ⟨B, by rintro _ ⟨a, rfl⟩; exact hB a⟩
  set m := ⨅ a, E a with hm
  have hle : ∀ a, m ≤ E a := fun a => ciInf_le hbdd a
  have hex : ∀ n : ℕ, ∃ u, E u < m + 1 / ((n : ℝ) + 1) := fun n =>
    exists_lt_of_ciInf_lt (by have : (0 : ℝ) < 1 / ((n : ℝ) + 1) := by positivity
                              linarith)
  choose u hu using hex
  -- Cauchy
  have hd : ∀ N n k, N ≤ n → N ≤ k → dist (u n) (u k) ≤ Real.sqrt (8 / σ * (1 / ((N : ℝ) + 1))) := by
    intro N n k hn hk
    have hmid := hs (u n) (u k)
    have hlm := hle ((1 / 2 : ℝ) • (u n + u k))
    have hn' : 1 / ((n : ℝ) + 1) ≤ 1 / ((N : ℝ) + 1) :=
      one_div_le_one_div_of_le (by positivity) (by exact_mod_cast Nat.add_le_add_right hn 1)
    have hk' : 1 / ((k : ℝ) + 1) ≤ 1 / ((N : ℝ) + 1) :=
      one_div_le_one_div_of_le (by positivity) (by exact_mod_cast Nat.add_le_add_right hk 1)
    have hun := hu n; have huk := hu k
    have key : σ / 8 * ‖u n - u k‖ ^ 2 ≤ 1 / ((N : ℝ) + 1) := by linarith
    have hsq : ‖u n - u k‖ ^ 2 ≤ 8 / σ * (1 / ((N : ℝ) + 1)) := by
      calc ‖u n - u k‖ ^ 2 = 8 / σ * (σ / 8 * ‖u n - u k‖ ^ 2) := by field_simp
        _ ≤ 8 / σ * (1 / ((N : ℝ) + 1)) := mul_le_mul_of_nonneg_left key (by positivity)
    rw [dist_eq_norm]
    exact Real.le_sqrt_of_sq_le hsq
  have hb : Tendsto (fun N : ℕ => Real.sqrt (8 / σ * (1 / ((N : ℝ) + 1)))) atTop (𝓝 0) := by
    have h0 : Tendsto (fun N : ℕ => 8 / σ * (1 / ((N : ℝ) + 1))) atTop (𝓝 0) := by
      have := tendsto_one_div_add_atTop_nhds_zero_nat.const_mul (8 / σ)
      rwa [mul_zero] at this
    have := (Real.continuous_sqrt.tendsto 0).comp h0
    rwa [Real.sqrt_zero] at this
  have hcs : CauchySeq u := cauchySeq_of_le_tendsto_0 _ (fun n k N hn hk => hd N n k hn hk) hb
  obtain ⟨x, hx⟩ := cauchySeq_tendsto_of_complete hcs
  have h1 : Tendsto (fun n => E (u n)) atTop (𝓝 (E x)) := (hc.tendsto x).comp hx
  have h2 : Tendsto (fun n => E (u n)) atTop (𝓝 m) := by
    have hup : Tendsto (fun n : ℕ => m + 1 / ((n : ℝ) + 1)) atTop (𝓝 m) := by
      have := (tendsto_const_nhds (x := m)).add (tendsto_one_div_add_atTop_nhds_zero_nat (𝕜 := ℝ))
      rwa [add_zero] at this
    exact tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds hup (fun n => hle _)
      (fun n => (hu n).le)
  have hEx : E x = m := tendsto_nhds_unique h1 h2
  exact ⟨x, fun b => hEx ▸ hle b⟩

theorem unique_of_midSC {E : V → ℝ} {σ : ℝ} (hσ : 0 < σ) (hs : MidSC E σ) {u v : V}
    (hu : ∀ b, E u ≤ E b) (hv : ∀ b, E v ≤ E b) : u = v := by
  have h := hs u v
  have h1 := hu ((1 / 2 : ℝ) • (u + v))
  have h2 := hv ((1 / 2 : ℝ) • (u + v))
  have h3 := hu v
  have h4 := hv u
  have : ‖u - v‖ ^ 2 ≤ 0 := by nlinarith [sq_nonneg ‖u - v‖]
  have : ‖u - v‖ = 0 := by nlinarith [norm_nonneg (u - v)]
  exact sub_eq_zero.mp (norm_eq_zero.mp this)

/-- (a) THE WINDOW THEOREM: for 0 <= m2 < mu lambda_1 the shifted energy has exactly one minimiser -/
theorem shifted_existsUnique [CompleteSpace V] {Φ : V → ℝ} (hc : Continuous Φ) {μ c0 : ℝ}
    (hΦ : MidSC Φ μ) (hgrow : ∀ a, μ / 2 * ‖a‖ ^ 2 - c0 ≤ Φ a)
    (T : V →L[ℝ] H) {lam : ℝ} (hlam : 0 < lam) (hP : ∀ a, ‖T a‖ ^ 2 ≤ lam⁻¹ * ‖a‖ ^ 2)
    {m2 : ℝ} (hm : 0 ≤ m2) (hwin : m2 < μ * lam) (l : V →L[ℝ] ℝ) :
    ∃! u, ∀ b, Esh Φ T m2 l u ≤ Esh Φ T m2 l b := by
  have hσ : 0 < μ - m2 / lam := by
    have : m2 / lam < μ := by rw [div_lt_iff₀ hlam]; linarith
    linarith
  have hs := Esh_midSC l hm hlam hP hΦ
  have hcE : Continuous (Esh Φ T m2 l) := by
    unfold Esh; fun_prop
  set σ := μ - m2 / lam
  have hB : ∀ a, -c0 - ‖l‖ ^ 2 / (2 * σ) ≤ Esh Φ T m2 l a := by
    intro a
    unfold Esh
    have h1 := hgrow a
    have h2 := hP a
    have h3 : -(‖l‖ * ‖a‖) ≤ l a := by
      have := l.le_opNorm a
      rw [Real.norm_eq_abs] at this
      linarith [neg_abs_le (l a)]
    have h4 : m2 / 2 * ‖T a‖ ^ 2 ≤ m2 / 2 * (lam⁻¹ * ‖a‖ ^ 2) := mul_le_mul_of_nonneg_left h2 (by linarith)
    have h5 : m2 / 2 * (lam⁻¹ * ‖a‖ ^ 2) = (μ - σ) / 2 * ‖a‖ ^ 2 := by
      simp only [σ]; field_simp; ring
    have h6 : -(‖l‖ ^ 2 / (2 * σ)) ≤ σ / 2 * ‖a‖ ^ 2 - ‖l‖ * ‖a‖ := by
      have e : σ / 2 * ‖a‖ ^ 2 - ‖l‖ * ‖a‖ + ‖l‖ ^ 2 / (2 * σ) = (σ * ‖a‖ - ‖l‖) ^ 2 / (2 * σ) := by
        field_simp; ring
      have : 0 ≤ (σ * ‖a‖ - ‖l‖) ^ 2 / (2 * σ) := by positivity
      linarith
    nlinarith
  obtain ⟨u, hu⟩ := exists_min_of_midSC hcE hσ hs hB
  exact ⟨u, hu, fun v hv => unique_of_midSC hσ hs hv hu⟩

/-- (a) the weak EL of the minimiser: D(u; z) - m2 <T u, T z> + l z = 0 for every z -/
theorem shifted_weak_EL {Φ : V → ℝ} {T : V →L[ℝ] H} {m2 : ℝ} {l : V →L[ℝ] ℝ} {u : V}
    (hu : ∀ b, Esh Φ T m2 l u ≤ Esh Φ T m2 l b) (z : V) {D : ℝ}
    (hD : HasDerivAt (fun t : ℝ => Φ (u + t • z)) D 0) :
    D - m2 * inner ℝ (T u) (T z) + l z = 0 := by
  set ψ : ℝ → ℝ := fun t => Esh Φ T m2 l (u + t • z)
  have hψ : ψ = fun t => Φ (u + t • z) - m2 / 2 * (‖T u‖ ^ 2 + 2 * t * inner ℝ (T u) (T z)
      + t ^ 2 * ‖T z‖ ^ 2) + (l u + t * l z) := by
    funext t
    simp only [ψ, Esh, map_add, map_smul, smul_eq_mul]
    rw [norm_add_sq_real, norm_smul, inner_smul_right, mul_pow, Real.norm_eq_abs, sq_abs]
    ring
  have hq : HasDerivAt (fun t : ℝ => ‖T u‖ ^ 2 + 2 * t * inner ℝ (T u) (T z) + t ^ 2 * ‖T z‖ ^ 2)
      (2 * inner ℝ (T u) (T z)) 0 := by
    have h := ((((hasDerivAt_id' (x := (0 : ℝ))).const_mul 2).mul_const (inner ℝ (T u) (T z))).const_add
      (‖T u‖ ^ 2)).add ((hasDerivAt_pow 2 (0 : ℝ)).mul_const (‖T z‖ ^ 2))
    exact h.congr_deriv (by simp)
  have hl : HasDerivAt (fun t : ℝ => l u + t * l z) (l z) 0 :=
    (((hasDerivAt_id' (x := (0 : ℝ))).mul_const (l z)).const_add (l u)).congr_deriv (by simp)
  have hd : HasDerivAt ψ (D - m2 * inner ℝ (T u) (T z) + l z) 0 := by
    rw [hψ]
    exact ((hD.sub (hq.const_mul (m2 / 2))).add hl).congr_deriv (by ring)
  have hmin : IsLocalMin ψ 0 := Filter.Eventually.of_forall fun t => by
    simp only [ψ, zero_smul, add_zero]; exact hu _
  exact hmin.hasDerivAt_eq_zero hd

end Abstract

section Converse

variable {V H : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
  [NormedAddCommGroup H] [InnerProductSpace ℝ H]

/-- the linear (constant-mu) energy -/
noncomputable def Phi0 (μ : ℝ) (a : V) : ℝ := μ / 2 * ‖a‖ ^ 2

theorem Phi0_midSC (μ : ℝ) : MidSC (Phi0 (V := V) μ) μ := by
  intro a b
  unfold Phi0
  rw [mid_norm_sq]
  exact le_of_eq (by ring)

theorem Te_sq {T : V →L[ℝ] H} {lam : ℝ} (hlam : 0 < lam) {e : V}
    (heig : ∀ u, lam * inner ℝ (T u) (T e) = inner ℝ u e) : ‖T e‖ ^ 2 = ‖e‖ ^ 2 / lam := by
  have h := heig e
  rw [real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq] at h
  field_simp; linarith

/-- (b) above the window the energy is unbounded below: no minimiser -/
theorem unbounded_above_window {T : V →L[ℝ] H} {lam μ m2 : ℝ} (hlam : 0 < lam) {e : V} (he : e ≠ 0)
    (heig : ∀ u, lam * inner ℝ (T u) (T e) = inner ℝ u e) (hgt : μ * lam < m2) (l : V →L[ℝ] ℝ) (C : ℝ) :
    ∃ a, Esh (Phi0 μ) T m2 l a < C := by
  have hTe := Te_sq hlam heig
  have hen : 0 < ‖e‖ ^ 2 := by have := norm_pos_iff.mpr he; positivity
  set α := ‖e‖ ^ 2 * (m2 - μ * lam) / (2 * lam) with hα
  have hαp : 0 < α := by rw [hα]; have : 0 < m2 - μ * lam := by linarith
                         positivity
  set β := l e
  have hE : ∀ t : ℝ, Esh (Phi0 μ) T m2 l (t • e) = -α * t ^ 2 + β * t := by
    intro t
    unfold Esh Phi0
    rw [map_smul, norm_smul, norm_smul, mul_pow, mul_pow, Real.norm_eq_abs, sq_abs, hTe, map_smul, smul_eq_mul, hα]
    field_simp; ring
  set s := (|β| + |C| + 1) / α + 1 with hsd
  have hX : 0 ≤ (|β| + |C| + 1) / α := by positivity
  have hs1 : 1 ≤ s := by rw [hsd]; linarith
  have hαs : |β| + |C| + 1 ≤ α * s := by
    rw [hsd, mul_add, mul_div_cancel₀ _ hαp.ne', mul_one]; linarith
  refine ⟨s • e, ?_⟩
  rw [hE]
  have hb : β * s ≤ |β| * s := mul_le_mul_of_nonneg_right (le_abs_self β) (by linarith)
  have hC : -|C| ≤ C := neg_abs_le C
  have k1 : s * (|β| + |C| + 1) ≤ α * s ^ 2 := by
    have := mul_le_mul_of_nonneg_left hαs (by linarith : (0 : ℝ) ≤ s); nlinarith
  have k2 : |C| + 1 ≤ s * (|C| + 1) := by nlinarith [abs_nonneg C]
  nlinarith

/-- (b) at the window edge (with l(e) = 0) the energy is constant along e -/
theorem flat_at_window {T : V →L[ℝ] H} {lam μ : ℝ} (hlam : 0 < lam) {e : V}
    (heig : ∀ u, lam * inner ℝ (T u) (T e) = inner ℝ u e) (l : V →L[ℝ] ℝ) (hl : l e = 0) (u : V) (t : ℝ) :
    Esh (Phi0 μ) T (μ * lam) l (u + t • e) = Esh (Phi0 μ) T (μ * lam) l u := by
  have hTe := Te_sq hlam heig
  have hc := heig u
  unfold Esh Phi0
  rw [map_add, map_smul, map_add, map_smul, hl, norm_add_sq_real, norm_add_sq_real, norm_smul, norm_smul,
    inner_smul_right, inner_smul_right, mul_pow, mul_pow, Real.norm_eq_abs, sq_abs, hTe, ← hc]
  field_simp; ring

/-- (b) at the window edge minimisers are never unique -/
theorem not_unique_at_window {T : V →L[ℝ] H} {lam μ : ℝ} (hlam : 0 < lam) {e : V} (he : e ≠ 0)
    (heig : ∀ u, lam * inner ℝ (T u) (T e) = inner ℝ u e) (l : V →L[ℝ] ℝ) (hl : l e = 0) :
    ¬ ∃! u, ∀ b, Esh (Phi0 μ) T (μ * lam) l u ≤ Esh (Phi0 μ) T (μ * lam) l b := by
  rintro ⟨u, hu, huniq⟩
  have h2 : ∀ b, Esh (Phi0 μ) T (μ * lam) l (u + (1 : ℝ) • e) ≤ Esh (Phi0 μ) T (μ * lam) l b := by
    intro b; rw [flat_at_window hlam heig l hl u 1]; exact hu b
  have := huniq _ h2
  apply he
  simpa using this

end Converse

section Box

open SOB1 SOB1.Box

variable {n : ℕ} (B : SOB1.Box n)

/-- the box's Poincare in the abstract form: ||U a||^2 <= lambda_min^-1 ||a||^2 -/
theorem box_poincare (a : V n) : ‖B.U a‖ ^ 2 ≤ B.lmin⁻¹ * ‖a‖ ^ 2 := by
  have := B.poincare a; rwa [B.Grad_norm] at this

/-- the first sine mode (all k_i = 1) in gradient coordinates -/
noncomputable def e1 : V n := lp.single 2 (0 : Mode n) (1 : ℝ)

theorem lam_zero : B.lam (0 : Mode n) = B.lmin := by
  unfold SOB1.Box.lam SOB1.Box.lmin; simp [kk]

theorem e1_ne_zero : (e1 : V n) ≠ 0 := by
  intro h
  have := congrArg (fun f : V n => f (0 : Mode n)) h
  simp [e1] at this

/-- the first sine mode attains Poincare: lambda_min <U u, U e1> = <u, e1> -/
theorem e1_eig (u : V n) : B.lmin * inner ℝ (B.U u) (B.U e1) = inner ℝ u e1 := by
  have hJ : B.W.J e1 = B.W.m 0 • (e1 : V n) := by
    ext k
    simp only [Weights.J, diag_apply, lp.coeFn_smul, Pi.smul_apply, smul_eq_mul, e1, lp.single_apply]
    by_cases hk : k = 0
    · subst hk; simp
    · simp [Pi.single_apply, hk]
  have hU : inner ℝ (B.U u) (B.U e1) = inner ℝ (B.W.J u) (B.W.J e1) := by
    simp only [SOB1.Box.U, ContinuousLinearMap.comp_apply, LinearIsometry.coe_toContinuousLinearMap,
      LinearIsometry.inner_map_map]
  rw [hU, hJ, inner_smul_right]
  unfold e1
  rw [lp.inner_single_right, lp.inner_single_right]
  simp only [Weights.J, diag_apply]
  have hm : B.W.m 0 * B.W.m 0 = 1 / B.lmin := by
    show (1 / Real.sqrt (B.lam 0)) * (1 / Real.sqrt (B.lam 0)) = _
    rw [lam_zero, div_mul_div_comm, one_mul, Real.mul_self_sqrt B.lmin_pos.le]
  have hl := B.lmin_pos
  simp only [RCLike.inner_apply, conj_trivial]
  calc B.lmin * (B.W.m 0 * (1 * (B.W.m 0 * u 0))) = B.lmin * (B.W.m 0 * B.W.m 0) * u 0 := by ring
    _ = 1 * u 0 := by rw [hm]; field_simp
    _ = 1 * u 0 := rfl

/-- the load l(z) = <rho, U z> -/
noncomputable def load (ρ : B.L2Q) : V n →L[ℝ] ℝ := (innerSL ℝ ρ).comp B.U

/-- (c) THE BOX WINDOW: -mu Lap u - mu_K^2 u = 4 pi G rho has exactly one H^1_0 minimiser when
    0 <= mu_K^2 < mu lambda_min, lambda_min = pi^2 sum 1/L_i^2 -/
theorem box_existsUnique {μ : ℝ} (hμ : 0 < μ) {m2 : ℝ} (hm : 0 ≤ m2) (hwin : m2 < μ * B.lmin) (ρ : B.L2Q) :
    ∃! u, ∀ b, Esh (Phi0 μ) B.U m2 (load B ρ) u ≤ Esh (Phi0 μ) B.U m2 (load B ρ) b :=
  shifted_existsUnique (by unfold Phi0; fun_prop) (c0 := 0) (Phi0_midSC μ)
    (fun a => by unfold Phi0; linarith) B.U B.lmin_pos (box_poincare B) hm hwin _

/-- (c) its weak EL: mu <grad u, grad z> - mu_K^2 <u, z> + <rho, z> = 0 for every z in H^1_0 -/
theorem box_weak_EL {μ m2 : ℝ} (ρ : B.L2Q) {u : V n}
    (hu : ∀ b, Esh (Phi0 μ) B.U m2 (load B ρ) u ≤ Esh (Phi0 μ) B.U m2 (load B ρ) b) (z : V n) :
    μ * inner ℝ (B.Grad u) (B.Grad z) - m2 * inner ℝ (B.U u) (B.U z) + inner ℝ ρ (B.U z) = 0 := by
  have hD : HasDerivAt (fun t : ℝ => Phi0 μ (u + t • z)) (μ * inner ℝ u z) 0 := by
    have e : (fun t : ℝ => Phi0 μ (u + t • z)) =
        fun t => μ / 2 * (‖u‖ ^ 2 + 2 * t * inner ℝ u z + t ^ 2 * ‖z‖ ^ 2) := by
      funext t; unfold Phi0
      rw [norm_add_sq_real, norm_smul, inner_smul_right, mul_pow, Real.norm_eq_abs, sq_abs]; ring
    rw [e]
    have h1 := ((((hasDerivAt_id' (x := (0 : ℝ))).const_mul 2).mul_const (inner ℝ u z)).const_add
      (‖u‖ ^ 2)).add ((hasDerivAt_pow 2 (0 : ℝ)).mul_const (‖z‖ ^ 2))
    exact (h1.const_mul (μ / 2)).congr_deriv (by simp; ring)
  have h := shifted_weak_EL hu z hD
  have hg : inner ℝ (B.Grad u) (B.Grad z) = inner ℝ u z := by
    simp only [SOB1.Box.Grad, LinearIsometry.coe_toContinuousLinearMap, LinearIsometry.inner_map_map]
  rw [hg]
  simpa [load] using h

/-- (c) above the window (mu_K^2 > mu lambda_min) no minimiser: the energy is unbounded below -/
theorem box_unbounded {μ m2 : ℝ} (hgt : μ * B.lmin < m2) (ρ : B.L2Q) (C : ℝ) :
    ∃ a, Esh (Phi0 μ) B.U m2 (load B ρ) a < C :=
  unbounded_above_window B.lmin_pos e1_ne_zero (e1_eig B) hgt _ C

/-- (c) at the window edge (mu_K^2 = mu lambda_min, rho orthogonal to the first mode) never unique -/
theorem box_not_unique {μ : ℝ} (ρ : B.L2Q) (hρ : inner ℝ ρ (B.U e1) = 0) :
    ¬ ∃! u, ∀ b, Esh (Phi0 μ) B.U (μ * B.lmin) (load B ρ) u ≤ Esh (Phi0 μ) B.U (μ * B.lmin) (load B ρ) b :=
  not_unique_at_window B.lmin_pos e1_ne_zero (e1_eig B) _ (by simpa [load] using hρ)

end Box

end DRV1.MS
