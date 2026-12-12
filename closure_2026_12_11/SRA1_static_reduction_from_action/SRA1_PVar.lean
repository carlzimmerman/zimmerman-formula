import SRA1_Static
import SRA1_Legendre
import FEQ1_MainAux

/-! # SRA1_PVar: block E (the P / multiplier equations of the chart action)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

The first variation of the matter action of (A) in P and the multiplier (metric and clock held), gam = 0,
W = Wlaw, on the static configuration, by dominated differentiation under the integral on the compact support:
the pointwise derivative comes from SRA1_Legendre's `var_P_law` (P = 0 included); the dominating bound uses that
the law's W is Lipschitz in the quadratic form G(P, P) while K |P| stays below a fixed value inside the domain
(`pv_Wlip`), so no derivative of |P| is taken. The equations follow by the fundamental lemma (FEQ1's
`fund_lemma`) on test variations of one P slot.
-/

noncomputable section
namespace SRA1
open BHS1.A5 BHS1.A6 HIL1 MeasureTheory
open scoped ContDiff

variable {U : Set ℝ} {N B p : ℝ → ℝ} {lam : X → ℝ}

lemma pv_F0 (mu K : ℝ) (W F : ℝ → ℝ) (j : Jet) : Ldens mu 0 K W F j = Ldens mu 0 K W (fun _ => 0) j := by
  simp [Ldens]

lemma pv_lam (mu K : ℝ) (W F : ℝ → ℝ) (j : Jet) (q : M4) (l : ℝ) :
    Ldens mu 0 K W F { j with dP := q, lam := l } =
      Ldens mu 0 K W F j + Sg j.G * ((l - j.lam) * ∑ a, j.nu a * j.P a) := by
  change Sg j.G * (mu ^ 2 * (j.Q - 1) ^ 2 / (2 * K) + ∑ a, ∑ b, j.G a b * j.P a * j.A b - W (K * j.Pn) -
      0 * F ({ j with dP := q, lam := l } : Jet).Pi + l * ∑ a, j.nu a * j.P a) =
    Sg j.G * (mu ^ 2 * (j.Q - 1) ^ 2 / (2 * K) + ∑ a, ∑ b, j.G a b * j.P a * j.A b - W (K * j.Pn) -
      0 * F j.Pi + j.lam * ∑ a, j.nu a * j.P a) + Sg j.G * ((l - j.lam) * ∑ a, j.nu a * j.P a)
  ring

lemma pv_line (mu K : ℝ) (W F : ℝ → ℝ) (j : Jet) (e : Fin 4 → ℝ) (ε : ℝ) :
    Ldens mu 0 K W F (jPl j e ε) - Ldens mu 0 K W F j =
      Sg j.G * (ε * ∑ a, ∑ b, j.G a b * e a * j.A b - (W (K * (jPl j e ε).Pn) - W (K * j.Pn)) +
        j.lam * (ε * ∑ a, j.nu a * e a)) := by
  change Sg j.G * (mu ^ 2 * (j.Q - 1) ^ 2 / (2 * K) + ∑ a, ∑ b, j.G a b * (j.P a + ε * e a) * j.A b -
      W (K * (jPl j e ε).Pn) - 0 * F (jPl j e ε).Pi + j.lam * ∑ a, j.nu a * (j.P a + ε * e a)) -
    Sg j.G * (mu ^ 2 * (j.Q - 1) ^ 2 / (2 * K) + ∑ a, ∑ b, j.G a b * j.P a * j.A b - W (K * j.Pn) -
      0 * F j.Pi + j.lam * ∑ a, j.nu a * j.P a) = _
  simp only [Fin.sum_univ_four]
  ring

lemma pv_pvj (N B p : ℝ → ℝ) (lam : X → ℝ) (δP : Fin 4 → X → ℝ) (δl : X → ℝ) (ε : ℝ) (x : X) :
    pvj N B p lam δP δl ε x = { jPl (sj N B p lam x) (fun c => δP c x) ε with
      dP := (pvj N B p lam δP δl ε x).dP, lam := lam x + ε * δl x } := rfl

lemma pv_split (mu K : ℝ) (W F : ℝ → ℝ) (N B p : ℝ → ℝ) (lam : X → ℝ) (δP : Fin 4 → X → ℝ) (δl : X → ℝ)
    (ε : ℝ) (x : X) :
    Ldens mu 0 K W F (pvj N B p lam δP δl ε x) - Ldens mu 0 K W F (sj N B p lam x) =
      Sg (sj N B p lam x).G * (ε * ∑ a, ∑ b, (sj N B p lam x).G a b * δP a x * (sj N B p lam x).A b
        - (W (K * (jPl (sj N B p lam x) (fun c => δP c x) ε).Pn) - W (K * (sj N B p lam x).Pn))
        + lam x * (ε * ∑ a, (sj N B p lam x).nu a * δP a x)
        + ε * δl x * ∑ a, (sj N B p lam x).nu a * ((sj N B p lam x).P a + ε * δP a x)) := by
  rw [pv_pvj, pv_lam]
  have h := pv_line mu K W F (sj N B p lam x) (fun c => δP c x) ε
  have e1 : (jPl (sj N B p lam x) (fun c => δP c x) ε).lam = lam x := rfl
  rw [e1]
  change Ldens mu 0 K W F (jPl (sj N B p lam x) (fun c => δP c x) ε) +
      Sg (sj N B p lam x).G * ((lam x + ε * δl x - lam x) *
        ∑ a, (sj N B p lam x).nu a * ((sj N B p lam x).P a + ε * δP a x)) - _ = _
  have e2 : (sj N B p lam x).lam = lam x := rfl
  rw [e2] at h
  linear_combination h

/-- the pointwise derivative along the P / multiplier line, at any jet inside W's domain. -/
lemma pv_deriv_jet {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (mu : ℝ) (F : ℝ → ℝ) (N B p : ℝ → ℝ) (lam : X → ℝ)
    (δP : Fin 4 → X → ℝ) (δl : X → ℝ) (x : X) (hdom : K * (sj N B p lam x).Pn < a0)
    (hP : 0 < ∑ a, ∑ b, (sj N B p lam x).G a b * (sj N B p lam x).P a * (sj N B p lam x).P b ∨
      (sj N B p lam x).P = 0) :
    HasDerivAt (fun ε => Ldens mu 0 K (Wlaw a0 K) F (pvj N B p lam δP δl ε x) -
        Ldens mu 0 K (Wlaw a0 K) F (sj N B p lam x))
      ((∑ c, EPj a0 K (sj N B p lam x) c * δP c x) + Elamj (sj N B p lam x) * δl x) 0 := by
  have hL := var_P_law mu 0 K a0 (F := fun _ => 0) (f1 := 0) ha hK (sj N B p lam x) (fun c => δP c x) hdom hP
    (hasDerivAt_const _ _)
  have hfun : (fun ε => Ldens mu 0 K (Wlaw a0 K) F (pvj N B p lam δP δl ε x) -
        Ldens mu 0 K (Wlaw a0 K) F (sj N B p lam x)) =
      fun ε => (Ldens mu 0 K (Wlaw a0 K) (fun _ => 0) (jPl (sj N B p lam x) (fun c => δP c x) ε) -
          Ldens mu 0 K (Wlaw a0 K) (fun _ => 0) (sj N B p lam x)) +
        Sg (sj N B p lam x).G * (δl x * ((∑ a, (sj N B p lam x).nu a * (sj N B p lam x).P a) * ε +
          (∑ a, (sj N B p lam x).nu a * δP a x) * ε ^ 2)) := by
    funext ε
    rw [pv_split, pv_line]
    simp only [Fin.sum_univ_four]
    change _ = _ * (_ - _ + lam x * _) + _
    ring
  rw [hfun]
  have hq : HasDerivAt (fun ε : ℝ => Sg (sj N B p lam x).G * (δl x * ((∑ a, (sj N B p lam x).nu a *
        (sj N B p lam x).P a) * ε + (∑ a, (sj N B p lam x).nu a * δP a x) * ε ^ 2)))
      (Sg (sj N B p lam x).G * (δl x * ((∑ a, (sj N B p lam x).nu a * (sj N B p lam x).P a) * 1 +
        (∑ a, (sj N B p lam x).nu a * δP a x) * (↑2 * (0:ℝ) ^ (2 - 1) * 1)))) 0 := by
    have h1 := (hasDerivAt_id (0:ℝ)).const_mul (∑ a, (sj N B p lam x).nu a * (sj N B p lam x).P a)
    have h2 := ((hasDerivAt_id (0:ℝ)).pow 2).const_mul (∑ a, (sj N B p lam x).nu a * δP a x)
    simp only [id] at h1 h2
    exact ((h1.add h2).const_mul (δl x)).const_mul (Sg (sj N B p lam x).G)
  refine ((hL.sub_const _).add hq).congr_deriv ?_
  simp only [EPj, Elamj, Fin.sum_univ_four]
  generalize a0 - K * (sj N B p lam x).Pn = d
  ring

/-- the quadratic form G(P + eps dP, P + eps dP) on the static configuration, explicitly. -/
def pv_s (N B p : ℝ → ℝ) (δP : Fin 4 → X → ℝ) (ε : ℝ) (x : X) : ℝ :=
  -(N (x 1) ^ 2)⁻¹ * (ε * δP 0 x) ^ 2 + (B (x 1) ^ 2)⁻¹ * (p (x 1) + ε * δP 1 x) ^ 2 +
    (B (x 1) ^ 2 * x 1 ^ 2)⁻¹ * (ε * δP 2 x) ^ 2 + (B (x 1) ^ 2 * x 1 ^ 2 * Real.sin (x 2) ^ 2)⁻¹ * (ε * δP 3 x) ^ 2

lemma pv_Pn_line (N B p : ℝ → ℝ) (lam : X → ℝ) (δP : Fin 4 → X → ℝ) (ε : ℝ) (x : X) :
    (jPl (sj N B p lam x) (fun c => δP c x) ε).Pn = Real.sqrt (pv_s N B p δP ε x) := by
  simp only [Jet.Pn, jPl]
  congr 1
  simp only [Fin.sum_univ_four]
  simp [sj, FEQ1.cj, mat, sGf, scf, sP, pv_s]
  ring

lemma pv_Pn0 (N B p : ℝ → ℝ) (lam : X → ℝ) (δP : Fin 4 → X → ℝ) (x : X) :
    (sj N B p lam x).Pn = Real.sqrt (pv_s N B p δP 0 x) := by
  simp only [Jet.Pn]
  congr 1
  simp only [Fin.sum_univ_four]
  simp [sj, FEQ1.cj, mat, sGf, scf, sP, pv_s]
  ring

lemma pv_s0 (N B p : ℝ → ℝ) (δP : Fin 4 → X → ℝ) (x : X) :
    pv_s N B p δP 0 x = (B (x 1) ^ 2)⁻¹ * p (x 1) ^ 2 := by
  simp [pv_s]

/-- the matter difference on the chart, explicitly. -/
lemma pv_red (hS : SData U N B) {x : X} (hx : x ∈ D6 U) (mu K : ℝ) (W F : ℝ → ℝ) (δP : Fin 4 → X → ℝ)
    (δl : X → ℝ) (ε : ℝ) :
    Ldens mu 0 K W F (pvj N B p lam δP δl ε x) - Ldens mu 0 K W F (sj N B p lam x) =
      sq (sGf N B) x * (ε * (δP 1 x * deriv N (x 1) / (N (x 1) * B (x 1) ^ 2))
        - (W (K * Real.sqrt (pv_s N B p δP ε x)) - W (K * Real.sqrt (pv_s N B p δP 0 x)))
        + ε * (lam x * δP 0 x / N (x 1)) + ε ^ 2 * (δl x * δP 0 x / N (x 1))) := by
  have hN := (hS.N_pos _ hx.1).ne'
  have hB := (hS.B_pos _ hx.1).ne'
  rw [pv_split, pv_Pn_line, pv_Pn0 N B p lam δP x]
  have hG : (sj N B p lam x).G = fun a b => scf N B (x 1) (x 2) a b := rfl
  have hPP : (sj N B p lam x).P = fun c => if c = 1 then p (x 1) else 0 := rfl
  simp only [Fin.sum_univ_four, nu_static hS hx, A_static hS hx, hG, hPP]
  have hsg : Sg (fun a b => scf N B (x 1) (x 2) a b) = sq (sGf N B) x := rfl
  rw [hsg]
  simp [scf]
  field_simp
  simp

lemma pv_GPP (N B p : ℝ → ℝ) (lam : X → ℝ) (x : X) :
    ∑ a, ∑ b, (sj N B p lam x).G a b * (sj N B p lam x).P a * (sj N B p lam x).P b =
      (B (x 1) ^ 2)⁻¹ * p (x 1) ^ 2 := by
  simp only [Fin.sum_univ_four]
  simp [sj, FEQ1.cj, mat, sGf, scf, sP]
  ring

lemma pv_hP (N B p : ℝ → ℝ) (lam : X → ℝ) (x : X) (hB : B (x 1) ≠ 0) :
    0 < ∑ a, ∑ b, (sj N B p lam x).G a b * (sj N B p lam x).P a * (sj N B p lam x).P b ∨
      (sj N B p lam x).P = 0 := by
  rw [pv_GPP]
  by_cases h : p (x 1) = 0
  · right; funext c; simp [sj, FEQ1.cj, sP, h]
  · left; exact mul_pos (inv_pos.mpr (by positivity)) (by positivity)

lemma pv_sqrt_sq (s : ℝ) : Real.sqrt s ^ 2 = max s 0 := by
  rcases le_total 0 s with h | h
  · rw [Real.sq_sqrt h, max_eq_left h]
  · rw [Real.sqrt_eq_zero'.mpr h, max_eq_right h]; ring

/-- the law's W term is Lipschitz in the quadratic form G(P, P) while K |P| stays below a fixed v1 inside the
domain (no differentiability of |P| needed). -/
lemma pv_Wlip {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) {v1 : ℝ} (hv1 : K * v1 < a0) {s s' : ℝ}
    (hs : Real.sqrt s ≤ v1) (hs' : Real.sqrt s' ≤ v1) :
    |Wlaw a0 K (K * Real.sqrt s) - Wlaw a0 K (K * Real.sqrt s')| ≤ a0 * K / (a0 - K * v1) * |s - s'| := by
  set u := Real.sqrt s
  set u' := Real.sqrt s'
  have hu : 0 ≤ u := Real.sqrt_nonneg _
  have hu' : 0 ≤ u' := Real.sqrt_nonneg _
  have hd : 0 < a0 - K * v1 := by linarith
  set C := a0 * K / (a0 - K * v1)
  have hC : 0 ≤ C := div_nonneg (by positivity) hd.le
  have hder : ∀ v ∈ Set.uIcc u' u, HasDerivWithinAt (fun v => Wlaw a0 K (K * v))
      (a0 * (K * v) / (K * (a0 - K * v)) * K) (Set.uIcc u' u) v := by
    intro v hv
    have hv1' : v ≤ v1 := by
      rcases Set.mem_uIcc.mp hv with ⟨_, h⟩ | ⟨_, h⟩ <;> linarith
    have hKv : K * v < a0 := lt_of_le_of_lt (mul_le_mul_of_nonneg_left hv1' hK.le) hv1
    have h1 := (Wlaw_hasDeriv ha hK hKv).comp v ((hasDerivAt_id v).const_mul K)
    simp only [mul_one] at h1
    exact (by simpa [Function.comp_def, mul_one] using h1 : HasDerivAt (fun v => Wlaw a0 K (K * v))
      (a0 * (K * v) / (K * (a0 - K * v)) * K) v).hasDerivWithinAt
  have hbd : ∀ v ∈ Set.uIcc u' u, ‖a0 * (K * v) / (K * (a0 - K * v)) * K‖ ≤ C * (u + u') := by
    intro v hv
    have hv0 : 0 ≤ v := by
      rcases Set.mem_uIcc.mp hv with ⟨h, _⟩ | ⟨h, _⟩ <;> linarith
    have hvm : v ≤ u + u' := by
      rcases Set.mem_uIcc.mp hv with ⟨_, h⟩ | ⟨_, h⟩ <;> linarith
    have hv1' : v ≤ v1 := by
      rcases Set.mem_uIcc.mp hv with ⟨_, h⟩ | ⟨_, h⟩ <;> linarith
    have hdv : a0 - K * v1 ≤ a0 - K * v := by nlinarith
    have e : a0 * (K * v) / (K * (a0 - K * v)) * K = a0 * K * v / (a0 - K * v) := by
      field_simp
    rw [e, Real.norm_eq_abs, abs_of_nonneg (div_nonneg (by positivity) (by linarith))]
    calc a0 * K * v / (a0 - K * v) ≤ a0 * K * v / (a0 - K * v1) :=
          div_le_div_of_nonneg_left (by positivity) hd hdv
      _ = C * v := by simp only [C]; ring
      _ ≤ C * (u + u') := mul_le_mul_of_nonneg_left hvm hC
  have hmv := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le hder hbd (convex_uIcc u' u)
    Set.left_mem_uIcc Set.right_mem_uIcc
  rw [Real.norm_eq_abs, Real.norm_eq_abs] at hmv
  have hsq : (u + u') * |u - u'| ≤ |s - s'| := by
    have e1 : (u + u') * |u - u'| = |u ^ 2 - u' ^ 2| := by
      rw [show u ^ 2 - u' ^ 2 = (u + u') * (u - u') by ring, abs_mul, abs_of_nonneg (by linarith : 0 ≤ u + u')]
    rw [e1, pv_sqrt_sq, pv_sqrt_sq]
    exact abs_max_sub_max_le_abs _ _ _
  calc |Wlaw a0 K (K * u) - Wlaw a0 K (K * u')| ≤ C * (u + u') * |u - u'| := hmv
    _ = C * ((u + u') * |u - u'|) := by ring
    _ ≤ C * |s - s'| := mul_le_mul_of_nonneg_left hsq hC

lemma pv_c1 {h : ℝ → ℝ} (hh : ContinuousOn h U) : ContinuousOn (fun x : X => h (x 1)) (D6 U) :=
  hh.comp (continuous_apply 1).continuousOn (fun _ hx => hx.1)

lemma pv_bd {Kc : Set X} (hKc : IsCompact Kc) (hsub : Kc ⊆ D6 U) {g : X → ℝ} (hg : ContinuousOn g (D6 U)) :
    ∃ M, 0 ≤ M ∧ ∀ x ∈ Kc, |g x| ≤ M := by
  obtain ⟨M, hM⟩ := hKc.exists_bound_of_continuousOn (hg.mono hsub)
  exact ⟨|M|, abs_nonneg _, fun x hx => (Real.norm_eq_abs _ ▸ hM x hx).trans (le_abs_self _)⟩

lemma pv_sq_cont (hS : SData U N B) : ContinuousOn (fun x => sq (sGf N B) x) (D6 U) := by
  have hN := hS.N_smooth.continuousOn
  have hB := hS.B_smooth.continuousOn
  refine (((((pv_c1 hN).mul ((pv_c1 hB).pow 3)).mul ((continuous_apply 1).continuousOn.pow 2)).mul
    (Real.continuous_sin.comp (continuous_apply 2)).continuousOn)).congr fun x hx => ?_
  exact sq_static hS hx

lemma pv_dN_cont (hS : SData U N B) : ContinuousOn (deriv N) U :=
  hS.N_smooth.continuousOn_deriv_of_isOpen hS.hU (by simp)

lemma pv_Wcont {a0 K : ℝ} (ha : 0 < a0) {g : X → ℝ} {S : Set X} (hg : ContinuousOn g S)
    (hlt : ∀ x ∈ S, K * Real.sqrt (g x) < a0) : ContinuousOn (fun x => Wlaw a0 K (K * Real.sqrt (g x))) S := by
  have hs : ContinuousOn (fun x => K * Real.sqrt (g x)) S := continuousOn_const.mul hg.sqrt
  unfold Wlaw
  refine continuousOn_const.mul ((hs.div_const a0).neg.sub ((continuousOn_const.sub (hs.div_const a0)).log ?_))
  intro x hx
  have h1 : K * Real.sqrt (g x) / a0 < 1 := (div_lt_one ha).mpr (hlt x hx)
  show 1 - K * Real.sqrt (g x) / a0 ≠ 0
  exact ne_of_gt (by linarith)


/-- the slot test variation: a bump on the P slot c, nothing in lam. -/
def pv_tv (φ : X → ℝ) (c : Fin 4) : Fin 4 → X → ℝ := fun c' => if c' = c then φ else fun _ => 0

lemma pv_tv_PVar {φ : X → ℝ} (hφ : ContDiff ℝ ∞ φ) (hcs : HasCompactSupport φ) (hsU : tsupport φ ⊆ D6 U)
    (c : Fin 4) : PVar U (pv_tv φ c) (fun _ => 0) (tsupport φ) where
  cP := fun c' => by
    unfold pv_tv; split_ifs
    · exact hφ
    · exact contDiff_const
  cl := contDiff_const
  hK := hcs
  hKD := hsU
  sP := fun c' => by
    unfold pv_tv; split_ifs
    · exact subset_rfl
    · simp
  sl := by simp

lemma pv_sq_ne (hS : SData U N B) {x : X} (hx : x ∈ D6 U) : sq (sGf N B) x ≠ 0 := by
  rw [sq_static hS hx]
  have := hS.N_pos _ hx.1; have := hS.B_pos _ hx.1; have := hS.pos _ hx.1; have := hx.2
  positivity


/-- E1: first variation of the matter action in P and lam (metric and clock held), gam = 0, W = Wlaw, p inside W's
domain on U: d/deps at 0 = int [ sum_c E_P^c dP_c + E_lam dlam ]. -/
theorem pvar_value (hS : SData U N B) {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (mu : ℝ) (F : ℝ → ℝ)
    (hp : ContinuousOn p U) (hdom : ∀ r ∈ U, K * |p r| / B r < a0) (hl : ContinuousOn lam (D6 U))
    {δP : Fin 4 → X → ℝ} {δl : X → ℝ} {Kc : Set X} (hV : PVar U δP δl Kc) :
    HasDerivAt (dSP a0 mu K F N B p lam δP δl)
      (∫ x, ((∑ c, EPj a0 K (sj N B p lam x) c * δP c x) + Elamj (sj N B p lam x) * δl x)) 0 := by
  have hU6 : IsOpen (D6 U) := isOpen_D6 hS.hU
  set f : ℝ → X → ℝ := fun ε x => Ldens mu 0 K (Wlaw a0 K) F (pvj N B p lam δP δl ε x) -
    Ldens mu 0 K (Wlaw a0 K) F (sj N B p lam x) with hfdef
  set Fp : X → ℝ := fun x => (∑ c, EPj a0 K (sj N B p lam x) c * δP c x) + Elamj (sj N B p lam x) * δl x
    with hFp
  have hPz : ∀ x, x ∉ Kc → ∀ c, δP c x = 0 := fun x hx c => FEQ1.zero_off (hV.sP c) hx
  have hlz : ∀ x, x ∉ Kc → δl x = 0 := fun x hx => FEQ1.zero_off hV.sl hx
  have hoff : ∀ x, x ∉ Kc → ∀ ε, f ε x = 0 := by
    intro x hx ε
    simp only [hfdef]
    rw [pv_split, pv_Pn_line, pv_Pn0 N B p lam δP x]
    have : pv_s N B p δP ε x = pv_s N B p δP 0 x := by simp [pv_s, hPz x hx]
    simp [this, hPz x hx, hlz x hx]
  have hFp_off : ∀ x, x ∉ Kc → Fp x = 0 := by
    intro x hx; simp [hFp, hPz x hx, hlz x hx]
  have hf0 : ∀ x, f 0 x = 0 := by
    intro x
    simp only [hfdef]
    rw [pv_split, pv_Pn_line, pv_Pn0 N B p lam δP x]
    simp
  -- pointwise derivative
  have hderiv : ∀ x, HasDerivAt (fun ε => f ε x) (Fp x) 0 := by
    intro x
    by_cases hx : x ∈ Kc
    · have hx6 := hV.hKD hx
      have hB := hS.B_pos _ hx6.1
      have hd : K * (sj N B p lam x).Pn < a0 := by
        rw [Pn_static hS hx6, ← mul_div_assoc]; exact hdom _ hx6.1
      exact pv_deriv_jet ha hK mu F N B p lam δP δl x hd (pv_hP N B p lam x hB.ne')
    · rw [hFp_off x hx, show (fun ε => f ε x) = fun _ => 0 from funext (hoff x hx)]
      exact hasDerivAt_const _ _
  -- continuity of the carriers on the chart
  have hNc := hS.N_smooth.continuousOn
  have hBc := hS.B_smooth.continuousOn
  have hNne : ∀ x ∈ D6 U, N (x 1) ≠ 0 := fun x hx => (hS.N_pos _ hx.1).ne'
  have hBne : ∀ x ∈ D6 U, B (x 1) ≠ 0 := fun x hx => (hS.B_pos _ hx.1).ne'
  have hrne : ∀ x ∈ D6 U, x 1 ≠ 0 := fun x hx => (hS.pos _ hx.1).ne'
  have hsne : ∀ x ∈ D6 U, Real.sin (x 2) ≠ 0 := fun x hx => hx.2.ne'
  have cN := pv_c1 hNc
  have cB := pv_c1 hBc
  have cdN := pv_c1 (pv_dN_cont hS)
  have cp := pv_c1 hp
  have cr : ContinuousOn (fun x : X => x 1) (D6 U) := (continuous_apply 1).continuousOn
  have cs : ContinuousOn (fun x : X => Real.sin (x 2)) (D6 U) :=
    (Real.continuous_sin.comp (continuous_apply 2)).continuousOn
  have cδ : ∀ c, ContinuousOn (δP c) (D6 U) := fun c => (hV.cP c).continuous.continuousOn
  have cl : ContinuousOn δl (D6 U) := hV.cl.continuous.continuousOn
  have hsqc := pv_sq_cont hS
  have hB2 : ∀ x ∈ D6 U, B (x 1) ^ 2 ≠ 0 := fun x hx => pow_ne_zero 2 (hBne x hx)
  have c1 : ContinuousOn (fun x => δP 1 x * deriv N (x 1) / (N (x 1) * B (x 1) ^ 2)) (D6 U) :=
    ((cδ 1).mul cdN).div (cN.mul (cB.pow 2)) fun x hx => mul_ne_zero (hNne x hx) (hB2 x hx)
  have c2 : ContinuousOn (fun x => lam x * δP 0 x / N (x 1)) (D6 U) := (hl.mul (cδ 0)).div cN hNne
  have c3 : ContinuousOn (fun x => δl x * δP 0 x / N (x 1)) (D6 U) := (cl.mul (cδ 0)).div cN hNne
  have ca : ContinuousOn (fun x => 2 * (B (x 1) ^ 2)⁻¹ * p (x 1) * δP 1 x) (D6 U) :=
    ((continuousOn_const.mul ((cB.pow 2).inv₀ hB2)).mul cp).mul (cδ 1)
  have cb : ContinuousOn (fun x => -(N (x 1) ^ 2)⁻¹ * δP 0 x ^ 2 + (B (x 1) ^ 2)⁻¹ * δP 1 x ^ 2 +
      (B (x 1) ^ 2 * x 1 ^ 2)⁻¹ * δP 2 x ^ 2 + (B (x 1) ^ 2 * x 1 ^ 2 * Real.sin (x 2) ^ 2)⁻¹ * δP 3 x ^ 2)
      (D6 U) := by
    refine ((((cN.pow 2).inv₀ fun x hx => pow_ne_zero 2 (hNne x hx)).neg.mul ((cδ 0).pow 2)).add
      (((cB.pow 2).inv₀ hB2).mul ((cδ 1).pow 2))).add ?_ |>.add ?_
    · exact (((cB.pow 2).mul (cr.pow 2)).inv₀ fun x hx => mul_ne_zero (hB2 x hx) (pow_ne_zero 2 (hrne x hx))).mul
        ((cδ 2).pow 2)
    · exact ((((cB.pow 2).mul (cr.pow 2)).mul (cs.pow 2)).inv₀ fun x hx =>
        mul_ne_zero (mul_ne_zero (hB2 x hx) (pow_ne_zero 2 (hrne x hx))) (pow_ne_zero 2 (hsne x hx))).mul
        ((cδ 3).pow 2)
  have cgm : ContinuousOn (fun x => |p (x 1)| / B (x 1)) (D6 U) := cp.abs.div cB hBne
  have cps : ∀ ε, ContinuousOn (fun x => pv_s N B p δP ε x) (D6 U) := by
    intro ε
    unfold pv_s
    refine ((((cN.pow 2).inv₀ fun x hx => pow_ne_zero 2 (hNne x hx)).neg.mul
      ((continuousOn_const.mul (cδ 0)).pow 2)).add
      (((cB.pow 2).inv₀ hB2).mul ((cp.add (continuousOn_const.mul (cδ 1))).pow 2))).add ?_ |>.add ?_
    · exact (((cB.pow 2).mul (cr.pow 2)).inv₀ fun x hx => mul_ne_zero (hB2 x hx) (pow_ne_zero 2 (hrne x hx))).mul
        ((continuousOn_const.mul (cδ 2)).pow 2)
    · exact ((((cB.pow 2).mul (cr.pow 2)).mul (cs.pow 2)).inv₀ fun x hx =>
        mul_ne_zero (mul_ne_zero (hB2 x hx) (pow_ne_zero 2 (hrne x hx))) (pow_ne_zero 2 (hsne x hx))).mul
        ((continuousOn_const.mul (cδ 3)).pow 2)
  have hsdiff : ∀ ε x, pv_s N B p δP ε x = pv_s N B p δP 0 x +
      (ε * (2 * (B (x 1) ^ 2)⁻¹ * p (x 1) * δP 1 x) + ε ^ 2 * (-(N (x 1) ^ 2)⁻¹ * δP 0 x ^ 2 +
        (B (x 1) ^ 2)⁻¹ * δP 1 x ^ 2 + (B (x 1) ^ 2 * x 1 ^ 2)⁻¹ * δP 2 x ^ 2 +
        (B (x 1) ^ 2 * x 1 ^ 2 * Real.sin (x 2) ^ 2)⁻¹ * δP 3 x ^ 2)) := by
    intro ε x; simp only [pv_s]; ring
  have hs0 : ∀ x ∈ D6 U, pv_s N B p δP 0 x = (|p (x 1)| / B (x 1)) ^ 2 := by
    intro x hx; rw [pv_s0, div_pow, sq_abs]; field_simp
  -- bounds on the compact support
  obtain ⟨m, hm0, hmK, hm⟩ : ∃ m, 0 ≤ m ∧ K * m < a0 ∧ ∀ x ∈ Kc, |p (x 1)| / B (x 1) ≤ m := by
    rcases Kc.eq_empty_or_nonempty with h | h
    · exact ⟨0, le_rfl, by linarith, by simp [h]⟩
    · obtain ⟨x0, hx0, hmax⟩ := hV.hK.exists_isMaxOn h (cgm.mono hV.hKD)
      refine ⟨|p (x0 1)| / B (x0 1), div_nonneg (abs_nonneg _) (hS.B_pos _ (hV.hKD hx0).1).le, ?_,
        fun x hx => hmax hx⟩
      rw [← mul_div_assoc]; exact hdom _ (hV.hKD hx0).1
  obtain ⟨Ms, hMs0, hMs⟩ := pv_bd hV.hK hV.hKD hsqc
  obtain ⟨M1, hM10, hM1⟩ := pv_bd hV.hK hV.hKD c1
  obtain ⟨M2, hM20, hM2⟩ := pv_bd hV.hK hV.hKD c2
  obtain ⟨M3, hM30, hM3⟩ := pv_bd hV.hK hV.hKD c3
  obtain ⟨Ma, hMa0, hMa⟩ := pv_bd hV.hK hV.hKD ca
  obtain ⟨Mb, hMb0, hMb⟩ := pv_bd hV.hK hV.hKD cb
  set v1 := (m + a0 / K) / 2 with hv1def
  have hmK' : m < a0 / K := by rw [lt_div_iff₀ hK]; linarith
  have hv1 : K * v1 < a0 := by
    have : K * v1 = (K * m + a0) / 2 := by rw [hv1def]; field_simp
    rw [this]; linarith
  have hmv : m < v1 := by rw [hv1def]; linarith
  have hgap : 0 < v1 ^ 2 - m ^ 2 := by nlinarith
  set Cw := a0 * K / (a0 - K * v1) with hCwdef
  have hCw : 0 ≤ Cw := div_nonneg (by positivity) (by linarith)
  set e := min 1 ((v1 ^ 2 - m ^ 2) / (Ma + Mb + 1)) with hedef
  have he : 0 < e := lt_min one_pos (div_pos hgap (by linarith))
  have hwin : ∀ ε, |ε| < e → ∀ x ∈ Kc, Real.sqrt (pv_s N B p δP ε x) ≤ v1 ∧
      |pv_s N B p δP ε x - pv_s N B p δP 0 x| ≤ |ε| * (Ma + Mb) := by
    intro ε hε x hx
    have hx6 := hV.hKD hx
    have he1 : |ε| ≤ 1 := (hε.trans_le (min_le_left _ _)).le
    have he2 : |ε| * (Ma + Mb + 1) < v1 ^ 2 - m ^ 2 := by
      have := hε.trans_le (min_le_right _ _)
      rwa [lt_div_iff₀ (by linarith)] at this
    have hdiff : |pv_s N B p δP ε x - pv_s N B p δP 0 x| ≤ |ε| * (Ma + Mb) := by
      rw [hsdiff ε x, add_sub_cancel_left]
      have t1 := hMa x hx
      have t2 := hMb x hx
      have hee : |ε| ^ 2 ≤ |ε| := by nlinarith [abs_nonneg ε]
      calc _ ≤ |ε * (2 * (B (x 1) ^ 2)⁻¹ * p (x 1) * δP 1 x)| + |ε ^ 2 * (-(N (x 1) ^ 2)⁻¹ * δP 0 x ^ 2 +
              (B (x 1) ^ 2)⁻¹ * δP 1 x ^ 2 + (B (x 1) ^ 2 * x 1 ^ 2)⁻¹ * δP 2 x ^ 2 +
              (B (x 1) ^ 2 * x 1 ^ 2 * Real.sin (x 2) ^ 2)⁻¹ * δP 3 x ^ 2)| := abs_add_le _ _
        _ ≤ |ε| * Ma + |ε| ^ 2 * Mb := by
            rw [abs_mul ε, abs_mul (ε ^ 2), abs_pow]
            exact add_le_add (mul_le_mul_of_nonneg_left t1 (abs_nonneg _))
              (mul_le_mul_of_nonneg_left t2 (by positivity))
        _ ≤ |ε| * Ma + |ε| * Mb := by nlinarith
        _ = |ε| * (Ma + Mb) := by ring
    refine ⟨?_, hdiff⟩
    have hle0 : pv_s N B p δP 0 x ≤ m ^ 2 := by
      rw [hs0 x hx6]
      exact pow_le_pow_left₀ (div_nonneg (abs_nonneg _) (hS.B_pos _ hx6.1).le) (hm x hx) 2
    have hle : pv_s N B p δP ε x ≤ v1 ^ 2 := by
      have := (abs_le.mp hdiff).2
      nlinarith [abs_nonneg ε]
    calc Real.sqrt (pv_s N B p δP ε x) ≤ Real.sqrt (v1 ^ 2) := Real.sqrt_le_sqrt hle
      _ = v1 := Real.sqrt_sq (by linarith)
  set C := Ms * (M1 + Cw * (Ma + Mb) + M2 + M3) with hCdef
  have hC : ∀ x ∈ Kc, ∀ ε, |ε| < e → |f ε x| ≤ C * |ε| := by
    intro x hx ε hε
    have hx6 := hV.hKD hx
    have he1 : |ε| ≤ 1 := (hε.trans_le (min_le_left _ _)).le
    obtain ⟨hw1, hw2⟩ := hwin ε hε x hx
    obtain ⟨hw01, -⟩ := hwin 0 (by simpa using he) x hx
    have hW := (pv_Wlip ha hK hv1 hw1 hw01).trans (mul_le_mul_of_nonneg_left hw2 hCw)
    simp only [hfdef]
    rw [pv_red hS hx6]
    have t1 : |ε * (δP 1 x * deriv N (x 1) / (N (x 1) * B (x 1) ^ 2))| ≤ |ε| * M1 := by
      rw [abs_mul]; exact mul_le_mul_of_nonneg_left (hM1 x hx) (abs_nonneg _)
    have t3 : |ε * (lam x * δP 0 x / N (x 1))| ≤ |ε| * M2 := by
      rw [abs_mul]; exact mul_le_mul_of_nonneg_left (hM2 x hx) (abs_nonneg _)
    have t4 : |ε ^ 2 * (δl x * δP 0 x / N (x 1))| ≤ |ε| * M3 := by
      rw [abs_mul, abs_pow]
      have hee : |ε| ^ 2 ≤ |ε| := by nlinarith [abs_nonneg ε]
      calc |ε| ^ 2 * |δl x * δP 0 x / N (x 1)| ≤ |ε| ^ 2 * M3 :=
            mul_le_mul_of_nonneg_left (hM3 x hx) (by positivity)
        _ ≤ |ε| * M3 := mul_le_mul_of_nonneg_right hee hM30
    set a1 := ε * (δP 1 x * deriv N (x 1) / (N (x 1) * B (x 1) ^ 2))
    set a2 := Wlaw a0 K (K * Real.sqrt (pv_s N B p δP ε x)) - Wlaw a0 K (K * Real.sqrt (pv_s N B p δP 0 x))
    set a3 := ε * (lam x * δP 0 x / N (x 1))
    set a4 := ε ^ 2 * (δl x * δP 0 x / N (x 1))
    have hin : |a1 - a2 + a3 + a4| ≤ |ε| * (M1 + Cw * (Ma + Mb) + M2 + M3) := by
      calc |a1 - a2 + a3 + a4| ≤ |a1| + |a2| + |a3| + |a4| := by
            have h1 := abs_add_le (a1 - a2 + a3) a4
            have h2 := abs_add_le (a1 - a2) a3
            have h3 := FEQ1.abs_sub_le' a1 a2
            linarith
        _ ≤ |ε| * M1 + Cw * (|ε| * (Ma + Mb)) + |ε| * M2 + |ε| * M3 := by linarith
        _ = _ := by ring
    rw [abs_mul]
    calc |sq (sGf N B) x| * |a1 - a2 + a3 + a4| ≤ Ms * (|ε| * (M1 + Cw * (Ma + Mb) + M2 + M3)) :=
          mul_le_mul (hMs x hx) hin (abs_nonneg _) hMs0
      _ = C * |ε| := by rw [hCdef]; ring
  -- measurability of the integrand for small eps
  have hmeas : ∀ ε, |ε| < e → AEStronglyMeasurable (f ε) volume := by
    intro ε hε
    have hind : f ε = Kc.indicator (fun x => sq (sGf N B) x * (ε * (δP 1 x * deriv N (x 1) / (N (x 1) * B (x 1) ^ 2))
        - (Wlaw a0 K (K * Real.sqrt (pv_s N B p δP ε x)) - Wlaw a0 K (K * Real.sqrt (pv_s N B p δP 0 x)))
        + ε * (lam x * δP 0 x / N (x 1)) + ε ^ 2 * (δl x * δP 0 x / N (x 1)))) := by
      funext x
      by_cases hx : x ∈ Kc
      · rw [Set.indicator_of_mem hx]; exact pv_red hS (hV.hKD hx) mu K (Wlaw a0 K) F δP δl ε
      · rw [Set.indicator_of_notMem hx]; exact hoff x hx ε
    rw [hind, aestronglyMeasurable_indicator_iff hV.hK.measurableSet]
    have hlt : ∀ ε', |ε'| < e → ∀ x ∈ Kc, K * Real.sqrt (pv_s N B p δP ε' x) < a0 := fun ε' hε' x hx =>
      lt_of_le_of_lt (mul_le_mul_of_nonneg_left (hwin ε' hε' x hx).1 hK.le) hv1
    have cW := pv_Wcont (K := K) ha ((cps ε).mono hV.hKD) (hlt ε hε)
    have cW0 := pv_Wcont (K := K) ha ((cps 0).mono hV.hKD) (hlt 0 (by simpa using he))
    refine ContinuousOn.aestronglyMeasurable ?_ hV.hK.measurableSet
    exact (hsqc.mono hV.hKD).mul ((((continuousOn_const.mul (c1.mono hV.hKD)).sub (cW.sub cW0)).add
      (continuousOn_const.mul (c2.mono hV.hKD))).add (continuousOn_const.mul (c3.mono hV.hKD)))
  -- the derivative density is continuous and compactly supported
  have hden : ∀ x ∈ D6 U, a0 - K * (|p (x 1)| / B (x 1)) ≠ 0 := by
    intro x hx; have := hdom _ hx.1; rw [← mul_div_assoc]; linarith
  have cFe : ContinuousOn (fun x => sq (sGf N B) x * (lam x / N (x 1) * δP 0 x +
      (deriv N (x 1) / N (x 1) - a0 * K * p (x 1) / (a0 - K * (|p (x 1)| / B (x 1)))) / B (x 1) ^ 2 * δP 1 x))
      (D6 U) :=
    hsqc.mul (((hl.div cN hNne).mul (cδ 0)).add ((((cdN.div cN hNne).sub
      ((continuousOn_const.mul cp).div (continuousOn_const.sub (continuousOn_const.mul cgm)) hden)).div
        (cB.pow 2) hB2).mul (cδ 1)))
  have hFpe : ∀ x ∈ D6 U, Fp x = sq (sGf N B) x * (lam x / N (x 1) * δP 0 x +
      (deriv N (x 1) / N (x 1) - a0 * K * p (x 1) / (a0 - K * (|p (x 1)| / B (x 1)))) / B (x 1) ^ 2 * δP 1 x) := by
    intro x hx
    simp only [hFp, Fin.sum_univ_four, EPj_static hS hx, Elamj_static hS hx]
    simp
    ring
  have hFpc : Continuous Fp :=
    (cFe.congr fun x hx => hFpe x hx).continuous_of_tsupport_subset hU6
      ((FEQ1.tsupport_sub_of_off hV.hK.isClosed hFp_off).trans hV.hKD)
  have hFpint : Integrable Fp := FEQ1.integrable_of_cont_off hFpc hV.hK hFp_off
  set L : ℝ →L[ℝ] ℝ →L[ℝ] ℝ := ContinuousLinearMap.smulRightL ℝ ℝ ℝ 1
  have hbound : Integrable (Kc.indicator fun _ => C) :=
    (continuousOn_const.integrableOn_compact hV.hK).integrable_indicator hV.hK.measurableSet
  obtain ⟨-, key⟩ := hasFDerivAt_integral_of_dominated_loc_of_lip' (μ := volume)
    (F := f) (x₀ := (0:ℝ)) (F' := fun x => L (Fp x)) (bound := Kc.indicator fun _ => C)
    (s := Metric.ball 0 e) (Metric.ball_mem_nhds 0 he)
    (fun ε hε => hmeas ε (by have := Metric.mem_ball.mp hε; rwa [Real.dist_eq, sub_zero] at this))
    (by rw [show f 0 = fun _ => 0 from funext hf0]; exact integrable_zero _ _ _)
    ((L.continuous.comp hFpc).aestronglyMeasurable)
    (Filter.Eventually.of_forall fun x ε hε => by
      have hε' : |ε| < e := by
        have := Metric.mem_ball.mp hε; rwa [Real.dist_eq, sub_zero] at this
      rw [hf0, sub_zero, sub_zero, Real.norm_eq_abs, Real.norm_eq_abs]
      by_cases hx : x ∈ Kc
      · rw [Set.indicator_of_mem hx]; exact hC x hx ε hε'
      · rw [Set.indicator_of_notMem hx, hoff x hx ε]; simp)
    hbound (Filter.Eventually.of_forall fun x => (hderiv x).hasFDerivAt)
  rw [ContinuousLinearMap.integral_comp_comm L hFpint] at key
  have hD : HasDerivAt (fun ε => ∫ x, f ε x) (∫ x, Fp x) 0 := by
    rw [hasDerivAt_iff_hasFDerivAt]; exact key
  exact hD

/-- E2 (main of block E): stationary under every admissible P / multiplier variation iff, on the chart, lam = 0 and
p = p*(N, N', B): the P equation of the full chart action IS the Legendre elimination. -/
theorem pvar_equations (hS : SData U N B) {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (mu : ℝ) (F : ℝ → ℝ)
    (hp : ContinuousOn p U) (hdom : ∀ r ∈ U, K * |p r| / B r < a0) (hl : ContinuousOn lam (D6 U)) :
    (∀ (δP : Fin 4 → X → ℝ) (δl : X → ℝ) (Kc : Set X), PVar U δP δl Kc →
        HasDerivAt (dSP a0 mu K F N B p lam δP δl) 0 0) ↔
      (∀ x ∈ D6 U, lam x = 0) ∧ ∀ r ∈ U, p r = pstar a0 K (N r) (deriv N r) (B r) := by
  have hU6 : IsOpen (D6 U) := isOpen_D6 hS.hU
  have hNne : ∀ x ∈ D6 U, N (x 1) ≠ 0 := fun x hx => (hS.N_pos _ hx.1).ne'
  have hBne : ∀ x ∈ D6 U, B (x 1) ≠ 0 := fun x hx => (hS.B_pos _ hx.1).ne'
  have hB2 : ∀ x ∈ D6 U, B (x 1) ^ 2 ≠ 0 := fun x hx => pow_ne_zero 2 (hBne x hx)
  have cN := pv_c1 hS.N_smooth.continuousOn
  have cB := pv_c1 hS.B_smooth.continuousOn
  have cdN := pv_c1 (pv_dN_cont hS)
  have cp := pv_c1 hp
  have hsqc := pv_sq_cont hS
  have hden : ∀ x ∈ D6 U, a0 - K * (|p (x 1)| / B (x 1)) ≠ 0 := by
    intro x hx; have := hdom _ hx.1; rw [← mul_div_assoc]; linarith
  set g1 : X → ℝ := fun x => sq (sGf N B) x *
    ((deriv N (x 1) / N (x 1) - a0 * K * p (x 1) / (a0 - K * (|p (x 1)| / B (x 1)))) / B (x 1) ^ 2) with hg1
  set g0 : X → ℝ := fun x => sq (sGf N B) x * (lam x / N (x 1)) with hg0
  have cg0 : ContinuousOn g0 (D6 U) := hsqc.mul (hl.div cN hNne)
  have cg1 : ContinuousOn g1 (D6 U) :=
    hsqc.mul (((cdN.div cN hNne).sub ((continuousOn_const.mul cp).div
      (continuousOn_const.sub (continuousOn_const.mul (cp.abs.div cB hBne))) hden)).div (cB.pow 2) hB2)
  constructor
  · intro hall
    have hint : ∀ φ : X → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → tsupport φ ⊆ D6 U → ∀ c : Fin 4,
        ∫ x, ((∑ c', EPj a0 K (sj N B p lam x) c' * pv_tv φ c c' x) + Elamj (sj N B p lam x) * (fun _ => (0:ℝ)) x)
          = ∫ x, φ x * sq (sGf N B) x * (if c = 0 then lam x / N (x 1)
            else if c = 1 then (deriv N (x 1) / N (x 1) - a0 * K * p (x 1) / (a0 - K * (|p (x 1)| / B (x 1)))) /
              B (x 1) ^ 2 else 0) := by
      intro φ hφ hcs hsU c
      congr 1
      funext x
      by_cases hx : x ∈ D6 U
      · simp only [pv_tv, Fin.sum_univ_four, EPj_static hS hx]
        fin_cases c <;> simp <;> ring
      · have hφx : φ x = 0 := image_eq_zero_of_notMem_tsupport fun h => hx (hsU h)
        simp only [pv_tv, Fin.sum_univ_four]
        fin_cases c <;> simp [hφx]
    have hzero : ∀ φ : X → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → tsupport φ ⊆ D6 U → ∀ c : Fin 4,
        ∫ x, φ x * sq (sGf N B) x * (if c = 0 then lam x / N (x 1)
            else if c = 1 then (deriv N (x 1) / N (x 1) - a0 * K * p (x 1) / (a0 - K * (|p (x 1)| / B (x 1)))) /
              B (x 1) ^ 2 else 0) = 0 := by
      intro φ hφ hcs hsU c
      rw [← hint φ hφ hcs hsU c]
      exact ((pvar_value hS ha hK mu F hp hdom hl (pv_tv_PVar hφ hcs hsU c)).unique
        (hall _ _ _ (pv_tv_PVar hφ hcs hsU c)))
    have h0 := FEQ1.fund_lemma hU6 cg0 fun φ hφ hcs hsU => by
      have := hzero φ hφ hcs hsU 0
      simp only [ite_true] at this
      rw [← this]; congr 1; funext x; simp only [hg0]; ring
    have h1 := FEQ1.fund_lemma hU6 cg1 fun φ hφ hcs hsU => by
      have := hzero φ hφ hcs hsU 1
      simp only [show (1 : Fin 4) ≠ 0 by decide, ite_false, ite_true] at this
      rw [← this]; congr 1; funext x; simp only [hg1]; ring
    refine ⟨fun x hx => ?_, fun r hr => ?_⟩
    · have := h0 x hx
      simp only [hg0, mul_eq_zero, div_eq_zero_iff] at this
      rcases this with h | h | h
      · exact absurd h (pv_sq_ne hS hx)
      · exact h
      · exact absurd h (hNne x hx)
    · set x : X := ![0, r, Real.pi / 2, 0] with hxdef
      have hx1 : x 1 = r := rfl
      have hx2 : x 2 = Real.pi / 2 := rfl
      have hx : x ∈ D6 U := ⟨hr, by rw [hx2, Real.sin_pi_div_two]; exact one_pos⟩
      have := h1 x hx
      simp only [hg1, mul_eq_zero, div_eq_zero_iff] at this
      rcases this with h | h | h
      · exact absurd h (pv_sq_ne hS hx)
      · rw [hx1] at h
        exact (P_eq_iff ha hK (hS.N_pos r hr) (hS.B_pos r hr) (hdom r hr)).mp h
      · exact absurd h (hB2 x hx)
  · rintro ⟨hlam, hpst⟩ δP δl Kc hV
    have hv := pvar_value hS ha hK mu F hp hdom hl hV
    have hz : (fun x => (∑ c, EPj a0 K (sj N B p lam x) c * δP c x) + Elamj (sj N B p lam x) * δl x) =
        fun _ => 0 := by
      funext x
      by_cases hx : x ∈ D6 U
      · have hP1 : deriv N (x 1) / N (x 1) - a0 * K * p (x 1) / (a0 - K * (|p (x 1)| / B (x 1))) = 0 :=
          (P_eq_iff ha hK (hS.N_pos _ hx.1) (hS.B_pos _ hx.1) (hdom _ hx.1)).mpr (hpst _ hx.1)
        simp [EPj_static hS hx, Elamj_static hS hx, hlam x hx, hP1]
      · have hxK : x ∉ Kc := fun h => hx (hV.hKD h)
        simp [FEQ1.zero_off (hV.sP _) hxK, FEQ1.zero_off hV.sl hxK]
    rw [hz, integral_zero] at hv
    exact hv

/-- E-witness: the class PVar has, at any point of the chart, a member non-zero in every P slot and in lam. -/
theorem pvar_nontrivial (hU : IsOpen U) {x0 : X} (hx0 : x0 ∈ D6 U) :
    ∃ (δP : Fin 4 → X → ℝ) (δl : X → ℝ) (Kc : Set X), PVar U δP δl Kc ∧ (∀ c, δP c x0 ≠ 0) ∧ δl x0 ≠ 0 := by
  obtain ⟨f, hfs, hfc, hfd, -, hf1⟩ := exists_contDiff_tsupport_subset (n := ⊤) ((isOpen_D6 hU).mem_nhds hx0)
  refine ⟨fun _ => f, f, tsupport f, ⟨fun _ => hfd, hfd, hfc.isCompact, hfs, fun _ => subset_rfl, subset_rfl⟩,
    fun c => ?_, ?_⟩ <;> simp [hf1]

/-- E-witness: E2 is not vacuous: on the witness with p = 0 (not p*) and lam = 0 some admissible variation has a
non-zero derivative. -/
theorem pvar_not_stationary (mu : ℝ) (F : ℝ → ℝ) :
    ¬ ∀ (δP : Fin 4 → X → ℝ) (δl : X → ℝ) (Kc : Set X), PVar (Set.Ioi 0) δP δl Kc →
        HasDerivAt (dSP 1 mu 1 F Nw Bw (fun _ => 0) (fun _ => 0) δP δl) 0 0 := by
  intro hall
  have h := (pvar_equations (p := fun _ => 0) (lam := fun _ => 0) witness_SData one_pos one_pos mu F
    continuousOn_const (fun r _ => by simp) continuousOn_const).mp hall
  exact pstar_witness_ne (h.2 1 (by norm_num)).symm

end SRA1
end
