import LCC2_Flat
import LCC1_Action
/-! U5 to U7: from the slow action of the whole metric to LCC1's, and back. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC2
open LCC1

/-! ### slopes -/
lemma grad_coord (f : Space → ℝ) (x : Space) (i : Fin 3) : fderiv ℝ f x (EuclideanSpace.single i 1) = gradient f x i := by
  have : ⟪gradient f x, EuclideanSpace.single i (1 : ℝ)⟫ = fderiv ℝ f x (EuclideanSpace.single i 1) :=
    InnerProductSpace.toDual_symm_apply
  rw [← this, EuclideanSpace.inner_single_right]; simp

lemma fd_smul (s : ℝ) (f : Space → ℝ) (x : Space) : fderiv ℝ (fun z => s • f z) x = s • fderiv ℝ f x := by
  by_cases h : s = 0
  · subst h; simp
  by_cases hf : DifferentiableAt ℝ f x
  · exact fderiv_fun_const_smul hf s
  · rw [fderiv_zero_of_not_differentiableAt hf, smul_zero]
    refine fderiv_zero_of_not_differentiableAt fun k => hf ?_
    have := k.const_smul s⁻¹
    refine this.congr_of_eventuallyEq (Eventually.of_forall fun z => ?_)
    simp only [Pi.smul_apply, smul_eq_mul]; field_simp

lemma inner3 (u v : Space) : ⟪u, v⟫ = u 0 * v 0 + u 1 * v 1 + u 2 * v 2 := by
  simp [PiLp.inner_apply, Fin.sum_univ_three]; ring
lemma norm3 (u : Space) : ‖u‖ ^ 2 = u 0 ^ 2 + u 1 ^ 2 + u 2 ^ 2 := by
  rw [← real_inner_self_eq_norm_sq, inner3]; ring

lemma still_succ (h : Space → Tab) (x : Space) (i : Fin 3) (a b : Fin 4) : still h x i.succ a b = fderiv ℝ (fun z => h z a b) x (EuclideanSpace.single i 1) := rfl

lemma calm_still {h : Space → Tab} (hs : ∀ x, (h x).IsSymm) (x : Space) : Calm (still h x) := by
  refine ⟨rfl, fun c a b => ?_⟩
  refine Fin.cases rfl (fun i => ?_) c
  rw [still_succ, still_succ]; congr 2; funext z; exact (hs z).apply b a

lemma still_add {h g : Space → Tab} {x : Space} (dh : ∀ a b, DifferentiableAt ℝ (fun z => h z a b) x) (dg : ∀ a b, DifferentiableAt ℝ (fun z => g z a b) x) :
    still (fun z => h z + g z) x = still h x + still g x := by
  funext c a b
  refine Fin.cases (by simp [still]) (fun i => ?_) c
  change fderiv ℝ (fun z => h z a b + g z a b) x _ = fderiv ℝ (fun z => h z a b) x _ + fderiv ℝ (fun z => g z a b) x _
  rw [fderiv_fun_add (dh a b) (dg a b), add_apply]

lemma still_smul (h : Space → Tab) (s : ℝ) (x : Space) : still (fun z => s • h z) x = s • still h x := by
  funext c a b
  refine Fin.cases (by simp [still]) (fun i => ?_) c
  change fderiv ℝ (fun z => s • h z a b) x _ = s • fderiv ℝ (fun z => h z a b) x _
  rw [fd_smul, smul_apply]

/-- slopes of a bending -2 f in all four directions -/
noncomputable def gr (f : Space → ℝ) (x : Space) : Fin 4 → ℝ := Fin.cons 0 fun i => -2 * gradient f x i

lemma still_unit (f : Space → ℝ) (x : Space) : still (fun z => (-2 * f z) • (1 : Tab)) x = one (gr f x) := by
  funext c a b
  rw [one_apply]
  refine Fin.cases (by simp [still, gr]) (fun i => ?_) c
  have e : (fun z => ((-2 * f z) • (1 : Tab)) a b) = fun z => (-2 * (if a = b then 1 else 0) : ℝ) • f z := by
    funext z; simp only [Matrix.smul_apply, Matrix.one_apply, smul_eq_mul]; split_ifs <;> ring
  rw [still_succ, e, fd_smul, smul_apply, grad_coord, gr, Fin.cons_succ]
  split_ifs <;> simp

/-- the potential's slope from the metric's -/
lemma still_time {h : Space → Tab} (x : Space) (i : Fin 3) : still h x i.succ 0 0 = -2 * gradient (fun z => pot (h z)) x i := by
  have e : (fun z => pot (h z)) = fun z => (-1 / 2 : ℝ) • h z 0 0 := by funext z; simp only [pot, smul_eq_mul]; ring
  rw [still_succ, ← grad_coord, e, fd_smul, smul_apply, smul_eq_mul]; ring

lemma pot_unit (a : ℝ) : pot ((-2 * a) • (1 : Tab)) = a := by simp [pot]
lemma pot_add (m m' : Tab) : pot (m + m') = pot m + pot m' := by simp only [pot, Matrix.add_apply]; ring
lemma pot_smul (t : ℝ) (m : Tab) : pot (t • m) = t * pot m := by simp only [pot, Matrix.smul_apply, smul_eq_mul]; ring

/-- gravity's action for a potential's bending on top of any metric -/
lemma lag_unit {k : Slopes} (hk : Calm k) (f : Space → ℝ) (x : Space) (g : Space) (hg : ∀ i : Fin 3, k i.succ 0 0 = -2 * g i) :
    Lag eta (k + one (gr f x)) = Lag eta k - 4 * ⟪g, gradient f x⟫ - 2 * ‖gradient f x‖ ^ 2 := by
  rw [lag_one hk (by simp [gr]), inner3, norm3]
  have h1 : k 1 0 0 = -2 * g 0 := hg 0
  have h2 : k 2 0 0 = -2 * g 1 := hg 1
  have h3 : k 3 0 0 = -2 * g 2 := hg 2
  have g1 : gr f x 1 = -2 * gradient f x 0 := rfl
  have g2 : gr f x 2 = -2 * gradient f x 1 := rfl
  have g3 : gr f x 3 = -2 * gradient f x 2 := rfl
  rw [h1, h2, h3, g1, g2, g3]; ring

lemma lag_unit' (f : Space → ℝ) (x : Space) : Lag eta (one (gr f x)) = -(2 * ‖gradient f x‖ ^ 2) := by
  have := lag_unit calm_zero f x 0 (by simp)
  rw [zero_add, lag_zero, inner_zero_left] at this; rw [this]; ring
lemma theta_unit' (f : Space → ℝ) (x : Space) : Theta eta (one (gr f x)) = 0 := theta_one' (by simp [gr])

/-! ### the two actions -/
variable (c : Par)

lemma sixteen {A : ℝ} : A / (16 * Real.pi * c.G) = (A / 2) / (8 * Real.pi * c.G) := by
  have := c.hG; have := Real.pi_pos; field_simp; ring

/-- with the same metric on both sides the two actions change alike -/
lemma same_metric (lam kap : ℝ) (rb rc : Space → ℝ) (h : Space → Tab) (y y' : Space → ℝ) (P P' X' : Space → Space) :
    slowChange c ⟨lam, 0, 0, kap⟩ rb rc ⟨h, y, P, id⟩ ⟨h, y', P', X'⟩ = c.change rb rc (fun x => pot (h x)) y P (fun x => pot (h x)) y' P' X' := by
  refine integral_congr_ae (ae_of_all _ fun x => ?_)
  simp only [slow, Par.density, id]; ring

theorem u5a (lam kap Lam nu : ℝ) (rb rc : Space → ℝ) (h : Space → Tab) (y : Space → ℝ) (P : Space → Space)
    (hs : ∀ x, (h x).IsSymm) (hl : ∀ a b, ∃ K, LipschitzWith K fun x => h x a b) (f : Space → ℝ) (hf : Par.Test f) :
    slowChange c ⟨lam, Lam, nu, kap⟩ rb rc ⟨h, y, P, id⟩ ⟨fun x => h x + (-2 * f x) • (1 : Tab), y, P, id⟩ =
      c.change (fun x => rb x - Lam / (4 * Real.pi * c.G)) rc (fun x => pot (h x)) y P (fun x => pot (h x) + f x) y P id := by
  refine integral_congr_ae ?_
  have hd : ∀ᵐ x, ∀ a b, DifferentiableAt ℝ (fun z => h z a b) x :=
    ae_all_iff.2 fun a => ae_all_iff.2 fun b => by obtain ⟨K, hK⟩ := hl a b; exact hK.ae_differentiableAt
  filter_upwards [hd] with x hx
  have du : ∀ a b, DifferentiableAt ℝ (fun z => ((-2 * f z) • (1 : Tab)) a b) x := fun a b => by
    have := hf.diff x
    simp only [Matrix.smul_apply, smul_eq_mul]
    exact (this.const_mul _).mul_const _
  have e1 := still_add hx du
  rw [still_unit] at e1
  have e2 := lag_unit (calm_still hs x) f x _ (still_time (h := h) x)
  have e3 : Theta eta (still h x + one (gr f x)) = Theta eta (still h x) := theta_one (calm_still hs x) (by simp [gr])
  have dp : DifferentiableAt ℝ (fun z => pot (h z)) x := by
    have := hx 0 0; unfold pot; fun_prop
  have e4 : gradient (fun z => pot (h z) + f z) x = gradient (fun z => pot (h z)) x + gradient f x := by
    have := grad_add 1 dp (hf.diff x); simpa using this
  have e5 : ‖gradient (fun z => pot (h z)) x + gradient f x‖ ^ 2 =
      ‖gradient (fun z => pot (h z)) x‖ ^ 2 + 2 * ⟪gradient (fun z => pot (h z)) x, gradient f x⟫ + ‖gradient f x‖ ^ 2 := norm_add_sq_real _ _
  simp only [slow, Par.density, id, e1, e2, e3, e4, e5, pot_add, pot_unit]
  have t : ∀ a, (h x + (-2 * f x) • (1 : Tab)) a a = h x a a - 2 * f x := fun a => by simp [Matrix.add_apply]; ring
  rw [t, t, t, t]
  have := c.hG; have := Real.pi_pos
  generalize ⟪gradient (fun z => pot (h z)) x, gradient f x⟫ = I
  generalize ‖gradient (fun z => pot (h z)) x‖ = A
  generalize ‖gradient f x‖ = B
  generalize Lag eta (still h x) = L
  generalize Theta eta (still h x) = T
  field_simp; ring

theorem u5 : U5 := by
  intro c lam kap rb rc h y P hs hl hc
  refine ⟨fun Lam nu f hf => u5a c lam kap Lam nu rb rc h y P hs hl f hf, fun s => ⟨fun f hf => ?_, fun f hf => ?_, fun Q hQ => ?_, fun v hv => ?_⟩⟩
  · have hH : ∀ a b, Par.Test fun x => ((-2 * f x) • (1 : Tab)) a b := fun a b => by
      refine ⟨?_, ?_⟩
      · simp only [Matrix.smul_apply, smul_eq_mul]; exact (contDiff_const.mul hf.1).mul contDiff_const
      · exact hf.2.comp_left (g := fun w => ((-2 * w) • (1 : Tab)) a b) (by simp)
    have := s.vary_metric (fun x => (-2 * f x) • (1 : Tab)) (fun x => by unfold Matrix.IsSymm; simp) hH
    convert this using 2 with t
    have e : (fun x => h x + t • (-2 * f x) • (1 : Tab)) = fun x => h x + (-2 * (t * f x)) • (1 : Tab) := by
      funext x; rw [smul_smul]; congr 2; ring
    have tf : Par.Test fun x => t * f x := ⟨contDiff_const.mul hf.1, hf.2.comp_left (g := fun w => t * w) (by simp)⟩
    rw [e, u5a c lam kap 0 0 rb rc h y P hs hl _ tf]; simp
  · have := s.vary_potential f hf; simp only [same_metric] at this; exact this
  · have := s.vary_flux Q hQ; simp only [same_metric] at this; exact this
  · have := s.vary_place v hv; simp only [same_metric] at this; exact this

/-! ### back -/
lemma still_supp {H : Space → Tab} (hH : ∀ a b, Par.Test fun x => H x a b) : HasCompactSupport (still H) := by
  refine HasCompactSupport.intro (K := ⋃ a, ⋃ b, tsupport fun x => H x a b)
    (isCompact_iUnion fun a => isCompact_iUnion fun b => (hH a b).2) fun x hx => ?_
  simp only [mem_iUnion, not_exists] at hx
  funext c a b
  refine Fin.cases rfl (fun i => ?_) c
  have : fderiv ℝ (fun z => H z a b) x = 0 := image_eq_zero_of_notMem_tsupport fun z => hx a b (tsupport_fderiv_subset ℝ z)
  rw [still_succ, this]; rfl

lemma still_cont {H : Space → Tab} (hH : ∀ a b, Par.Test fun x => H x a b) (c a b : Fin 4) : Continuous fun x => still H x c a b := by
  refine Fin.cases (continuous_const (y := (0 : ℝ))) (fun i => ?_) c
  exact ((hH a b).1.continuous_fderiv (by simp)).clm_apply continuous_const

/-- the part of second order in the slopes of the metric -/
lemma second_int {H : Space → Tab} (hH : ∀ a b, Par.Test fun x => H x a b) (lam A : ℝ) :
    Integrable fun x => |(Lag eta (still H x) - lam * Theta eta (still H x) ^ 2) / A| := by
  have k := still_cont hH
  have c1 : Continuous fun x => |(Lag eta (still H x) - lam * Theta eta (still H x) ^ 2) / A| := by
    have l : Continuous fun x => Lag eta (still H x) := by
      simp only [lag_eta, gam_eta]
      exact continuous_finsetSum _ fun a _ => continuous_finsetSum _ fun b _ => continuous_finsetSum _ fun c _ => by fun_prop
    have t : Continuous fun x => Theta eta (still H x) := by
      simp only [Theta, dinv, gam_eta]
      refine (continuous_finsetSum _ fun a _ => ?_).add (continuous_finsetSum _ fun a _ => continuous_finsetSum _ fun b _ => by fun_prop)
      have : ∀ a b, Continuous fun x => ∑ d, ∑ e, eta⁻¹ a d * still H x a d e * eta⁻¹ e b := fun a b =>
        continuous_finsetSum _ fun d _ => continuous_finsetSum _ fun e _ => by fun_prop
      have t' : Continuous fun x => ∑ d, ∑ e, eta⁻¹ 0 d * still H x a d e * eta⁻¹ e 0 :=
        continuous_finsetSum _ fun d _ => continuous_finsetSum _ fun e _ => by fun_prop
      have := this a 0
      fun_prop
    fun_prop
  refine c1.integrable_of_hasCompactSupport ((still_supp hH).comp_left (g := fun k => |(Lag eta k - lam * Theta eta k ^ 2) / A|) ?_)
  simp [lag_zero, theta_zero]

lemma same_potential (lam kap : ℝ) (rb rc phi y phi' y' : Space → ℝ) (P P' X' : Space → Space) :
    slowChange c ⟨lam, 0, 0, kap⟩ rb rc ⟨fun x => (-2 * phi x) • (1 : Tab), y, P, id⟩ ⟨fun x => (-2 * phi' x) • (1 : Tab), y', P', X'⟩ = c.change rb rc phi y P phi' y' P' X' := by
  refine integral_congr_ae (ae_of_all _ fun x => ?_)
  simp only [slow, Par.density, id, still_unit, lag_unit', theta_unit', pot_unit]
  have := c.hG; have := Real.pi_pos
  field_simp; ring

theorem u6 : U6 := by
  intro c lam kap rb rc phi y P hc
  refine ⟨fun s => ⟨fun H hs hH => ?_, fun f hf => ?_, fun Q hQ => ?_, fun v hv => ?_⟩, fun phi' y' P' X' _ => same_potential c lam kap rb rc phi y phi' y' P P' X'⟩
  · obtain ⟨K, hK⟩ := hc.phi
    let f : Space → ℝ := fun x => pot (H x)
    have hf : Par.Test f := by
      refine ⟨?_, ?_⟩
      · have := (hH 0 0).1; unfold f pot; fun_prop
      · exact (hH 0 0).2.comp_left (g := fun w : ℝ => -w / 2) (by simp)
    have z := (c.gravity_start hc hf).unique (s.vary_gravity f hf)
    have i1 : Integrable fun x => ⟪gradient phi x, gradient f x⟫ := int_inner (grad_meas phi) (grad_bound hK) hf.grad_int
    have i2 : Integrable fun x => (rb x + rc x) * f x := int_mul (hc.rb.add hc.rc) hf
    have ia : Integrable fun x => -(4 * Real.pi * c.G)⁻¹ * ⟪gradient phi x, gradient f x⟫ - (rb x + rc x) * f x := (i1.const_mul _).sub i2
    have iq := second_int hH lam (16 * Real.pi * c.G)
    have m : AEStronglyMeasurable (fun x => (Lag eta (still H x) - lam * Theta eta (still H x) ^ 2) / (16 * Real.pi * c.G)) volume := by
      have k := still_cont hH
      have l : Continuous fun x => Lag eta (still H x) := by
        simp only [lag_eta, gam_eta]
        exact continuous_finsetSum _ fun a _ => continuous_finsetSum _ fun b _ => continuous_finsetSum _ fun c _ => by fun_prop
      have t : Continuous fun x => Theta eta (still H x) := by
        have : (fun x => Theta eta (still H x)) = fun x => -(still H x 1 0 1 + still H x 2 0 2 + still H x 3 0 3) := funext fun x => theta_eta (calm_still hs x)
        rw [this]; fun_prop
      have : Continuous fun x => (Lag eta (still H x) - lam * Theta eta (still H x) ^ 2) / (16 * Real.pi * c.G) := by fun_prop
      exact this.aestronglyMeasurable
    have iq' : Integrable fun x => (Lag eta (still H x) - lam * Theta eta (still H x) ^ 2) / (16 * Real.pi * c.G) := (integrable_norm_iff m).1 iq
    have key : ∀ t : ℝ, slowChange c ⟨lam, 0, 0, kap⟩ rb rc ⟨fun x => (-2 * phi x) • (1 : Tab), y, P, id⟩ ⟨fun x => (-2 * phi x) • (1 : Tab) + t • H x, y, P, id⟩ =
        ∫ x, (t * (-(4 * Real.pi * c.G)⁻¹ * ⟪gradient phi x, gradient f x⟫ - (rb x + rc x) * f x)
          - (Lag eta (still H x) - lam * Theta eta (still H x) ^ 2) / (16 * Real.pi * c.G) * (-t ^ 2)) := fun t => by
      refine integral_congr_ae ?_
      filter_upwards [hK.ae_differentiableAt] with x hx
      have du : ∀ a b, DifferentiableAt ℝ (fun z => ((-2 * phi z) • (1 : Tab)) a b) x := fun a b => by
        simp only [Matrix.smul_apply, smul_eq_mul]; exact (hx.const_mul _).mul_const _
      have dt : ∀ a b, DifferentiableAt ℝ (fun z => (t • H z) a b) x := fun a b => by
        simp only [Matrix.smul_apply, smul_eq_mul]; exact ((hH a b).diff x).const_mul _
      have e1 := still_add du dt
      rw [still_unit, still_smul] at e1
      have ck : Calm (t • still H x) := ⟨by rw [Pi.smul_apply, (calm_still hs x).rest, smul_zero], fun a b d => by
        simp only [Pi.smul_apply, Matrix.smul_apply, (calm_still hs x).symm a b d]⟩
      have e2 : Lag eta (one (gr phi x) + t • still H x) = t ^ 2 * Lag eta (still H x) - 4 * (t * ⟪gradient phi x, gradient f x⟫) - 2 * ‖gradient phi x‖ ^ 2 := by
        rw [add_comm, lag_unit ck phi x (t • gradient f x) fun i => ?_, lag_smul, real_inner_smul_left, real_inner_comm]
        change t * still H x i.succ 0 0 = -2 * (t * gradient f x i)
        rw [still_time]; ring
      have e3 : Theta eta (one (gr phi x) + t • still H x) = t * Theta eta (still H x) := by
        rw [add_comm, theta_one ck (by simp [gr]), theta_smul]
      simp only [slow, id, e1, e2, e3, still_unit, lag_unit', theta_unit', pot_add, pot_smul]
      have := c.hG; have := Real.pi_pos
      change _ = t * (-(4 * Real.pi * c.G)⁻¹ * ⟪gradient phi x, gradient f x⟫ - (rb x + rc x) * pot (H x)) - _
      generalize ⟪gradient phi x, gradient f x⟫ = I
      generalize ‖gradient phi x‖ = A
      generalize Lag eta (still H x) = L
      generalize Theta eta (still H x) = T
      field_simp; ring
    have := lin_start ia iq (R := fun t x => (Lag eta (still H x) - lam * Theta eta (still H x) ^ 2) / (16 * Real.pi * c.G) * (-t ^ 2)) (fun t => iq'.mul_const _)
      (fun t x => by rw [abs_mul, abs_neg, abs_of_nonneg (sq_nonneg t)]) key
    rwa [z] at this
  · have := s.vary_potential f hf; simp only [same_potential]; exact this
  · have := s.vary_flux Q hQ; simp only [same_potential]; exact this
  · have := s.vary_place v hv; simp only [same_potential]; exact this

theorem u7 : U7 := fun c lam kap rb rc h y P h1 hs hl hc s =>
  Par.t3 c rb rc _ y P h1 hc ((u5 c lam kap rb rc h y P hs hl hc).2 s)

end LCC2
