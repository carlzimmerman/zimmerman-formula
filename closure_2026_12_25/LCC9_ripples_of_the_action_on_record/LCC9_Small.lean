import LCC9_Cost
import LCC2_Near
/-! Q5: the equations of small ripples, out of the action: the action's change is taken to second order in the ripple, evenly over the box. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC9
open LCC1 LCC2 LCC3

/-- near a place at a time of J the times are in J -/
lemma soon' {J : Set ℝ} (hJ : IsOpen J) {e : Event} (he : e 0 ∈ J) : ∀ᶠ z : Event in 𝓝 e, z 0 ∈ J :=
  ((continuous_apply (0 : Fin 4)).continuousAt (x := e)).eventually (hJ.mem_nhds he)

/-! ### the push's energy to second order -/
lemma second {V V' : ℝ → ℝ} {u0 k : ℝ} (h1 : ∀ u, HasDerivAt V (V' u) u) (h2 : HasDerivAt V' k u0) :
    ContinuousAt (fun u => if u = u0 then k / 2 else (V u - V u0 - V' u0 * (u - u0)) / (u - u0) ^ 2) u0 := by
  rw [Metric.continuousAt_iff]
  intro ε hε
  obtain ⟨δ, δ0, hδ⟩ := Metric.eventually_nhds_iff.1 ((hasDerivAt_iff_isLittleO.1 h2).def (half_pos hε))
  refine ⟨δ, δ0, fun {u} hu => ?_⟩
  by_cases e : u = u0
  · simp [e, hε]
  simp only [e, ite_false, ite_true]
  let φ : ℝ → ℝ := fun x => V x - V u0 - V' u0 * (x - u0) - k / 2 * (x - u0) ^ 2
  have dφ : ∀ x, HasDerivAt φ (V' x - V' u0 - (x - u0) • k) x := fun x => by
    have a := ((hasDerivAt_id x).sub_const u0)
    exact ((((h1 x).sub_const (V u0)).fun_sub (a.const_mul (V' u0))).fun_sub ((a.fun_pow 2).const_mul (k / 2))).congr_deriv (by simp; ring)
  have mv := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le (f := φ) (C := ε / 2 * |u - u0|) (s := Metric.closedBall u0 |u - u0|) (x := u0) (y := u) (fun x _ => (dφ x).hasDerivWithinAt)
    (fun x hx => by
      have hx' : |x - u0| ≤ |u - u0| := by simpa [Real.dist_eq] using hx
      have q := hδ (y := x) (lt_of_le_of_lt (by simpa [Real.dist_eq] using hx) hu)
      rw [Real.norm_eq_abs (x - u0)] at q
      exact q.trans (mul_le_mul_of_nonneg_left hx' (half_pos hε).le)) (convex_closedBall _ _) (Metric.mem_closedBall_self (abs_nonneg _)) (by simp [Real.dist_eq])
  have p0 : φ u0 = 0 := by simp [φ]
  have d0 : 0 < |u - u0| := abs_pos.2 (sub_ne_zero.2 e)
  have d2 : (u - u0) ^ 2 = |u - u0| ^ 2 := (sq_abs _).symm
  have e1 : (V u - V u0 - V' u0 * (u - u0)) / (u - u0) ^ 2 - k / 2 = φ u / (u - u0) ^ 2 := by
    have : (u - u0) ^ 2 ≠ 0 := pow_ne_zero 2 (sub_ne_zero.2 e)
    simp only [φ]; field_simp
  rw [p0, sub_zero, Real.norm_eq_abs, Real.norm_eq_abs] at mv
  rw [Real.dist_eq, e1, abs_div, d2, abs_of_pos (pow_pos d0 2), div_lt_iff₀ (pow_pos d0 2)]
  nlinarith [pow_pos d0 2]

section
variable (c : Par) (lam : ℝ) (b : Space)
/-- half the second slope of the push's energy, in the square of the flux; away from the even push, the quotient -/
noncomputable def bendy (u : ℝ) : ℝ := if u = carry c ‖b‖ ^ 2 then (stiff c ‖b‖ - ‖b‖ / carry c ‖b‖) / (4 * carry c ‖b‖ ^ 2) / 2
  else (Vq c u - Vq c (carry c ‖b‖ ^ 2) - Vd c (carry c ‖b‖ ^ 2) * (u - carry c ‖b‖ ^ 2)) / (u - carry c ‖b‖ ^ 2) ^ 2
lemma bendy_eq (u : ℝ) : Vq c u = Vq c (carry c ‖b‖ ^ 2) + Vd c (carry c ‖b‖ ^ 2) * (u - carry c ‖b‖ ^ 2) + bendy c b u * (u - carry c ‖b‖ ^ 2) ^ 2 := by
  unfold bendy; by_cases e : u = carry c ‖b‖ ^ 2
  · simp [e]
  · have : (u - carry c ‖b‖ ^ 2) ^ 2 ≠ 0 := pow_ne_zero 2 (sub_ne_zero.2 e)
    simp only [e, ite_false]; field_simp; ring
variable {b}
lemma V_at (hb : b ≠ 0) : Vq c (carry c ‖b‖ ^ 2) = c.W (carry c ‖b‖) ∧ Vd c (carry c ‖b‖ ^ 2) = ‖b‖ / (2 * carry c ‖b‖) := by
  have P := carry_pos c (nb hb)
  unfold Vq Vd; rw [Real.sqrt_sq P.le, slope_carry c (nb hb)]; exact ⟨rfl, rfl⟩
lemma bendy_cont (h1 : c.D0 < 1) (hb : b ≠ 0) (hne : ‖b‖ ≠ c.edge) : ContinuousAt (bendy c b) (carry c ‖b‖ ^ 2) := by
  have P := carry_pos c (nb hb)
  refine second (V_has c) (k := (stiff c ‖b‖ - ‖b‖ / carry c ‖b‖) / (4 * carry c ‖b‖ ^ 2)) ?_
  have s := Real.hasDerivAt_sqrt (pow_pos P 2).ne'
  have a := slope_deriv c h1 (nb hb) hne
  have r : √(carry c ‖b‖ ^ 2) = carry c ‖b‖ := Real.sqrt_sq P.le
  have a' : HasDerivAt c.slope (stiff c ‖b‖) √(carry c ‖b‖ ^ 2) := by rw [r]; exact a
  have q := (a'.comp (carry c ‖b‖ ^ 2) s).fun_div (s.const_mul 2) (by rw [r]; positivity)
  refine q.congr_deriv ?_
  simp only [Function.comp_apply, r, slope_carry c (nb hb)]
  field_simp; ring

/-! ### what a small ripple costs, to second order -/
variable (b)
noncomputable def mm (p : ℝ × Jet) : ℝ := (2 * ⟪calm c b, p.2.2.2⟫ + p.1 * (‖p.2.2.2‖ ^ 2 - ⟪calm c b + p.1 • p.2.2.2, p.2.1⟫ ^ 2 + carry c ‖b‖ ^ 2 * ‖p.2.1‖ ^ 2)) / (1 - p.1 ^ 2 * ‖p.2.1‖ ^ 2)
noncomputable def m1 (p : ℝ × Jet) : ℝ := (‖p.2.2.2‖ ^ 2 - ⟪calm c b + p.1 • p.2.2.2, p.2.1⟫ ^ 2 + carry c ‖b‖ ^ 2 * ‖p.2.1‖ ^ 2 + 2 * ⟪calm c b, p.2.2.2⟫ * p.1 * ‖p.2.1‖ ^ 2) / (1 - p.1 ^ 2 * ‖p.2.1‖ ^ 2)
noncomputable def ta (p : ℝ × Jet) : ℝ := (√(1 - p.1 ^ 2 * ‖p.2.1‖ ^ 2))⁻¹ * (∑ i, p.2.2.1 i i) + p.1 ^ 2 * ((√(1 - p.1 ^ 2 * ‖p.2.1‖ ^ 2))⁻¹) ^ 3 * ∑ i, ∑ k, p.2.1 i * p.2.1 k * p.2.2.1 i k
noncomputable def NN (p : ℝ × Jet) : ℝ := ‖b‖ / (2 * carry c ‖b‖) * m1 c b p + bendy c b (carry c ‖b‖ ^ 2 + p.1 * mm c b p) * mm c b p ^ 2 + lam / (16 * Real.pi * c.G) * ta p ^ 2
abbrev Vj := ℝ × Space × Jet
noncomputable def hq (p : ℝ × Vj) : ℝ := ⟪p.2.2.2.2.2, p.2.2.1⟫ - p.2.1 * ⟪b, p.2.2.2.2.2⟫ - (1 + p.1 * p.2.1) * NN c lam b (p.1, p.2.2.2)
/-- the energy of a small ripple as a function of its slopes and flux -/
noncomputable def st (j : Jet) : ℝ := stiff c ‖b‖ / 2 * ⟪j.2.2, dir b⟫ ^ 2 + ‖b‖ / carry c ‖b‖ / 2 * (‖j.2.2‖ ^ 2 - ⟪j.2.2, dir b⟫ ^ 2)
  + carry c ‖b‖ * ‖b‖ / 2 * (‖j.1‖ ^ 2 - ⟪j.1, dir b⟫ ^ 2) + lam / (16 * Real.pi * c.G) * (∑ i, j.2.1 i i) ^ 2
noncomputable def SS (v : Vj) : ℝ := ⟪v.2.2.2.2, v.2.1⟫ - v.1 * ⟪b, v.2.2.2.2⟫ - st c lam b v.2.2
variable {b}

lemma expand (hb : b ≠ 0) (r : ℝ) (j : Jet) (h : r ^ 2 * ‖j.1‖ ^ 2 < 1) :
    Cst c lam ((0, 0, calm c b) + r • j) = c.W (carry c ‖b‖) + r * ⟪b, j.2.2⟫ + r ^ 2 * NN c lam b (r, j) := by
  have P := carry_pos c (nb hb); have B := nb hb
  have d0 : 1 - r ^ 2 * ‖j.1‖ ^ 2 ≠ 0 := (sub_pos.2 h).ne'
  have ng : ‖r • j.1‖ ^ 2 = r ^ 2 * ‖j.1‖ ^ 2 := by rw [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]
  have e0 : ((0, 0, calm c b) + r • j : Jet) = (r • j.1, r • j.2.1, calm c b + r • j.2.2) := by simp [Prod.ext_iff]
  have nP : ‖calm c b + r • j.2.2‖ ^ 2 = carry c ‖b‖ ^ 2 + 2 * r * ⟪calm c b, j.2.2⟫ + r ^ 2 * ‖j.2.2‖ ^ 2 := by
    rw [norm_add_sq_real, norm_calm c hb, real_inner_smul_right, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]; ring
  have cb : ⟪calm c b, j.2.2⟫ = carry c ‖b‖ / ‖b‖ * ⟪b, j.2.2⟫ := by unfold calm; rw [real_inner_smul_left]
  have z : sz ((0, 0, calm c b) + r • j) = carry c ‖b‖ ^ 2 + r * mm c b (r, j) := by
    rw [e0]; unfold sz mm; simp only
    rw [ng, nP, inner_smul_right]
    field_simp; ring
  have mmm : mm c b (r, j) = 2 * ⟪calm c b, j.2.2⟫ + r * m1 c b (r, j) := by unfold mm m1; simp only; field_simp; ring
  have t : tq ((0, 0, calm c b) + r • j) = r * ta (r, j) := by
    rw [e0]; unfold tq ta; simp only
    rw [ng]
    simp only [Pi.smul_apply, PiLp.smul_apply, smul_eq_mul, Fin.sum_univ_three]; ring
  unfold Cst
  rw [z, t, bendy_eq c b, (V_at c hb).1, (V_at c hb).2]
  unfold NN; simp only
  have : ‖b‖ / (2 * carry c ‖b‖) * (carry c ‖b‖ ^ 2 + r * mm c b (r, j) - carry c ‖b‖ ^ 2) = r * ⟪b, j.2.2⟫ + r ^ 2 * (‖b‖ / (2 * carry c ‖b‖) * m1 c b (r, j)) := by
    rw [mmm, cb]; field_simp; ring
  rw [this]; ring

lemma hq_zero (hb : b ≠ 0) (v : Vj) : hq c lam b (0, v) = SS c lam b v := by
  have P := carry_pos c (nb hb); have B := nb hb
  have e1 : ⟪calm c b, v.2.2.2.2⟫ = carry c ‖b‖ * ⟪v.2.2.2.2, dir b⟫ := by rw [calm_dir c hb, real_inner_smul_left, real_inner_comm]
  have e2 : ⟪calm c b, v.2.2.1⟫ = carry c ‖b‖ * ⟪v.2.2.1, dir b⟫ := by rw [calm_dir c hb, real_inner_smul_left, real_inner_comm]
  have e3 : NN c lam b (0, v.2.2) = st c lam b v.2.2 := by
    unfold NN mm m1 ta st bendy
    simp only [zero_mul, zero_smul, add_zero, zero_pow two_ne_zero, sub_zero, ite_true, div_one, Real.sqrt_one, inv_one, one_mul, mul_zero, e1, e2]
    field_simp; ring
  unfold hq SS; simp only [zero_mul, add_zero, one_mul, e3]

lemma hq_cont (h1 : c.D0 < 1) (hb : b ≠ 0) (hne : ‖b‖ ≠ c.edge) (v : Vj) : ContinuousAt (hq c lam b) (0, v) := by
  have d : Continuous fun p : ℝ × Vj => 1 - p.1 ^ 2 * ‖p.2.2.2.1‖ ^ 2 := by fun_prop
  have d0 : 1 - ((0 : ℝ), v).1 ^ 2 * ‖((0 : ℝ), v).2.2.2.1‖ ^ 2 ≠ 0 := by simp
  have cm : ContinuousAt (fun p : ℝ × Vj => mm c b (p.1, p.2.2.2)) (0, v) := by
    refine ContinuousAt.div (Continuous.continuousAt ?_) d.continuousAt d0
    fun_prop
  have c1 : ContinuousAt (fun p : ℝ × Vj => m1 c b (p.1, p.2.2.2)) (0, v) := by
    refine ContinuousAt.div (Continuous.continuousAt ?_) d.continuousAt d0
    fun_prop
  have cr : ContinuousAt (fun p : ℝ × Vj => (√(1 - p.1 ^ 2 * ‖p.2.2.2.1‖ ^ 2))⁻¹) (0, v) := (Real.continuous_sqrt.comp d).continuousAt.inv₀ (by simp)
  have s1 : Continuous fun p : ℝ × Vj => ∑ i, p.2.2.2.2.1 i i := by fun_prop
  have s2 : Continuous fun p : ℝ × Vj => ∑ i, ∑ k, p.2.2.2.1 i * p.2.2.2.1 k * p.2.2.2.2.1 i k := by fun_prop
  have ct : ContinuousAt (fun p : ℝ × Vj => ta (p.1, p.2.2.2)) (0, v) :=
    (cr.mul s1.continuousAt).add ((((continuous_fst.pow 2).continuousAt).mul (cr.pow 3)).mul s2.continuousAt)
  have cb : ContinuousAt (fun p : ℝ × Vj => bendy c b (carry c ‖b‖ ^ 2 + p.1 * mm c b (p.1, p.2.2.2))) (0, v) := by
    refine ContinuousAt.comp (f := fun p : ℝ × Vj => carry c ‖b‖ ^ 2 + p.1 * mm c b (p.1, p.2.2.2)) (g := bendy c b) ?_ (continuousAt_const.add (continuous_fst.continuousAt.mul cm))
    simp only [zero_mul, add_zero]; exact bendy_cont c h1 hb hne
  have cN : ContinuousAt (fun p : ℝ × Vj => NN c lam b (p.1, p.2.2.2)) (0, v) :=
    ((continuousAt_const.mul c1).add (cb.mul (cm.pow 2))).add (continuousAt_const.mul (ct.pow 2))
  have a1 : Continuous fun p : ℝ × Vj => ⟪p.2.2.2.2.2, p.2.2.1⟫ - p.2.1 * ⟪b, p.2.2.2.2.2⟫ := by fun_prop
  have a2 : Continuous fun p : ℝ × Vj => 1 + p.1 * p.2.1 := by fun_prop
  exact a1.continuousAt.sub (a2.continuousAt.mul cN)

/-! ### slopes and flux of a small ripple -/
lemma D_co (a k : Fin 4) (e : Event) : D k (fun x : Event => x a) e = if a = k then 1 else 0 := by
  unfold D; rw [(hasFDerivAt_apply a e).fderiv]; simp [Pi.single_apply]
lemma even_eq (b : Space) : (fun e : Event => ⟪b, place e⟫) = fun e => ∑ i : Fin 3, b i * e i.succ := funext fun e => by simp [PiLp.inner_apply, place, mul_comm]
lemma even_cd (b : Space) : ContDiff ℝ ∞ fun e : Event => ⟪b, place e⟫ := by rw [even_eq]; exact ContDiff.sum fun i _ => contDiff_const.mul (contDiff_apply ℝ ℝ i.succ)
lemma grad_even (b : Space) (e : Event) : grad (fun e : Event => ⟪b, place e⟫) e = b := by
  ext i
  show D i.succ (fun e : Event => ⟪b, place e⟫) e = b i
  have h : HasFDerivAt (fun e : Event => ∑ k : Fin 3, b k * e k.succ) (∑ k : Fin 3, b k • fderiv ℝ (fun e : Event => e k.succ) e) e :=
    HasFDerivAt.fun_sum fun k _ => (hasFDerivAt_apply k.succ e).differentiableAt.hasFDerivAt.const_mul (b k)
  have q : ∀ k : Fin 3, fderiv ℝ (fun e : Event => e k.succ) e (Pi.single i.succ 1) = if k = i then 1 else 0 := fun k => by
    have := D_co k.succ i.succ e; unfold D at this; rw [this]; simp [Fin.succ_inj]
  rw [even_eq]; unfold D; rw [h.fderiv]
  show (∑ k : Fin 3, b k • fderiv ℝ (fun e : Event => e k.succ) e) (Pi.single i.succ 1) = b i
  rw [sum_apply]
  have r : ∀ k : Fin 3, (b k • fderiv ℝ (fun e : Event => e k.succ) e) (Pi.single i.succ 1) = b k * (if k = i then 1 else 0) := fun k => by rw [← q k]; rfl
  simp [r]
/-- the even push, no ripple -/
noncomputable def ground (c : Par) (b : Space) : Rip := ⟨fun e => e 0, fun e => ⟪b, place e⟫, fun _ => calm c b⟩
lemma ground_jet (e : Event) : jet (ground c b) e = (0, 0, calm c b) := by
  have k : ∀ (i : Fin 3), D i.succ (fun e : Event => e 0) = 0 := fun i => funext fun z => by rw [D_co]; simp [(Fin.succ_ne_zero i).symm]
  refine Prod.ext (by ext i; exact congrFun (k i) e) (Prod.ext ?_ rfl)
  funext i j
  show D i.succ (D j.succ fun e : Event => e 0) e = 0
  rw [k]; unfold D; rw [show (0 : Event → ℝ) = fun _ => (0 : ℝ) from rfl]; simp
lemma D_nil' (k : Fin 4) (e : Event) : D k (0 : Event → ℝ) e = 0 := by unfold D; rw [show (0 : Event → ℝ) = fun _ => (0 : ℝ) from rfl]; simp
lemma grad_nil0 (e : Event) : grad (0 : Event → ℝ) e = 0 := by ext i; exact D_nil' _ _
lemma jet_nil' (Y : Event → ℝ) (e : Event) : jet ⟨0, Y, 0⟩ e = 0 := Prod.ext (grad_nil0 e) (Prod.ext (by funext i k; show D i.succ (D k.succ (0 : Event → ℝ)) e = 0; rw [show D k.succ (0 : Event → ℝ) = 0 from funext (D_nil' _)]; exact D_nil' _ _) rfl)
noncomputable def vj (G : Rip) (e : Event) : Vj := (D 0 G.T e, grad G.Y e, jet G e)

variable {G τ : Rip} {J : Set ℝ} {L : ℝ}
lemma vj_plus {e : Event} (gT : ContDiffAt ℝ ∞ G.T e) (gY : ContDiffAt ℝ ∞ G.Y e) (tT : ContDiffAt ℝ ∞ τ.T e) (tY : ContDiffAt ℝ ∞ τ.Y e) (t : ℝ) : vj (plus G τ t) e = vj G e + t • vj τ e :=
  Prod.ext (D_plus (gT.differentiableAt (by simp)) (tT.differentiableAt (by simp)) t 0) (Prod.ext (grad_plus (gY.differentiableAt (by simp)) (tY.differentiableAt (by simp)) t) (jet_plus gT tT t))

lemma stir_tilt {e : Event} (gT : ContDiffAt ℝ ∞ G.T e) (r : ℝ) : grad (stir c b G r).T e = r • grad G.T e := by
  have h := grad_plus (e := e) (f := fun e : Event => e 0) (g := G.T) (differentiableAt_apply _ _) (gT.differentiableAt (by simp)) r
  have z : grad (fun e : Event => e 0) e = 0 := congrArg Prod.fst (ground_jet c (b := b) e)
  rw [z, zero_add] at h; exact h
lemma act_stir (hb : b ≠ 0) {e : Event} (gT : ContDiffAt ℝ ∞ G.T e) (gY : ContDiffAt ℝ ∞ G.Y e) {r : ℝ} (h : r ^ 2 * ‖grad G.T e‖ ^ 2 < 1) :
    act c lam 0 (stir c b G r) e = (⟪calm c b, b⟫ - c.W (carry c ‖b‖)) + r * (⟪calm c b, grad G.Y e⟫ - c.W (carry c ‖b‖) * D 0 G.T e) + r ^ 2 * hq c lam b (r, vj G e) := by
  have t0 : ContDiffAt ℝ ∞ (fun e : Event => e 0) e := (contDiff_apply ℝ ℝ (0 : Fin 4)).contDiffAt
  have ti := stir_tilt c (b := b) gT r
  have tl : ‖grad (stir c b G r).T e‖ < 1 := by
    rw [ti]; refine lt_of_pow_lt_pow_left₀ 2 zero_le_one ?_
    rw [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, one_pow]; exact h
  have cT : ContDiffAt ℝ ∞ (stir c b G r).T e := t0.add (contDiffAt_const.mul gT)
  have j : jet (stir c b G r) e = (0, 0, calm c b) + r • jet G e := by rw [← ground_jet c e]; exact jet_plus (F := ground c b) t0 gT r
  have y : grad (stir c b G r).Y e = b + r • grad G.Y e := by
    have := grad_plus (e := e) ((even_cd b).contDiffAt.differentiableAt (by simp)) (gY.differentiableAt (by simp)) r
    rw [grad_even] at this; exact this
  have d : D 0 (stir c b G r).T e = 1 + r * D 0 G.T e := by
    have := D_plus (e := e) (f := fun e : Event => e 0) (g := G.T) (differentiableAt_apply _ _) (gT.differentiableAt (by simp)) r 0
    rw [D_co, ite_eq_left rfl] at this; exact this
  unfold act
  rw [cost_eq c lam cT tl, j, expand c lam hb r (jet G e) h, y, d]
  show ⟪calm c b + r • G.P e, b + r • grad G.Y e⟫ - _ - (0 : Space → ℝ) (place e) * _ = _
  unfold hq vj
  simp only [Pi.zero_apply, zero_mul, sub_zero, inner_add_left, inner_add_right, real_inner_smul_left, real_inner_smul_right]
  show _ - (1 + r * D 0 G.T e) * (c.W (carry c ‖b‖) + r * ⟪b, G.P e⟫ + r ^ 2 * NN c lam b (r, jet G e)) = _ + r ^ 2 * (⟪G.P e, grad G.Y e⟫ - D 0 G.T e * ⟪b, G.P e⟫ - (1 + r * D 0 G.T e) * NN c lam b (r, jet G e))
  rw [real_inner_comm (G.P e) b]; ring

lemma act_cont {F : Rip} {e : Event} (hT : ∀ᶠ z in 𝓝 e, ContDiffAt ℝ ∞ F.T z) (hY : ContDiffAt ℝ ∞ F.Y e) (hP : ContDiffAt ℝ ∞ F.P e) (h : ‖grad F.T e‖ < 1) : ContinuousAt (act c lam 0 F) e := by
  have n := (grad_cd hT.self_of_nhds).continuousAt.norm.eventually_lt_const h
  have c1 := (cost_rate c lam (F := F) (hT.and n) hP).1.continuousAt
  exact ((hP.continuousAt.inner (𝕜 := ℝ) (grad_cd hY).continuousAt).sub ((cdD hT.self_of_nhds 0).continuousAt.mul c1)).sub ((show ContinuousAt (fun z : Event => (0 : Space → ℝ) (place z) * F.Y z) e by simpa using continuousAt_const))

lemma vj_cont {e : Event} (gT : ContDiffAt ℝ ∞ G.T e) (gY : ContDiffAt ℝ ∞ G.Y e) (gP : ContDiffAt ℝ ∞ G.P e) : ContinuousAt (vj G) e :=
  (cdD gT 0).continuousAt.prodMk ((grad_cd gY).continuousAt.prodMk (jet_cd gT gP).continuousAt)
lemma SS_cont : Continuous (SS c lam b) := by unfold SS st; fun_prop
lemma vj_out {p q : ℝ} (hτ : Brief p q τ) : ∀ e : Event, e 0 ∉ Icc p q → vj τ e = 0 := fun e he =>
  Prod.ext (D_out hτ.outT 0 e he) (Prod.ext (by ext i; exact D_out hτ.outY i.succ e he) (Prod.ext (by ext i; exact D_out hτ.outT i.succ e he) (Prod.ext (by funext i k; exact D_out (D_out hτ.outT k.succ) i.succ e he) (hτ.outP e he))))

/-- the square of the tilt of the slices of r G, as a function of r and the slopes -/
noncomputable def t2 (p : ℝ × Vj) : ℝ := p.1 ^ 2 * ‖p.2.2.2.1‖ ^ 2
lemma t2_cont : Continuous t2 := by unfold t2; fun_prop
lemma t2_zero (v : Vj) : t2 (0, v) < 1 := by unfold t2; simp
/-- for small r the slices of a small ripple stay tilted less than light -/
lemma tilts_in {K : Set Event} (hK : IsCompact K) (h : ContinuousOn (vj G) K) : ∀ᶠ r in 𝓝 (0 : ℝ), ∀ v ∈ vj G '' K, r ^ 2 * ‖v.2.2.1‖ ^ 2 < 1 := by
  have k : ∀ᶠ r in 𝓝 (0 : ℝ), ∀ v ∈ vj G '' K, t2 (r, v) < 1 :=
    (hK.image_of_continuousOn h).eventually_forall_of_forall_eventually (P := fun r (v : Vj) => t2 (r, v) < 1) fun v _ => (t2_cont.continuousAt (x := ((0 : ℝ), v))).eventually_lt_const (t2_zero v)
  exact k
lemma tilt_read {K : Set Event} {r : ℝ} (w : ∀ v ∈ vj G '' K, r ^ 2 * ‖v.2.2.1‖ ^ 2 < 1) {e : Event} (he : e ∈ K) : r ^ 2 * ‖grad G.T e‖ ^ 2 < 1 := by
  have k := w (vj G e) (mem_image_of_mem (vj G) he)
  exact k
/-- the action of a small ripple is continuous at the times J, r small -/
lemma stir_cont (hJ : IsOpen J) (gT : Fine J G.T) (gY : Fine J G.Y) (gP : Fine J G.P) {K : Set Event} (inJ : ∀ e ∈ K, e 0 ∈ J) {r : ℝ} (w : ∀ e ∈ K, r ^ 2 * ‖grad G.T e‖ ^ 2 < 1) : ContinuousOn (act c lam 0 (stir c b G r)) K := fun e he => by
  have hj := inJ e he
  have T : ∀ᶠ z in 𝓝 e, ContDiffAt ℝ ∞ (stir c b G r).T z := (soon' hJ hj).mono fun z hz => (contDiff_apply ℝ ℝ (0 : Fin 4)).contDiffAt.add (contDiffAt_const.mul (gT z hz))
  have Y : ContDiffAt ℝ ∞ (stir c b G r).Y e := (even_cd b).contDiffAt.add (contDiffAt_const.mul (gY e hj))
  have P : ContDiffAt ℝ ∞ (stir c b G r).P e := contDiffAt_const.add (ContDiffAt.fun_smul (f := fun _ => r) (g := G.P) contDiffAt_const (gP e hj))
  have t : ‖grad (stir c b G r).T e‖ < 1 := by
    rw [stir_tilt c (gT e hj)]; refine lt_of_pow_lt_pow_left₀ 2 zero_le_one ?_
    rw [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, one_pow]; exact w e he
  exact (act_cont c lam T Y P t).continuousWithinAt

set_option maxHeartbeats 1600000 in
/-- SECOND ORDER: the limit in `Comes` is there, and it is the sum of `SS` over the box -/
lemma comes (h1 : c.D0 < 1) (hb : b ≠ 0) (hne : ‖b‖ ≠ c.edge) (hJ : IsOpen J) (gT : Fine J G.T) (gY : Fine J G.Y) (gP : Fine J G.P) {p q : ℝ} (hpq : Icc p q ⊆ J) (hτ : Brief p q τ)
    (A : ∫ e in slab L, (⟪calm c b, grad τ.Y e⟫ - c.W (carry c ‖b‖) * D 0 τ.T e) = 0) (t : ℝ) :
    Comes c lam L b G (plus G τ t) (∫ e in slab L, (SS c lam b (vj G e + t • vj τ e) - SS c lam b (vj G e))) := by
  have inJ : ∀ e ∈ brick L p q, e 0 ∈ J := fun e he => hpq (mem_brick.1 he).1
  have ms : MeasurableSet (brick L p q) := measurableSet_Icc
  have K := brick_compact (L := L) (a := p) (b := q)
  let G' := plus G τ t
  have gT' : Fine J G'.T := fun e he => (gT e he).add (contDiffAt_const.mul hτ.T.contDiffAt)
  have gY' : Fine J G'.Y := fun e he => (gY e he).add (contDiffAt_const.mul hτ.Y.contDiffAt)
  have gP' : Fine J G'.P := fun e he => (gP e he).add (ContDiffAt.fun_smul (f := fun _ => t) (g := τ.P) contDiffAt_const hτ.P.contDiffAt)
  have v' : ∀ e, e 0 ∈ J → vj G' e = vj G e + t • vj τ e := fun e he => vj_plus (gT e he) (gY e he) hτ.T.contDiffAt hτ.Y.contDiffAt t
  have cv : ContinuousOn (vj G) (brick L p q) := fun e he => (vj_cont (gT e (inJ e he)) (gY e (inJ e he)) (gP e (inJ e he))).continuousWithinAt
  have cv' : ContinuousOn (vj G') (brick L p q) := fun e he => (vj_cont (gT' e (inJ e he)) (gY' e (inJ e he)) (gP' e (inJ e he))).continuousWithinAt
  let Af : Event → ℝ := fun e => ⟪calm c b, grad τ.Y e⟫ - c.W (carry c ‖b‖) * D 0 τ.T e
  have cA : Continuous Af := (continuous_const.inner (continuous_iff_continuousAt.2 fun e => (grad_cd hτ.Y.contDiffAt).continuousAt)).sub (continuous_const.mul (continuous_iff_continuousAt.2 fun e => (cdD hτ.T.contDiffAt 0).continuousAt))
  have A0 : ∫ e in brick L p q, Af e = 0 := by
    rw [← slab_brick (L := L) (a := p) (b := q) (f := Af) fun e he => ?_]
    · exact A
    · have := vj_out hτ e he
      have t1 : D 0 τ.T e = 0 := congrArg Prod.fst this
      have t2 : grad τ.Y e = 0 := congrArg (fun v : Vj => v.2.1) this
      simp only [Af, t1, t2, inner_zero_right, mul_zero, sub_zero]
  -- on the other side of the box nothing changes
  have same : ∀ r, stir c b G' r = plus (stir c b G r) τ (r * t) := fun r => by
    simp only [stir, plus, G', Rip.mk.injEq]
    refine ⟨funext fun e => by ring, funext fun e => by ring, funext fun e => by rw [smul_add, smul_smul, add_assoc]⟩
  have out : ∀ r (e : Event), e 0 ∉ Icc p q → act c lam 0 (stir c b G' r) e - act c lam 0 (stir c b G r) e = 0 := fun r e he => by rw [same, out_same hτ he, sub_self]
  have goal0 : ∫ e in slab L, (SS c lam b (vj G e + t • vj τ e) - SS c lam b (vj G e)) = ∫ e in brick L p q, (hq c lam b (0, vj G' e) - hq c lam b (0, vj G e)) := by
    rw [slab_brick (a := p) (b := q) fun e he => by rw [vj_out hτ e he, smul_zero, add_zero, sub_self]]
    exact setIntegral_congr_fun ms fun e he => by simp only [hq_zero c lam hb, v' e (inJ e he)]
  rw [goal0]
  set M := volume.real (brick L p q)
  have M0 : 0 ≤ M := measureReal_nonneg
  unfold Comes
  rw [Metric.tendsto_nhds]
  intro ε hε
  have δ0 : 0 < ε / (2 * M + 1) := div_pos hε (by linarith)
  have u1 := unif (K.image_of_continuousOn cv) (E := hq c lam b) (fun v _ => hq_cont c lam h1 hb hne v) δ0
  have u2 := unif (K.image_of_continuousOn cv') (E := hq c lam b) (fun v _ => hq_cont c lam h1 hb hne v) δ0
  filter_upwards [self_mem_nhdsWithin, nhdsWithin_le_nhds u1, nhdsWithin_le_nhds u2, nhdsWithin_le_nhds (tilts_in K cv), nhdsWithin_le_nhds (tilts_in K cv')] with r r0 w1 w2 q3 q4
  have w3 : ∀ e ∈ brick L p q, r ^ 2 * ‖grad G.T e‖ ^ 2 < 1 := fun e he => tilt_read q3 he
  have w4 : ∀ e ∈ brick L p q, r ^ 2 * ‖grad G'.T e‖ ^ 2 < 1 := fun e he => tilt_read q4 he
  have r0 : r ≠ 0 := r0
  have r2 : r ^ 2 ≠ 0 := pow_ne_zero 2 r0
  let dd : ℝ → Event → ℝ := fun r e => hq c lam b (r, vj G' e) - hq c lam b (r, vj G e)
  have ex : ∀ e ∈ brick L p q, act c lam 0 (stir c b G' r) e - act c lam 0 (stir c b G r) e = r * t * Af e + r ^ 2 * dd r e := fun e he => by
    have hj := inJ e he
    rw [act_stir c lam hb (gT' e hj) (gY' e hj) (w4 e he), act_stir c lam hb (gT e hj) (gY e hj) (w3 e he)]
    have y1 : grad G'.Y e = grad G.Y e + t • grad τ.Y e := congrArg (fun v : Vj => v.2.1) (v' e hj)
    have t1 : D 0 G'.T e = D 0 G.T e + t * D 0 τ.T e := congrArg (fun v : Vj => v.1) (v' e hj)
    simp only [dd, Af]; rw [y1, t1, inner_add_right, real_inner_smul_right]; ring
  have iA : IntegrableOn Af (brick L p q) := cA.continuousOn.integrableOn_compact K
  have cd : ContinuousOn (dd r) (brick L p q) := by
    have k := (((stir_cont c lam (b := b) hJ gT' gY' gP' inJ w4).sub (stir_cont c lam (b := b) hJ gT gY gP inJ w3)).sub ((continuousOn_const (c := r * t)).mul cA.continuousOn)).div_const (r ^ 2)
    refine k.congr fun e he => ?_
    simp only [Pi.sub_apply, Pi.mul_apply]
    have := ex e he
    rw [this]; field_simp; ring
  have id : IntegrableOn (dd r) (brick L p q) := cd.integrableOn_compact K
  have i0 : IntegrableOn (dd 0) (brick L p q) := by
    have : ContinuousOn (dd 0) (brick L p q) := by
      refine (((SS_cont c lam (b := b)).comp_continuousOn cv').sub ((SS_cont c lam (b := b)).comp_continuousOn cv)).congr fun e _ => ?_
      simp only [dd, hq_zero c lam hb]; rfl
    exact this.integrableOn_compact K
  have ch : change c lam L (stir c b G r) (stir c b G' r) / r ^ 2 = ∫ e in brick L p q, dd r e := by
    unfold change
    rw [slab_brick (a := p) (b := q) (out r), setIntegral_congr_fun ms ex, integral_add (iA.const_mul _) (id.const_mul _), integral_const_mul, integral_const_mul, A0, mul_zero, zero_add]
    field_simp
  rw [ch, Real.dist_eq, ← integral_sub id i0]
  have bd := norm_setIntegral_le_of_norm_le_const (μ := volume) (s := brick L p q) (f := fun e => dd r e - dd 0 e) (C := 2 * (ε / (2 * M + 1))) K.measure_lt_top fun e he => by
    have a1 := w1 (vj G e) (mem_image_of_mem (vj G) he); have a2 := w2 (vj G' e) (mem_image_of_mem (vj G') he)
    have : dd r e - dd 0 e = (hq c lam b (r, vj G' e) - hq c lam b (0, vj G' e)) - (hq c lam b (r, vj G e) - hq c lam b (0, vj G e)) := by simp only [dd]; ring
    rw [this, Real.norm_eq_abs]; refine (abs_sub _ _).trans ?_; linarith
  rw [Real.norm_eq_abs] at bd
  refine lt_of_le_of_lt bd ?_
  have : 2 * (ε / (2 * M + 1)) * M = ε * (2 * M) / (2 * M + 1) := by ring
  show 2 * (ε / (2 * M + 1)) * M < ε
  rw [this, div_lt_iff₀ (by linarith)]; nlinarith

/-! ### the double form -/
variable (b) in
noncomputable def stB (j j' : Jet) : ℝ := stiff c ‖b‖ * (⟪j.2.2, dir b⟫ * ⟪j'.2.2, dir b⟫) + ‖b‖ / carry c ‖b‖ * (⟪j.2.2, j'.2.2⟫ - ⟪j.2.2, dir b⟫ * ⟪j'.2.2, dir b⟫)
  + carry c ‖b‖ * ‖b‖ * (⟪j.1, j'.1⟫ - ⟪j.1, dir b⟫ * ⟪j'.1, dir b⟫) + lam / (8 * Real.pi * c.G) * ((∑ i, j.2.1 i i) * ∑ i, j'.2.1 i i)
variable (b) in
noncomputable def Bl (v w : Vj) : ℝ := ⟪w.2.2.2.2, v.2.1⟫ + ⟪v.2.2.2.2, w.2.1⟫ - w.1 * ⟪b, v.2.2.2.2⟫ - v.1 * ⟪b, w.2.2.2.2⟫ - stB c lam b v.2.2 w.2.2
lemma st_plus (j j' : Jet) (t : ℝ) : st c lam b (j + t • j') = st c lam b j + t * stB c lam b j j' + t ^ 2 * st c lam b j' := by
  have hG := c.hG.ne'; have := Real.pi_pos.ne'
  unfold st stB
  simp only [Prod.snd_add, Prod.fst_add, Prod.smul_snd, Prod.smul_fst, Pi.add_apply, Pi.smul_apply, smul_eq_mul, Finset.sum_add_distrib, ← Finset.mul_sum]
  rw [norm_add_sq_real, norm_add_sq_real, inner_add_left, inner_add_left, real_inner_smul_left, real_inner_smul_left, real_inner_smul_right, real_inner_smul_right, norm_smul, norm_smul, mul_pow, mul_pow, Real.norm_eq_abs, sq_abs]
  field_simp; ring
lemma SS_plus (v w : Vj) (t : ℝ) : SS c lam b (v + t • w) - SS c lam b v = t * Bl c lam b v w + t ^ 2 * SS c lam b w := by
  unfold SS Bl
  simp only [Prod.snd_add, Prod.fst_add, Prod.smul_snd, Prod.smul_fst, smul_eq_mul]
  rw [st_plus, inner_add_left, inner_add_right, inner_add_right, inner_add_right, real_inner_smul_left, real_inner_smul_left, real_inner_smul_right, real_inner_smul_right, real_inner_smul_right]
  ring
lemma Bl_cont : Continuous fun p : Vj × Vj => Bl c lam b p.1 p.2 := by unfold Bl stB; fun_prop

/-- a small ripple settles along a change if and only if the double form, summed over the box, is zero -/
lemma settles_iff (h1 : c.D0 < 1) (hb : b ≠ 0) (hne : ‖b‖ ≠ c.edge) (hJ : IsOpen J) (gT : Fine J G.T) (gY : Fine J G.Y) (gP : Fine J G.P) {p q : ℝ} (hpq : Icc p q ⊆ J) (hτ : Brief p q τ)
    (A : ∫ e in slab L, (⟪calm c b, grad τ.Y e⟫ - c.W (carry c ‖b‖) * D 0 τ.T e) = 0) :
    IntegrableOn (fun e => Bl c lam b (vj G e) (vj τ e)) (slab L) ∧ (Settles c lam L b G (fun t => plus G τ t) ↔ ∫ e in slab L, Bl c lam b (vj G e) (vj τ e) = 0) := by
  have oB : ∀ e : Event, e 0 ∉ Icc p q → Bl c lam b (vj G e) (vj τ e) = 0 := fun e he => by rw [vj_out hτ e he]; simp [Bl, stB]
  have oS : ∀ e : Event, e 0 ∉ Icc p q → SS c lam b (vj τ e) = 0 := fun e he => by rw [vj_out hτ e he]; simp [SS, st]
  have ct : ∀ e, ContinuousAt (vj τ) e := fun e => vj_cont hτ.T.contDiffAt hτ.Y.contDiffAt hτ.P.contDiffAt
  have iB : IntegrableOn (fun e => Bl c lam b (vj G e) (vj τ e)) (slab L) :=
    slab_ok (a := p) (b := q) (patch0 hpq (fun e he => (Bl_cont c lam (b := b)).continuousAt.comp (f := fun e => (vj G e, vj τ e)) ((vj_cont (gT e he) (gY e he) (gP e he)).prodMk (ct e))) oB) oB
  have iS : IntegrableOn (fun e => SS c lam b (vj τ e)) (slab L) := slab_ok (a := p) (b := q) ((SS_cont c lam (b := b)).comp (continuous_iff_continuousAt.2 ct)) oS
  refine ⟨iB, ?_⟩
  have lim := comes c lam (L := L) h1 hb hne hJ gT gY gP hpq hτ A
  set I1 := ∫ e in slab L, Bl c lam b (vj G e) (vj τ e)
  set I2 := ∫ e in slab L, SS c lam b (vj τ e)
  have val : ∀ t : ℝ, ∫ e in slab L, (SS c lam b (vj G e + t • vj τ e) - SS c lam b (vj G e)) = t * I1 + t ^ 2 * I2 := fun t => by
    simp only [SS_plus]; rw [integral_add (iB.const_mul _) (iS.const_mul _), integral_const_mul, integral_const_mul]
  have dv : HasDerivAt (fun t : ℝ => t * I1 + t ^ 2 * I2) I1 0 := (((hasDerivAt_id (0 : ℝ)).mul_const I1).fun_add (((hasDerivAt_id (0 : ℝ)).fun_pow 2).mul_const I2)).congr_deriv (by simp)
  constructor
  · rintro ⟨l, hl, hd⟩
    have : l = fun t : ℝ => t * I1 + t ^ 2 * I2 := funext fun t => tendsto_nhds_unique (hl t) (val t ▸ lim t)
    rw [this] at hd; exact dv.unique hd
  · intro z
    refine ⟨fun t => t * I1 + t ^ 2 * I2, fun t => val t ▸ lim t, ?_⟩
    rw [z] at dv ⊢; exact dv
end
end LCC9
