import OPR1_Statement
import FEX1_A23
import Mathlib

/-! OPR1: form B's flux meets the hypotheses of the published theorems, and every field of FEX1 is a local weak solution in their sense. -/
noncomputable section
open MeasureTheory Metric Set Filter Topology
open scoped ContDiff
namespace OPR1
open Astra63.Gap (Space)
open FEX1 (Test Potential Solves)

/-- 2 c / a0^2 = 1 / (4 pi G) -/
def dK (K : SOB1.Coef) : ℝ := 2 * K.c / K.a0 ^ 2
lemma dK_pos (K : SOB1.Coef) : 0 < dK K := by have := K.c_pos; have := K.a0_pos; unfold dK; positivity

/-- form B's profile t^2/(a0 + t), scaled to 1 at t = 1; |s| only makes it continuous on the whole line -/
def bB (a : ℝ) (s : ℝ) : ℝ := (a + 1) * s ^ 2 / (a + |s|)

lemma bB_cont {a : ℝ} (ha : 0 < a) : Continuous (bB a) := by
  unfold bB
  exact (by fun_prop : Continuous fun s : ℝ => (a + 1) * s ^ 2).div (by fun_prop) fun s => by have := abs_nonneg s; positivity

lemma bB_of_pos {a t : ℝ} (ht : 0 ≤ t) : bB a t = (a + 1) * t ^ 2 / (a + t) := by unfold bB; rw [abs_of_nonneg ht]

lemma bB_nonneg {a : ℝ} (ha : 0 < a) (t : ℝ) : 0 ≤ bB a t := by unfold bB; have := abs_nonneg t; positivity

lemma bB_le {a t : ℝ} (ha : 0 < a) (ht : 0 ≤ t) : bB a t ≤ (a + 1) * t := by
  rw [bB_of_pos ht, div_le_iff₀ (by positivity)]; nlinarith [mul_nonneg ha.le ht]

lemma bB_div {a t : ℝ} (ha : 0 < a) (ht : 0 < t) : bB a t / t = (a + 1) * t / (a + t) := by
  rw [bB_of_pos ht.le]; field_simp

lemma bB_smooth {a : ℝ} (ha : 0 < a) : ContDiffOn ℝ 1 (bB a) (Ioi 0) := by
  have h : ContDiffOn ℝ 1 (fun t : ℝ => (a + 1) * t ^ 2 / (a + t)) (Ioi 0) :=
    ContDiffOn.div (by fun_prop) (by fun_prop) fun t ht => by have : (0 : ℝ) < t := ht; positivity
  exact h.congr fun t ht => bB_of_pos (le_of_lt ht)

lemma quot_deriv {a t : ℝ} (ha : 0 < a) (ht : 0 < t) : deriv (fun s => bB a s / s) t = (a + 1) * a / (a + t) ^ 2 := by
  have e : (fun s => bB a s / s) =ᶠ[𝓝 t] fun s => (a + 1) * s / (a + s) :=
    Filter.eventually_of_mem (Ioi_mem_nhds ht) fun s hs => bB_div ha hs
  rw [e.deriv_eq]
  have h0 : a + t ≠ 0 := by positivity
  have h := (((hasDerivAt_id t).const_mul (a + 1)).div ((hasDerivAt_id t).const_add a) h0).deriv
  simp only [id] at h
  rw [show (fun s => (a + 1) * s / (a + s)) = (fun y => (a + 1) * y) / (fun x => a + x) from rfl] 
  rw [h]; field_simp; ring

lemma bB_deriv {a t : ℝ} (ha : 0 < a) (ht : 0 < t) : deriv (bB a) t = (a + 1) * (t ^ 2 + 2 * a * t) / (a + t) ^ 2 := by
  have e : bB a =ᶠ[𝓝 t] fun s => (a + 1) * s ^ 2 / (a + s) :=
    Filter.eventually_of_mem (Ioi_mem_nhds ht) fun s hs => bB_of_pos (le_of_lt hs)
  rw [e.deriv_eq]
  have h0 : a + t ≠ 0 := by positivity
  have h := (((hasDerivAt_pow 2 t).const_mul (a + 1)).div ((hasDerivAt_id t).const_add a) h0).deriv
  simp only [id] at h
  rw [show (fun s => (a + 1) * s ^ 2 / (a + s)) = (fun y => (a + 1) * y ^ 2) / (fun x => a + x) from rfl]
  rw [h]; field_simp; push_cast; ring

/-- (1.6) for form B: t a'(t)/a(t) = a0/(a0 + t), between 0 and 1 -/
theorem profile {a : ℝ} (ha : 0 < a) : Profile (bB a) 0 1 where
  cont := (bB_cont ha).continuousOn
  smooth := bB_smooth ha
  pos t ht := by rw [bB_of_pos ht.le]; positivity
  mono := by
    intro s hs t ht hst
    have hs' : (0 : ℝ) < s := hs
    have ht' : (0 : ℝ) < t := ht
    rw [bB_of_pos hs'.le, bB_of_pos ht'.le, div_le_div_iff₀ (by positivity) (by positivity)]
    have h1 : s ^ 2 ≤ t ^ 2 := pow_le_pow_left₀ hs'.le hst 2
    have h2 : s ^ 2 * (a + t) ≤ t ^ 2 * (a + s) := by nlinarith [mul_le_mul_of_nonneg_left hst (mul_pos hs' ht').le]
    nlinarith
  index t ht := by
    have e : t * deriv (fun s => bB a s / s) t / (bB a t / t) = a / (a + t) := by
      rw [quot_deriv ha ht, bB_div ha ht]; field_simp
    rw [e]
    exact ⟨by positivity, by rw [div_le_one (by positivity)]; linarith⟩
  one := by rw [bB_of_pos zero_le_one]; field_simp

/-- Lieberman's condition for form B: t g'(t)/g(t) = (2 a0 + t)/(a0 + t), between 1 and 2 -/
theorem lprofile_ratio {a t : ℝ} (ha : 0 < a) (ht : 0 < t) : t * deriv (bB a) t / bB a t = (2 * a + t) / (a + t) := by
  rw [bB_deriv ha ht, bB_of_pos ht.le]; field_simp; ring

theorem lprofile {a : ℝ} (ha : 0 < a) : LProfile (bB a) 1 2 where
  cont := (bB_cont ha).continuousOn
  smooth := bB_smooth ha
  pos := (profile ha).pos
  index t ht := by
    rw [lprofile_ratio ha ht, le_div_iff₀ (by positivity), div_le_iff₀ (by positivity)]
    constructor <;> linarith

/-! ## The derivative of the flux -/

lemma norm_fderiv {ξ : Space} (h : ξ ≠ 0) : HasFDerivAt (fun w : Space => ‖w‖) (‖ξ‖⁻¹ • innerSL ℝ ξ) ξ := by
  have hn : 0 < ‖ξ‖ := norm_pos_iff.2 h
  have h1 := (hasStrictFDerivAt_norm_sq ξ).hasFDerivAt.sqrt (by positivity)
  have e : (fun w : Space => √(‖w‖ ^ 2)) = fun w => ‖w‖ := by funext w; exact Real.sqrt_sq (norm_nonneg w)
  rw [e, Real.sqrt_sq hn.le] at h1
  refine h1.congr_fderiv ?_
  ext v; simp; field_simp

def sB (K : SOB1.Coef) (t : ℝ) : ℝ := dK K * (t / (K.a0 + t))
def sB' (K : SOB1.Coef) (t : ℝ) : ℝ := dK K * (K.a0 / (K.a0 + t) ^ 2)

lemma flux_fderiv (K : SOB1.Coef) {ξ : Space} (h : ξ ≠ 0) :
    HasFDerivAt (K.Df : Space → Space) (sB K ‖ξ‖ • ContinuousLinearMap.id ℝ Space + ((sB' K ‖ξ‖) • (‖ξ‖⁻¹ • innerSL ℝ ξ)).smulRight ξ) ξ := by
  have ha := K.a0_pos
  have hn : 0 < ‖ξ‖ := norm_pos_iff.2 h
  have h0 : K.a0 + ‖ξ‖ ≠ 0 := by positivity
  have h1 : HasDerivAt (sB K) (sB' K ‖ξ‖) ‖ξ‖ := by
    have := (((hasDerivAt_id ‖ξ‖).div ((hasDerivAt_id ‖ξ‖).const_add K.a0) h0).const_mul (dK K))
    refine this.congr_deriv ?_
    unfold sB'; simp only [id]; field_simp; ring
  have h2 := (h1.comp_hasFDerivAt ξ (norm_fderiv h)).smul (hasFDerivAt_id (𝕜 := ℝ) ξ)
  have e : (K.Df : Space → Space) = fun w => sB K ‖w‖ • w := by funext w; exact FEX1.A23.Df_eq K w
  rw [e]
  exact h2

lemma entry_eq (K : SOB1.Coef) {ξ : Space} (h : ξ ≠ 0) (i j : Fin 3) :
    entry (K.Df : Space → Space) ξ i j = sB K ‖ξ‖ * (if i = j then 1 else 0) + sB' K ‖ξ‖ * (‖ξ‖⁻¹ * ξ j) * ξ i := by
  unfold entry
  rw [(flux_fderiv K h).fderiv]
  simp [EuclideanSpace.inner_single_right, Pi.single_apply]

lemma coord_le (ξ : Space) (i : Fin 3) : |ξ i| ≤ ‖ξ‖ := by simpa using PiLp.norm_apply_le ξ i

lemma sB_nonneg (K : SOB1.Coef) {t : ℝ} (ht : 0 ≤ t) : 0 ≤ sB K t := by
  have := K.a0_pos; have := dK_pos K; unfold sB; positivity
lemma sB'_nonneg (K : SOB1.Coef) {t : ℝ} (ht : 0 ≤ t) : 0 ≤ sB' K t := by
  have := K.a0_pos; have := dK_pos K; unfold sB'; positivity
lemma sB'_le (K : SOB1.Coef) {t : ℝ} (ht : 0 ≤ t) : sB' K t * t ≤ sB K t := by
  have ha := K.a0_pos; have hd := dK_pos K; unfold sB sB'
  rw [mul_assoc]; apply mul_le_mul_of_nonneg_left _ hd.le
  rw [div_mul_eq_mul_div, div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_nonneg ht (by positivity : 0 ≤ (K.a0 + t) * t)]

/-- the lower and upper ellipticity constants -/
def lamB (K : SOB1.Coef) : ℝ := dK K / (K.a0 + 1)
def LamB (K : SOB1.Coef) : ℝ := 18 * lamB K
lemma lamB_pos (K : SOB1.Coef) : 0 < lamB K := by have := dK_pos K; have := K.a0_pos; unfold lamB; positivity

lemma sB_eq (K : SOB1.Coef) {t : ℝ} (ht : 0 < t) : sB K t = lamB K * (bB K.a0 t / t) := by
  have ha := K.a0_pos; rw [bB_div ha ht]; unfold sB lamB; field_simp

lemma growthB (K : SOB1.Coef) {ξ : Space} (h : ξ ≠ 0) : ∑ i, ∑ j, |entry (K.Df : Space → Space) ξ i j| ≤ LamB K * (bB K.a0 ‖ξ‖ / ‖ξ‖) := by
  have hn : 0 < ‖ξ‖ := norm_pos_iff.2 h
  have one : ∀ i j, |entry (K.Df : Space → Space) ξ i j| ≤ 2 * sB K ‖ξ‖ := by
    intro i j
    rw [entry_eq K h]
    have h1 : |sB K ‖ξ‖ * (if i = j then 1 else 0)| ≤ sB K ‖ξ‖ := by
      have := sB_nonneg K hn.le
      split_ifs <;> simp [abs_of_nonneg this, this]
    have h2 : |sB' K ‖ξ‖ * (‖ξ‖⁻¹ * ξ j) * ξ i| ≤ sB K ‖ξ‖ := by
      rw [abs_mul, abs_mul, abs_mul, abs_of_nonneg (sB'_nonneg K hn.le), abs_of_pos (inv_pos.2 hn)]
      have h3 : ‖ξ‖⁻¹ * |ξ j| ≤ 1 := by rw [inv_mul_le_iff₀ hn, mul_one]; exact coord_le ξ j
      calc sB' K ‖ξ‖ * (‖ξ‖⁻¹ * |ξ j|) * |ξ i| ≤ sB' K ‖ξ‖ * 1 * ‖ξ‖ := by
            gcongr
            · exact mul_nonneg (sB'_nonneg K hn.le) zero_le_one
            · exact sB'_nonneg K hn.le
            · exact coord_le ξ i
        _ ≤ _ := by rw [mul_one]; exact sB'_le K hn.le
    exact (abs_add_le _ _).trans (by linarith)
  calc ∑ i, ∑ j, |entry (K.Df : Space → Space) ξ i j| ≤ ∑ _i : Fin 3, ∑ _j : Fin 3, 2 * sB K ‖ξ‖ :=
        Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j _ => one i j
    _ = LamB K * (bB K.a0 ‖ξ‖ / ‖ξ‖) := by rw [sB_eq K hn]; simp [LamB]; ring

lemma coerciveB (K : SOB1.Coef) {ξ : Space} (h : ξ ≠ 0) (η : Space) :
    lamB K * (bB K.a0 ‖ξ‖ / ‖ξ‖) * ‖η‖ ^ 2 ≤ ∑ i, ∑ j, entry (K.Df : Space → Space) ξ i j * η i * η j := by
  have hn : 0 < ‖ξ‖ := norm_pos_iff.2 h
  rw [← sB_eq K hn, EuclideanSpace.real_norm_sq_eq]
  simp only [entry_eq K h, Fin.sum_univ_three]
  have h1 : 0 ≤ sB' K ‖ξ‖ * ‖ξ‖⁻¹ * (ξ 0 * η 0 + ξ 1 * η 1 + ξ 2 * η 2) ^ 2 := by
    have := sB'_nonneg K hn.le; positivity
  simp
  nlinarith [h1]

lemma diffB (K : SOB1.Coef) : ContDiffOn ℝ 1 (K.Df : Space → Space) {0}ᶜ := by
  have ha := K.a0_pos
  have e : (K.Df : Space → Space) = fun w => (dK K * (‖w‖ / (K.a0 + ‖w‖))) • w := by funext w; exact FEX1.A23.Df_eq K w
  rw [e]
  intro w hw
  have hw' : w ≠ 0 := hw
  have h1 : ContDiffAt ℝ 1 (fun w : Space => ‖w‖) w := contDiffAt_norm ℝ hw'
  exact ((contDiffAt_const.mul (h1.div (contDiffAt_const.add h1) (by positivity))).smul contDiffAt_id).contDiffWithinAt

lemma Df_zero (K : SOB1.Coef) : (K.Df (0 : Space)) = 0 := by rw [FEX1.A23.Df_eq]; simp

/-- (1.8) to (1.10) for form B, on any open set -/
theorem flux (K : SOB1.Coef) (Ω : Set (Sp 3)) : Flux Ω (fun _ ξ => K.Df ξ) (bB K.a0) (lamB K) (LamB K) 1 1 where
  cont := (K.Df_continuous.comp continuous_snd).continuousOn
  diff _ _ := diffB K
  growth _ _ _ h := growthB K h
  coercive _ _ _ h η := coerciveB K h η
  holder x _ y _ ξ := by
    have := bB_nonneg K.a0_pos ‖ξ‖
    simp only [sub_self, norm_zero, Real.rpow_one]; positivity
  zero _ _ := by
    have := lamB_pos K
    simp only [Df_zero, norm_zero]; unfold LamB; positivity

theorem lflux (K : SOB1.Coef) (Ω : Set (Sp 3)) {F : Sp 3 → ℝ} {L M0 : ℝ} (hL : 0 < L) (hF : ∀ x, |F x| ≤ L) :
    LFlux Ω (fun _ _ p => K.Df p) (fun x _ _ => F x) (bB K.a0) (lamB K) (LamB K) L M0 1 where
  cont := K.Df_continuous.comp (continuous_snd.comp continuous_snd)
  diff _ _ _ _ := diffB K
  zero _ _ _ _ := Df_zero K
  growth _ _ _ _ _ h := growthB K h
  coercive _ _ _ _ _ h η := coerciveB K h η
  holder x _ y _ z w _ _ p := by
    have := bB_nonneg K.a0_pos ‖p‖
    simp only [sub_self, norm_zero, Real.rpow_one]; positivity
  source x _ _ _ p := by
    have := bB_nonneg K.a0_pos ‖p‖
    have h2 : L * 1 ≤ L * (1 + bB K.a0 ‖p‖ * ‖p‖) := mul_le_mul_of_nonneg_left (by nlinarith [norm_nonneg p, mul_nonneg this (norm_nonneg p)]) hL.le
    exact (hF x).trans (by linarith)

/-! ## The solution class -/

lemma young_cont {a : ℝ} (ha : 0 < a) : Continuous (Young (bB a)) :=
  intervalIntegral.continuous_primitive (fun s t => (bB_cont ha).intervalIntegrable s t) 0

lemma young_bound {a t : ℝ} (ha : 0 < a) (ht : 0 ≤ t) : ‖Young (bB a) t‖ ≤ (a + 1) * t ^ 2 := by
  have h := intervalIntegral.norm_integral_le_of_norm_le_const (a := 0) (b := t) (f := bB a) (C := (a + 1) * t) fun s hs => by
    rw [uIoc_of_le ht] at hs
    rw [Real.norm_of_nonneg (bB_nonneg ha s)]
    exact (bB_le ha hs.1.le).trans (mul_le_mul_of_nonneg_left hs.2 (by positivity))
  rw [sub_zero, abs_of_nonneg ht] at h
  unfold Young; linarith [h, (by ring : (a + 1) * t * t = (a + 1) * t ^ 2)]

lemma l1_of_sq {E : Type*} [NormedAddCommGroup E] {w : Space → E} {S : Set Space} (hm : AEStronglyMeasurable w volume) (hS : volume S ≠ ⊤)
    (h : IntegrableOn (fun x => ‖w x‖ ^ 2) S volume) : IntegrableOn w S volume := by
  have h1 : IntegrableOn (fun _ : Space => (1 : ℝ)) S volume := integrableOn_const hS
  refine Integrable.mono' (h1.add h) hm.restrict (Eventually.of_forall fun x => ?_)
  simp only [Pi.add_apply]; nlinarith [sq_nonneg (‖w x‖ - 1), sq_nonneg (‖w x‖)]

lemma TestIn.test {Ω : Set (Sp 3)} {φ : Sp 3 → ℝ} (h : TestIn Ω φ) : Test φ := ⟨h.1, h.2.1⟩

lemma grad_inner (φ : Space → ℝ) (x v : Space) : inner ℝ (gradient φ x) v = fderiv ℝ φ x v := by simp [gradient]
lemma grad_off {Ω : Set (Sp 3)} {φ : Sp 3 → ℝ} (h : tsupport φ ⊆ Ω) {x : Sp 3} (hx : x ∉ Ω) : gradient φ x = 0 := by
  have : fderiv ℝ φ x = 0 := image_eq_zero_of_notMem_tsupport fun hh => hx (h (tsupport_fderiv_subset ℝ hh))
  simp [gradient, this]

section fields
variable {K : SOB1.Coef} {f u : Space → ℝ} {g : Space → Space}

lemma weakGrad (hp : Potential u g) (Ω : Set (Sp 3)) : WeakGrad Ω u g := by
  intro φ hφ v
  have h := hp.weak φ hφ.test v
  simp only [grad_inner] at h
  rw [setIntegral_eq_integral_of_forall_compl_eq_zero, setIntegral_eq_integral_of_forall_compl_eq_zero, h]
  · intro x hx; rw [image_eq_zero_of_notMem_tsupport fun hh => hx (hφ.2.2 hh), zero_mul]
  · intro x hx; rw [← grad_inner, grad_off hφ.2.2 hx, inner_zero_left, mul_zero]

lemma solvesIn (hs : Solves K f g) {Ω : Set (Sp 3)} {φ : Sp 3 → ℝ} (hφ : TestIn Ω φ) :
    (∫ x in Ω, inner ℝ (K.Df (g x)) (gradient φ x)) = ∫ x in Ω, (-f x) * φ x := by
  rw [setIntegral_eq_integral_of_forall_compl_eq_zero, setIntegral_eq_integral_of_forall_compl_eq_zero, (hs φ hφ.test).2, ← integral_neg]
  · congr 1; funext x; ring
  · intro x hx; rw [image_eq_zero_of_notMem_tsupport fun hh => hx (hφ.2.2 hh), mul_zero]
  · intro x hx; rw [grad_off hφ.2.2 hx, inner_zero_right]

lemma u_int (hp : Potential u g) (R : ℝ) : IntegrableOn u (ball 0 R) volume :=
  l1_of_sq hp.meas_u measure_ball_lt_top.ne (by simpa using hp.sq_u R)
lemma g_int (hp : Potential u g) (R : ℝ) : IntegrableOn g (ball 0 R) volume := l1_of_sq hp.meas_g measure_ball_lt_top.ne (hp.sq_g R)
lemma modular_int (K : SOB1.Coef) (hp : Potential u g) (R : ℝ) : IntegrableOn (fun x => Young (bB K.a0) ‖g x‖) (ball 0 R) volume :=
  Integrable.mono' ((hp.sq_g R).const_mul (K.a0 + 1)) ((young_cont K.a0_pos).comp_aestronglyMeasurable hp.meas_g.norm).restrict
    (Eventually.of_forall fun x => young_bound K.a0_pos (norm_nonneg _))

/-- every field of FEX1 is a local weak solution in the sense of the published theorem, on every open set -/
theorem localSolution (hp : Potential u g) (hs : Solves K f g) (Ω : Set (Sp 3)) :
    LocalSolution Ω (fun _ ξ => K.Df ξ) (bB K.a0) (fun x => -f x) u g := by
  have inb : ∀ S : Set (Sp 3), IsCompact S → ∃ R, S ⊆ ball 0 R := fun S hS => hS.isBounded.subset_ball 0
  refine ⟨fun S hS _ => ?_, fun S hS _ => ?_, fun S hS _ => ?_, weakGrad hp Ω, fun φ hφ => solvesIn hs hφ⟩
  · obtain ⟨R, hR⟩ := inb S hS; exact (u_int hp R).mono_set hR
  · obtain ⟨R, hR⟩ := inb S hS; exact (g_int hp R).mono_set hR
  · obtain ⟨R, hR⟩ := inb S hS; exact (modular_int K hp R).mono_set hR
end fields

lemma source_memLp {f : Space → ℝ} (hf : Continuous f) {S : Set (Sp 3)} (hS : IsCompact S) (p : ENNReal) : MemLp f p (volume.restrict S) := by
  haveI : IsFiniteMeasure (volume.restrict S) := ⟨by rw [Measure.restrict_apply_univ]; exact hS.measure_lt_top⟩
  obtain ⟨C, hC⟩ := hS.exists_bound_of_continuousOn hf.continuousOn
  exact MemLp.of_bound hf.aestronglyMeasurable C ((ae_restrict_iff' hS.measurableSet).2 (Eventually.of_forall fun x hx => hC x hx))
end OPR1

/-- T1: Antonini's Theorem 1.1 gives FEX4's hypothesis, for every a0 and G -/
theorem OPR1.interiorFromAntonini (K : SOB1.Coef) : OPR1.InteriorFromAntonini K := by
  intro hA f u g hf _ hp hs R _
  obtain ⟨β, -, -, h⟩ := hA 3 0 1 (OPR1.lamB K) (OPR1.LamB K) 1 4 (by norm_num) (by norm_num) (by norm_num) (OPR1.lamB_pos K)
    (by have := OPR1.lamB_pos K; unfold OPR1.LamB; linarith) one_pos le_rfl (by norm_num)
  obtain ⟨φ, h1, h2, -⟩ := h univ (fun _ ξ => K.Df ξ) (OPR1.bB K.a0) 1 (fun x => -f x) u g isOpen_univ one_pos (OPR1.profile K.a0_pos) (OPR1.flux K univ)
    (fun S hS _ => OPR1.source_memLp hf.neg hS _) (OPR1.localSolution hp hs univ)
  rw [Measure.restrict_univ] at h2
  exact ⟨φ, h1.mono (subset_univ _), h2.mono fun x hx _ => hx⟩

/-- T5: the hypotheses are met by the field of a round lump of mass 1 -/
theorem OPR1.witnessAntonini (K : SOB1.Coef) : OPR1.WitnessAntonini K := by
  obtain ⟨f, u, p, hf, hc, -, -, hM, -, hP, hS⟩ := FEX1.A23.roundReference K 1 zero_le_one
  have hx : ∃ x, f x ≠ 0 := by
    by_contra hcon; push Not at hcon
    simp [hcon] at hM
  refine ⟨fun _ ξ => K.Df ξ, OPR1.bB K.a0, 0, 1, OPR1.lamB K, OPR1.LamB K, 1, fun x => -f x, u, p, by norm_num, by norm_num, OPR1.lamB_pos K,
    (by have := OPR1.lamB_pos K; unfold OPR1.LamB; linarith), one_pos, OPR1.profile K.a0_pos, OPR1.flux K univ, fun _ _ => rfl,
    fun S hS _ => OPR1.source_memLp hf.continuous.neg hS _, OPR1.localSolution hP hS univ, hx.imp fun x h => neg_ne_zero.2 h, fun h0 => ?_⟩
  obtain ⟨x, hx⟩ := hx
  have hz : ∀ φ, FEX1.Test φ → (∫ y, f y * φ y) = 0 := by
    intro φ hφ
    have h1 := (hS φ hφ).2
    have h2 : (∫ y, inner ℝ (K.Df (p y)) (gradient φ y)) = 0 := by
      rw [integral_congr_ae (g := fun _ => (0 : ℝ)) (h0.mono fun y hy => by simp only [hy, Pi.zero_apply, OPR1.Df_zero, inner_zero_left])]; simp
    linarith
  have h3 : ∀ᵐ y ∂(volume : Measure (OPR1.Sp 3)), f y = 0 := by
    apply ae_eq_zero_of_integral_contDiff_smul_eq_zero hf.continuous.locallyIntegrable
    intro φ h1 h2
    simpa only [smul_eq_mul, mul_comm] using hz φ ⟨h1, h2⟩
  exact hx (congrFun ((Continuous.ae_eq_iff_eq volume hf.continuous continuous_const).1 h3) x)

#print axioms OPR1.interiorFromAntonini
#print axioms OPR1.witnessAntonini
