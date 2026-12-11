import Mathlib

/-!
# BHS1.H.Bifurcation — addendum A10: the PG clock at the bifurcation sphere (Lambda = 0)

Schwarzschild region I (r > 2M, M > 0) in coordinates (t, r). Kruskal coordinates
U = -sqrt(r/2M - 1) e^{(r-t)/4M}, V = sqrt(r/2M - 1) e^{(r+t)/4M} (`Uk`, `Vk`; `kruskal_UV`: UV = -(r/2M - 1) e^{r/2M}).
The PG clock of A5/A9 is T = t + s g(r) with g' = v/f, v = sqrt(2M/r), f = 1 - 2M/r (`gPG_hasDeriv`); `pg_metric`
shows T turns -f dt^2 + dr^2/f into A5's -(1 - v^2) dT^2 + 2 v dT dr + dr^2.

* `Tp_kruskal`: T_+ = 4M log V + h(r), with h continuous at r = 2M (`hPG`); `Tm_kruskal`: T_- = -(4M log(-U) + h(r)).
* `Tp_atBot`: along any approach with V -> 0+ (the past horizon, including the bifurcation sphere U = V = 0) and
  r -> rho > 0, T_+ -> -infinity. `Tm_atTop`: T_- -> +infinity as -U -> 0+ (the future horizon).
* `bifurcation_path`: on t = 0, r -> 2M+, (U, V) -> (0, 0) while T_+ -> -infinity and T_- -> +infinity;
  `no_limit_Tp`, `no_limit_Tm`: neither PG clock has a finite limit at the bifurcation sphere.
* `branches_differ`: T_+ - T_- = 2 g(r) is not constant on region I, so the two PG configurations are not one
  configuration up to a constant shift of the clock.

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
-/

namespace BHS1H.A10

open Real Filter Topology

noncomputable section

variable {M : ℝ}

def gPG (M r : ℝ) : ℝ := 2 * √(2 * M * r) + 2 * M * Real.log ((√r - √(2 * M)) / (√r + √(2 * M)))
def hPG (M r : ℝ) : ℝ := 2 * √(2 * M * r) - r + 2 * M * Real.log (2 * M / (√r + √(2 * M)) ^ 2)
def Uk (M t r : ℝ) : ℝ := -(√(r / (2 * M) - 1) * Real.exp ((r - t) / (4 * M)))
def Vk (M t r : ℝ) : ℝ := √(r / (2 * M) - 1) * Real.exp ((r + t) / (4 * M))
/-- the PG clocks: s = +1 (`Tp`, black-hole branch) and s = -1 (`Tm`). -/
def Tp (M t r : ℝ) : ℝ := t + gPG M r
def Tm (M t r : ℝ) : ℝ := t - gPG M r

/-- the PG coordinate change: with dt = dT - (v/f) dr and v^2 = 1 - f, Schwarzschild's -f dt^2 + dr^2/f is A5's
PG form -(1 - v^2) dT^2 + 2 v dT dr + dr^2. -/
theorem pg_metric (f v dT dr : ℝ) (hf : f ≠ 0) (hv : v ^ 2 = 1 - f) :
    -f * (dT - v / f * dr) ^ 2 + dr ^ 2 / f = -(1 - v ^ 2) * dT ^ 2 + 2 * v * dT * dr + dr ^ 2 := by
  have hf' : f = 1 - v ^ 2 := by linarith
  subst hf'
  field_simp
  ring

section region
variable (hM : 0 < M)
include hM

lemma rpos {r : ℝ} (hr : 2 * M < r) : 0 < r := by linarith

lemma sq_lt {r : ℝ} (hr : 2 * M < r) : √(2 * M) < √r := Real.sqrt_lt_sqrt (by linarith) hr

lemma arg_pos {r : ℝ} (hr : 2 * M < r) : 0 < r / (2 * M) - 1 := by
  rw [sub_pos, one_lt_div (by linarith)]; exact hr

lemma arg_eq {r : ℝ} : r / (2 * M) - 1 = (r - 2 * M) / (2 * M) := by
  field_simp

lemma log_ratio {r : ℝ} (hr : 2 * M < r) :
    Real.log ((√r - √(2 * M)) / (√r + √(2 * M))) = Real.log (r - 2 * M) - 2 * Real.log (√r + √(2 * M)) := by
  have ha := Real.sq_sqrt (rpos hM hr).le
  have hb := Real.sq_sqrt (by linarith : (0:ℝ) ≤ 2 * M)
  have hab : 0 < √r + √(2 * M) := by positivity
  have hq : (√r - √(2 * M)) / (√r + √(2 * M)) = (r - 2 * M) / (√r + √(2 * M)) ^ 2 := by
    field_simp
    nlinarith [ha, hb]
  rw [hq, Real.log_div (by linarith) (by positivity), Real.log_pow]
  push_cast; ring

lemma log_h {r : ℝ} (hr : 2 * M < r) :
    Real.log (2 * M / (√r + √(2 * M)) ^ 2) = Real.log (2 * M) - 2 * Real.log (√r + √(2 * M)) := by
  have hab : 0 < √r + √(2 * M) := by
    have := Real.sqrt_pos.mpr (rpos hM hr); positivity
  rw [Real.log_div (by linarith) (by positivity), Real.log_pow]
  push_cast; ring

lemma log_V (t : ℝ) {r : ℝ} (hr : 2 * M < r) :
    Real.log (Vk M t r) = Real.log (r - 2 * M) / 2 - Real.log (2 * M) / 2 + (r + t) / (4 * M) := by
  unfold Vk
  rw [Real.log_mul (Real.sqrt_pos.mpr (arg_pos hM hr)).ne' (Real.exp_pos _).ne', Real.log_sqrt (arg_pos hM hr).le,
    Real.log_exp, arg_eq hM, Real.log_div (by linarith) (by linarith)]
  ring

lemma log_mU (t : ℝ) {r : ℝ} (hr : 2 * M < r) :
    Real.log (-Uk M t r) = Real.log (r - 2 * M) / 2 - Real.log (2 * M) / 2 + (r - t) / (4 * M) := by
  unfold Uk
  rw [neg_neg, Real.log_mul (Real.sqrt_pos.mpr (arg_pos hM hr)).ne' (Real.exp_pos _).ne',
    Real.log_sqrt (arg_pos hM hr).le, Real.log_exp, arg_eq hM, Real.log_div (by linarith) (by linarith)]
  ring

lemma Vk_pos (t : ℝ) {r : ℝ} (hr : 2 * M < r) : 0 < Vk M t r :=
  mul_pos (Real.sqrt_pos.mpr (arg_pos hM hr)) (Real.exp_pos _)

lemma mUk_pos (t : ℝ) {r : ℝ} (hr : 2 * M < r) : 0 < -Uk M t r := by
  unfold Uk; rw [neg_neg]; exact mul_pos (Real.sqrt_pos.mpr (arg_pos hM hr)) (Real.exp_pos _)

/-- Kruskal's relation: UV = -(r/2M - 1) e^{r/2M}. -/
theorem kruskal_UV (t : ℝ) {r : ℝ} (hr : 2 * M < r) :
    Uk M t r * Vk M t r = -((r / (2 * M) - 1) * Real.exp (r / (2 * M))) := by
  unfold Uk Vk
  have h := Real.mul_self_sqrt (arg_pos hM hr).le
  have he : Real.exp ((r - t) / (4 * M)) * Real.exp ((r + t) / (4 * M)) = Real.exp (r / (2 * M)) := by
    rw [← Real.exp_add]; congr 1; field_simp; ring
  calc -(√(r / (2 * M) - 1) * Real.exp ((r - t) / (4 * M))) * (√(r / (2 * M) - 1) * Real.exp ((r + t) / (4 * M)))
      = -((√(r / (2 * M) - 1) * √(r / (2 * M) - 1)) *
          (Real.exp ((r - t) / (4 * M)) * Real.exp ((r + t) / (4 * M)))) := by ring
    _ = _ := by rw [h, he]

/-- T_+ = 4M log V + h(r) on region I. -/
theorem Tp_kruskal (t : ℝ) {r : ℝ} (hr : 2 * M < r) : Tp M t r = 4 * M * Real.log (Vk M t r) + hPG M r := by
  unfold Tp gPG hPG
  rw [log_V hM t hr, log_ratio hM hr, log_h hM hr]
  field_simp
  ring

/-- T_- = -(4M log(-U) + h(r)) on region I. -/
theorem Tm_kruskal (t : ℝ) {r : ℝ} (hr : 2 * M < r) : Tm M t r = -(4 * M * Real.log (-Uk M t r) + hPG M r) := by
  unfold Tm gPG hPG
  rw [log_mU hM t hr, log_ratio hM hr, log_h hM hr]
  field_simp
  ring

lemma hPG_cont {ρ : ℝ} (hρ : 0 < ρ) : ContinuousAt (hPG M) ρ := by
  have hb : 0 < √ρ + √(2 * M) := by have := Real.sqrt_pos.mpr hρ; positivity
  unfold hPG
  apply ContinuousAt.add
  · fun_prop
  · apply ContinuousAt.mul continuousAt_const
    apply ContinuousAt.log
    · fun_prop (disch := positivity)
    · have : 0 < 2 * M / (√ρ + √(2 * M)) ^ 2 := by positivity
      exact this.ne'

/-- **No-go (s = +1).** Along any approach in region I with V -> 0+ (the past horizon V = 0, the bifurcation sphere
U = V = 0 included) and r -> rho > 0, the PG clock T_+ -> -infinity. -/
theorem Tp_atBot {ι : Type*} {l : Filter ι} {t r : ι → ℝ} {ρ : ℝ} (hρ : 0 < ρ) (hr : ∀ᶠ i in l, 2 * M < r i)
    (hrl : Tendsto r l (𝓝 ρ)) (hV : Tendsto (fun i => Vk M (t i) (r i)) l (𝓝[>] 0)) :
    Tendsto (fun i => Tp M (t i) (r i)) l atBot := by
  have h1 : Tendsto (fun i => 4 * M * Real.log (Vk M (t i) (r i))) l atBot :=
    (Real.tendsto_log_nhdsGT_zero.comp hV).const_mul_atBot (by linarith)
  have h2 : Tendsto (fun i => hPG M (r i)) l (𝓝 (hPG M ρ)) := (hPG_cont hM hρ).tendsto.comp hrl
  refine (h1.atBot_add h2).congr' ?_
  filter_upwards [hr] with i hi
  exact (Tp_kruskal hM (t i) hi).symm

/-- **No-go (s = -1).** Along any approach with -U -> 0+ (the future horizon U = 0, the bifurcation sphere included)
and r -> rho > 0, T_- -> +infinity. -/
theorem Tm_atTop {ι : Type*} {l : Filter ι} {t r : ι → ℝ} {ρ : ℝ} (hρ : 0 < ρ) (hr : ∀ᶠ i in l, 2 * M < r i)
    (hrl : Tendsto r l (𝓝 ρ)) (hU : Tendsto (fun i => -Uk M (t i) (r i)) l (𝓝[>] 0)) :
    Tendsto (fun i => Tm M (t i) (r i)) l atTop := by
  have h1 : Tendsto (fun i => 4 * M * Real.log (-Uk M (t i) (r i))) l atBot :=
    (Real.tendsto_log_nhdsGT_zero.comp hU).const_mul_atBot (by linarith)
  have h2 : Tendsto (fun i => hPG M (r i)) l (𝓝 (hPG M ρ)) := (hPG_cont hM hρ).tendsto.comp hrl
  have h3 := tendsto_neg_atBot_atTop.comp (h1.atBot_add h2)
  refine h3.congr' ?_
  filter_upwards [hr] with i hi
  simp only [Function.comp, Pi.add_apply]
  exact (Tm_kruskal hM (t i) hi).symm

lemma tend_sqrt0 : Tendsto (fun r => √(r / (2 * M) - 1)) (𝓝[>] (2 * M)) (𝓝 0) := by
  have hc : Continuous (fun r => √(r / (2 * M) - 1)) := by fun_prop
  have h0 : √((2 * M) / (2 * M) - 1) = 0 := by rw [div_self (by linarith)]; simp
  rw [← h0]; exact hc.tendsto _ |>.mono_left nhdsWithin_le_nhds

/-- **The bifurcation sphere.** On the slice t = 0, as r -> 2M+, (U, V) -> (0, 0) (the bifurcation sphere) while
T_+ -> -infinity and T_- -> +infinity. -/
theorem bifurcation_path :
    Tendsto (fun r => Uk M 0 r) (𝓝[>] (2 * M)) (𝓝 0) ∧ Tendsto (fun r => Vk M 0 r) (𝓝[>] (2 * M)) (𝓝 0) ∧
      Tendsto (fun r => Tp M 0 r) (𝓝[>] (2 * M)) atBot ∧ Tendsto (fun r => Tm M 0 r) (𝓝[>] (2 * M)) atTop := by
  have he : ∀ s : ℝ, Tendsto (fun r => Real.exp ((r + s) / (4 * M))) (𝓝[>] (2 * M))
      (𝓝 (Real.exp ((2 * M + s) / (4 * M)))) := fun s =>
    ((by fun_prop : Continuous fun r => Real.exp ((r + s) / (4 * M))).tendsto _).mono_left nhdsWithin_le_nhds
  have hV : Tendsto (fun r => Vk M 0 r) (𝓝[>] (2 * M)) (𝓝 0) := by
    have := (tend_sqrt0 hM).mul (he 0)
    simpa [Vk] using this
  have hmU : Tendsto (fun r => -Uk M 0 r) (𝓝[>] (2 * M)) (𝓝 0) := by
    have := (tend_sqrt0 hM).mul (he 0)
    simpa [Uk] using this
  have hr : ∀ᶠ r in 𝓝[>] (2 * M), 2 * M < r := self_mem_nhdsWithin
  have hid : Tendsto (fun r : ℝ => r) (𝓝[>] (2 * M)) (𝓝 (2 * M)) := tendsto_nhdsWithin_of_tendsto_nhds tendsto_id
  refine ⟨by simpa using hmU.neg, hV, ?_, ?_⟩
  · refine Tp_atBot hM (t := fun _ => 0) (by linarith) hr hid ?_
    exact tendsto_nhdsWithin_iff.mpr ⟨hV, by filter_upwards [hr] with r h using Vk_pos hM 0 h⟩
  · refine Tm_atTop hM (t := fun _ => 0) (by linarith) hr hid ?_
    exact tendsto_nhdsWithin_iff.mpr ⟨hmU, by filter_upwards [hr] with r h using mUk_pos hM 0 h⟩

/-- the s = +1 PG clock has no finite limit at the bifurcation sphere. -/
theorem no_limit_Tp : ¬ ∃ L : ℝ, Tendsto (fun r => Tp M 0 r) (𝓝[>] (2 * M)) (𝓝 L) := by
  rintro ⟨L, hL⟩
  exact not_tendsto_nhds_of_tendsto_atBot (bifurcation_path hM).2.2.1 L hL

/-- the s = -1 PG clock has no finite limit at the bifurcation sphere. -/
theorem no_limit_Tm : ¬ ∃ L : ℝ, Tendsto (fun r => Tm M 0 r) (𝓝[>] (2 * M)) (𝓝 L) := by
  rintro ⟨L, hL⟩
  exact not_tendsto_nhds_of_tendsto_atTop (bifurcation_path hM).2.2.2 L hL

/-- g' = v/f with v = sqrt(2M/r), f = 1 - 2M/r: T_+ = t + g(r) is A5's s = +1 clock (`pg_metric`). -/
theorem gPG_hasDeriv {r : ℝ} (hr : 2 * M < r) :
    HasDerivAt (gPG M) (√(2 * M / r) / (1 - 2 * M / r)) r := by
  have r0 := rpos hM hr
  have ha := Real.sqrt_pos.mpr r0
  have hb := Real.sqrt_pos.mpr (by linarith : (0:ℝ) < 2 * M)
  have hab := sq_lt hM hr
  have hsr : HasDerivAt (fun x => √x) (1 / (2 * √r)) r := by
    simpa using (Real.hasDerivAt_sqrt r0.ne')
  have h1 : HasDerivAt (fun x => 2 * √(2 * M * x)) (2 * ((2 * M) / (2 * √(2 * M * r)))) r := by
    have := ((hasDerivAt_id r).const_mul (2 * M)).sqrt (by positivity)
    simpa using this.const_mul 2
  have hq : HasDerivAt (fun x => (√x - √(2 * M)) / (√x + √(2 * M)))
      (((1 / (2 * √r)) * (√r + √(2 * M)) - (√r - √(2 * M)) * (1 / (2 * √r))) / (√r + √(2 * M)) ^ 2) r :=
    (hsr.sub_const _).div (hsr.add_const _) (by positivity)
  have hqpos : 0 < (√r - √(2 * M)) / (√r + √(2 * M)) := div_pos (by linarith) (by positivity)
  have h2 := (hq.log hqpos.ne').const_mul (2 * M)
  have hsum := h1.add h2
  unfold gPG
  refine hsum.congr_deriv ?_
  have hA := Real.sq_sqrt r0.le
  have hB := Real.sq_sqrt (by linarith : (0:ℝ) ≤ 2 * M)
  have hAB : √(2 * M * r) = √(2 * M) * √r := Real.sqrt_mul (by linarith) r
  have hC : √(2 * M / r) = √(2 * M) / √r := Real.sqrt_div (by linarith) r
  rw [hAB, hC]
  have hfne : r - 2 * M ≠ 0 := by linarith
  have hrf : 1 - 2 * M / r = (r - 2 * M) / r := by field_simp
  rw [hrf]
  set a := √r with ha_def
  set b := √(2 * M) with hb_def
  have hne : a - b ≠ 0 := by linarith
  have hpl : a + b ≠ 0 := by linarith
  rw [← hA, ← hB]
  rw [← hA, ← hB] at hfne
  have hsq : a ^ 2 - b ^ 2 ≠ 0 := hfne
  field_simp
  ring

lemma gPG_deriv_pos {r : ℝ} (hr : 2 * M < r) : 0 < √(2 * M / r) / (1 - 2 * M / r) := by
  have r0 := rpos hM hr
  apply div_pos (Real.sqrt_pos.mpr (by positivity))
  rw [sub_pos, div_lt_one r0]; exact hr

/-- the two PG configurations differ on region I by 2 g(r), which is not constant. -/
theorem branches_differ : ¬ ∃ c : ℝ, ∀ t r, 2 * M < r → Tp M t r - Tm M t r = c := by
  rintro ⟨c, hc⟩
  have hmono : StrictMonoOn (gPG M) (Set.Ioi (2 * M)) := by
    apply strictMonoOn_of_deriv_pos (convex_Ioi _)
    · exact fun r hr => (gPG_hasDeriv hM hr).continuousAt.continuousWithinAt
    · intro r hr
      rw [interior_Ioi] at hr
      rw [(gPG_hasDeriv hM hr).deriv]; exact gPG_deriv_pos hM hr
  have h3 : 2 * M < 3 * M := by linarith
  have h4 : 2 * M < 4 * M := by linarith
  have e3 := hc 0 (3 * M) h3
  have e4 := hc 0 (4 * M) h4
  have hlt := hmono (Set.mem_Ioi.mpr h3) (Set.mem_Ioi.mpr h4) (by linarith)
  unfold Tp Tm at e3 e4
  linarith

end region

end

end BHS1H.A10
