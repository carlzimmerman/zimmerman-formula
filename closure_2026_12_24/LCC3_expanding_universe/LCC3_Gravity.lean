import LCC3_Vary
import LCC3_Size
/-! X4, second half: all ten parts of the metric varied about a uniform universe without a push. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC3
open LCC1 LCC2

/-- metric, slopes, change of the metric and its slopes at one event -/
abbrev QQ := (Fin 4 → Fin 4 → ℝ) × (Fin 4 → Fin 4 → Fin 4 → ℝ) × (Fin 4 → Fin 4 → ℝ) × (Fin 4 → Fin 4 → Fin 4 → ℝ)
def gz (z : ℝ × QQ) : Tab := fun i j => z.2.1 i j + z.1 * z.2.2.2.1 i j
def kz (z : ℝ × QQ) : Slopes := fun c i j => z.2.2.1 c i j + z.1 * z.2.2.2.2 c i j
/-- gravity, clock, Lambda and rest mass A -/
noncomputable def grav (w : Law) (A : ℝ) (g : Tab) (k : Slopes) : ℝ :=
  (Lag g k - w.lam * (vol g * Theta g k ^ 2) - 2 * w.Lam * vol g) / (16 * Real.pi * w.c.G) - A * √(-(g 0 0))

lemma grav_cd (w : Law) (A : ℝ) {z : ℝ × QQ} (d : (gz z).det < 0) (i : (gz z)⁻¹ 0 0 < 0) (p : gz z 0 0 < 0) : ContDiffAt ℝ 1 (fun z => grav w A (gz z) (kz z)) z := by
  have hg : ∀ i j, ContDiffAt ℝ 1 (fun z => gz z i j) z := fun i j => by
    have a1 : ContDiff ℝ 1 fun z : ℝ × QQ => z.2.1 i j := (contDiff_apply_apply ℝ ℝ i j).comp (contDiff_fst.comp contDiff_snd)
    have a2 : ContDiff ℝ 1 fun z : ℝ × QQ => z.2.2.2.1 i j := (contDiff_apply_apply ℝ ℝ i j).comp (contDiff_fst.comp (contDiff_snd.comp (contDiff_snd.comp contDiff_snd)))
    exact (a1.add (contDiff_fst.mul a2)).contDiffAt
  have hk : ∀ c i j, ContDiffAt ℝ 1 (fun z => kz z c i j) z := fun c i j => by
    have a1 : ContDiff ℝ 1 fun z : ℝ × QQ => z.2.2.1 c i j := (contDiff_apply_apply ℝ ℝ i j).comp ((contDiff_apply ℝ (Fin 4 → Fin 4 → ℝ) c).comp (contDiff_fst.comp (contDiff_snd.comp contDiff_snd)))
    have a2 : ContDiff ℝ 1 fun z : ℝ × QQ => z.2.2.2.2 c i j :=
      (contDiff_apply_apply ℝ ℝ i j).comp ((contDiff_apply ℝ (Fin 4 → Fin 4 → ℝ) c).comp (contDiff_snd.comp (contDiff_snd.comp (contDiff_snd.comp contDiff_snd))))
    exact (a1.add (contDiff_fst.mul a2)).contDiffAt
  have v := cd_vol hg d
  exact (((((cd_lag hg d hk).sub (contDiffAt_const.mul (v.mul ((cd_theta hg d.ne i hk).pow 2)))).sub (contDiffAt_const.mul v)).div_const _)).sub
    (contDiffAt_const.mul ((hg 0 0).neg.sqrt (by simp only [ne_eq, neg_eq_zero]; exact p.ne)))

/-- the first variation, before anything is shifted by parts -/
lemma grav_line (w : Law) (A : ℝ) {n r n' r' : ℝ} (hn : 0 < n) (hr : 0 < r) {H : Tab} {K : Slopes} (hH : ∀ i j, H i j = H j i) (hK : ∀ c i j, K c i j = K c j i) :
    HasDerivAt (fun s : ℝ => grav w A (even n r + s • H) (evk n r n' r' + s • K))
      (-(3 * r ^ 3 / (16 * Real.pi * w.c.G * n)) * ((1 + 3 * w.lam / 2) * (r' / (r * n)) ^ 2 - (8 * Real.pi * w.c.G * (A / r ^ 3) + w.Lam) / 3) * H 0 0
        + ((1 + 3 * w.lam / 2) * r' ^ 2 / (n * r) - w.Lam * n * r) / (16 * Real.pi * w.c.G) * (H 1 1 + H 2 2 + H 3 3)
        + -(2 + 3 * w.lam) / (16 * Real.pi * w.c.G) * (r' / n) * (K 0 1 1 + K 0 2 2 + K 0 3 3)
        + (r' / n + n' * r / n ^ 2 + 6 * w.lam * r' / n) / (16 * Real.pi * w.c.G) * (K 1 0 1 + K 2 0 2 + K 3 0 3)) 0 := by
  have G := w.c.hG
  have pi := Real.pi_pos
  have L := lag_line hn hr hH hK (n' := n') (r' := r')
  have Θ := theta_line hn hr hH hK (n' := n') (r' := r')
  have V := vol_line hn hr (H := H)
  have p : even n r 0 0 = -n ^ 2 := by simp [ev_apply]
  have R := ((entry_line (even n r) H 0 0 0).fun_neg.sqrt (by rw [zero_smul, add_zero, p]; simp [hn.ne'])).const_mul A
  have a := (((L.fun_sub ((V.fun_mul (Θ.fun_pow 2)).const_mul w.lam)).fun_sub (V.const_mul (2 * w.Lam))).div_const (16 * Real.pi * w.c.G)).fun_sub R
  refine a.congr_deriv ?_
  simp only [zero_smul, add_zero, p, neg_neg, Real.sqrt_sq hn.le, theta_even hn hr, even_vol hn hr, Fin.sum_univ_four]
  simp [ev]
  field_simp; ring

section
variable {w : Law} {A : ℝ} {T : Set ℝ} {N a : ℝ → ℝ}

noncomputable def E0 (w : Law) (A : ℝ) (N a : ℝ → ℝ) (t : ℝ) : ℝ :=
  -(3 * a t ^ 3 / (16 * Real.pi * w.c.G * N t)) * ((1 + 3 * w.lam / 2) * rate N a t ^ 2 - (8 * Real.pi * w.c.G * (A / a t ^ 3) + w.Lam) / 3)
noncomputable def E1 (w : Law) (A : ℝ) (N a : ℝ → ℝ) (t : ℝ) : ℝ :=
  N t * a t / (16 * Real.pi * w.c.G) * (3 * ((1 + 3 * w.lam / 2) * rate N a t ^ 2 - (8 * Real.pi * w.c.G * (A / a t ^ 3) + w.Lam) / 3)
    + 2 * ((1 + 3 * w.lam / 2) * (deriv (rate N a) t / N t) + 4 * Real.pi * w.c.G * (A / a t ^ 3)))
/-- before the shift -/
noncomputable def Ea (w : Law) (N a : ℝ → ℝ) (t : ℝ) : ℝ := ((1 + 3 * w.lam / 2) * deriv a t ^ 2 / (N t * a t) - w.Lam * N t * a t) / (16 * Real.pi * w.c.G)
noncomputable def Eb (w : Law) (N a : ℝ → ℝ) (t : ℝ) : ℝ := -(2 + 3 * w.lam) / (16 * Real.pi * w.c.G) * (deriv a t / N t)
noncomputable def Ec (w : Law) (N a : ℝ → ℝ) (t : ℝ) : ℝ := (deriv a t / N t + deriv N t * a t / N t ^ 2 + 6 * w.lam * deriv a t / N t) / (16 * Real.pi * w.c.G)

variable (hT : IsOpen T) (hF : Fine T N a)
include hF

lemma cont_all : ContinuousOn N T ∧ ContinuousOn a T ∧ ContinuousOn (deriv N) T ∧ ContinuousOn (deriv a) T ∧ ContinuousOn (rate N a) T := by
  have c1 : ContinuousOn N T := fun t ht => (hF.N1 t ht).continuousAt.continuousWithinAt
  have c2 : ContinuousOn a T := fun t ht => (hF.a2 t ht).continuousAt.continuousWithinAt
  have c4 : ContinuousOn (deriv a) T := fun t ht => (cd_deriv (hF.a2 t ht)).continuousAt.continuousWithinAt
  have c3 : ContinuousOn (deriv N) T := fun t ht => by
    have : ContDiffAt ℝ 0 (fun t => fderiv ℝ N t 1) t := ((hF.N1 t ht).fderiv_right (m := 0) (by simp)).clm_apply contDiffAt_const
    exact this.continuousAt.continuousWithinAt
  exact ⟨c1, c2, c3, c4, c4.div (c2.mul c1) fun t ht => (mul_pos (hF.a0 t ht) (hF.N0 t ht)).ne'⟩

lemma drate_cont : ContinuousOn (deriv (rate N a)) T := fun t ht => by
  have : ContDiffAt ℝ 1 (rate N a) t := (cd_deriv (hF.a2 t ht)).div (((hF.a2 t ht).of_le (by norm_num)).mul (hF.N1 t ht)) (mul_pos (hF.a0 t ht) (hF.N0 t ht)).ne'
  have : ContDiffAt ℝ 0 (fun t => fderiv ℝ (rate N a) t 1) t := (this.fderiv_right (m := 0) (by simp)).clm_apply contDiffAt_const
  exact this.continuousAt.continuousWithinAt

lemma E_cont : ContinuousOn (E0 w A N a) T ∧ ContinuousOn (E1 w A N a) T ∧ ContinuousOn (Ea w N a) T ∧ ContinuousOn (Ec w N a) T := by
  obtain ⟨c1, c2, c3, c4, c5⟩ := cont_all hF
  have c6 := drate_cont hF
  have G := w.c.hG
  have pi := Real.pi_pos
  have n0 : ∀ t ∈ T, N t ≠ 0 := fun t ht => (hF.N0 t ht).ne'
  have a0 : ∀ t ∈ T, a t ≠ 0 := fun t ht => (hF.a0 t ht).ne'
  have rho : ContinuousOn (fun t => A / a t ^ 3) T := continuousOn_const.div (c2.pow 3) fun t ht => pow_ne_zero 3 (a0 t ht)
  have fst : ContinuousOn (fun t => (1 + 3 * w.lam / 2) * rate N a t ^ 2 - (8 * Real.pi * w.c.G * (A / a t ^ 3) + w.Lam) / 3) T :=
    (continuousOn_const.mul (c5.pow 2)).sub (((continuousOn_const.mul rho).add continuousOn_const).div_const 3)
  refine ⟨?_, ?_, ?_, ?_⟩
  · exact ((continuousOn_const.mul (c2.pow 3)).div (continuousOn_const.mul c1) fun t ht => mul_ne_zero (by positivity) (n0 t ht)).neg.mul fst
  · exact ((c1.mul c2).div_const _).mul ((continuousOn_const.mul fst).add (continuousOn_const.mul ((continuousOn_const.mul (c6.div c1 n0)).add (continuousOn_const.mul rho))))
  · exact (((continuousOn_const.mul (c4.pow 2)).div (c1.mul c2) fun t ht => mul_ne_zero (n0 t ht) (a0 t ht)).sub ((continuousOn_const.mul c1).mul c2)).div_const _
  · exact (((c4.div c1 n0).add ((c3.mul c2).div (c1.pow 2) fun t ht => pow_ne_zero 2 (n0 t ht))).add ((continuousOn_const.mul c4).div c1 n0)).div_const _

lemma Eb_deriv {t : ℝ} (ht : t ∈ T) : HasDerivAt (Eb w N a) (Ea w N a t - E1 w A N a t) t := by
  have pN := hF.N0 t ht
  have pa := hF.a0 t ht
  have G := w.c.hG
  have pi := Real.pi_pos
  have d := ((hF.dda ht).fun_div (hF.dN ht) pN.ne').const_mul (-(2 + 3 * w.lam) / (16 * Real.pi * w.c.G))
  refine d.congr_deriv ?_
  simp only [Ea, E1, (hF.drate ht).deriv, rate]
  field_simp; ring

omit hF in
/-- a function of time beside a sideways slope adds up to nothing -/
lemma no_side {c : ℝ → ℝ} (hc : ContinuousOn c T) {φ : Event → ℝ} (hφ : Bump T φ) (i : Fin 3) :
    Integrable (fun e => c (e 0) * D i.succ φ e) ∧ ∫ e, c (e 0) * D i.succ φ e = 0 := by
  have i1 := slab_int hc (φ := fun e => D i.succ φ e) hφ.2.1 (fun e he => hφ.2.2 e he) ((hφ.1.continuous_fderiv (by simp)).clm_apply continuous_const)
    (fun e he => image_eq_zero_of_notMem_tsupport fun z => he (tsupport_fderiv_apply_subset ℝ _ z))
  have i2 := slab_int hc hφ.2.1 (fun e he => hφ.2.2 e he) hφ.1.continuous (fun e he => image_eq_zero_of_notMem_tsupport he)
  refine ⟨i1, ?_⟩
  have := integral_bilinear_hasLineDerivAt_right_eq_neg_left_of_integrable (μ := (volume : Measure Event)) (f := fun e : Event => c (e 0)) (f' := fun _ => 0) (g := φ) (g' := fun e => D i.succ φ e)
    (v := Pi.single i.succ 1) (B := ContinuousLinearMap.mul ℝ ℝ) (by simp) i1 i2
    (fun e _ => by
      have : (fun t : ℝ => c ((e + t • (Pi.single i.succ 1 : Event)) 0)) = fun _ => c (e 0) := by funext t; simp [Fin.succ_ne_zero]
      unfold HasLineDerivAt; rw [this]; exact hasDerivAt_const _ _)
    (fun e _ => ((hφ.1.differentiable (by simp)) e).hasFDerivAt.hasLineDerivAt _)
  simpa using this
end
end LCC3
