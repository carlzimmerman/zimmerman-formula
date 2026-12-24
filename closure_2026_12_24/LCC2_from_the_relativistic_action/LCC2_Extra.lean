import LCC2_Curvature
import LCC2_Limit
/-! Two steps beyond the frozen statements, written after U1 to U8 were proved. They close gaps in the link from RFM3's action to `rel`:
`hilbert_rest`: for smooth metrics at rest the divergence of U1 drops out of every change inside a ball, so Lag may stand for sqrt(-g) R;
`kap_mu_drops`: RFM3's term kap mu, which `rel` leaves out, does not reach the slow limit. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC2
open LCC1

/-- the event at the place x at time 0 -/
def now (x : Space) : Event := Fin.cons 0 fun i => x i
lemma place_now (x : Space) : place (now x) = x := by ext i; simp [place, now]

/-- the flow of a metric at rest, as a function of the place -/
noncomputable def drift (g : Space → Tab) (c : Fin 4) (x : Space) : ℝ :=
  vol (g x) * ∑ a, ∑ b, ((g x)⁻¹ a b * Gam (g x) (still g x) c a b - (g x)⁻¹ c b * Gam (g x) (still g x) a a b)

section
variable {g : Space → Tab} (h2 : ∀ a b, ContDiff ℝ 2 fun x => g x a b) (hd : ∀ x, (g x).det < 0)
include h2

lemma still_c1 (c a b : Fin 4) : ContDiff ℝ 1 fun x => still g x c a b := by
  refine Fin.cases (contDiff_const (c := (0 : ℝ))) (fun i => ?_) c
  exact ((h2 a b).fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const

lemma flow_rest (c : Fin 4) : flow (fun e => g (place e)) c = fun e => drift g c (place e) := by
  funext e
  have s : slopes (fun e => g (place e)) e = still g (place e) := u2.2 g e fun a b => ((h2 a b).differentiable (by simp)) _
  simp only [flow, Chr, drift, s]

include hd

lemma gam_c1 (c a b : Fin 4) : ContDiff ℝ 1 fun x => Gam (g x) (still g x) c a b := by
  have i : ∀ a b, ContDiff ℝ 1 fun x => (g x)⁻¹ a b := fun a b => contDiff_iff_contDiffAt.2 fun x =>
    cd_inv (fun a b => ((h2 a b).of_le (by norm_num)).contDiffAt) (hd x).ne a b
  have k := still_c1 h2
  unfold Gam
  exact contDiff_const.mul (ContDiff.sum fun d _ => (i c d).mul (((k a d b).add (k b d a)).sub (k d a b)))

lemma vol_c1 : ContDiff ℝ 1 fun x => vol (g x) := contDiff_iff_contDiffAt.2 fun x =>
  (cd_det fun a b => ((h2 a b).of_le (by norm_num)).contDiffAt).neg.sqrt (by have := hd x; simp only [ne_eq, neg_eq_zero]; exact this.ne)

lemma drift_c1 (c : Fin 4) : ContDiff ℝ 1 (drift g c) := by
  have i : ∀ a b, ContDiff ℝ 1 fun x => (g x)⁻¹ a b := fun a b => contDiff_iff_contDiffAt.2 fun x =>
    cd_inv (fun a b => ((h2 a b).of_le (by norm_num)).contDiffAt) (hd x).ne a b
  have G := gam_c1 h2 hd
  exact (vol_c1 h2 hd).mul (ContDiff.sum fun a _ => ContDiff.sum fun b _ => ((i a b).mul (G c a b)).sub ((i c b).mul (G a a b)))

lemma lag_c0 : Continuous fun x => Lag (g x) (still g x) := by
  have i : ∀ a b, Continuous fun x => (g x)⁻¹ a b := fun a b => (contDiff_iff_contDiffAt.2 fun x =>
    cd_inv (n := 1) (fun a b => ((h2 a b).of_le (by norm_num)).contDiffAt) (hd x).ne a b).continuous
  have G := fun c a b => (gam_c1 h2 hd c a b).continuous
  unfold Lag
  exact (vol_c1 h2 hd).continuous.mul (continuous_finsetSum _ fun a _ => continuous_finsetSum _ fun b _ => continuous_finsetSum _ fun c _ => continuous_finsetSum _ fun d _ =>
    (i a b).mul (((G c a d).mul (G d b c)).sub ((G c a b).mul (G d c d))))

/-- U1 for a metric at rest -/
lemma rest_eq (hs : ∀ x, (g x).IsSymm) (x : Space) : vol (g x) * Scal (fun e => g (place e)) (now x) =
    Lag (g x) (still g x) + ∑ i : Fin 3, fderiv ℝ (drift g i.succ) x (EuclideanSpace.single i 1) := by
  have pc : ContDiff ℝ 2 place := placeL.contDiff
  have a := u1 (fun e => g (place e)) (now x) (fun z => hs _) (fun a b => ((h2 a b).comp pc).contDiffAt) (by simpa only [place_now] using hd x)
  have s : slopes (fun e => g (place e)) (now x) = still g (place (now x)) := u2.2 g _ fun a b => ((h2 a b).differentiable (by simp)) _
  rw [s] at a; simp only [place_now] at a
  rw [a, Fin.sum_univ_succ]
  have d : ∀ c, D c (flow (fun e => g (place e)) c) (now x) = fderiv ℝ (drift g c) x (place (Pi.single c 1)) := fun c => by
    rw [flow_rest h2]
    have l : HasFDerivAt (fun e => drift g c (place e)) ((fderiv ℝ (drift g c) (place (now x))).comp placeL) (now x) :=
      (((drift_c1 h2 hd c).differentiable (by simp)) _).hasFDerivAt.comp (now x) placeL.hasFDerivAt
    unfold D; rw [l.fderiv, ContinuousLinearMap.comp_apply, placeL_eq, place_now]
  have z0 : place (Pi.single 0 1) = 0 := by ext j; simp [place]
  have z1 : ∀ i : Fin 3, place (Pi.single i.succ 1) = EuclideanSpace.single i 1 := fun i => by ext j; simp [place, Pi.single_apply]
  rw [d, z0, map_zero, zero_add]
  simp only [d, z1]
end

/-- the slopes of what is zero far away add up to nothing -/
lemma no_net_slope {F : Space → ℝ} (h : ContDiff ℝ 1 F) (hc : HasCompactSupport F) (v : Space) :
    Integrable (fun x => fderiv ℝ F x v) ∧ ∫ x, fderiv ℝ F x v = 0 := by
  have c1 : Continuous fun x => fderiv ℝ F x v := (h.continuous_fderiv (by simp)).clm_apply continuous_const
  have s1 : HasCompactSupport fun x => fderiv ℝ F x v := (hc.fderiv ℝ).comp_left (g := fun l : Space →L[ℝ] ℝ => l v) rfl
  have i1 := c1.integrable_of_hasCompactSupport (μ := volume) s1
  refine ⟨i1, ?_⟩
  have := integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (μ := (volume : Measure Space)) (f := fun _ => (1 : ℝ)) (g := F) (v := v)
    (by simp) (by simpa using i1) (by simpa using h.continuous.integrable_of_hasCompactSupport hc) (fun x _ => differentiableAt_const _) (fun x _ => (h.differentiable (by simp)) x)
  simpa using this

/-- sqrt(-g) R and the first-slope form change alike when a metric at rest is changed inside a ball -/
theorem hilbert_rest (g g' : Space → Tab) (hs : ∀ x, (g x).IsSymm) (hs' : ∀ x, (g' x).IsSymm) (h2 : ∀ a b, ContDiff ℝ 2 fun x => g x a b)
    (h2' : ∀ a b, ContDiff ℝ 2 fun x => g' x a b) (hd : ∀ x, (g x).det < 0) (hd' : ∀ x, (g' x).det < 0) (R : ℝ) (hR : ∀ x, R < ‖x‖ → g' x = g x) :
    ∫ x, (vol (g' x) * Scal (fun e => g' (place e)) (now x) - vol (g x) * Scal (fun e => g (place e)) (now x)) = ∫ x, (Lag (g' x) (still g' x) - Lag (g x) (still g x)) := by
  have st : ∀ x, R < ‖x‖ → still g' x = still g x := fun x hx => by
    have op : ∀ᶠ z in 𝓝 x, R < ‖z‖ := (isOpen_lt continuous_const continuous_norm).mem_nhds hx
    funext c a b
    refine Fin.cases rfl (fun i => ?_) c
    have : (fun z => g' z a b) =ᶠ[𝓝 x] fun z => g z a b := op.mono fun z hz => by simp only [hR z hz]
    rw [still_succ, still_succ, this.fderiv_eq]
  have far : ∀ {F : Space → ℝ}, (∀ x, R < ‖x‖ → F x = 0) → HasCompactSupport F := fun {F} h =>
    HasCompactSupport.intro (isCompact_closedBall (0 : Space) R) fun x hx => h x (by simpa using hx)
  let e : Fin 3 → Space → ℝ := fun i x => drift g' i.succ x - drift g i.succ x
  have ce : ∀ i, ContDiff ℝ 1 (e i) := fun i => (drift_c1 h2' hd' _).sub (drift_c1 h2 hd _)
  have he : ∀ i, HasCompactSupport (e i) := fun i => far fun x hx => by simp only [e, drift, hR x hx, st x hx, sub_self]
  have n := fun i => no_net_slope (ce i) (he i) (EuclideanSpace.single i 1)
  have iL : Integrable fun x => Lag (g' x) (still g' x) - Lag (g x) (still g x) :=
    ((lag_c0 h2' hd').sub (lag_c0 h2 hd)).integrable_of_hasCompactSupport (far fun x hx => by simp only [Pi.sub_apply, hR x hx, st x hx, sub_self])
  have eq : ∀ x, vol (g' x) * Scal (fun e => g' (place e)) (now x) - vol (g x) * Scal (fun e => g (place e)) (now x) =
      (Lag (g' x) (still g' x) - Lag (g x) (still g x)) + ∑ i : Fin 3, fderiv ℝ (e i) x (EuclideanSpace.single i 1) := fun x => by
    rw [rest_eq h2 hd hs, rest_eq h2' hd' hs']
    have : ∀ i : Fin 3, fderiv ℝ (e i) x (EuclideanSpace.single i 1) = fderiv ℝ (drift g' i.succ) x (EuclideanSpace.single i 1) - fderiv ℝ (drift g i.succ) x (EuclideanSpace.single i 1) := fun i => by
      have := fderiv_fun_sub (((drift_c1 h2' hd' i.succ).differentiable (by simp)) x) (((drift_c1 h2 hd i.succ).differentiable (by simp)) x)
      simp only [e]; rw [this, sub_apply]
    simp only [this, Finset.sum_sub_distrib]; ring
  simp only [eq]
  rw [integral_add iL (integrable_finsetSum _ fun i _ => (n i).1), integral_finsetSum _ fun i _ => (n i).1]
  simp only [(n _).2, Finset.sum_const_zero, add_zero]

/-- RFM3's term kap mu sqrt(-g), with kap and mu given numbers of order s as nu is: its change is of third order -/
theorem kap_mu_drops (kap mu : ℝ) (F F' : Fields) (hF : Fair F) (hF' : Fair F') (R : ℝ) (hR : ∀ x, R < ‖x‖ → F'.h x = F.h x) (err : ℝ) (herr : 0 < err) :
    ∃ del : ℝ, 0 < del ∧ ∀ s : ℝ, 0 < s → s < del →
      |(∫ x, (s * kap * (s * mu) * vol (eta + s • F'.h x) - s * kap * (s * mu) * vol (eta + s • F.h x))) / s ^ 2| < err := by
  obtain ⟨B, g, g', hB⟩ := ((good_eventually hF R).and ((good_eventually hF' R).and (eventually_ge_atTop (0 : ℝ)))).exists
  let K := Metric.closedBall (0 : Space) R
  let V := (volume : Measure Space).real K
  have V0 : 0 ≤ V := measureReal_nonneg
  let A := 2 * |kap * mu| * (1 + 2 * B)
  have A0 : 0 ≤ A := by positivity
  obtain ⟨d, d0, hd⟩ := Metric.eventually_nhds_iff.1 (near_vol B (e := 1) one_pos)
  refine ⟨min d (err / (A * V + 1)), lt_min d0 (by positivity), fun s hs hsd => ?_⟩
  have nr := hd (y := s) (by rw [Real.dist_eq, sub_zero, abs_of_pos hs]; exact hsd.trans_le (min_le_left _ _))
  have s2 : 0 < s ^ 2 := by positivity
  have v : ∀ m ∈ Box B, |vol (eta + s • m) - 1| ≤ s * (1 + 2 * B) := fun m hm => by
    have a := nr m hm
    have t : |tr m| ≤ 4 * B := by
      unfold tr
      have := abs_le.1 (hm 0 0); have := abs_le.1 (hm 1 1); have := abs_le.1 (hm 2 2); have := abs_le.1 (hm 3 3)
      exact abs_le.2 ⟨by linarith, by linarith⟩
    have b : |s * tr m / 2| ≤ s * (2 * B) := by rw [abs_div, abs_mul, abs_of_pos hs, abs_two]; nlinarith
    rw [abs_of_pos hs] at a
    calc _ = |(vol (eta + s • m) - 1 - s * tr m / 2) + s * tr m / 2| := by ring_nf
      _ ≤ 1 * s + s * (2 * B) := (abs_add_le _ _).trans (add_le_add a b)
      _ = _ := by ring
  have bd : ∀ x, ‖s * kap * (s * mu) * vol (eta + s • F'.h x) - s * kap * (s * mu) * vol (eta + s • F.h x)‖ ≤ K.indicator (fun _ => s ^ 2 * (s * A)) x := fun x => by
    by_cases hx : x ∈ K
    · rw [indicator_of_mem hx, Real.norm_eq_abs]
      have a := v _ (g' x hx).h; have b := v _ (g x hx).h
      have e : s * kap * (s * mu) * vol (eta + s • F'.h x) - s * kap * (s * mu) * vol (eta + s • F.h x) =
          s ^ 2 * ((kap * mu) * ((vol (eta + s • F'.h x) - 1) - (vol (eta + s • F.h x) - 1))) := by ring
      rw [e, abs_mul, abs_of_pos s2, abs_mul]
      refine mul_le_mul_of_nonneg_left ?_ s2.le
      calc _ ≤ |kap * mu| * (s * (1 + 2 * B) + s * (1 + 2 * B)) := mul_le_mul_of_nonneg_left ((abs_sub _ _).trans (add_le_add a b)) (abs_nonneg _)
        _ = _ := by simp only [A]; ring
    · rw [indicator_of_notMem hx, hR x (by simpa [K] using hx), sub_self, norm_zero]
  have mK : MeasurableSet K := Metric.isClosed_closedBall.measurableSet
  have i1 : Integrable (K.indicator fun _ : Space => s ^ 2 * (s * A)) := (integrable_indicator_iff mK).2 (integrableOn_const (isCompact_closedBall _ _).measure_lt_top.ne)
  have r := norm_integral_le_of_norm_le i1 (ae_of_all _ bd)
  rw [integral_indicator mK, setIntegral_const, smul_eq_mul, Real.norm_eq_abs] at r
  rw [abs_div, abs_of_pos s2, div_lt_iff₀ s2]
  refine r.trans_lt ?_
  have k : s * (A * V + 1) < err := by
    have := hsd.trans_le (min_le_right _ _); rwa [lt_div_iff₀ (by positivity)] at this
  change V * (s ^ 2 * (s * A)) < err * s ^ 2
  nlinarith

end LCC2
