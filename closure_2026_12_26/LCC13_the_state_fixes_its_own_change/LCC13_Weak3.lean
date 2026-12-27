import LCC13_Weak2
/-! From one test over the box to equations at every time: the slope in time of what the action keeps, and the theorem. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13.Weak
open LCC2 LCC3
open LCC9 (Fit)

/-- a switch times a continuous function can be summed over time -/
lemma line {J : Set ℝ} {φ p : ℝ → ℝ} (h : Fit J φ) (hp : ContinuousOn p J) : Integrable fun s => φ s * p s := by
  obtain ⟨h1, α, β, hab, h0⟩ := h
  refine (integrableOn_iff_integrable_of_support_subset (s := Icc α β) fun s hs => ?_).1 ((h1.continuous.continuousOn.mul (hp.mono hab)).integrableOn_compact isCompact_Icc)
  by_contra k; exact hs (by simp only [h0 s k, zero_mul])

/-- a function q of time whose sum with the rate of every switch is minus the sum of p with the switch: q has the slope p -/
lemma rate {J : Set ℝ} (hJ : IsOpen J) {p q : ℝ → ℝ} (hp : ContinuousOn p J) (hq : ContinuousOn q J) (h : ∀ φ, Fit J φ → ∫ s, (φ s * p s + deriv φ s * q s) = 0) {t : ℝ} (ht : t ∈ J) :
    HasDerivAt q (p t) t := by
  obtain ⟨r, r0, hr⟩ := Metric.isOpen_iff.1 hJ t ht
  rw [Real.ball_eq_Ioo] at hr
  have tI : t ∈ Ioo (t - r) (t + r) := ⟨by linarith, by linarith⟩
  have oI : IsOpen (Ioo (t - r) (t + r)) := isOpen_Ioo
  have hp' := hp.mono hr
  obtain ⟨P, dP⟩ : ∃ P : ℝ → ℝ, ∀ s ∈ Ioo (t - r) (t + r), HasDerivAt P (p s) s := ⟨fun s => ∫ x in t..s, p x, fun s hs =>
    intervalIntegral.integral_hasDerivAt_right ((hp'.mono (ordConnected_Ioo.uIcc_subset tI hs)).intervalIntegrable) (hp'.stronglyMeasurableAtFilter oI s hs) (hp'.continuousAt (oI.mem_nhds hs))⟩
  have cP : ContinuousOn (fun s => q s - P s) (Ioo (t - r) (t + r)) := (hq.mono hr).sub fun s hs => (dP s hs).continuousAt.continuousWithinAt
  have cP' : ContinuousOn P (Ioo (t - r) (t + r)) := fun s hs => (dP s hs).continuousAt.continuousWithinAt
  -- with the primitive taken off, nothing is left with the rate of any switch
  have h1 : ∀ φ, Fit (Ioo (t - r) (t + r)) φ → ∫ s, deriv φ s * (q s - P s) = 0 := fun φ hφ => by
    have hφ' := hφ.d
    have hφJ : Fit J φ := ⟨hφ.1, let ⟨α, β, hab, h0⟩ := hφ.2; ⟨α, β, hab.trans hr, h0⟩⟩
    have k := h φ hφJ
    have d : ∀ s, HasDerivAt (fun s => φ s * P s) (deriv φ s * P s + φ s * p s) s := fun s => by
      by_cases hs : s ∈ Ioo (t - r) (t + r)
      · exact ((hφ.1.differentiable (by simp)) s).hasDerivAt.mul (dP s hs)
      · obtain ⟨_, α, β, hab, h0⟩ := hφ
        have z : φ =ᶠ[𝓝 s] fun _ => 0 := by filter_upwards [isClosed_Icc.isOpen_compl.mem_nhds fun k => hs (hab k)] with z hz using h0 z hz
        rw [z.deriv_eq, z.self_of_nhds, deriv_const, zero_mul, zero_mul, add_zero]
        exact (hasDerivAt_const s (0 : ℝ)).congr_of_eventuallyEq (z.mono fun x hx => by simp only [hx, zero_mul])
    have z := integral_eq_zero_of_hasDerivAt_of_integrable d ((line hφ' cP').add (line hφ hp')) (line hφ cP')
    have i1 := line hφ hp'; have i2 := line hφ' cP'; have i3 := line hφ' (hq.mono hr)
    rw [integral_add i2 i1] at z
    rw [integral_add i1 i3] at k
    simp only [mul_sub]
    rw [integral_sub i3 i2]; linarith
  -- so it is constant: try the rate of a switch made of any switch g and a fixed one
  obtain ⟨g0, G0, G1, G2⟩ := LCC9.switch oI tI
  have ends : ∀ g, Fit (Ioo (t - r) (t + r)) g → ∃ α β, α ∈ Ioo (t - r) (t + r) ∧ β ∈ Ioo (t - r) (t + r) ∧ ∀ s, s ∉ Icc α β → g s = 0 := fun g hg => by
    obtain ⟨_, α, β, hab, h0⟩ := hg
    by_cases k : α ≤ β
    · exact ⟨α, β, hab ⟨le_rfl, k⟩, hab ⟨k, le_rfl⟩, h0⟩
    · exact ⟨t, t, tI, tI, fun s _ => h0 s fun q => k (q.1.trans q.2)⟩
  obtain ⟨α0, β0, a0, b0, z0⟩ := ends g0 G0
  have pos : 0 < ∫ s, g0 s := G0.1.continuous.integral_pos_of_hasCompactSupport_nonneg_nonzero (HasCompactSupport.intro isCompact_Icc z0) G1 G2.ne'
  have ig : ∀ g, Fit (Ioo (t - r) (t + r)) g → Integrable g := fun g hg => by simpa using line hg (p := fun _ => 1) continuousOn_const
  obtain ⟨K, hK⟩ : ∃ K, K = (∫ s, g0 s * (q s - P s)) / ∫ s, g0 s := ⟨_, rfl⟩
  have h2 : ∀ g, Fit (Ioo (t - r) (t + r)) g → ∫ s, g s * (q s - P s - K) = 0 := fun g hg => by
    obtain ⟨α, β, a1, b1, z1⟩ := ends g hg
    obtain ⟨m, hm⟩ : ∃ m, m = (∫ s, g s) / ∫ s, g0 s := ⟨_, rfl⟩
    have cρ : ContDiff ℝ ∞ fun s => g s - m * g0 s := hg.1.sub (contDiff_const.mul G0.1)
    have ρ0 : ∀ s, s ∉ Icc (min α α0) (max β β0) → g s - m * g0 s = 0 := fun s hs => by
      rw [z1 s fun k => hs ⟨(min_le_left _ _).trans k.1, k.2.trans (le_max_left _ _)⟩, z0 s fun k => hs ⟨(min_le_right _ _).trans k.1, k.2.trans (le_max_right _ _)⟩]; ring
    have iρ : ∫ s, (g s - m * g0 s) = 0 := by
      rw [integral_sub (ig g hg) ((ig g0 G0).const_mul m), integral_const_mul, hm, div_mul_cancel₀ _ pos.ne', sub_self]
    have d : ∀ s, HasDerivAt (fun s => ∫ x in (t - r)..s, (g x - m * g0 x)) (g s - m * g0 s) s := fun s => cρ.continuous.integral_hasStrictDerivAt _ _ |>.hasDerivAt
    have dd : deriv (fun s => ∫ x in (t - r)..s, (g x - m * g0 x)) = fun s => g s - m * g0 s := funext fun s => (d s).deriv
    have amin : min α α0 ∈ Ioo (t - r) (t + r) := ⟨lt_min a1.1 a0.1, (min_le_left _ _).trans_lt a1.2⟩
    have bmax : max β β0 ∈ Ioo (t - r) (t + r) := ⟨b1.1.trans_le (le_max_left _ _), max_lt b1.2 b0.2⟩
    have k := h1 _ ⟨contDiff_infty_iff_deriv.2 ⟨fun s => (d s).differentiableAt, by rw [dd]; exact cρ⟩, min α α0, max β β0, ordConnected_Ioo.out amin bmax, fun s hs => by
      by_cases l : s < min α α0
      · refine (intervalIntegral.integral_congr (g := fun _ => (0 : ℝ)) fun x hx => ρ0 x fun q => ?_).trans (by simp)
        have := hx.2.trans_lt (max_lt amin.1 l); exact absurd q.1 (not_le.2 this)
      · have l' : max β β0 < s := by by_contra n; exact hs ⟨not_lt.1 l, not_lt.1 n⟩
        rw [intervalIntegral.integral_eq_integral_of_support_subset fun x hx => ?_, iρ]
        have : x ∈ Icc (min α α0) (max β β0) := by by_contra n; exact hx (ρ0 x n)
        exact ⟨amin.1.trans_le this.1, this.2.trans l'.le⟩⟩
    rw [dd] at k
    have j1 := line hg cP; have j0 := line G0 cP
    simp only [sub_mul, mul_assoc] at k
    simp only [mul_sub _ _ K]
    rw [integral_sub j1 (j0.const_mul m), integral_const_mul] at k
    rw [integral_sub j1 ((ig g hg).mul_const K), integral_mul_const, hK]
    rw [hm] at k
    field_simp at k ⊢; linarith
  have h3 := LCC9.found' oI ordConnected_Ioo (cP.sub continuousOn_const) h2
  refine ((dP t tI).add_const K).congr_of_eventuallyEq ?_
  filter_upwards [oI.mem_nhds tI] with s hs
  have k : q s - P s - K = 0 := h3 s hs; linarith
end LCC13.Weak

namespace LCC13
open LCC1 LCC2 LCC3 Weak
open LCC9 (Glued cube)

/-- WHAT THE ACTION SAYS ON A SLICE. The action's first change with every smooth change f of a field that is zero outside a bounded piece of space-time is zero; then for every change f that fits the box and has one continuous slope, the sum over the box of b 0 (f) changes in time
as the rest of the action's first change says. v j e: the way from e to the place of the matter that belongs to e. The brackets around the integral in W are needed: without them the integral sign takes in the terms at the places of matter, W asks nothing where their sum is not zero, and the theorem is false -/
theorem slices' {k : ℕ} {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [FiniteDimensional ℝ E] {J : Set ℝ} (hJ : IsOpen J) {A : ℝ} (hA : 0 < A)
    {a : Event → E →L[ℝ] ℝ} {b : Fin 4 → Event → E →L[ℝ] ℝ} {c : Fin k → Event → E →L[ℝ] ℝ} {v : Fin k → Event → Space}
    (ca : ∀ e, e 0 ∈ J → ContinuousAt a e) (cb : ∀ i e, e 0 ∈ J → ContinuousAt (b i) e) (cc : ∀ j e, e 0 ∈ J → ContinuousAt (c j) e) (cv : ∀ j e, e 0 ∈ J → ContinuousAt (v j) e)
    (ga : Glued A a) (gb : ∀ i, Glued A (b i)) (gc : ∀ j, Glued A (c j)) (gv : ∀ j, Glued A (v j))
    (W : ∀ f : Event → E, Bump J f → (∫ e, (a e (f e) + ∑ i, b i e (fderiv ℝ f e (Pi.single i 1)))) - ∑ j, ∫ e, c j e (f (spot (v j) e)) = 0)
    {f : Event → E} (hf : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 f e) (gf : Glued A f) {t : ℝ} (ht : t ∈ J) :
    HasDerivAt (fun t => ∫ x in cube A, b 0 (Fin.cons t x) (f (Fin.cons t x)))
      ((∫ x in cube A, (a (Fin.cons t x) (f (Fin.cons t x)) + ∑ i, b i (Fin.cons t x) (fderiv ℝ f (Fin.cons t x) (Pi.single i 1))))
        - ∑ j, ∫ x in cube A, c j (Fin.cons t x) (f (spot (v j) (Fin.cons t x)))) t := by
  have : CompleteSpace E := FiniteDimensional.complete ℝ E
  have c1 : ∀ e, e 0 ∈ J → ContinuousAt (part a b f) e := fun e he => part_at (ca e he) (fun i => cb i e he) (hf e he)
  have c2 : ∀ j e, e 0 ∈ J → ContinuousAt (fun e => c j e (f (spot (v j) e))) e := fun j e he => (cc j e he).clm_apply ((hf (spot (v j) e) he).continuousAt.comp (spot_at (cv j e he)))
  have cQ : ∀ e, e 0 ∈ J → ContinuousAt (fun e => b 0 e (f e)) e := fun e he => (cb 0 e he).clm_apply (hf e he).continuousAt
  have cP : ∀ e, e 0 ∈ J → ContinuousAt (fun e => part a b f e - ∑ j, c j e (f (spot (v j) e))) e := fun e he => (c1 e he).sub (tendsto_finsetSum _ fun j _ => c2 j e he)
  refine (rate hJ (LCC9.sum_cont (L := A) hJ cP) (LCC9.sum_cont (L := A) hJ cQ) (fun φ hφ => ?_) ht).congr_deriv ?_
  · have hφ' := hφ.d
    obtain ⟨p1, α, β, hab, p0⟩ := id hφ
    have d0 : ∀ s, s ∉ Icc α β → deriv φ s = 0 := fun s hs => by
      have z : φ =ᶠ[𝓝 s] fun _ => 0 := by filter_upwards [isClosed_Icc.isOpen_compl.mem_nhds hs] with z hz using p0 z hz
      rw [z.deriv_eq, deriv_const]
    have F0 : ∀ e : Event, e 0 ∉ Icc α β → φ (e 0) • f e = 0 := fun e he => by rw [p0 _ he, zero_smul]
    have F1 : ContDiff ℝ 1 fun e : Event => φ (e 0) • f e := LCC9.patch hab (fun e he => (LCC9.time_cd' (p1.of_le LCC9.one_le_inf)).contDiffAt.smul (hf e he)) F0
    have z := wrap hJ hA ca cb cc cv ga gb gc gv W F1 ((LCC9.Glued.time φ).pair gf fun r v => r • v) hab F0
    have e1 : ∀ e, part a b (fun e : Event => φ (e 0) • f e) e = φ (e 0) * part a b f e + deriv φ (e 0) * b 0 e (f e) := fun e => by
      by_cases he : e 0 ∈ J
      · have d := (time_at ((p1.differentiable (by simp)) (e 0)).hasDerivAt).fun_smul ((hf e he).differentiableAt (by simp)).hasFDerivAt
        simp only [part]
        rw [d.fderiv]
        simp only [_root_.add_apply, _root_.smul_apply, ContinuousLinearMap.smulRight_apply, ContinuousLinearMap.proj_apply, map_add, map_smul, smul_eq_mul, Finset.sum_add_distrib, mul_add, Finset.mul_sum]
        rw [Fin.sum_univ_succ (fun i : Fin 4 => deriv φ (e 0) * (Pi.single i 1 : Event) 0 * b i e (f e))]
        simp [add_assoc]
      · have he' : e 0 ∉ Icc α β := fun k => he (hab k)
        have := flat_out (F := fun e : Event => φ (e 0) • f e) (K := {e | e 0 ∈ Icc α β}) (isClosed_Icc.preimage (continuous_apply (0 : Fin 4))) F0 e he'
        simp only [part]
        rw [this, F0 e he', p0 _ he', d0 _ he']; simp
    have e2 : ∀ j e, c j e (φ (spot (v j) e 0) • f (spot (v j) e)) = φ (e 0) * c j e (f (spot (v j) e)) := fun j e => by rw [map_smul, smul_eq_mul]; rfl
    simp only [e1, e2] at z
    have i1 : IntegrableOn (fun e => φ (e 0) * part a b f e + deriv φ (e 0) * b 0 e (f e)) (LCC9.slab A) := (hφ.ok (L := A) c1).add (hφ'.ok (L := A) cQ)
    have i2 := fun j => hφ.ok (L := A) (c2 j)
    rw [← integral_finsetSum _ fun j _ => i2 j, ← integral_sub i1 (integrable_finsetSum _ fun j _ => i2 j)] at z
    have e3 : ∀ e : Event, φ (e 0) * part a b f e + deriv φ (e 0) * b 0 e (f e) - ∑ j, φ (e 0) * c j e (f (spot (v j) e)) =
      φ (e 0) * (part a b f e - ∑ j, c j e (f (spot (v j) e))) + deriv φ (e 0) * b 0 e (f e) := fun e => by rw [← Finset.mul_sum]; ring
    simp only [e3] at z
    have o : ∀ e : Event, e 0 ∉ Icc α β → φ (e 0) * (part a b f e - ∑ j, c j e (f (spot (v j) e))) + deriv φ (e 0) * b 0 e (f e) = 0 := fun e he => by rw [p0 _ he, d0 _ he]; ring
    have cT : Continuous fun e : Event => φ (e 0) * (part a b f e - ∑ j, c j e (f (spot (v j) e))) + deriv φ (e 0) * b 0 e (f e) :=
      LCC9.patch0 hab (fun e he => ((LCC9.time_cd' p1).continuous.continuousAt.mul (cP e he)).add ((LCC9.time_cd' hφ'.1).continuous.continuousAt.mul (cQ e he))) o
    rw [LCC9.layers cT o] at z
    rw [← z]
    refine integral_congr_ae (ae_of_all _ fun s => ?_)
    simp only [Fin.cons_zero]
    by_cases hs : s ∈ J
    · rw [integral_add ((LCC9.cube_ok cP hs).const_mul _) ((LCC9.cube_ok cQ hs).const_mul _), integral_const_mul, integral_const_mul]
    · simp only [p0 s fun k => hs (hab k), d0 s fun k => hs (hab k), zero_mul, add_zero, integral_zero]
  · rw [integral_sub (LCC9.cube_ok c1 ht) (integrable_finsetSum _ fun j _ => LCC9.cube_ok (c2 j) ht), integral_finsetSum _ fun j _ => LCC9.cube_ok (c2 j) ht]
    rfl
end LCC13
