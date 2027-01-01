import LCC25_Example

/-! LCC25, part 7: one energy of several fluxes. What is pushed is the source of its own flux `k`; the
energy may couple the fluxes in any way. What must a coupling be for the host's push to drop out? -/
namespace LCC25
open Finset MeasureTheory Set Filter Topology

section many
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- the push on the source of flux `k`: the slope of the energy in flux `k` along axis `i` -/
noncomputable def Dk (k : ι) (i : Fin 3) (Ψ : (ι → V) → ℝ) (Q : ι → V) : ℝ :=
  fderiv ℝ Ψ Q (Pi.single k (Pi.single i 1))

/-- **The setting with several fluxes** `Q x k`, each with its own source `ρ k`, and one energy of them
all. It is `Setting` line by line. -/
structure ManySetting (Ψ : (ι → V) → ℝ) (U : Set (ι → V)) (Q : V → ι → V) (ρ : ι → V → ℝ) (Q0 : ι → V)
    (K : ℝ) : Prop where
  open_U : IsOpen U
  energy : ContDiffOn ℝ 1 Ψ U
  values : ∀ x, Q x ∈ U
  value0 : Q0 ∈ U
  flux : Differentiable ℝ Q
  pushes : ∀ k, Differentiable ℝ fun x i => Dk k i Ψ (Q x)
  source : ∀ k x, ∑ j, D j (fun z => Q z k j) x = ρ k x
  no_curl : ∀ k x i j, D j (fun z => Dk k i Ψ (Q z)) x = D i (fun z => Dk k j Ψ (Q z)) x
  far : ∀ x, 1 ≤ ‖x‖ → ‖Q x - Q0‖ ≤ K / ‖x‖ ^ 2
  charge : ∀ k, Integrable (ρ k)

/-- a linear map on families of triples is the sum of its slopes -/
theorem apply_eq_sum_many (A : (ι → V) →L[ℝ] ℝ) (w : ι → V) :
    A w = ∑ k, ∑ l, w k l * A (Pi.single k (Pi.single l 1)) := by
  conv_lhs => rw [← Finset.univ_sum_single w]
  rw [map_sum]
  refine sum_congr rfl fun k _ => ?_
  have h := apply_eq_sum (A.comp (ContinuousLinearMap.single ℝ (fun _ : ι => V) k)) (w k)
  simpa using h

theorem norm_single_single (k : ι) (i : Fin 3) : ‖(Pi.single k (Pi.single i 1) : ι → V)‖ = 1 := by
  rw [Pi.norm_single, Pi.norm_single, norm_one]

theorem abs_apply_single_single_le (A : (ι → V) →L[ℝ] ℝ) (k : ι) (i : Fin 3) :
    |A (Pi.single k (Pi.single i 1))| ≤ ‖A‖ := by
  have h := A.le_opNorm (Pi.single k (Pi.single i 1))
  rwa [norm_single_single, mul_one, Real.norm_eq_abs] at h

/-- what stands for `Σ H·P - Ψ` once the host's share is taken off both -/
noncomputable def besideMany (Ψ : (ι → V) → ℝ) (Q : V → ι → V) (Q0 : ι → V) (x : V) : ℝ :=
  (∑ k, ∑ l, (Dk k l Ψ (Q x) - Dk k l Ψ Q0) * (Q x k l - Q0 k l))
    - (Ψ (Q x) - Ψ Q0 - fderiv ℝ Ψ Q0 (Q x - Q0))

theorem hasFDerivAt_besideMany {Ψ : (ι → V) → ℝ} {Q : V → ι → V} {x : V} (Q0 : ι → V)
    (hΨ : DifferentiableAt ℝ Ψ (Q x)) (hQ : DifferentiableAt ℝ Q x)
    (hH : ∀ k, DifferentiableAt ℝ (fun z i => Dk k i Ψ (Q z)) x) :
    HasFDerivAt (besideMany Ψ Q Q0)
      (∑ k, ∑ l, (Q x k l - Q0 k l) • fderiv ℝ (fun z => Dk k l Ψ (Q z) - Dk k l Ψ Q0) x) x := by
  have dQ (k : ι) (l : Fin 3) : HasFDerivAt (fun z => Q z k l) (fderiv ℝ (fun z => Q z k l) x) x :=
    (differentiableAt_pi.1 (differentiableAt_pi.1 hQ k) l).hasFDerivAt
  have dH (k : ι) (l : Fin 3) : HasFDerivAt (fun z => Dk k l Ψ (Q z)) (fderiv ℝ (fun z => Dk k l Ψ (Q z)) x) x :=
    (differentiableAt_pi.1 (hH k) l).hasFDerivAt
  have h0 : besideMany Ψ Q Q0 = fun z => ((∑ k, ∑ l, Dk k l Ψ (Q z) * (Q z k l - Q0 k l)) - Ψ (Q z)) + Ψ Q0 := by
    funext z
    have hl : fderiv ℝ Ψ Q0 (Q z - Q0) = ∑ k, ∑ l, (Q z k l - Q0 k l) * Dk k l Ψ Q0 := apply_eq_sum_many _ _
    have e : ∑ k, ∑ l, (Dk k l Ψ (Q z) - Dk k l Ψ Q0) * (Q z k l - Q0 k l)
        = (∑ k, ∑ l, Dk k l Ψ (Q z) * (Q z k l - Q0 k l)) - ∑ k, ∑ l, (Q z k l - Q0 k l) * Dk k l Ψ Q0 := by
      simp only [← sum_sub_distrib]
      exact sum_congr rfl fun k _ => sum_congr rfl fun l _ => by ring
    simp only [besideMany, hl, e]
    ring
  have h1 : HasFDerivAt (fun z => ∑ k, ∑ l, Dk k l Ψ (Q z) * (Q z k l - Q0 k l))
      (∑ k, ∑ l, (Dk k l Ψ (Q x) • fderiv ℝ (fun z => Q z k l) x
        + (Q x k l - Q0 k l) • fderiv ℝ (fun z => Dk k l Ψ (Q z)) x)) x :=
    HasFDerivAt.fun_sum fun k _ => HasFDerivAt.fun_sum fun l _ => (dH k l).mul ((dQ k l).sub_const _)
  have h2 : HasFDerivAt (fun z => Ψ (Q z)) ((fderiv ℝ Ψ (Q x)).comp (fderiv ℝ Q x)) x :=
    hΨ.hasFDerivAt.comp x hQ.hasFDerivAt
  have h3 : (fderiv ℝ Ψ (Q x)).comp (fderiv ℝ Q x)
      = ∑ k, ∑ l, Dk k l Ψ (Q x) • fderiv ℝ (fun z => Q z k l) x := by
    ext w
    rw [ContinuousLinearMap.comp_apply, apply_eq_sum_many, _root_.sum_apply]
    refine sum_congr rfl fun k _ => ?_
    rw [_root_.sum_apply]
    refine sum_congr rfl fun l _ => ?_
    have e1 : fderiv ℝ (fun z => Q z k l) x w = (fderiv ℝ Q x w) k l := by
      rw [fderiv_apply (Φ := fun z => Q z k) (differentiableAt_pi.1 hQ k) l, fderiv_apply hQ k]; rfl
    rw [smul_apply, e1, smul_eq_mul, mul_comm]; rfl
  have h4 := (h1.fun_sub h2).add_const (Ψ Q0)
  have h5 : (∑ k, ∑ l, (Dk k l Ψ (Q x) • fderiv ℝ (fun z => Q z k l) x
        + (Q x k l - Q0 k l) • fderiv ℝ (fun z => Dk k l Ψ (Q z)) x)) - (fderiv ℝ Ψ (Q x)).comp (fderiv ℝ Q x)
      = ∑ k, ∑ l, (Q x k l - Q0 k l) • fderiv ℝ (fun z => Dk k l Ψ (Q z) - Dk k l Ψ Q0) x := by
    rw [h3, ← sum_sub_distrib]
    refine sum_congr rfl fun k _ => ?_
    rw [← sum_sub_distrib]
    refine sum_congr rfl fun l _ => ?_
    rw [fderiv_sub_const, add_sub_cancel_left]
  rw [h5] at h4
  rw [h0]
  exact h4

namespace ManySetting
variable {Ψ : (ι → V) → ℝ} {U : Set (ι → V)} {Q : V → ι → V} {ρ : ι → V → ℝ} {Q0 : ι → V} {K : ℝ}

theorem diff (h : ManySetting Ψ U Q ρ Q0 K) {v : ι → V} (hv : v ∈ U) : DifferentiableAt ℝ Ψ v :=
  (h.energy.contDiffAt (h.open_U.mem_nhds hv)).differentiableAt (by simp)

theorem small (h : ManySetting Ψ U Q ρ Q0 K) {ε : ℝ} (hε : 0 < ε) : ∃ δ > 0, ∀ v, ‖v - Q0‖ ≤ δ →
    DifferentiableAt ℝ Ψ v ∧ ‖fderiv ℝ Ψ v - fderiv ℝ Ψ Q0‖ ≤ ε ∧
      |Ψ v - Ψ Q0 - fderiv ℝ Ψ Q0 (v - Q0)| ≤ ε * ‖v - Q0‖ :=
  small_beside (by filter_upwards [h.open_U.mem_nhds h.value0] with v hv using h.diff hv)
    ((h.energy.contDiffAt (h.open_U.mem_nhds h.value0)).fderiv_right (m := 0) (by simp)).continuousAt hε

theorem push_bounded (h : ManySetting Ψ U Q ρ Q0 K) (k : ι) (i : Fin 3) :
    ∃ B, ∀ x, ‖Dk k i Ψ (Q x) - Dk k i Ψ Q0‖ ≤ B := by
  obtain ⟨δ, hδ, hs⟩ := h.small one_pos
  obtain ⟨R, hR1, hR⟩ := far_small K hδ
  have hc : Continuous fun x => Dk k i Ψ (Q x) - Dk k i Ψ Q0 :=
    ((continuous_apply i).comp (h.pushes k).continuous).sub continuous_const
  obtain ⟨B, hB⟩ := (isCompact_closedBall (0 : V) R).exists_bound_of_continuousOn hc.continuousOn
  refine ⟨max B 1, fun x => ?_⟩
  rcases le_total ‖x‖ R with hx | hx
  · exact (hB x (by simpa using hx)).trans (le_max_left _ _)
  · refine le_trans ?_ (le_max_right _ _)
    have h1 := (hs (Q x) ((h.far x (hR1.trans hx)).trans (hR _ hx))).2.1
    exact (abs_apply_single_single_le (fderiv ℝ Ψ (Q x) - fderiv ℝ Ψ Q0) k i).trans h1

theorem integrable_beside (h : ManySetting Ψ U Q ρ Q0 K) (k : ι) (i : Fin 3) :
    Integrable fun x => ρ k x * (Dk k i Ψ (Q x) - Dk k i Ψ Q0) := by
  obtain ⟨B, hB⟩ := h.push_bounded k i
  exact (h.charge k).mul_bdd
    (((continuous_apply i).comp (h.pushes k).continuous).sub continuous_const).aestronglyMeasurable (ae_of_all _ hB)

theorem integrable_push (h : ManySetting Ψ U Q ρ Q0 K) (k : ι) (i : Fin 3) :
    Integrable fun x => ρ k x * Dk k i Ψ (Q x) := by
  have := (h.integrable_beside k i).add ((h.charge k).mul_const (Dk k i Ψ Q0))
  refine this.congr (ae_of_all _ fun x => ?_)
  simp only [Pi.add_apply]; ring

end ManySetting

/-- **T6, the net push with several fluxes.** For every energy of the fluxes: the whole push on all
charges together is the sum of charge times host's push, flux by flux. -/
theorem net_push_many {Ψ : (ι → V) → ℝ} {U : Set (ι → V)} {Q : V → ι → V} {ρ : ι → V → ℝ} {Q0 : ι → V}
    {K : ℝ} (h : ManySetting Ψ U Q ρ Q0 K) (i : Fin 3) :
    ∑ k, ∫ x, ρ k x * Dk k i Ψ (Q x) = ∑ k, Dk k i Ψ Q0 * ∫ x, ρ k x := by
  have hQ (x : V) : DifferentiableAt ℝ Ψ (Q x) := h.diff (h.values x)
  have key := lone_family (p := fun k z => Q z k - Q0 k) (η := fun k z l => Dk k l Ψ (Q z) - Dk k l Ψ Q0)
    (e := besideMany Ψ Q Q0) (σ := ρ) (fun k => (differentiable_pi.1 h.flux k).sub_const _)
    (fun k => differentiable_pi.2 fun l => (differentiable_pi.1 (h.pushes k) l).sub_const _)
    (fun x => by simpa using hasFDerivAt_besideMany Q0 (hQ x) (h.flux x) (fun k => h.pushes k x))
    (fun k x => by
      rw [← h.source k x]
      refine sum_congr rfl fun j _ => ?_
      simp [D, fderiv_sub_const])
    (fun k x i j => by simpa [D, fderiv_sub_const] using h.no_curl k x i j) i
    (fun ε hε => by
      set n : ℝ := (Fintype.card ι : ℝ) with hn
      have hn0 : 0 ≤ n := Nat.cast_nonneg _
      set c : ℝ := ε / ((4 * n + 1) * (|K| + 1)) with hc
      have hc0 : 0 < c := by positivity
      obtain ⟨δ, hδ, hs⟩ := h.small hc0
      obtain ⟨R, hR1, hR⟩ := far_small K hδ
      refine ⟨R, fun x hx j => ?_⟩
      have hx1 : 1 ≤ ‖x‖ := hR1.trans hx
      have hx0 : 0 < ‖x‖ := by linarith
      have hf := h.far x hx1
      obtain ⟨_, s1, s2⟩ := hs (Q x) (hf.trans (hR _ hx))
      set B := ‖Q x - Q0‖ with hB
      have hB0 : 0 ≤ B := norm_nonneg _
      have a1 (k : ι) (l : Fin 3) : |Dk k l Ψ (Q x) - Dk k l Ψ Q0| ≤ c :=
        (abs_apply_single_single_le (fderiv ℝ Ψ (Q x) - fderiv ℝ Ψ Q0) k l).trans s1
      have a2 (k : ι) (l : Fin 3) : |Q x k l - Q0 k l| ≤ B :=
        (norm_le_pi_norm (Q x k - Q0 k) l).trans (norm_le_pi_norm (Q x - Q0) k)
      have a3 (k : ι) (l m : Fin 3) : |(Dk k l Ψ (Q x) - Dk k l Ψ Q0) * (Q x k m - Q0 k m)| ≤ c * B := by
        rw [abs_mul]; exact mul_le_mul (a1 k l) (a2 k m) (abs_nonneg _) hc0.le
      have a4 : |∑ k, (Dk k i Ψ (Q x) - Dk k i Ψ Q0) * (Q x k j - Q0 k j)| ≤ n * (c * B) := by
        refine (abs_sum_le_sum_abs _ _).trans ((sum_le_sum fun k _ => a3 k i j).trans (le_of_eq ?_))
        simp [hn]
      have a5 : |∑ k, ∑ l, (Dk k l Ψ (Q x) - Dk k l Ψ Q0) * (Q x k l - Q0 k l)| ≤ 3 * n * (c * B) := by
        refine (abs_sum_le_sum_abs _ _).trans ((sum_le_sum fun k _ =>
          (abs_sum_le_sum_abs _ _).trans (sum_le_sum fun l _ => a3 k l l)).trans (le_of_eq ?_))
        simp [hn]; ring
      have a6 : |besideMany Ψ Q Q0 x| ≤ 3 * n * (c * B) + c * B := (abs_sub _ _).trans (add_le_add a5 s2)
      have a7 : |fam (fun k z => Q z k - Q0 k) (fun k z l => Dk k l Ψ (Q z) - Dk k l Ψ Q0) (besideMany Ψ Q Q0) x i j|
          ≤ (4 * n + 1) * (c * B) := by
        unfold fam
        refine (abs_sub _ _).trans ?_
        have a8 : |if i = j then besideMany Ψ Q Q0 x else 0| ≤ 3 * n * (c * B) + c * B := by
          split_ifs
          · exact a6
          · rw [abs_zero]; positivity
        refine (add_le_add a4 a8).trans (le_of_eq ?_)
        ring
      calc _ ≤ (4 * n + 1) * (c * (K / ‖x‖ ^ 2)) * ‖x‖ ^ 2 := by
            gcongr
            exact a7.trans (by gcongr)
        _ = (4 * n + 1) * c * K := by field_simp
        _ ≤ (4 * n + 1) * c * (|K| + 1) := by gcongr; linarith [le_abs_self K]
        _ = ε := by rw [hc]; field_simp)
    (integrable_finsetSum _ fun k _ => h.integrable_beside k i)
  rw [integral_finsetSum _ fun k _ => h.integrable_beside k i] at key
  have h3 (k : ι) : ∫ x, ρ k x * (Dk k i Ψ (Q x) - Dk k i Ψ Q0)
      = (∫ x, ρ k x * Dk k i Ψ (Q x)) - Dk k i Ψ Q0 * ∫ x, ρ k x := by
    rw [mul_comm (Dk k i Ψ Q0), ← integral_mul_const, ← integral_sub (h.integrable_push k i) ((h.charge k).mul_const _)]
    exact integral_congr_ae (ae_of_all _ fun x => by simp only []; ring)
  simp only [h3, sum_sub_distrib, sub_eq_zero] at key
  exact key

/-- **Charge of one label.** If the satellite is the source of flux `k` alone, the whole push on it is its
charge times the host's push in flux `k`, whatever the coupling. -/
theorem net_push_one_label {Ψ : (ι → V) → ℝ} {U : Set (ι → V)} {Q : V → ι → V} {ρ : ι → V → ℝ} {Q0 : ι → V}
    {K : ℝ} (h : ManySetting Ψ U Q ρ Q0 K) {k : ι} (only : ∀ l, l ≠ k → ∀ x, ρ l x = 0) (i : Fin 3) :
    ∫ x, ρ k x * Dk k i Ψ (Q x) = Dk k i Ψ Q0 * ∫ x, ρ k x := by
  have key := net_push_many h i
  rwa [sum_eq_single k (fun l _ hl => by simp [only l hl]) (by simp),
    sum_eq_single k (fun l _ hl => by simp [only l hl]) (by simp)] at key

/-- **When the host's push drops out.** The whole push on a satellite of label `k` with charge is nil
exactly if the energy has no slope in flux `k` at the host's fluxes. -/
theorem host_push_gone_iff {Ψ : (ι → V) → ℝ} {U : Set (ι → V)} {Q : V → ι → V} {ρ : ι → V → ℝ} {Q0 : ι → V}
    {K : ℝ} (h : ManySetting Ψ U Q ρ Q0 K) {k : ι} (only : ∀ l, l ≠ k → ∀ x, ρ l x = 0)
    (hq : ∫ x, ρ k x ≠ 0) :
    (∀ i, ∫ x, ρ k x * Dk k i Ψ (Q x) = 0) ↔ ∀ i, Dk k i Ψ Q0 = 0 := by
  refine forall_congr' fun i => ?_
  rw [net_push_one_label h only i, mul_eq_zero, or_iff_left hq]

/-! ### Energies that are sums of separate terms -/

/-- for a sum of separate terms the push in flux `k` is the slope of its own term, at its own flux -/
theorem Dk_separate {W : ι → V → ℝ} {Q : ι → V} (hW : ∀ l, DifferentiableAt ℝ (W l) (Q l)) (k : ι) (i : Fin 3) :
    Dk k i (fun R => ∑ l, W l (R l)) Q = D i (W k) (Q k) := by
  have h : HasFDerivAt (fun R : ι → V => ∑ l, W l (R l))
      (∑ l, (fderiv ℝ (W l) (Q l)).comp (ContinuousLinearMap.proj l : (ι → V) →L[ℝ] V)) Q :=
    HasFDerivAt.fun_sum fun l _ => (hW l).hasFDerivAt.comp Q (ContinuousLinearMap.proj l : (ι → V) →L[ℝ] V).hasFDerivAt
  unfold Dk D
  rw [h.fderiv, _root_.sum_apply, sum_eq_single k]
  · simp
  · intro l _ hl; simp [hl]
  · simp

/-- **Separate terms let go.** If the energy is a sum of separate terms, the host has no flux of label `k`
and the term of `k` has no slope at flux nil, then the whole push on a satellite of label `k` is nil. -/
theorem separate_terms_let_go {W : ι → V → ℝ} {U : Set (ι → V)} {Q : V → ι → V} {ρ : ι → V → ℝ} {Q0 : ι → V}
    {K : ℝ} (hW : ∀ l, Differentiable ℝ (W l)) (h : ManySetting (fun R => ∑ l, W l (R l)) U Q ρ Q0 K) {k : ι}
    (only : ∀ l, l ≠ k → ∀ x, ρ l x = 0) (host : Q0 k = 0) (flat : ∀ i, D i (W k) 0 = 0) (i : Fin 3) :
    ∫ x, ρ k x * Dk k i (fun R => ∑ l, W l (R l)) (Q x) = 0 := by
  rw [net_push_one_label h only i, Dk_separate (fun l => hW l _), host, flat i, zero_mul]

/-- **The coupling has to be nil.** For a differentiable energy, the push in flux `k` takes no notice of
the other fluxes, at any values, exactly if the energy is a term of flux `k` plus a term of the others. -/
theorem no_coupling_iff_separate {Ψ : (ι → V) → ℝ} (hΨ : Differentiable ℝ Ψ) (k : ι) :
    (∀ Q R : ι → V, Q k = R k → ∀ i, Dk k i Ψ Q = Dk k i Ψ R) ↔
      ∃ (f : V → ℝ) (g : (ι → V) → ℝ), ∀ Q, Ψ Q = f (Q k) + g (Function.update Q k 0) := by
  constructor
  · intro h
    refine ⟨fun v => Ψ (Function.update 0 k v) - Ψ 0, Ψ, fun Q => ?_⟩
    have hsg : (ContinuousLinearMap.pi (Pi.single k (ContinuousLinearMap.id ℝ V)) : V →L[ℝ] ι → V)
        = ContinuousLinearMap.single ℝ (fun _ : ι => V) k := by
      ext w l : 2
      by_cases hl : l = k
      · subst hl; simp
      · simp [Pi.single_eq_of_ne hl]
    have d (R : ι → V) (v : V) : HasFDerivAt (fun w => Ψ (Function.update R k w))
        ((fderiv ℝ Ψ (Function.update R k v)).comp (ContinuousLinearMap.single ℝ (fun _ : ι => V) k)) v := by
      rw [← hsg]
      exact (hΨ _).hasFDerivAt.comp v (hasFDerivAt_update R v)
    have hz (v : V) : fderiv ℝ (fun w => Ψ (Function.update Q k w) - Ψ (Function.update 0 k w)) v = 0 := by
      rw [((d Q v).fun_sub (d 0 v)).fderiv]
      ext w
      rw [apply_eq_sum]
      refine sum_eq_zero fun i _ => ?_
      have := h (Function.update Q k v) (Function.update 0 k v) (by simp) i
      unfold Dk at this
      simp [this]
    have hd : Differentiable ℝ fun w => Ψ (Function.update Q k w) - Ψ (Function.update 0 k w) :=
      fun v => ((d Q v).fun_sub (d 0 v)).differentiableAt
    have hk := is_const_of_fderiv_eq_zero hd hz (Q k) 0
    simp only [Function.update_eq_self] at hk
    have h0 : Function.update (0 : ι → V) k 0 = 0 := by simp
    rw [h0] at hk
    linarith
  · rintro ⟨f, g, h⟩ Q R hQR i
    have d (S : ι → V) : HasDerivAt (fun t : ℝ => Ψ (S + t • (Pi.single k (Pi.single i 1) : ι → V)))
        (Dk k i Ψ S) 0 := by
      have h1 : HasDerivAt (fun t : ℝ => S + t • (Pi.single k (Pi.single i 1) : ι → V)) (Pi.single k (Pi.single i 1)) 0 := by
        simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (Pi.single k (Pi.single i 1) : ι → V)).const_add S
      have h2 : HasFDerivAt Ψ (fderiv ℝ Ψ S) (S + (0 : ℝ) • (Pi.single k (Pi.single i 1) : ι → V)) := by
        simpa using (hΨ S).hasFDerivAt
      exact h2.comp_hasDerivAt (0 : ℝ) h1
    have e (S : ι → V) (t : ℝ) : Ψ (S + t • (Pi.single k (Pi.single i 1) : ι → V))
        = f (S k + t • (Pi.single i 1 : V)) + g (Function.update S k 0) := by
      rw [h]
      congr 2
      · simp
      · funext l
        by_cases hl : l = k
        · subst hl; simp
        · simp [Function.update_of_ne hl, Pi.single_eq_of_ne hl]
    have d1 := d Q
    have d2 := d R
    simp only [e] at d1 d2
    rw [hQR] at d1
    have d3 : HasDerivAt (fun t : ℝ => f (R k + t • (Pi.single i 1 : V))) (Dk k i Ψ Q) 0 := by
      simpa using d1.sub_const (g (Function.update Q k 0))
    have d4 : HasDerivAt (fun t : ℝ => f (R k + t • (Pi.single i 1 : V))) (Dk k i Ψ R) 0 := by
      simpa using d2.sub_const (g (Function.update R k 0))
    exact d3.unique d4

end many
end LCC25
#print axioms LCC25.apply_eq_sum_many
#print axioms LCC25.hasFDerivAt_besideMany
#print axioms LCC25.net_push_many
#print axioms LCC25.net_push_one_label
#print axioms LCC25.host_push_gone_iff
#print axioms LCC25.Dk_separate
#print axioms LCC25.separate_terms_let_go
#print axioms LCC25.no_coupling_iff_separate
