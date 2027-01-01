import LCC25_Cube

/-! LCC25, part 4: the whole push on a satellite is its charge times the host's push. -/
namespace LCC25
open Finset MeasureTheory Set Filter Topology

section family
variable {ι : Type*} [Fintype ι] {p η : ι → V → V} {e : V → ℝ} {σ : ι → V → ℝ}

/-- For a family of fluxes `p k` with sources `σ k` and pushes `η k` that are pure slopes: the whole
push on the charge in a cube is at most `24 L^2` times the largest stress on its surface. -/
theorem family_in_cube {L M : ℝ} (hL : 0 ≤ L) (hp : ∀ k, ∀ x ∈ cube L, DifferentiableAt ℝ (p k) x)
    (hη : ∀ k, ∀ x ∈ cube L, DifferentiableAt ℝ (η k) x)
    (he : ∀ x ∈ cube L, HasFDerivAt e (∑ k, ∑ l, p k x l • fderiv ℝ (fun z => η k z l) x) x)
    (src : ∀ k, ∀ x ∈ cube L, ∑ j, D j (fun z => p k z j) x = σ k x)
    (slope : ∀ k, ∀ x ∈ cube L, ∀ i j, D j (fun z => η k z i) x = D i (fun z => η k z j) x) (i : Fin 3)
    (hM : ∀ x, ‖x‖ = L → ∀ j, |fam p η e x i j| ≤ M)
    (hint : IntegrableOn (fun x => ∑ k, σ k x * η k x i) (cube L)) :
    |∫ x in cube L, ∑ k, σ k x * η k x i| ≤ 24 * L ^ 2 * M := by
  have h : ∀ x ∈ cube L, ∑ j, D j (fun z => fam p η e z i j) x = ∑ k, σ k x * η k x i := by
    intro x hx
    rw [div_fam (fun k => hp k x hx) (fun k => hη k x hx) (he x hx) i]
    refine sum_congr rfl fun k _ => ?_
    rw [src k x hx]
    simp [slope k x hx i]
  rw [← setIntegral_congr_fun (measurableSet_cube L) h]
  refine cube_surface hL (R := fun j z => fam p η e z i j) (fun j x hx => ?_) (fun j x hx => hM x hx j) ?_
  · exact (hasFDerivAt_fam (fun k => hp k x hx) (fun k => hη k x hx) (he x hx) i j).differentiableAt
  · exact hint.congr_fun (fun x hx => (h x hx).symm) (measurableSet_cube L)

/-- **A lone body does not push itself.** If the stress dies away faster than `1/|x|^2`, the whole push
of a family on its own sources is nil. -/
theorem lone_family (hp : ∀ k, Differentiable ℝ (p k)) (hη : ∀ k, Differentiable ℝ (η k))
    (he : ∀ x, HasFDerivAt e (∑ k, ∑ l, p k x l • fderiv ℝ (fun z => η k z l) x) x)
    (src : ∀ k x, ∑ j, D j (fun z => p k z j) x = σ k x)
    (slope : ∀ k x i j, D j (fun z => η k z i) x = D i (fun z => η k z j) x) (i : Fin 3)
    (far : ∀ ε > 0, ∃ R : ℝ, ∀ x, R ≤ ‖x‖ → ∀ j, |fam p η e x i j| * ‖x‖ ^ 2 ≤ ε)
    (hint : Integrable (fun x => ∑ k, σ k x * η k x i)) :
    ∫ x, ∑ k, σ k x * η k x i = 0 := by
  have key : ∀ ε > 0, |∫ x, ∑ k, σ k x * η k x i| ≤ 24 * ε := by
    intro ε hε
    obtain ⟨R, hR⟩ := far ε hε
    have hlim : Tendsto (fun L : ℝ => ∫ x in cube L, ∑ k, σ k x * η k x i) atTop
        (𝓝 (∫ x, ∑ k, σ k x * η k x i)) := by
      have h := (aecover_closedBall (μ := (volume : Measure V)) (x := (0 : V))
        (tendsto_id (α := ℝ) (x := atTop))).integral_tendsto_of_countably_generated hint
      refine h.congr' ?_
      filter_upwards [eventually_ge_atTop 0] with L hL
      rw [cube_eq_closedBall hL]; rfl
    refine le_of_tendsto hlim.abs ?_
    filter_upwards [eventually_ge_atTop (max R 1)] with L hL
    have hL1 : 1 ≤ L := (le_max_right _ _).trans hL
    have hL0 : 0 < L := by linarith
    have h := family_in_cube (L := L) (M := ε / L ^ 2) hL0.le (fun k x _ => hp k x) (fun k x _ => hη k x)
      (fun x _ => he x) (fun k x _ => src k x) (fun k x _ => slope k x) i (fun x hx j => by
        rw [le_div_iff₀ (by positivity), ← hx]
        exact hR x (by rw [hx]; exact (le_max_left _ _).trans hL) j) hint.integrableOn
    refine h.trans (le_of_eq ?_)
    field_simp
  by_contra hne
  have h1 := abs_pos.2 hne
  have h2 := key (|∫ x, ∑ k, σ k x * η k x i| / 48) (by positivity)
  linarith

end family

/-- what stands for `H·P - Ψ` once the host's share is taken off both -/
noncomputable def beside (Ψ : V → ℝ) (P : V → V) (P0 : V) (x : V) : ℝ :=
  (∑ l, (push Ψ P x l - D l Ψ P0) * (P x l - P0 l)) - shifted Ψ P0 (P x - P0)

theorem hasFDerivAt_beside {Ψ : V → ℝ} {P : V → V} {x : V} (P0 : V) (hΨ : DifferentiableAt ℝ Ψ (P x))
    (hP : DifferentiableAt ℝ P x) (hH : DifferentiableAt ℝ (push Ψ P) x) :
    HasFDerivAt (beside Ψ P P0)
      (∑ l, (P x l - P0 l) • fderiv ℝ (fun z => push Ψ P z l - D l Ψ P0) x) x := by
  have h0 : beside Ψ P P0 = fun z => ((∑ l, push Ψ P z l * P z l) - Ψ (P z)) - (∑ l, P0 l * push Ψ P z l) + Ψ P0 := by
    funext z
    have hl : fderiv ℝ Ψ P0 (P z - P0) = ∑ k, (P z k - P0 k) * D k Ψ P0 := by rw [apply_eq_sum]; rfl
    simp only [beside, shifted, add_sub_cancel, hl, Fin.sum_univ_three]
    ring
  have h1 : HasFDerivAt (fun z => ∑ l, P0 l * push Ψ P z l) (∑ l, P0 l • fderiv ℝ (fun z => push Ψ P z l) x) x :=
    HasFDerivAt.fun_sum fun l _ => ((differentiableAt_pi.1 hH l).hasFDerivAt).const_mul (P0 l)
  rw [h0]
  have h2 := ((hasFDerivAt_partner hΨ hP hH).fun_sub h1).add_const (Ψ P0)
  have h3 : (∑ l, P x l • fderiv ℝ (fun z => push Ψ P z l) x) - ∑ l, P0 l • fderiv ℝ (fun z => push Ψ P z l) x
      = ∑ l, (P x l - P0 l) • fderiv ℝ (fun z => push Ψ P z l - D l Ψ P0) x := by
    rw [← sum_sub_distrib]
    exact sum_congr rfl fun l _ => by rw [fderiv_sub_const]; exact (_root_.sub_smul _ _ _).symm
  rw [h3] at h2
  exact h2

/-- the field stress beside the host's is the rest of T2, taken at the flux at that place -/
theorem fam_beside {Ψ : V → ℝ} {P : V → V} {P0 x : V} (hΨ : DifferentiableAt ℝ Ψ (P x)) (i j : Fin 3) :
    fam (fun _ : Unit => fun z => P z - P0) (fun _ => fun z k => push Ψ P z k - D k Ψ P0) (beside Ψ P P0) x i j
      = rest Ψ P0 (P x) i j := by
  have hv : P0 + (P x - P0) = P x := add_sub_cancel P0 (P x)
  have hs (k : Fin 3) : D k (shifted Ψ P0) (P x - P0) = D k Ψ (P x) - D k Ψ P0 := by
    rw [D_shifted (by rwa [hv]), hv]
  simp [fam, rest, stress, beside, hs, push]

/-- **The setting.** A satellite with calm charge `ρ`, in a host's even flux `P0`, where all calm charge
shares one push with energy `Ψ`. `‖x‖` is the largest coordinate of `x`; as `K` is free, any other
length would do as well. -/
structure Setting (Ψ : V → ℝ) (U : Set V) (P : V → V) (ρ : V → ℝ) (P0 : V) (K : ℝ) : Prop where
  /-- the energy is any function with one continuous slope on an open set `U` of fluxes -/
  open_U : IsOpen U
  energy : ContDiffOn ℝ 1 Ψ U
  /-- and the flux takes its values there, the host's among them -/
  values : ∀ x, P x ∈ U
  value0 : P0 ∈ U
  /-- flux and push have slopes at every place -/
  flux : Differentiable ℝ P
  pushes : Differentiable ℝ (push Ψ P)
  /-- the source of the flux is the charge: `div P = ρ` -/
  source : ∀ x, ∑ j, D j (fun z => P z j) x = ρ x
  /-- the push is a pure slope: `d_j H_i = d_i H_j` -/
  no_curl : ∀ x i j, D j (fun z => push Ψ P z i) x = D i (fun z => push Ψ P z j) x
  /-- away from the satellite the flux is the host's, up to `K/|x|^2` -/
  far : ∀ x, 1 ≤ ‖x‖ → ‖P x - P0‖ ≤ K / ‖x‖ ^ 2
  /-- the satellite's charge is integrable -/
  charge : Integrable ρ

theorem far_small (K : ℝ) {δ : ℝ} (hδ : 0 < δ) : ∃ R : ℝ, 1 ≤ R ∧ ∀ r, R ≤ r → K / r ^ 2 ≤ δ := by
  refine ⟨max 1 (|K| / δ), le_max_left _ _, fun r hr => ?_⟩
  have h1 : 1 ≤ r := (le_max_left _ _).trans hr
  have h2 : |K| ≤ r * δ := (div_le_iff₀ hδ).1 ((le_max_right _ _).trans hr)
  rw [div_le_iff₀ (by positivity)]
  nlinarith [le_abs_self K, mul_le_mul_of_nonneg_left h1 (show 0 ≤ r * δ by positivity)]

namespace Setting
variable {Ψ : V → ℝ} {U : Set V} {P : V → V} {ρ : V → ℝ} {P0 : V} {K : ℝ}

theorem diff (h : Setting Ψ U P ρ P0 K) {v : V} (hv : v ∈ U) : DifferentiableAt ℝ Ψ v :=
  (h.energy.contDiffAt (h.open_U.mem_nhds hv)).differentiableAt (by simp)

theorem small (h : Setting Ψ U P ρ P0 K) {ε : ℝ} (hε : 0 < ε) : ∃ δ > 0, ∀ v, ‖v - P0‖ ≤ δ →
    DifferentiableAt ℝ Ψ v ∧ ‖fderiv ℝ Ψ v - fderiv ℝ Ψ P0‖ ≤ ε ∧
      |Ψ v - Ψ P0 - fderiv ℝ Ψ P0 (v - P0)| ≤ ε * ‖v - P0‖ :=
  small_beside (by filter_upwards [h.open_U.mem_nhds h.value0] with v hv using h.diff hv)
    ((h.energy.contDiffAt (h.open_U.mem_nhds h.value0)).fderiv_right (m := 0) (by simp)).continuousAt hε

/-- the push beside the host's is bounded -/
theorem push_bounded (h : Setting Ψ U P ρ P0 K) (i : Fin 3) : ∃ B, ∀ x, ‖push Ψ P x i - D i Ψ P0‖ ≤ B := by
  obtain ⟨δ, hδ, hs⟩ := h.small one_pos
  obtain ⟨R, hR1, hR⟩ := far_small K hδ
  have hc : Continuous fun x => push Ψ P x i - D i Ψ P0 :=
    ((continuous_apply i).comp h.pushes.continuous).sub continuous_const
  obtain ⟨B, hB⟩ := (isCompact_closedBall (0 : V) R).exists_bound_of_continuousOn hc.continuousOn
  refine ⟨max B 1, fun x => ?_⟩
  rcases le_total ‖x‖ R with hx | hx
  · exact (hB x (by simpa using hx)).trans (le_max_left _ _)
  · refine le_trans ?_ (le_max_right _ _)
    have h1 := (hs (P x) ((h.far x (hR1.trans hx)).trans (hR _ hx))).2.1
    exact (abs_apply_single_le (fderiv ℝ Ψ (P x) - fderiv ℝ Ψ P0) i).trans h1

theorem integrable_beside (h : Setting Ψ U P ρ P0 K) (i : Fin 3) :
    Integrable fun x => ρ x * (push Ψ P x i - D i Ψ P0) := by
  obtain ⟨B, hB⟩ := h.push_bounded i
  exact h.charge.mul_bdd (((continuous_apply i).comp h.pushes.continuous).sub continuous_const).aestronglyMeasurable
    (ae_of_all _ hB)

theorem integrable_push (h : Setting Ψ U P ρ P0 K) (i : Fin 3) : Integrable fun x => ρ x * push Ψ P x i := by
  have := (h.integrable_beside i).add (h.charge.mul_const (D i Ψ P0))
  refine this.congr (ae_of_all _ fun x => ?_)
  simp only [Pi.add_apply]; ring

end Setting

/-- **T3, the net push.** For every energy `Ψ` of the class and whatever the satellite is made of:
the whole push on the satellite is the host's push times the satellite's charge,
`∫ ρ H_i = h0_i ∫ ρ`. -/
theorem net_push {Ψ : V → ℝ} {U : Set V} {P : V → V} {ρ : V → ℝ} {P0 : V} {K : ℝ}
    (h : Setting Ψ U P ρ P0 K) (i : Fin 3) :
    ∫ x, ρ x * push Ψ P x i = D i Ψ P0 * ∫ x, ρ x := by
  have hP (x : V) : DifferentiableAt ℝ Ψ (P x) := h.diff (h.values x)
  have key := lone_family (ι := Unit) (p := fun _ z => P z - P0) (η := fun _ z k => push Ψ P z k - D k Ψ P0)
    (e := beside Ψ P P0) (σ := fun _ => ρ) (fun _ => h.flux.sub_const P0)
    (fun _ => differentiable_pi.2 fun k => (differentiable_pi.1 h.pushes k).sub_const _)
    (fun x => by simpa using hasFDerivAt_beside P0 (hP x) (h.flux x) (h.pushes x))
    (fun _ x => by
      rw [← h.source x]
      refine sum_congr rfl fun j _ => ?_
      simp [D, fderiv_sub_const])
    (fun _ x i j => by simpa [D, fderiv_sub_const] using h.no_curl x i j) i
    (fun ε hε => by
      obtain ⟨δ, hδ, hs⟩ := remainder_small (Ψ := Ψ) (P0 := P0)
        (by filter_upwards [h.open_U.mem_nhds h.value0] with v hv using h.diff hv)
        ((h.energy.contDiffAt (h.open_U.mem_nhds h.value0)).fderiv_right (m := 0) (by simp)).continuousAt
        (show 0 < ε / (|K| + 1) by positivity)
      obtain ⟨R, hR1, hR⟩ := far_small K hδ
      refine ⟨R, fun x hx j => ?_⟩
      have hx1 : 1 ≤ ‖x‖ := hR1.trans hx
      have hf := h.far x hx1
      rw [fam_beside (hP x)]
      calc |rest Ψ P0 (P x) i j| * ‖x‖ ^ 2
          ≤ ε / (|K| + 1) * (K / ‖x‖ ^ 2) * ‖x‖ ^ 2 := by
            gcongr
            exact (hs (P x) (hf.trans (hR _ hx)) i j).trans (by gcongr)
        _ = ε / (|K| + 1) * K := by field_simp
        _ ≤ ε / (|K| + 1) * (|K| + 1) := by gcongr; linarith [le_abs_self K]
        _ = ε := by field_simp)
    (by simpa using h.integrable_beside i)
  have h2 : ∫ x, ρ x * (push Ψ P x i - D i Ψ P0) = 0 := by simpa using key
  have h3 : ∫ x, ρ x * (push Ψ P x i - D i Ψ P0) = (∫ x, ρ x * push Ψ P x i) - ∫ x, ρ x * D i Ψ P0 := by
    rw [← integral_sub (h.integrable_push i) (h.charge.mul_const _)]
    exact integral_congr_ae (ae_of_all _ fun x => by simp only []; ring)
  rw [h3, integral_mul_const, sub_eq_zero] at h2
  rw [h2, mul_comm]

/-- a C² energy, a flux with slopes, a continuous charge of compact support: the plainest case -/
theorem setting_of_compact {Ψ : V → ℝ} {P : V → V} {ρ : V → ℝ} {P0 : V} {K : ℝ} (energy : ContDiff ℝ 2 Ψ)
    (flux : Differentiable ℝ P) (source : ∀ x, ∑ j, D j (fun z => P z j) x = ρ x)
    (no_curl : ∀ x i j, D j (fun z => push Ψ P z i) x = D i (fun z => push Ψ P z j) x)
    (far : ∀ x, 1 ≤ ‖x‖ → ‖P x - P0‖ ≤ K / ‖x‖ ^ 2) (cont : Continuous ρ) (body : HasCompactSupport ρ) :
    Setting Ψ univ P ρ P0 K where
  open_U := isOpen_univ
  energy := (energy.of_le (by norm_num)).contDiffOn
  values _ := trivial
  value0 := trivial
  flux := flux
  pushes := by
    have h1 : Differentiable ℝ (fderiv ℝ Ψ) := (energy.fderiv_right (m := 1) (by norm_num)).differentiable (by simp)
    exact differentiable_pi.2 fun i => (h1.comp flux).clm_apply (differentiable_const _)
  source := source
  no_curl := no_curl
  far := far
  charge := cont.integrable_of_hasCompactSupport body

/-- **T3, first form:** `ρ` continuous and of compact support, `Ψ` twice continuously differentiable. -/
theorem net_push_compact {Ψ : V → ℝ} {P : V → V} {ρ : V → ℝ} {P0 : V} {K : ℝ} (energy : ContDiff ℝ 2 Ψ)
    (flux : Differentiable ℝ P) (source : ∀ x, ∑ j, D j (fun z => P z j) x = ρ x)
    (no_curl : ∀ x i j, D j (fun z => push Ψ P z i) x = D i (fun z => push Ψ P z j) x)
    (far : ∀ x, 1 ≤ ‖x‖ → ‖P x - P0‖ ≤ K / ‖x‖ ^ 2) (cont : Continuous ρ) (body : HasCompactSupport ρ)
    (i : Fin 3) : ∫ x, ρ x * push Ψ P x i = D i Ψ P0 * ∫ x, ρ x :=
  net_push (setting_of_compact energy flux source no_curl far cont body) i

end LCC25
#print axioms LCC25.family_in_cube
#print axioms LCC25.lone_family
#print axioms LCC25.hasFDerivAt_beside
#print axioms LCC25.fam_beside
#print axioms LCC25.far_small
#print axioms LCC25.Setting.diff
#print axioms LCC25.Setting.small
#print axioms LCC25.Setting.push_bounded
#print axioms LCC25.Setting.integrable_beside
#print axioms LCC25.Setting.integrable_push
#print axioms LCC25.net_push
#print axioms LCC25.setting_of_compact
#print axioms LCC25.net_push_compact
