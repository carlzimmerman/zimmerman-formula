import LCC17_Statement
/-! Equations told as sums over the distance r, from the middle out or from far away in: they have an answer, and it changes evenly with what is in them. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC17
set_option linter.unusedSectionVars false

/-- summed from the middle out to r, or from far away in to r -/
noncomputable def J (up : Bool) (r : ℝ) (φ : ℝ → ℝ) : ℝ := if up then ∫ s in Ioc 0 r, φ s else -∫ s in Ioi r, φ s
/-- where -/
def Dm (up : Bool) (r : ℝ) : Set ℝ := if up then Ioc 0 r else Ioi r
section
variable {up : Bool} {r a : ℝ} {φ χ g : ℝ → ℝ}
lemma Dm_meas : MeasurableSet (Dm up r) := by unfold Dm; split_ifs <;> measurability
lemma Dm_pos (hr : 0 < r) {s : ℝ} (h : s ∈ Dm up r) : 0 < s := by
  unfold Dm at h; split_ifs at h
  · exact h.1
  · exact hr.trans h
lemma J_abs : |J up r φ| = |∫ s in Dm up r, φ s| := by unfold J Dm; split_ifs <;> simp
lemma J_sub (h : IntegrableOn φ (Dm up r)) (h' : IntegrableOn χ (Dm up r)) : J up r φ - J up r χ = J up r fun s => φ s - χ s := by
  unfold J Dm at *; split_ifs at * <;> rw [integral_sub h h']; ring
lemma J_le (h : IntegrableOn g (Dm up r)) (l : ∀ᵐ s ∂volume.restrict (Dm up r), |φ s| ≤ g s) : |J up r φ| ≤ ∫ s in Dm up r, g s := by
  rw [J_abs]; exact norm_integral_le_of_norm_le (f := φ) h l
lemma J_step (ha : 0 < a) (hr : 0 < r) (h : ∀ r, 0 < r → IntegrableOn φ (Dm up r)) : J up r φ = J up a φ + ∫ s in a..r, φ s := by
  unfold J Dm at *; split_ifs at * with u
  · rw [← intervalIntegral.integral_of_le hr.le, ← intervalIntegral.integral_of_le ha.le]
    refine (intervalIntegral.integral_add_adjacent_intervals ?_ ?_).symm
    · exact (intervalIntegrable_iff_integrableOn_Ioc_of_le ha.le).2 (h a ha)
    · rw [intervalIntegrable_iff]; exact (h (max a r) (lt_max_of_lt_left ha)).mono_set fun s hs => ⟨(lt_min ha hr).trans hs.1, hs.2⟩
  · have := intervalIntegral.integral_interval_add_Ioi (h a ha) (h r hr); linarith
end

/-- what the equations are made of. p: how large the unknowns may be; g: how large the densities; up: from the middle out; d: the densities, for each distance s and each value of the unknowns -/
structure Sys (ι : Type) [Fintype ι] (N : Set ℝ) (up : ι → Bool) (p g : ι → ℝ → ℝ) (d : ℝ → (ι → ℝ) → ι → ℝ) : Prop where
  thin : N.Countable
  shut : IsClosed N
  pc : ∀ i, ContinuousOn (p i) (Ioi 0)
  p0 : ∀ i r, 0 < r → 0 < p i r
  gi : ∀ i r, 0 < r → IntegrableOn (g i) (Dm (up i) r)
  gh : ∀ i r, 0 < r → ∫ s in Dm (up i) r, g i s ≤ p i r / 2
  sub : ∀ s F F', d s (F - F') = d s F - d s F'
  le : ∀ s, 0 < s → s ∉ N → ∀ c : ℝ, 0 ≤ c → ∀ F : ι → ℝ, (∀ j, |F j| ≤ c * p j s) → ∀ i, |d s F i| ≤ c * g i s
  ct : ∀ F : ℝ → ι → ℝ, ContinuousOn F (Ioi 0) → ∀ i, ContinuousOn (fun s => d s (F s) i) (Ioi 0 \ N)

section
variable {ι : Type} [Fintype ι] {N : Set ℝ} {up : ι → Bool} {p g : ι → ℝ → ℝ} {d d' : ℝ → (ι → ℝ) → ι → ℝ} (H : Sys ι N up p g d) {F F' : ℝ → ι → ℝ} {c r : ℝ} {i : ι}
include H
lemma Sys.null (D : Set ℝ) : ∀ᵐ s ∂volume.restrict D, s ∉ N := by
  have : volume.restrict D N = 0 := Measure.restrict_le_self.absolutelyContinuous (H.thin.measure_zero volume)
  rw [ae_iff]; simpa using this
/-- the densities of what is as small as p are as small as g, and can be summed -/
lemma Sys.dens (cF : ContinuousOn F (Ioi 0)) (c0 : 0 ≤ c) (b : ∀ r, 0 < r → ∀ j, |F r j| ≤ c * p j r) (i : ι) {r : ℝ} (hr : 0 < r) :
    (∀ᵐ s ∂volume.restrict (Dm (up i) r), |d s (F s) i| ≤ c * g i s) ∧ IntegrableOn (fun s => d s (F s) i) (Dm (up i) r) := by
  have A : ∀ᵐ s ∂volume.restrict (Dm (up i) r), |d s (F s) i| ≤ c * g i s := by
    filter_upwards [H.null _, ae_restrict_mem Dm_meas] with s h1 h2
    exact H.le s (Dm_pos hr h2) h1 c c0 _ (b s (Dm_pos hr h2)) i
  refine ⟨A, Integrable.mono' ((H.gi i r hr).const_mul c) ?_ A⟩
  have m : MeasurableSet (Ioi (0 : ℝ) \ N) := measurableSet_Ioi.diff H.shut.measurableSet
  have := (H.ct F cF i).aestronglyMeasurable (μ := volume) m
  refine (this.mono_measure (Measure.restrict_mono' (?_ : _ ≤ᵐ[volume] _) le_rfl))
  filter_upwards [(H.thin.measure_zero volume : volume N = 0) |> fun h => (ae_iff (p := fun s => s ∉ N)).2 (by simpa using h)] with s h1 h2
  exact ⟨Dm_pos hr h2, h1⟩
lemma Sys.jle (cF : ContinuousOn F (Ioi 0)) (c0 : 0 ≤ c) (b : ∀ r, 0 < r → ∀ j, |F r j| ≤ c * p j r) (i : ι) (hr : 0 < r) : |J (up i) r fun s => d s (F s) i| ≤ c * p i r / 2 := by
  obtain ⟨A, _⟩ := H.dens cF c0 b i hr
  refine (J_le ((H.gi i r hr).const_mul c) A).trans ?_
  rw [integral_const_mul]; have := mul_le_mul_of_nonneg_left (H.gh i r hr) c0; linarith
lemma Sys.jct (cF : ContinuousOn F (Ioi 0)) (c0 : 0 ≤ c) (b : ∀ r, 0 < r → ∀ j, |F r j| ≤ c * p j r) (i : ι) : ContinuousOn (fun r => J (up i) r fun s => d s (F s) i) (Ioi 0) := by
  intro r hr
  have I := fun r hr => (H.dens cF c0 b i (r := r) hr).2
  have hr' : 0 < r := hr
  have a0 : 0 < r / 2 := by positivity
  have e : (fun r => J (up i) r fun s => d s (F s) i) =ᶠ[𝓝 r] fun r' => J (up i) (r / 2) (fun s => d s (F s) i) + ∫ s in (r / 2)..r', d s (F s) i := by
    filter_upwards [Ioi_mem_nhds hr'] with r' h; exact J_step a0 h I
  refine (ContinuousAt.congr_of_eventuallyEq ?_ e).continuousWithinAt
  refine continuousAt_const.add ?_
  have ii : IntegrableOn (fun s => d s (F s) i) (Icc (r / 2) (2 * r)) := by
    have k := (J_step (up := up i) a0 (by linarith : 0 < 2 * r) I)
    have : IntegrableOn (fun s => d s (F s) i) (Ioc (r / 4) (2 * r)) := by
      have q := I
      unfold Dm at q; split_ifs at q
      · exact (q (2 * r) (by linarith)).mono_set fun s hs => ⟨by linarith [hs.1], hs.2⟩
      · exact (q (r / 4) (by linarith)).mono_set fun s hs => hs.1
    exact this.mono_set fun s hs => ⟨by linarith [hs.1], hs.2⟩
  have := intervalIntegral.continuousOn_primitive_interval (μ := volume) (f := fun s => d s (F s) i) (a := r / 2) (b := 2 * r) (by rwa [uIcc_of_le (by linarith)])
  rw [uIcc_of_le (by linarith)] at this
  exact this.continuousAt (Icc_mem_nhds (by linarith) (by linarith))
end

section
open BoundedContinuousFunction
variable {ι : Type} [Fintype ι] {N : Set ℝ} {up : ι → Bool} {p g : ι → ℝ → ℝ} {d d' : ℝ → (ι → ℝ) → ι → ℝ} (H : Sys ι N up p g d) (F0 : ι → ℝ) (h0 : ∀ i r, 0 < r → |F0 i| ≤ p i r)
/-- bounded functions of the distance, as unknowns of the size p -/
noncomputable def big (p : ι → ℝ → ℝ) (h : (Ioi (0 : ℝ)) →ᵇ (ι → ℝ)) (r : ℝ) (i : ι) : ℝ := if q : 0 < r then p i r * h ⟨r, q⟩ i else 0
lemma big_of {h : (Ioi (0 : ℝ)) →ᵇ (ι → ℝ)} {r : ℝ} (hr : 0 < r) (i : ι) : big p h r i = p i r * h ⟨r, hr⟩ i := dite_eq_left hr
include H
lemma big_ct (h : (Ioi (0 : ℝ)) →ᵇ (ι → ℝ)) : ContinuousOn (big p h) (Ioi 0) := by
  rw [continuousOn_iff_continuous_restrict]
  refine continuous_pi fun i => ?_
  have : (fun x : Ioi (0 : ℝ) => (Ioi (0 : ℝ)).domRestrict (big p h) x i) = fun x : Ioi (0 : ℝ) => p i x * h x i := funext fun x => big_of x.2 i
  rw [this]; exact (continuousOn_iff_continuous_restrict.1 (H.pc i)).mul ((continuous_apply i).comp h.continuous)
lemma big_le (h : (Ioi (0 : ℝ)) →ᵇ (ι → ℝ)) (r : ℝ) (hr : 0 < r) (j : ι) : |big p h r j| ≤ ‖h‖ * p j r := by
  rw [big_of hr, abs_mul, abs_of_pos (H.p0 j r hr), mul_comm]
  exact mul_le_mul_of_nonneg_right ((norm_le_pi_norm (h ⟨r, hr⟩) j).trans (h.norm_coe_le_norm _)) (H.p0 j r hr).le
include h0
lemma turn_le (h : (Ioi (0 : ℝ)) →ᵇ (ι → ℝ)) (x : Ioi (0 : ℝ)) : ‖fun i => (F0 i + J (up i) x fun s => d s (big p h s) i) / p i x‖ ≤ 1 + ‖h‖ := by
  refine (pi_norm_le_iff_of_nonneg (by positivity)).2 fun i => ?_
  have P := H.p0 i x x.2
  rw [Real.norm_eq_abs, abs_div, abs_of_pos P, div_le_iff₀ P]
  have a := h0 i x x.2; have b := H.jle (big_ct H h) (norm_nonneg h) (big_le H h) i x.2
  have := mul_nonneg (norm_nonneg h) P.le
  refine (abs_add_le _ _).trans ?_; linarith
/-- one round -/
noncomputable def turnB (h : (Ioi (0 : ℝ)) →ᵇ (ι → ℝ)) : (Ioi (0 : ℝ)) →ᵇ (ι → ℝ) :=
  BoundedContinuousFunction.ofNormedAddCommGroup (fun x i => (F0 i + J (up i) x fun s => d s (big p h s) i) / p i x) (continuous_pi fun i => by
    have a := continuousOn_iff_continuous_restrict.1 (H.jct (big_ct H h) (norm_nonneg h) (big_le H h) i)
    have b := continuousOn_iff_continuous_restrict.1 (H.pc i)
    exact (continuous_const.add a).div b fun x => (H.p0 i x x.2).ne') (1 + ‖h‖) (turn_le H F0 h0 h)
lemma turn_con : ContractingWith (1 / 2) (turnB H F0 h0) := by
  refine ⟨by rw [← NNReal.coe_lt_coe]; norm_num, LipschitzWith.of_dist_le_mul fun h h' => ?_⟩
  refine (BoundedContinuousFunction.dist_le (by positivity)).2 fun x => ?_
  refine (dist_pi_le_iff (by positivity)).2 fun i => ?_
  have P := H.p0 i x x.2
  have I := (H.dens (big_ct H h) (norm_nonneg h) (big_le H h) i x.2).2
  have I' := (H.dens (big_ct H h') (norm_nonneg h') (big_le H h') i x.2).2
  have e : big p h - big p h' = big p (h - h') := by
    funext r i; change big p h r i - big p h' r i = _
    by_cases q : 0 < r
    · rw [big_of q, big_of q, big_of q]; change _ = p i r * (h ⟨r, q⟩ i - h' ⟨r, q⟩ i); ring
    · unfold big; simp [q]
  have k : (fun s => d s (big p h s) i - d s (big p h' s) i) = fun s => d s (big p (h - h') s) i := funext fun s => by rw [← e, Pi.sub_apply, H.sub]; rfl
  change |(F0 i + J (up i) x fun s => d s (big p h s) i) / p i x - (F0 i + J (up i) x fun s => d s (big p h' s) i) / p i x| ≤ _
  rw [← sub_div, add_sub_add_left_eq_sub, J_sub I I', k, abs_div, abs_of_pos P, div_le_iff₀ P, dist_eq_norm]
  have := H.jle (big_ct H (h - h')) (norm_nonneg _) (big_le H (h - h')) i x.2
  refine this.trans (le_of_eq ?_); push_cast; ring
/-- THE EQUATIONS HAVE AN ANSWER, no larger than twice p -/
theorem fix : ∃ F : ℝ → ι → ℝ, ContinuousOn F (Ioi 0) ∧ (∀ r, 0 < r → ∀ i, |F r i| ≤ 2 * p i r) ∧ ∀ r, 0 < r → ∀ i, F r i = F0 i + J (up i) r fun s => d s (F s) i := by
  have C := turn_con H F0 h0
  set h := ContractingWith.fixedPoint _ C with hh
  have fx : turnB H F0 h0 h = h := C.fixedPoint_isFixedPt
  have eq : ∀ r, 0 < r → ∀ i, big p h r i = F0 i + J (up i) r fun s => d s (big p h s) i := fun r hr i => by
    rw [big_of hr]; nth_rewrite 1 [← fx]
    change p i r * ((F0 i + J (up i) r fun s => d s (big p h s) i) / p i r) = _
    rw [mul_div_cancel₀ _ (H.p0 i r hr).ne']
  refine ⟨big p h, big_ct H h, fun r hr i => ?_, eq⟩
  -- the size: at most 1 + half of itself
  have n2 : ‖h‖ ≤ 1 + ‖h‖ / 2 := by
    refine (BoundedContinuousFunction.norm_le (by positivity)).2 fun x => (pi_norm_le_iff_of_nonneg (by positivity)).2 fun i => ?_
    have P := H.p0 i x x.2
    have e := eq x x.2 i; rw [big_of x.2] at e
    have b := H.jle (big_ct H h) (norm_nonneg h) (big_le H h) i x.2
    have k : |p i x * h x i| ≤ p i x * (1 + ‖h‖ / 2) := by rw [e]; refine (abs_add_le _ _).trans ?_; linarith [h0 i x x.2]
    rw [abs_mul, abs_of_pos P] at k; exact le_of_mul_le_mul_left k P
  refine (big_le H h r hr i).trans (mul_le_mul_of_nonneg_right (by linarith) (H.p0 i r hr).le)
end

section
variable {ι : Type} [Fintype ι] {N : Set ℝ} {up : ι → Bool} {p g G : ι → ℝ → ℝ} {d d' : ℝ → (ι → ℝ) → ι → ℝ} {F0 : ι → ℝ} {F F' : ℝ → ι → ℝ} {C q : ℝ}
/-- AND IT CHANGES EVENLY: two such systems whose densities differ by q have answers that differ by no more than a number times q -/
theorem near (H : Sys ι N up p g d) (H' : Sys ι N up p g d') (cF : ContinuousOn F (Ioi 0)) (cF' : ContinuousOn F' (Ioi 0)) (b : ∀ r, 0 < r → ∀ i, |F r i| ≤ 2 * p i r) (b' : ∀ r, 0 < r → ∀ i, |F' r i| ≤ 2 * p i r)
    (e : ∀ r, 0 < r → ∀ i, F r i = F0 i + J (up i) r fun s => d s (F s) i) (e' : ∀ r, 0 < r → ∀ i, F' r i = F0 i + J (up i) r fun s => d' s (F' s) i) (q0 : 0 ≤ q) (C0 : 0 ≤ C)
    (Gi : ∀ i r, 0 < r → IntegrableOn (G i) (Dm (up i) r)) (Gh : ∀ i r, 0 < r → ∫ s in Dm (up i) r, G i s ≤ C * p i r)
    (l : ∀ s, 0 < s → s ∉ N → ∀ F : ι → ℝ, (∀ j, |F j| ≤ 2 * p j s) → ∀ i, |d s F i - d' s F i| ≤ q * G i s) : ∀ r, 0 < r → ∀ i, |F r i - F' r i| ≤ 2 * C * q * p i r := by
  have go : ∀ n : ℕ, ∀ r, 0 < r → ∀ i, |F r i - F' r i| ≤ (4 / 2 ^ n + 2 * C * q) * p i r := by
    intro n
    induction n with
    | zero =>
      intro r hr i
      have P := (H.p0 i r hr).le; have := mul_nonneg (by positivity : 0 ≤ 2 * C * q) P
      refine (abs_sub _ _).trans ?_; have := b r hr i; have := b' r hr i; rw [pow_zero, div_one]; linarith
    | succ n ih =>
      intro r hr i
      have c0 : (0 : ℝ) ≤ 4 / 2 ^ n + 2 * C * q := by positivity
      have cD : ContinuousOn (F - F') (Ioi 0) := cF.sub cF'
      have I := (H.dens cF zero_le_two b i hr).2
      have I' := (H'.dens cF' zero_le_two b' i hr).2
      have K := (H.dens cF' zero_le_two b' i hr).2
      have s1 : F r i - F' r i = J (up i) r (fun s => d s ((F - F') s) i) + J (up i) r fun s => d s (F' s) i - d' s (F' s) i := by
        rw [e r hr i, e' r hr i, ← J_sub K I']
        have : (fun s => d s ((F - F') s) i) = fun s => d s (F s) i - d s (F' s) i := funext fun s => by rw [Pi.sub_apply, H.sub]; rfl
        rw [this, ← J_sub I K]; ring
      have a := H.jle cD c0 ih i hr
      have b2 : |J (up i) r fun s => d s (F' s) i - d' s (F' s) i| ≤ q * (C * p i r) := by
        refine (J_le ((Gi i r hr).const_mul q) ?_).trans ?_
        · filter_upwards [H.null _, ae_restrict_mem Dm_meas] with s h1 h2
          exact l s (Dm_pos hr h2) h1 _ (b' s (Dm_pos hr h2)) i
        · rw [integral_const_mul]; exact mul_le_mul_of_nonneg_left (Gh i r hr) q0
      rw [s1]; refine (abs_add_le _ _).trans ((add_le_add a b2).trans (le_of_eq ?_))
      rw [pow_succ]; field_simp; ring
  intro r hr i
  have t : Tendsto (fun n : ℕ => (4 / 2 ^ n + 2 * C * q) * p i r) atTop (𝓝 ((0 + 2 * C * q) * p i r)) := by
    refine (Tendsto.add_const _ ?_).mul_const _
    have := (tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num : (0 : ℝ) ≤ 1 / 2) (by norm_num)).const_mul 4
    simp only [mul_zero, one_div, inv_pow] at this; exact this
  rw [zero_add] at t
  exact ge_of_tendsto' t fun n => go n r hr i
end
end LCC17
