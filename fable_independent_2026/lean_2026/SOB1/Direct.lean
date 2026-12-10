import Mathlib.Analysis.InnerProductSpace.l2Space
import Mathlib.Analysis.InnerProductSpace.Dual
import Mathlib.Topology.Sequences
import Mathlib.Topology.Algebra.InfiniteSum.Real
import Mathlib.Analysis.Calculus.LocalExtr.Basic
import Mathlib.Analysis.Calculus.Deriv.Mul

/-!
# SOB1.Direct — the direct method on l^2 (abstract layer)

Lane SOB1 (criteria FROZEN_CRITERIA.md, origin 58408d4f18). V = l^2(iota) is the Dirichlet space H^1_0 written in
gradient coordinates. This file proves, with no Sobolev theory:
* `weak_extract`: a bounded sequence in l^2(iota) (iota countable) has a subsequence converging weakly (against every
  z in l^2) to some b with ||b|| <= R (coordinatewise compactness by Tychonoff + a finite-support tail estimate);
* `exists_min` (T7, abstract): S(a) = Phi(G a) + <r, a> has a global minimiser whenever Phi has a continuous-linear
  subgradient at every point (convexity in the form used) and Phi(G a) >= alpha ||a||^2 - beta (coercivity);
  weak lower semicontinuity is the subgradient inequality passed through the weak limit;
* `unique_min` (T8, abstract): G injective and Phi strictly midpoint-convex give at most one minimiser;
* `EL_of_min` (T9, abstract): a minimiser makes the Gateaux derivative vanish in every direction.
-/

open Filter Topology

namespace SOB1

variable {ι : Type*}

/-- l^2(iota) with real entries -/
abbrev L2 (ι : Type*) := lp (fun _ : ι => ℝ) 2

theorem two_toReal : (2 : ENNReal).toReal = 2 := by norm_num

theorem coord_le (a : L2 ι) (k : ι) : |a k| ≤ ‖a‖ := by
  have := lp.norm_apply_le_norm (by norm_num : (2 : ENNReal) ≠ 0) a k
  simpa [Real.norm_eq_abs] using this

/-- finite truncation of z: sum over s of single k (z k) -/
noncomputable def trunc [DecidableEq ι] (s : Finset ι) (z : L2 ι) : L2 ι :=
  ∑ k ∈ s, lp.single 2 k (z k)

theorem inner_trunc [DecidableEq ι] (s : Finset ι) (x z : L2 ι) :
    inner ℝ x (trunc s z) = ∑ k ∈ s, x k * z k := by
  unfold trunc
  rw [inner_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [lp.inner_single_right]
  simp [mul_comm]

theorem trunc_approx [DecidableEq ι] (z : L2 ι) {ε : ℝ} (hε : 0 < ε) :
    ∃ s : Finset ι, ‖z - trunc s z‖ < ε := by
  have h := lp.hasSum_single (p := 2) (E := fun _ : ι => ℝ) (by norm_num) z
  rw [HasSum] at h
  have := (Metric.tendsto_nhds.mp h) ε hε
  obtain ⟨s, hs⟩ := this.exists
  refine ⟨s, ?_⟩
  rw [dist_comm, dist_eq_norm] at hs
  exact hs

/-- WEAK EXTRACTION: bounded sequences in l^2(iota) have weakly convergent subsequences. -/
theorem weak_extract [Countable ι] (a : ℕ → L2 ι) {R : ℝ} (hR : 0 ≤ R) (ha : ∀ n, ‖a n‖ ≤ R) :
    ∃ b : L2 ι, ∃ φ : ℕ → ℕ, StrictMono φ ∧ ‖b‖ ≤ R ∧
      ∀ z : L2 ι, Tendsto (fun n => inner ℝ (a (φ n)) z) atTop (𝓝 (inner ℝ b z)) := by
  classical
  -- coordinatewise compactness
  set K : Set (ι → ℝ) := Set.pi Set.univ (fun _ => Set.Icc (-R) R)
  have hK : IsCompact K := isCompact_univ_pi fun _ => isCompact_Icc
  have hmem : ∀ n, (fun k => (a n) k) ∈ K := fun n k _ =>
    abs_le.mp ((coord_le (a n) k).trans (ha n))
  obtain ⟨β, -, φ, hφ, hlim⟩ := hK.tendsto_subseq hmem
  have hco : ∀ k, Tendsto (fun n => (a (φ n)) k) atTop (𝓝 (β k)) := fun k =>
    (continuous_apply k).continuousAt.tendsto.comp hlim
  -- finite partial sums bounded by R^2
  have hfin : ∀ s : Finset ι, ∑ k ∈ s, ‖β k‖ ^ (2 : ENNReal).toReal ≤ R ^ (2 : ENNReal).toReal := by
    intro s
    have ht : Tendsto (fun n => ∑ k ∈ s, ‖(a (φ n)) k‖ ^ (2 : ENNReal).toReal) atTop
        (𝓝 (∑ k ∈ s, ‖β k‖ ^ (2 : ENNReal).toReal)) :=
      tendsto_finsetSum _ fun k _ => ((hco k).norm.rpow_const (Or.inr (by norm_num)))
    refine le_of_tendsto' ht fun n => ?_
    refine (lp.sum_rpow_le_norm_rpow (by norm_num) (a (φ n)) s).trans ?_
    exact Real.rpow_le_rpow (norm_nonneg _) (ha _) (by norm_num)
  have hβ : Memℓp β 2 := memℓp_gen' hfin
  set b : L2 ι := ⟨β, hβ⟩
  have hb : ‖b‖ ≤ R := lp.norm_le_of_forall_sum_le (by norm_num) hR hfin
  refine ⟨b, φ, hφ, hb, fun z => ?_⟩
  rw [Metric.tendsto_atTop]
  intro ε hε
  obtain ⟨s, hs⟩ := trunc_approx z (by positivity : (0:ℝ) < ε / (4 * (R + 1)))
  have hfs : Tendsto (fun n => ∑ k ∈ s, ((a (φ n)) k - β k) * z k) atTop (𝓝 0) := by
    have := tendsto_finsetSum s fun k _ => ((hco k).sub_const (β k)).mul_const (z k)
    simpa using this
  obtain ⟨N, hN⟩ := (Metric.tendsto_atTop.mp hfs) (ε / 2) (by positivity)
  refine ⟨N, fun n hn => ?_⟩
  have h1 := hN n hn
  rw [Real.dist_eq, sub_zero] at h1
  rw [Real.dist_eq, ← inner_sub_left]
  set x := a (φ n) - b
  have hsplit : inner ℝ x z = inner ℝ x (trunc s z) + inner ℝ x (z - trunc s z) := by
    rw [inner_sub_right]; ring
  have hxs : inner ℝ x (trunc s z) = ∑ k ∈ s, ((a (φ n)) k - β k) * z k := by
    rw [inner_trunc]; rfl
  have hx : ‖x‖ ≤ 2 * R := (norm_sub_le _ _).trans (by linarith [ha (φ n)])
  have h2 : |inner ℝ x (z - trunc s z)| ≤ 2 * R * (ε / (4 * (R + 1))) :=
    (abs_real_inner_le_norm _ _).trans
      (mul_le_mul hx hs.le (norm_nonneg _) (by positivity))
  have h3 : 2 * R * (ε / (4 * (R + 1))) < ε / 2 := by
    rw [mul_div_assoc', div_lt_div_iff₀ (by positivity) (by norm_num)]
    nlinarith
  rw [hsplit, hxs]
  calc |(∑ k ∈ s, ((a (φ n)) k - β k) * z k) + inner ℝ x (z - trunc s z)|
      ≤ |∑ k ∈ s, ((a (φ n)) k - β k) * z k| + |inner ℝ x (z - trunc s z)| := abs_add_le _ _
    _ < ε / 2 + ε / 2 := by linarith
    _ = ε := by ring

section Abstract

variable {Y : Type*} [NormedAddCommGroup Y] [InnerProductSpace ℝ Y]

/-- the abstract functional S(a) = Phi(G a) + <r, a> -/
noncomputable def Sfun (G : L2 ι →L[ℝ] Y) (Φ : Y → ℝ) (r : L2 ι) (a : L2 ι) : ℝ :=
  Φ (G a) + inner ℝ r a

/-- a continuous-linear subgradient at every point (the form of convexity used) -/
def HasSubgrad (Φ : Y → ℝ) : Prop := ∀ y, ∃ ℓ : Y →L[ℝ] ℝ, ∀ z, Φ y + ℓ (z - y) ≤ Φ z

theorem radius_bound {α ρ C t : ℝ} (hα : 0 < α) (hρ : 0 ≤ ρ) (ht : 0 ≤ t)
    (h : α * t ^ 2 - ρ * t ≤ C) : t ≤ (ρ + |C| + α) / α := by
  rw [le_div_iff₀ hα]
  by_contra hlt
  push Not at hlt
  have h1 : 1 ≤ t := by
    by_contra h1; push Not at h1
    nlinarith [abs_nonneg C]
  nlinarith [le_abs_self C, abs_nonneg C]

/-- T7 (abstract): THE DIRECT METHOD. -/
theorem exists_min [Countable ι] (G : L2 ι →L[ℝ] Y) (Φ : Y → ℝ) (r : L2 ι) (hsub : HasSubgrad Φ)
    {α β : ℝ} (hα : 0 < α) (hcoer : ∀ a, α * ‖a‖ ^ 2 - β ≤ Φ (G a)) :
    ∃ a, ∀ b, Sfun G Φ r a ≤ Sfun G Φ r b := by
  set S := Sfun G Φ r
  have hlow : ∀ a, α * ‖a‖ ^ 2 - ‖r‖ * ‖a‖ - β ≤ S a := by
    intro a
    have h1 := hcoer a
    have h2 : -(‖r‖ * ‖a‖) ≤ inner ℝ r a := (abs_le.mp (abs_real_inner_le_norm r a)).1
    simp only [S, Sfun]; linarith
  have hbdd : BddBelow (Set.range S) := by
    refine ⟨-β - ‖r‖ ^ 2 / (4 * α), ?_⟩
    rintro _ ⟨a, rfl⟩
    have := hlow a
    have h3 : -(‖r‖ ^ 2 / (4 * α)) ≤ α * ‖a‖ ^ 2 - ‖r‖ * ‖a‖ := by
      have e : α * ‖a‖ ^ 2 - ‖r‖ * ‖a‖ + ‖r‖ ^ 2 / (4 * α) = (2 * α * ‖a‖ - ‖r‖) ^ 2 / (4 * α) := by
        field_simp; ring
      have : 0 ≤ (2 * α * ‖a‖ - ‖r‖) ^ 2 / (4 * α) := by positivity
      linarith
    linarith
  set m := ⨅ a, S a
  have hm : ∀ b, m ≤ S b := fun b => ciInf_le hbdd b
  have hseq : ∀ n : ℕ, ∃ a, S a < m + 1 / ((n : ℝ) + 1) := fun n =>
    exists_lt_of_ciInf_lt (by have : (0:ℝ) < 1 / ((n:ℝ) + 1) := by positivity
                              linarith)
  choose a ha using hseq
  set R := (‖r‖ + |β + m + 1| + α) / α
  have hR : ∀ n, ‖a n‖ ≤ R := by
    intro n
    refine radius_bound hα (norm_nonneg r) (norm_nonneg _) ?_
    have h1 := hlow (a n)
    have h2 := ha n
    have h3 : 1 / ((n : ℝ) + 1) ≤ 1 := by
      rw [div_le_one (by positivity)]; linarith [(Nat.cast_nonneg n : (0:ℝ) ≤ n)]
    linarith
  have hR0 : 0 ≤ R := (norm_nonneg _).trans (hR 0)
  obtain ⟨b, φ, hφ, -, hw⟩ := weak_extract a hR0 hR
  obtain ⟨ℓ, hℓ⟩ := hsub (G b)
  set z0 : L2 ι := (InnerProductSpace.toDual ℝ (L2 ι)).symm (ℓ.comp G)
  have hz0 : ∀ x, inner ℝ z0 x = ℓ (G x) := fun x => by
    simp [z0, InnerProductSpace.toDual_symm_apply]
  have hkey : ∀ n, S b ≤ S (a (φ n)) - inner ℝ (z0 + r) (a (φ n) - b) := by
    intro n
    have h := hℓ (G (a (φ n)))
    rw [← map_sub, ← hz0] at h
    simp only [S, Sfun, inner_add_left, inner_sub_right]
    rw [inner_sub_right] at h
    linarith
  have hlim1 : Tendsto (fun n => S (a (φ n))) atTop (𝓝 m) := by
    have hup : Tendsto (fun n => m + 1 / ((φ n : ℝ) + 1)) atTop (𝓝 m) := by
      have : Tendsto (fun n => 1 / ((φ n : ℝ) + 1)) atTop (𝓝 0) :=
        (tendsto_one_div_add_atTop_nhds_zero_nat).comp hφ.tendsto_atTop
      simpa using this.const_add m
    exact tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds hup (fun n => hm _)
      (fun n => (ha (φ n)).le)
  have hlim2 : Tendsto (fun n => inner ℝ (z0 + r) (a (φ n) - b)) atTop (𝓝 0) := by
    have h := hw (z0 + r)
    have e : ∀ n, inner ℝ (z0 + r) (a (φ n) - b) = inner ℝ (a (φ n)) (z0 + r) - inner ℝ b (z0 + r) := by
      intro n; rw [inner_sub_right, real_inner_comm (a (φ n)), real_inner_comm b]
    simp only [e]
    simpa using h.sub_const (inner ℝ b (z0 + r))
  have hSb : S b ≤ m := by
    have := hlim1.sub hlim2
    rw [sub_zero] at this
    exact ge_of_tendsto' this hkey
  exact ⟨b, fun c => hSb.trans (hm c)⟩

/-- strict midpoint convexity -/
def StrictMid (Φ : Y → ℝ) : Prop :=
  ∀ y z, y ≠ z → Φ ((1 / 2 : ℝ) • (y + z)) < (Φ y + Φ z) / 2

/-- T8 (abstract): at most one minimiser. -/
theorem unique_min (G : L2 ι →L[ℝ] Y) (hG : Function.Injective G) (Φ : Y → ℝ) (r : L2 ι)
    (hs : StrictMid Φ) {u v : L2 ι} (hu : ∀ b, Sfun G Φ r u ≤ Sfun G Φ r b)
    (hv : ∀ b, Sfun G Φ r v ≤ Sfun G Φ r b) : u = v := by
  by_contra hne
  have hGne : G u ≠ G v := fun h => hne (hG h)
  have h1 := hs _ _ hGne
  have hm : G ((1 / 2 : ℝ) • (u + v)) = (1 / 2 : ℝ) • (G u + G v) := by
    rw [map_smul, map_add]
  have hi : inner ℝ r ((1 / 2 : ℝ) • (u + v)) = (inner ℝ r u + inner ℝ r v) / 2 := by
    rw [inner_smul_right, inner_add_right]; ring
  have h2 := hu ((1 / 2 : ℝ) • (u + v))
  have h3 := hu v
  have h4 := hv u
  simp only [Sfun] at h2 h3 h4
  rw [hm, hi] at h2
  linarith

/-- T9 (abstract): THE EULER-LAGRANGE EQUATION of a minimiser (Gateaux derivative zero). -/
theorem EL_of_min (G : L2 ι →L[ℝ] Y) (Φ : Y → ℝ) (r : L2 ι) {a : L2 ι}
    (ha : ∀ b, Sfun G Φ r a ≤ Sfun G Φ r b) (w : L2 ι) {D : ℝ}
    (hD : HasDerivAt (fun t : ℝ => Φ (G a + t • G w)) D 0) : D + inner ℝ r w = 0 := by
  set ψ : ℝ → ℝ := fun t => Sfun G Φ r (a + t • w)
  have hψ : ψ = fun t => Φ (G a + t • G w) + (inner ℝ r a + t * inner ℝ r w) := by
    funext t; simp [ψ, Sfun, map_add, map_smul, inner_add_right, inner_smul_right]
  have hd : HasDerivAt ψ (D + inner ℝ r w) 0 := by
    rw [hψ]
    refine hD.add ?_
    simpa using ((hasDerivAt_id (0:ℝ)).mul_const (inner ℝ r w)).const_add (inner ℝ r a)
  have hmin : IsLocalMin ψ 0 := Filter.Eventually.of_forall fun t => by
    simp only [ψ, zero_smul, add_zero]; exact ha _
  exact hmin.hasDerivAt_eq_zero hd

end Abstract

end SOB1
