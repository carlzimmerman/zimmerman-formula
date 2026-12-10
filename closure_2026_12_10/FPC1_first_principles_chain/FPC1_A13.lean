import FPC1_A1
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Arsinh
import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Topology.Order.IntermediateValue

/-!
# FPC1 addendum A13 (INT) — the background on an interval, with a matter witness

Lane FPC1, addendum A13 (FROZEN_CRITERIA_A13.md). Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.
The cold component is cold dark energy.

A1's `FPC1.EinsteinFRW` asks for a > 0 and Einstein's equation at every real time. A flat universe with positive
matter density has a big bang, so that premise is empty for a universe with matter (I1 below proves it). This file
states the background on an open, preconnected time set I containing 0, re-proves A1's background theorems there, and
builds a dust + Lambda solution on (tb, inf).

* Localisation: ELV1's Christoffel, Ricci, Einstein and Bianchi computations use only the germ of a at y 0, so they
  hold at every point y with y 0 in an open set I on which a is positive and twice differentiable (`pd_congr`).
* I2 `EinsteinFRWOn`; I3 its theorems and `T8BackgroundOn`; I4 `consistentOn_matter`; I5 `EinsteinFRW.toOn`;
  I1 `no_global_matter`.
-/

open Filter Topology Real Set Finset

namespace FPC1A13

open DRV1 ELV1.FRW

/-! ## Localisation of ELV1's FRW computations to a slab y 0 ∈ I -/

/-- the coordinate line through x (direction sigma) stays in the slab {y | y 0 ∈ I} near x sigma -/
theorem eventually_slab {I : Set ℝ} (hI : IsOpen I) {x : Pt} (hx : x 0 ∈ I) (σ : Fin 4) :
    ∀ᶠ s in 𝓝 (x σ), (Function.update x σ s) 0 ∈ I := by
  by_cases hσ : σ = 0
  · subst hσ
    simp only [Function.update_self]
    exact hI.mem_nhds hx
  · exact Filter.Eventually.of_forall fun s => by rw [Function.update_of_ne (Ne.symm hσ)]; exact hx

/-- partial derivatives at a point of the slab depend only on the function on the slab -/
theorem pd_congr {I : Set ℝ} (hI : IsOpen I) {f g : Pt → ℝ} (hfg : ∀ y : Pt, y 0 ∈ I → f y = g y)
    {x : Pt} (hx : x 0 ∈ I) (σ : Fin 4) : pd σ f x = pd σ g x := by
  unfold pd
  apply Filter.EventuallyEq.deriv_eq
  filter_upwards [eventually_slab hI hx σ] with s hs
  exact hfg _ hs

/-- `pd_timeOnly` on the slab -/
theorem pd_timeOnly_on {I : Set ℝ} (hI : IsOpen I) {f : Pt → ℝ} (h : ℝ → ℝ)
    (hf : ∀ y : Pt, y 0 ∈ I → f y = h (y 0)) {x : Pt} (hx : x 0 ∈ I) (σ : Fin 4) :
    pd σ f x = if σ = 0 then deriv h (x 0) else 0 := by
  rw [pd_congr hI (g := fun y => h (y 0)) hf hx σ, pd_timeOnly]

theorem deriv_gT_at {a : ℝ → ℝ} {t A' : ℝ} (hda : HasDerivAt a A' t) (μ ν : Fin 4) :
    deriv (fun s => gT a s μ ν) t = if μ = ν ∧ μ ≠ 0 then 2 * a t * A' else 0 := by
  have hp : HasDerivAt (fun s => a s ^ 2) (2 * a t * A') t :=
    ((hda.mul hda).congr_deriv (by ring)).congr_of_eventuallyEq
      (Filter.Eventually.of_forall fun s => (by ring : a s ^ 2 = a s * a s))
  unfold gT
  by_cases h1 : μ = ν
  · subst h1
    by_cases h2 : μ = 0
    · subst h2; simp
    · simp [h2]; exact hp.deriv
  · simp [h1]

theorem pd_g_at {a : ℝ → ℝ} {x : Pt} {A' : ℝ} (hda : HasDerivAt a A' (x 0)) (σ μ ν : Fin 4) :
    pd σ (fun y => gT a (y 0) μ ν) x =
      if σ = 0 ∧ μ = ν ∧ μ ≠ 0 then 2 * a (x 0) * A' else 0 := by
  rw [pd_timeOnly (fun s => gT a s μ ν) σ x, deriv_gT_at hda]
  by_cases hσ : σ = 0 <;> simp [hσ]

/-- ELV1's `christoffel`, pointwise: needs a > 0 and a' only at the time x 0 -/
theorem christoffel_at {a : ℝ → ℝ} {x : Pt} {A' : ℝ} (ha : 0 < a (x 0)) (hda : HasDerivAt a A' (x 0))
    (l m n : Fin 4) : Chr a x l m n = ChrT (a (x 0)) A' l m n := by
  have hx := ha.ne'
  unfold Chr
  simp only [pd_g_at hda]
  unfold giT ChrT
  fin_cases l <;> fin_cases m <;> fin_cases n <;> simp [Fin.sum_univ_four] <;>
    (try field_simp)

theorem pd_T_time_at {a ρ p : ℝ → ℝ} {R : ℝ} (m : Fin 4) (x : Pt) (hρ : HasDerivAt ρ R (x 0)) :
    pd m (fun y => TT a ρ p (y 0) m 0) x = if m = 0 then R else 0 := by
  rw [pd_timeOnly (fun t => TT a ρ p t m 0) m x]
  by_cases hm : m = 0
  · subst hm; simp only [ite_true, TT00, hρ.deriv]
  · simp only [hm, ite_false]

section OnI

variable {I : Set ℝ} {a a' a'' : ℝ → ℝ} (hI : IsOpen I) (ha : ∀ t ∈ I, 0 < a t)
  (hda : ∀ t ∈ I, HasDerivAt a (a' t) t) (hda' : ∀ t ∈ I, HasDerivAt a' (a'' t) t)
include hI ha hda

theorem pd_Chr_on (hda' : ∀ t ∈ I, HasDerivAt a' (a'' t) t) (σ l m n : Fin 4) {x : Pt} (hx : x 0 ∈ I) :
    pd σ (fun y => Chr a y l m n) x =
      if σ = 0 then dChrT (a (x 0)) (a' (x 0)) (a'' (x 0)) l m n else 0 := by
  rw [pd_timeOnly_on hI (fun t => a t * a' t * c0 l m n + a' t / a t * c1 l m n)
    (fun y hy => by rw [christoffel_at (ha _ hy) (hda _ hy), ChrT_split]) hx σ]
  by_cases hσ : σ = 0
  · simp only [hσ, ite_true]
    have h : HasDerivAt (fun t => a t * a' t * c0 l m n + a' t / a t * c1 l m n)
        ((a' (x 0) * a' (x 0) + a (x 0) * a'' (x 0)) * c0 l m n +
          (a'' (x 0) * a (x 0) - a' (x 0) * a' (x 0)) / a (x 0) ^ 2 * c1 l m n) (x 0) :=
      (((hda _ hx).mul (hda' _ hx)).mul_const (c0 l m n)).add
        (((hda' _ hx).div (hda _ hx) (ha _ hx).ne').mul_const (c1 l m n))
    rw [h.deriv]; unfold dChrT; ring
  · simp only [hσ, ite_false]

include hda' in
/-- ELV1's `ricci` on the slab -/
theorem ricci_on {x : Pt} (hx : x 0 ∈ I) (m n : Fin 4) :
    Ric a x m n = RicT (a (x 0)) (a' (x 0)) (a'' (x 0)) m n := by
  have hx' := (ha _ hx).ne'
  unfold Ric
  simp only [pd_Chr_on hI ha hda hda' _ _ _ _ hx]
  simp only [christoffel_at (ha _ hx) (hda _ hx), ChrT_split]
  fin_cases m <;> fin_cases n <;> simp [Fin.sum_univ_four, RicT, dChrT, c0, c1] <;> field_simp <;> ring

include hda' in
/-- ELV1's `einstein` on the slab: G^{mu nu} at y with y 0 ∈ I is the FRW table -/
theorem einstein_on {x : Pt} (hx : x 0 ∈ I) (μ ν : Fin 4) :
    Gup a x μ ν = GT (a (x 0)) (a' (x 0)) (a'' (x 0)) μ ν := by
  have hx' := (ha _ hx).ne'
  unfold Gup Rs
  simp only [ricci_on hI ha hda hda' hx]
  fin_cases μ <;> fin_cases ν <;> simp [Fin.sum_univ_four, GT, RicT, giT, gT] <;> field_simp <;> ring

include hda' in
theorem pd_Gup_on (m ν : Fin 4) {x : Pt} (hx : x 0 ∈ I) :
    pd m (fun y => Gup a y m ν) x =
      if m = 0 ∧ ν = 0 then
        3 * ((a'' (x 0) * a' (x 0) + a' (x 0) * a'' (x 0)) * (a (x 0) * a (x 0))
          - a' (x 0) * a' (x 0) * (a' (x 0) * a (x 0) + a (x 0) * a' (x 0))) / (a (x 0) * a (x 0)) ^ 2
      else 0 := by
  rw [pd_timeOnly_on hI (fun t => GT (a t) (a' t) (a'' t) m ν)
    (fun y hy => einstein_on hI ha hda hda' hy m ν) hx m]
  by_cases hm : m = 0
  · subst hm
    by_cases hν : ν = 0
    · subst hν
      have e : (fun t => GT (a t) (a' t) (a'' t) 0 0) = fun t => 3 * (a' t * a' t) / (a t * a t) := by
        funext t; simp [GT]
      have h : HasDerivAt (fun t => 3 * (a' t * a' t) / (a t * a t))
          ((3 * (a'' (x 0) * a' (x 0) + a' (x 0) * a'' (x 0)) * (a (x 0) * a (x 0)) -
            3 * (a' (x 0) * a' (x 0)) * (a' (x 0) * a (x 0) + a (x 0) * a' (x 0))) /
            (a (x 0) * a (x 0)) ^ 2) (x 0) :=
        (((hda' _ hx).mul (hda' _ hx)).const_mul 3).div ((hda _ hx).mul (hda _ hx))
          (mul_ne_zero (ha _ hx).ne' (ha _ hx).ne')
      rw [e, h.deriv]
      simp only [ite_true, and_self]
      ring
    · have e : (fun t => GT (a t) (a' t) (a'' t) 0 ν) = fun _ => 0 := by
        funext t; simp [GT, Ne.symm hν]
      simp [hν, e]
  · simp [hm]

set_option linter.unnecessarySeqFocus false in
include hda' in
/-- ELV1's contracted Bianchi identity on the slab -/
theorem bianchi_on {x : Pt} (hx : x 0 ∈ I) (ν : Fin 4) : divF a (fun y => Gup a y) x ν = 0 := by
  have hx' := (ha _ hx).ne'
  unfold divF
  simp only [pd_Gup_on hI ha hda hda' _ _ hx]
  simp only [einstein_on hI ha hda hda' hx, christoffel_at (ha _ hx) (hda _ hx)]
  fin_cases ν <;> simp [Fin.sum_univ_four, GT, ChrT] <;> field_simp <;> ring

include hda' in
/-- ELV1's `conservation_of_einstein` on the slab -/
theorem conservation_of_einstein_on {ρ p : ℝ → ℝ} {k : ℝ} (hk : k ≠ 0)
    (hE : ∀ y : Pt, y 0 ∈ I → ∀ μ ν, Gup a y μ ν = k * TT a ρ p (y 0) μ ν) {x : Pt} (hx : x 0 ∈ I)
    (ν : Fin 4) : divT a ρ p x ν = 0 := by
  have h := bianchi_on hI ha hda hda' hx ν
  have hpd : ∀ m, pd m (fun y => Gup a y m ν) x = pd m (fun y => k * TT a ρ p (y 0) m ν) x :=
    fun m => pd_congr hI (fun y hy => hE y hy m ν) hx m
  have hpt : ∀ l n', Gup a x l n' = k * TT a ρ p (x 0) l n' := hE x hx
  have e : divF a (fun y => Gup a y) x ν = k * divT a ρ p x ν := by
    rw [divT_eq_divF, ← divF_const_mul]
    simp only [divF, hpd, hpt]
  rw [e] at h
  exact (mul_eq_zero.mp h).resolve_left hk

omit hI in
/-- ELV1's `conservation_iff` on the slab -/
theorem conservation_on {ρ ρ' p : ℝ → ℝ} (hρ : ∀ t ∈ I, HasDerivAt ρ (ρ' t) t) :
    (∀ x : Pt, x 0 ∈ I → ∀ ν, divT a ρ p x ν = 0) ↔
      ∀ t ∈ I, ρ' t + 3 * (a' t / a t) * (ρ t + p t) = 0 := by
  have dtime : ∀ x : Pt, x 0 ∈ I →
      divT a ρ p x 0 = ρ' (x 0) + 3 * (a' (x 0) / a (x 0)) * (ρ (x 0) + p (x 0)) := by
    intro x hx
    have hx' := (ha _ hx).ne'
    unfold divT
    simp only [christoffel_at (ha _ hx) (hda _ hx), pd_T_time_at _ x (hρ _ hx)]
    simp [Fin.sum_univ_four, ChrT, TT, u, giT]
    field_simp
    ring
  have dspace : ∀ x : Pt, x 0 ∈ I → ∀ ν : Fin 4, ν ≠ 0 → divT a ρ p x ν = 0 := by
    intro x hx ν hν
    have hx' := (ha _ hx).ne'
    unfold divT
    simp only [christoffel_at (ha _ hx) (hda _ hx), pd_T_space a ρ p hν]
    fin_cases ν
    · exact absurd rfl hν
    all_goals simp [Fin.sum_univ_four, ChrT, TT, u, giT]
  constructor
  · intro h t ht
    have := h (fun _ => t) ht 0
    rwa [dtime _ ht] at this
  · intro h x hx ν
    by_cases hν : ν = 0
    · subst hν; rw [dtime x hx]; exact h (x 0) hx
    · exact dspace x hx ν hν

end OnI

/-- a function with zero derivative on an open preconnected set is constant there -/
theorem const_on {I : Set ℝ} (hI : IsOpen I) (hc : IsPreconnected I) {f f' : ℝ → ℝ}
    (hd : ∀ t ∈ I, HasDerivAt f (f' t) t) (h0 : ∀ t ∈ I, f' t = 0) {t s : ℝ} (ht : t ∈ I) (hs : s ∈ I) :
    f t = f s :=
  hI.is_const_of_deriv_eq_zero hc (fun x hx => (hd x hx).differentiableAt.differentiableWithinAt)
    (fun x hx => by simp only [Pi.zero_apply]; rw [(hd x hx).deriv]; exact h0 x hx) ht hs

/-! ## I2: the background on an open, preconnected time set I containing 0 -/

/-- I2: A FLAT FRW SOLUTION OF EINSTEIN'S EQUATION ON A TIME SET I. The fields of A1's `FPC1.EinsteinFRW`, with every
    `∀ t` restricted to `t ∈ I` and Einstein's equation and the separate conservation of the non-Lambda sector at
    every point y with `y 0 ∈ I`; I is open, preconnected and contains 0. Outside I the functions are unconstrained.
    POSTULATES as in A1: `efe` (Einstein's equation with this content), `matter_conserved` (covariant P9);
    `a_zero` is a normalisation. -/
structure EinsteinFRWOn (I : Set ℝ) (G H0 X : ℝ) where
  a : ℝ → ℝ
  a' : ℝ → ℝ
  a'' : ℝ → ℝ
  /-- the baryon density -/
  n : ℝ → ℝ
  n' : ℝ → ℝ
  /-- the Lambda density (a function of time a priori; constancy on I is a theorem) -/
  ρL : ℝ → ℝ
  ρL' : ℝ → ℝ
  G_pos : 0 < G
  X_nonneg : 0 ≤ X
  I_open : IsOpen I
  I_conn : IsPreconnected I
  zero_mem : (0 : ℝ) ∈ I
  a_pos : ∀ t ∈ I, 0 < a t
  da : ∀ t ∈ I, HasDerivAt a (a' t) t
  da' : ∀ t ∈ I, HasDerivAt a' (a'' t) t
  dn : ∀ t ∈ I, HasDerivAt n (n' t) t
  dρL : ∀ t ∈ I, HasDerivAt ρL (ρL' t) t
  /-- POSTULATE (Einstein's equation on flat FRW, ELV1's form, at every point of the slab y 0 ∈ I) -/
  efe : ∀ y : Pt, y 0 ∈ I → ∀ μ ν, Gup a y μ ν =
    (8 * π * G) * TT a (fun t => ρL t + (n t + X * n t)) (fun t => -ρL t + 0) (y 0) μ ν
  /-- POSTULATE (separate conservation of the non-Lambda sector on the slab; covariant P9) -/
  matter_conserved : ∀ x : Pt, x 0 ∈ I → ∀ ν, divT a (fun t => n t + X * n t) (fun _ => 0) x ν = 0
  /-- normalisation a(0) = 1 -/
  a_zero : a 0 = 1

namespace EinsteinFRWOn

open FPC1

variable {I : Set ℝ} {G H0 X : ℝ} (E : EinsteinFRWOn I G H0 X)

/-! ## I3: A1's background theorems on I -/

/-- the non-Lambda density (1 + X) n has derivative (1 + X) n' on I -/
theorem dm (t : ℝ) (ht : t ∈ I) : HasDerivAt (fun t => E.n t + X * E.n t) (E.n' t + X * E.n' t) t :=
  (E.dn t ht).add ((E.dn t ht).const_mul X)

include E in
theorem k_ne : (8 * π * G) ≠ 0 := by have := E.G_pos; have := Real.pi_pos; positivity


/-- I3: rho_L has zero derivative on I (Einstein's equation, the Bianchi identity on the slab, and the separate
    conservation of the rest) -/
theorem rhoL_deriv_zero (t : ℝ) (ht : t ∈ I) : E.ρL' t = 0 := by
  have htot := (conservation_on (ρ := fun t => E.ρL t + (E.n t + X * E.n t))
    (ρ' := fun t => E.ρL' t + (E.n' t + X * E.n' t)) (p := fun t => -E.ρL t + 0)
    E.a_pos E.da (fun t ht => (E.dρL t ht).add (E.dm t ht))).mp
    (fun x hx ν => conservation_of_einstein_on E.I_open E.a_pos E.da E.da' E.k_ne E.efe hx ν) t ht
  have hmat := (conservation_on E.a_pos E.da E.dm).mp E.matter_conserved t ht
  linear_combination htot - hmat

/-- I3: P8 ON I. rho_L t = rho_L 0 for every t ∈ I (zero derivative on a connected open set) -/
theorem rhoL_const (t : ℝ) (ht : t ∈ I) : E.ρL t = E.ρL 0 :=
  const_on E.I_open E.I_conn E.dρL E.rhoL_deriv_zero ht E.zero_mem

/-- I3: P9's ODE on I, n' = -3 (a'/a) n -/
theorem conserved (t : ℝ) (ht : t ∈ I) : E.n' t = -3 * (E.a' t / E.a t) * E.n t := by
  have h := (conservation_on E.a_pos E.da E.dm).mp E.matter_conserved t ht
  have hX : 0 < 1 + X := by linarith [E.X_nonneg]
  have h2 : (1 + X) * (E.n' t + 3 * (E.a' t / E.a t) * E.n t) = 0 := by linear_combination h
  rcases mul_eq_zero.1 h2 with h3 | h3
  · linarith
  · linarith

/-- I3: P10 ON I. (a'/a)^2 = (8 pi G/3)(n + X n + rho_L), from the 00 component of Einstein's equation -/
theorem friedmann (t : ℝ) (ht : t ∈ I) :
    (E.a' t / E.a t) ^ 2 = 8 * π * G / 3 * (E.n t + X * E.n t + E.ρL t) := by
  have h := E.efe (fun _ => t) ht 0 0
  rw [einstein_on E.I_open E.a_pos E.da E.da' (x := fun _ => t) ht] at h
  have h00 : TT E.a (fun t => E.ρL t + (E.n t + X * E.n t)) (fun t => -E.ρL t + 0) t 0 0
      = E.ρL t + (E.n t + X * E.n t) := congrFun (TT00 _ _ _) t
  simp only [GT, ite_true] at h
  rw [h00] at h
  have hx := (E.a_pos t ht).ne'
  rw [div_pow]
  field_simp
  field_simp at h
  linarith

/-- I3: the dust law on I, n t = n 0 / a t^3 -/
theorem dust (t : ℝ) (ht : t ∈ I) : E.n t = E.n 0 / E.a t ^ 3 := by
  have hd : ∀ s ∈ I, HasDerivAt (fun s => E.n s * (E.a s * (E.a s * E.a s)))
      (E.n' s * (E.a s * (E.a s * E.a s)) + E.n s * (E.a' s * (E.a s * E.a s)
        + E.a s * (E.a' s * E.a s + E.a s * E.a' s))) s :=
    fun s hs => (E.dn s hs).mul ((E.da s hs).mul ((E.da s hs).mul (E.da s hs)))
  have h0 : ∀ s ∈ I, E.n' s * (E.a s * (E.a s * E.a s)) + E.n s * (E.a' s * (E.a s * E.a s)
        + E.a s * (E.a' s * E.a s + E.a s * E.a' s)) = 0 := by
    intro s hs
    rw [E.conserved s hs]
    have := (E.a_pos s hs).ne'
    field_simp
    ring
  have hc := const_on E.I_open E.I_conn hd h0 ht E.zero_mem
  simp only [E.a_zero, mul_one] at hc
  have := E.a_pos t ht
  field_simp
  linear_combination hc

/-- I3: the expansion with share (1 + X) Omega_b on I (DRV1's `friedmann_share`) -/
theorem expansion (hH0 : 0 < H0) (t : ℝ) (ht : t ∈ I) :
    (E.a' t / E.a t) ^ 2 / H0 ^ 2 =
      (1 + X) * (E.n 0 / rhoCrit G H0) / E.a t ^ 3 + E.ρL 0 / rhoCrit G H0 := by
  have hF := E.friedmann t ht
  rw [E.dust t ht, E.rhoL_const t ht] at hF
  exact friedmann_share E.G_pos hH0 (E.a_pos t ht) hF

/-- I3: a0 = kappa c sqrt(G rho_L(t)) is the same at every t ∈ I -/
theorem a0_const (κ c : ℝ) (t : ℝ) (ht : t ∈ I) : a0tie κ c G (E.ρL t) = a0tie κ c G (E.ρL 0) := by
  rw [E.rhoL_const t ht]

/-- I3: rho_crit(H(t)) is the total density n + X n + rho_L on I -/
theorem rhoCrit_total (t : ℝ) (ht : t ∈ I) :
    rhoCrit G (E.a' t / E.a t) = E.n t + X * E.n t + E.ρL 0 := by
  have hG := E.G_pos
  have hpi := Real.pi_pos
  unfold rhoCrit
  rw [E.friedmann t ht, E.rhoL_const t ht]
  field_simp

end EinsteinFRWOn

/-- I3: the background conjuncts of `FPC1_CLOSED.T8Holds` (the (E), (A0) blocks) and the two background lines of
    `FPC1.T6Holds` ((8) dust, (9) expansion), each stated `∀ t ∈ I`, with H(t) = a'(t)/a(t) and the constant
    rho_L read as rho_L(0) -/
def T8BackgroundOn (FP : FPC1.FirstPrinciples) {I : Set ℝ} (E : EinsteinFRWOn I FP.G FP.H0 FP.X) : Prop :=
    (∀ t ∈ I, E.n t = E.n 0 / E.a t ^ 3) ∧
    (∀ t ∈ I, (E.a' t / E.a t) ^ 2 / FP.H0 ^ 2 =
      (1 + FP.X) * (E.n 0 / rhoCrit FP.G FP.H0) / E.a t ^ 3 + E.ρL 0 / rhoCrit FP.G FP.H0) ∧
    (∀ t ∈ I, (E.a' t / E.a t) ^ 2 = 8 * π * FP.G / 3 * (E.n t + FP.X * E.n t + E.ρL t)) ∧
    (∀ t ∈ I, E.ρL' t = 0 ∧ E.ρL t = E.ρL 0) ∧
    (∀ t ∈ I, a0tie (1 / 2) FP.c FP.G (E.ρL t) = a0tie (1 / 2) FP.c FP.G (E.ρL 0)) ∧
    (FP.footing = Footing.canonical → E.ρL 0 = FP.ΩΛ * rhoCrit FP.G FP.H0 →
      ∀ t ∈ I, FP.a0 = a0tie (1 / 2) FP.c FP.G (E.ρL t)) ∧
    (∀ t ∈ I, rhoCrit FP.G (E.a' t / E.a t) = E.n t + FP.X * E.n t + E.ρL 0)

/-- I3: THE BACKGROUND BLOCK ON I, proved from `EinsteinFRWOn` -/
theorem T8_background_on (FP : FPC1.FirstPrinciples) {I : Set ℝ} (E : EinsteinFRWOn I FP.G FP.H0 FP.X) :
    T8BackgroundOn FP E := by
  refine ⟨E.dust, E.expansion FP.hH0, E.friedmann, fun t ht => ⟨E.rhoL_deriv_zero t ht, E.rhoL_const t ht⟩,
    E.a0_const (1 / 2) FP.c, fun hf h0 t ht => ?_, E.rhoCrit_total⟩
  rw [FP.a0_eq, hf]
  simp only [FormB.a0, FPC1.FirstPrinciples.toFormB]
  rw [E.rhoL_const t ht, h0]

/-! ## I5: every global solution is a solution on Set.univ -/

/-- I5: A1's global `EinsteinFRW` restricts to `EinsteinFRWOn Set.univ` with the same functions -/
def ofGlobal {G H0 X : ℝ} (E : FPC1.EinsteinFRW G H0 X) : EinsteinFRWOn univ G H0 X where
  a := E.a
  a' := E.a'
  a'' := E.a''
  n := E.n
  n' := E.n'
  ρL := E.ρL
  ρL' := E.ρL'
  G_pos := E.G_pos
  X_nonneg := E.X_nonneg
  I_open := isOpen_univ
  I_conn := isPreconnected_univ
  zero_mem := mem_univ 0
  a_pos := fun t _ => E.a_pos t
  da := fun t _ => E.da t
  da' := fun t _ => E.da' t
  dn := fun t _ => E.dn t
  dρL := fun t _ => E.dρL t
  efe := fun y _ => E.efe y
  matter_conserved := fun x _ => E.matter_conserved x
  a_zero := E.a_zero

/-- I5: on Set.univ the interval block holds for every global solution (nothing proved before is lost) -/
theorem T8_background_ofGlobal (FP : FPC1.FirstPrinciples) (E : FPC1.EinsteinFRW FP.G FP.H0 FP.X) :
    T8BackgroundOn FP (ofGlobal E) :=
  T8_background_on FP (ofGlobal E)

/-! ## I4: a dust + Lambda solution on (tb, inf) -/

section Witness

variable (G X ρ m : ℝ)

/-- M = (1 + X) m, the non-Lambda density today -/
noncomputable def Mw : ℝ := (1 + X) * m
/-- beta = sqrt(6 pi G rho) -/
noncomputable def βw : ℝ := Real.sqrt (6 * π * G * ρ)
/-- the big-bang time tb = -arsinh(sqrt(rho/M))/beta, chosen so that a(0) = 1 -/
noncomputable def tbw : ℝ := -Real.arsinh (Real.sqrt (ρ / Mw X m)) / βw G ρ
noncomputable def Sw (t : ℝ) : ℝ := Real.sinh (βw G ρ * (t - tbw G X ρ m))
noncomputable def Kw (t : ℝ) : ℝ := Real.cosh (βw G ρ * (t - tbw G X ρ m))
/-- a(t) = ((M/rho) sinh^2(beta (t - tb)))^(1/3), i.e. a^3 = (M/rho) sinh^2(beta (t - tb)) -/
noncomputable def aw (t : ℝ) : ℝ := (Mw X m / ρ * Sw G X ρ m t ^ 2) ^ (1 / 3 : ℝ)
noncomputable def aw' (t : ℝ) : ℝ := 2 / 3 * βw G ρ * aw G X ρ m t * Kw G X ρ m t / Sw G X ρ m t
noncomputable def aw'' (t : ℝ) : ℝ :=
  2 / 3 * βw G ρ ^ 2 * aw G X ρ m t * (2 / 3 * Kw G X ρ m t ^ 2 - 1) / Sw G X ρ m t ^ 2
/-- the baryon density m / a^3 -/
noncomputable def nw (t : ℝ) : ℝ := m / aw G X ρ m t ^ 3
noncomputable def nw' (t : ℝ) : ℝ := -3 * (aw' G X ρ m t / aw G X ρ m t) * nw G X ρ m t

variable {G X ρ m} (hG : 0 < G) (hX : 0 ≤ X) (hρ : 0 < ρ) (hm : 0 < m)
include hG hX hρ hm

omit hG hρ in
theorem Mw_pos : 0 < Mw X m := by unfold Mw; exact mul_pos (by linarith) hm

omit hX hm in
theorem βw_pos : 0 < βw G ρ := by unfold βw; have := Real.pi_pos; positivity

omit hX hm in
theorem βw_sq : βw G ρ ^ 2 = 6 * π * G * ρ := by
  unfold βw; have := Real.pi_pos; rw [Real.sq_sqrt]; positivity

theorem tbw_neg : tbw G X ρ m < 0 := by
  unfold tbw
  have hb := βw_pos hG hρ
  have hM := Mw_pos hX hm
  have : 0 < Real.arsinh (Real.sqrt (ρ / Mw X m)) := by
    rw [Real.arsinh_pos_iff]; positivity
  have : 0 < Real.arsinh (Real.sqrt (ρ / Mw X m)) / βw G ρ := div_pos this hb
  rw [neg_div]; linarith

omit hX hm in
theorem Sw_pos {t : ℝ} (ht : tbw G X ρ m < t) : 0 < Sw G X ρ m t := by
  unfold Sw
  rw [Real.sinh_pos_iff]
  exact mul_pos (βw_pos hG hρ) (by linarith)

omit hG hX hρ hm in
theorem hasDerivAt_Sw (t : ℝ) : HasDerivAt (Sw G X ρ m) (Kw G X ρ m t * βw G ρ) t := by
  have h := (((hasDerivAt_id t).sub_const (tbw G X ρ m)).const_mul (βw G ρ)).sinh
  show HasDerivAt (fun x => Real.sinh (βw G ρ * (x - tbw G X ρ m))) _ t
  simpa [Kw] using h

omit hG hX hρ hm in
theorem hasDerivAt_Kw (t : ℝ) : HasDerivAt (Kw G X ρ m) (Sw G X ρ m t * βw G ρ) t := by
  have h := (((hasDerivAt_id t).sub_const (tbw G X ρ m)).const_mul (βw G ρ)).cosh
  show HasDerivAt (fun x => Real.cosh (βw G ρ * (x - tbw G X ρ m))) _ t
  simpa [Sw] using h

omit hG hX hρ hm in
theorem Kw_sq (t : ℝ) : Kw G X ρ m t ^ 2 = Sw G X ρ m t ^ 2 + 1 := by
  unfold Kw Sw; exact Real.cosh_sq _

omit hG in
theorem aw_cube (t : ℝ) : aw G X ρ m t ^ 3 = Mw X m / ρ * Sw G X ρ m t ^ 2 := by
  have hM := Mw_pos hX hm
  unfold aw
  rw [← Real.rpow_natCast, ← Real.rpow_mul (by positivity)]
  norm_num

theorem aw_pos {t : ℝ} (ht : tbw G X ρ m < t) : 0 < aw G X ρ m t := by
  have hM := Mw_pos hX hm
  have hS := Sw_pos hG hρ ht
  unfold aw; positivity

theorem aw_zero : aw G X ρ m 0 = 1 := by
  have hM := Mw_pos hX hm
  have hb := (βw_pos hG hρ).ne'
  have hS : Sw G X ρ m 0 = Real.sqrt (ρ / Mw X m) := by
    unfold Sw tbw
    rw [show βw G ρ * (0 - -Real.arsinh (Real.sqrt (ρ / Mw X m)) / βw G ρ)
      = Real.arsinh (Real.sqrt (ρ / Mw X m)) by field_simp; ring]
    exact Real.sinh_arsinh _
  unfold aw
  rw [hS, Real.sq_sqrt (by positivity)]
  rw [show Mw X m / ρ * (ρ / Mw X m) = 1 by field_simp]
  exact Real.one_rpow _

omit hG hX hρ hm in
theorem hasDerivAt_base (t : ℝ) : HasDerivAt (fun t => Mw X m / ρ * Sw G X ρ m t ^ 2)
      (Mw X m / ρ * (2 * Sw G X ρ m t * (Kw G X ρ m t * βw G ρ))) t := by
    have h0 := ((hasDerivAt_Sw (G := G) (X := X) (ρ := ρ) (m := m) t).mul
      (hasDerivAt_Sw (G := G) (X := X) (ρ := ρ) (m := m) t)).const_mul (Mw X m / ρ)
    refine (h0.congr_deriv (by ring)).congr_of_eventuallyEq (Filter.Eventually.of_forall fun s => ?_)
    (try simp only [Pi.mul_apply]); ring

theorem hasDerivAt_aw {t : ℝ} (ht : tbw G X ρ m < t) :
    HasDerivAt (aw G X ρ m) (aw' G X ρ m t) t := by
  have hM := Mw_pos hX hm
  have hS := Sw_pos hG hρ ht
  have hf := hasDerivAt_base (G := G) (X := X) (ρ := ρ) (m := m) t
  have hne : Mw X m / ρ * Sw G X ρ m t ^ 2 ≠ 0 := by positivity
  have h := hf.rpow_const (p := (1 / 3 : ℝ)) (Or.inl hne)
  have hr : (Mw X m / ρ * Sw G X ρ m t ^ 2) ^ ((1 / 3 : ℝ) - 1)
      = aw G X ρ m t / (Mw X m / ρ * Sw G X ρ m t ^ 2) := by
    unfold aw; rw [Real.rpow_sub_one hne]
  rw [hr] at h
  refine h.congr_deriv ?_
  unfold aw'
  field_simp

theorem hasDerivAt_aw' {t : ℝ} (ht : tbw G X ρ m < t) :
    HasDerivAt (aw' G X ρ m) (aw'' G X ρ m t) t := by
  have hS := Sw_pos hG hρ ht
  have ha := aw_pos hG hX hρ hm ht
  have h := ((((hasDerivAt_aw hG hX hρ hm ht).const_mul (2 / 3 * βw G ρ)).mul
    (hasDerivAt_Kw (G := G) (X := X) (ρ := ρ) (m := m) t)).div
    (hasDerivAt_Sw (G := G) (X := X) (ρ := ρ) (m := m) t) hS.ne')
  have hK := Kw_sq (G := G) (X := X) (ρ := ρ) (m := m) t
  simp only [Pi.mul_apply] at h
  refine h.congr_deriv ?_
  unfold aw' aw''
  field_simp
  linear_combination (-3 * βw G ρ ^ 2) * hK

theorem hasDerivAt_nw {t : ℝ} (ht : tbw G X ρ m < t) :
    HasDerivAt (nw G X ρ m) (nw' G X ρ m t) t := by
  have hM := Mw_pos hX hm
  have hS := Sw_pos hG hρ ht
  have ha := aw_pos hG hX hρ hm ht
  have hfun : nw G X ρ m = fun t => m / (Mw X m / ρ * Sw G X ρ m t ^ 2) := by
    funext s; unfold nw; rw [aw_cube hX hρ hm]
  have hne : Mw X m / ρ * Sw G X ρ m t ^ 2 ≠ 0 := by positivity
  have h := (hasDerivAt_const t m).div (hasDerivAt_base (G := G) (X := X) (ρ := ρ) (m := m) t) hne
  rw [hfun]
  refine h.congr_deriv ?_
  unfold nw' nw aw'
  rw [aw_cube hX hρ hm]
  field_simp
  ring

/-- the 00 component's content for the witness: 3 (a'/a)^2 = 8 pi G (rho + (1 + X) n) -/
theorem friedmann_w {t : ℝ} (ht : tbw G X ρ m < t) :
    3 * (aw' G X ρ m t * aw' G X ρ m t) / (aw G X ρ m t * aw G X ρ m t)
      = 8 * π * G * (ρ + (nw G X ρ m t + X * nw G X ρ m t)) := by
  have hM := Mw_pos hX hm
  have hS := Sw_pos hG hρ ht
  have ha := aw_pos hG hX hρ hm ht
  have hK := Kw_sq (G := G) (X := X) (ρ := ρ) (m := m) t
  have hb := βw_sq hG hρ
  unfold aw' nw
  rw [aw_cube hX hρ hm]
  unfold Mw
  have h1 : 0 < 1 + X := by linarith
  field_simp
  linear_combination (24 * π * G * ρ) * hK + (4 * Kw G X ρ m t ^ 2) * hb

/-- the ii components' content for the witness: 2 a''/a + (a'/a)^2 = 8 pi G rho -/
theorem accel_w {t : ℝ} (ht : tbw G X ρ m < t) :
    2 * aw'' G X ρ m t / aw G X ρ m t + aw' G X ρ m t ^ 2 / aw G X ρ m t ^ 2 = 8 * π * G * ρ := by
  have hS := Sw_pos hG hρ ht
  have ha := aw_pos hG hX hρ hm ht
  have hK := Kw_sq (G := G) (X := X) (ρ := ρ) (m := m) t
  have hb := βw_sq hG hρ
  unfold aw' aw''
  field_simp
  linear_combination (12 * βw G ρ ^ 2) * hK + (12 * Sw G X ρ m t ^ 2) * hb

/-- I4: the witness as an `EinsteinFRWOn (Ioi tb)`: baryons m/a^3, cold dark energy X m/a^3, Lambda density rho -/
noncomputable def witness (H0 : ℝ) : EinsteinFRWOn (Ioi (tbw G X ρ m)) G H0 X where
  a := aw G X ρ m
  a' := aw' G X ρ m
  a'' := aw'' G X ρ m
  n := nw G X ρ m
  n' := nw' G X ρ m
  ρL := fun _ => ρ
  ρL' := fun _ => 0
  G_pos := hG
  X_nonneg := hX
  I_open := isOpen_Ioi
  I_conn := isPreconnected_Ioi
  zero_mem := tbw_neg hG hX hρ hm
  a_pos := fun _ ht => aw_pos hG hX hρ hm ht
  da := fun _ ht => hasDerivAt_aw hG hX hρ hm ht
  da' := fun _ ht => hasDerivAt_aw' hG hX hρ hm ht
  dn := fun _ ht => hasDerivAt_nw hG hX hρ hm ht
  dρL := fun t _ => hasDerivAt_const t ρ
  efe := by
    intro y hy μ ν
    rw [einstein_on isOpen_Ioi (fun _ ht => aw_pos hG hX hρ hm ht) (fun _ ht => hasDerivAt_aw hG hX hρ hm ht)
      (fun _ ht => hasDerivAt_aw' hG hX hρ hm ht) hy]
    have h00 := friedmann_w hG hX hρ hm hy
    have hii := accel_w hG hX hρ hm hy
    have hii' : aw' G X ρ m (y 0) ^ 2 / aw G X ρ m (y 0) ^ 2 + 2 * aw'' G X ρ m (y 0) / aw G X ρ m (y 0)
        = 8 * π * G * ρ := by linarith
    fin_cases μ <;> fin_cases ν <;> simp [GT, TT, u, giT]
    · rw [h00]; ring
    all_goals (rw [← neg_add, hii']; ring)
  matter_conserved := by
    refine (conservation_on (fun _ ht => aw_pos hG hX hρ hm ht) (fun _ ht => hasDerivAt_aw hG hX hρ hm ht)
      (fun t ht => (hasDerivAt_nw hG hX hρ hm ht).add ((hasDerivAt_nw hG hX hρ hm ht).const_mul X))).mpr ?_
    intro t ht
    unfold nw'
    simp only [Pi.add_apply]
    ring
  a_zero := aw_zero hG hX hρ hm

end Witness

/-- I4: A SOLUTION WITH MATTER. For G > 0, X >= 0, a Lambda density rho > 0 and a baryon density today m > 0 there
    is a big-bang time tb < 0 and a flat FRW solution of Einstein's equation on (tb, inf) with n(0) = m,
    rho_L(0) = rho, positive matter density at every t > tb, and a^3 = ((1 + X) m/rho) sinh^2(sqrt(6 pi G rho)(t - tb)) -/
theorem consistentOn_matter {G H0 X ρ m : ℝ} (hG : 0 < G) (hX : 0 ≤ X) (hρ : 0 < ρ) (hm : 0 < m) :
    ∃ tb : ℝ, tb < 0 ∧ ∃ E : EinsteinFRWOn (Ioi tb) G H0 X, E.n 0 = m ∧ E.ρL 0 = ρ ∧
      (∀ t ∈ Ioi tb, 0 < E.n t) ∧
      (∀ t ∈ Ioi tb, E.a t ^ 3 = (1 + X) * m / ρ * Real.sinh (Real.sqrt (6 * π * G * ρ) * (t - tb)) ^ 2) := by
  refine ⟨tbw G X ρ m, tbw_neg hG hX hρ hm, witness hG hX hρ hm H0, ?_, rfl, fun t ht => ?_, fun t _ => ?_⟩
  · show m / aw G X ρ m 0 ^ 3 = m
    rw [aw_zero hG hX hρ hm]; simp
  · show 0 < m / aw G X ρ m t ^ 3
    have := aw_pos hG hX hρ hm ht; positivity
  · show aw G X ρ m t ^ 3 = _
    rw [aw_cube hX hρ hm]; rfl

/-- I4, closed form of the witness (for a clock on it): for t > tb the named witness `witness` has
    a(t)^3 = (M/rho) sinh^2(beta (t - tb)), M = (1 + X) m = `Mw X m`, beta = `βw G ρ`, tb = `tbw G X ρ m` -/
theorem witness_a_cube {G H0 X ρ m : ℝ} (hG : 0 < G) (hX : 0 ≤ X) (hρ : 0 < ρ) (hm : 0 < m) {t : ℝ}
    (_ht : tbw G X ρ m < t) :
    (witness hG hX hρ hm H0).a t ^ 3 = Mw X m / ρ * Real.sinh (βw G ρ * (t - tbw G X ρ m)) ^ 2 :=
  aw_cube hX hρ hm t

/-- I4, closed form: sinh(beta (t - tb)) > 0 for t > tb -/
theorem witness_sinh_pos {G X ρ m : ℝ} (hG : 0 < G) (hρ : 0 < ρ) {t : ℝ} (ht : tbw G X ρ m < t) :
    0 < Real.sinh (βw G ρ * (t - tbw G X ρ m)) :=
  Sw_pos hG hρ ht

/-- I4, closed form: the witness's fields are the named functions, a(0) = 1, n(0) = m, rho_L = rho -/
theorem witness_fields {G H0 X ρ m : ℝ} (hG : 0 < G) (hX : 0 ≤ X) (hρ : 0 < ρ) (hm : 0 < m) :
    (witness hG hX hρ hm H0).a = aw G X ρ m ∧ (witness hG hX hρ hm H0).n = nw G X ρ m ∧
      (witness hG hX hρ hm H0).ρL = (fun _ => ρ) ∧ (witness hG hX hρ hm H0).a 0 = 1 ∧
      (witness hG hX hρ hm H0).n 0 = m := by
  refine ⟨rfl, rfl, rfl, aw_zero hG hX hρ hm, ?_⟩
  show m / aw G X ρ m 0 ^ 3 = m
  rw [aw_zero hG hX hρ hm]; simp

/-- I4 with the first principles: on each FirstPrinciples (X = 5.41 >= 0) and for every rho > 0, m > 0 there is an
    interval background with matter on which the whole background block `T8BackgroundOn` holds -/
theorem T8_background_matter (FP : FPC1.FirstPrinciples) {ρ m : ℝ} (hρ : 0 < ρ) (hm : 0 < m) :
    ∃ tb : ℝ, tb < 0 ∧ ∃ E : EinsteinFRWOn (Ioi tb) FP.G FP.H0 FP.X, E.n 0 = m ∧ E.ρL 0 = ρ ∧
      T8BackgroundOn FP E := by
  obtain ⟨tb, htb, E, hn, hL, -, -⟩ :=
    consistentOn_matter (H0 := FP.H0) (X := FP.X) FP.hG (by rw [FP.X_measured]; norm_num) hρ hm
  exact ⟨tb, htb, E, hn, hL, T8_background_on FP E⟩

/-! ## I1: the defect — a global solution has no positive matter density -/

/-- a positive function whose derivative is >= c > 0 on a left half-line reaches 0: impossible -/
theorem no_pos_left {a a' : ℝ → ℝ} (hda : ∀ t, HasDerivAt a (a' t) t) (hpos : ∀ t, 0 < a t) {t0 c : ℝ}
    (hc : 0 < c) (h : ∀ t ≤ t0, c ≤ a' t) : False := by
  have h0 := hpos t0
  have hq : 0 < a t0 / c := div_pos h0 hc
  set t1 := t0 - a t0 / c - 1 with ht1
  have ht : t1 < t0 := by linarith
  obtain ⟨ξ, hξ, hξe⟩ := exists_hasDerivAt_eq_slope (f := a) (f' := a') (hab := ht)
    (hfc := fun x _ => (hda x).continuousAt.continuousWithinAt) (hff' := fun x _ => hda x)
  have hc' := h ξ hξ.2.le
  rw [hξe, le_div_iff₀ (by linarith)] at hc'
  have e : c * (t0 - t1) = a t0 + c := by rw [ht1]; field_simp; ring
  have := hpos t1
  linarith

/-- a positive function whose derivative is <= -c < 0 on a right half-line reaches 0: impossible -/
theorem no_neg_right {a a' : ℝ → ℝ} (hda : ∀ t, HasDerivAt a (a' t) t) (hpos : ∀ t, 0 < a t) {t0 c : ℝ}
    (hc : 0 < c) (h : ∀ t, t0 ≤ t → a' t ≤ -c) : False := by
  have h0 := hpos t0
  have hq : 0 < a t0 / c := div_pos h0 hc
  set t1 := t0 + a t0 / c + 1 with ht1
  have ht : t0 < t1 := by linarith
  obtain ⟨ξ, hξ, hξe⟩ := exists_hasDerivAt_eq_slope (f := a) (f' := a') (hab := ht)
    (hfc := fun x _ => (hda x).continuousAt.continuousWithinAt) (hff' := fun x _ => hda x)
  have hc' := h ξ hξ.1.le
  rw [hξe, div_le_iff₀ (by linarith)] at hc'
  have e : -c * (t1 - t0) = -(a t0 + c) := by rw [ht1]; field_simp; ring
  have := hpos t1
  linarith

/-- the ii component of Einstein's equation for a global solution: 2 a''/a + (a'/a)^2 = 8 pi G rho_L -/
theorem accel_global {G H0 X : ℝ} (E : FPC1.EinsteinFRW G H0 X) (t : ℝ) :
    E.a' t ^ 2 / E.a t ^ 2 + 2 * E.a'' t / E.a t = 8 * π * G * E.ρL t := by
  have h := E.efe (fun _ => t) 1 1
  rw [ELV1.FRW.einstein E.a_pos E.da E.da'] at h
  have hA := (E.a_pos t).ne'
  simp [GT, TT, u, giT] at h
  rw [← neg_add, neg_div, neg_inj, div_eq_iff (pow_ne_zero 2 hA)] at h
  rw [h]
  field_simp

/-- I1 (case rho_L < 0, no matter hypothesis needed): a global solution with rho_L(0) < 0 does not exist. The ii
    component gives 2 a''/a = 8 pi G rho_L - (a'/a)^2 < 0, so a' is strictly decreasing, and a positive function with
    a strictly decreasing derivative on the whole line reaches 0 on one side -/
theorem no_global_negLambda {G H0 X : ℝ} (E : FPC1.EinsteinFRW G H0 X) (hL : E.ρL 0 < 0) : False := by
  have hG := E.G_pos
  have hpi := Real.pi_pos
  have hneg : ∀ t, E.a'' t < 0 := by
    intro t
    have h := accel_global E t
    rw [E.rhoL_const t] at h
    have ha := E.a_pos t
    have h1 : 8 * π * G * E.ρL 0 < 0 := mul_neg_of_pos_of_neg (by positivity) hL
    have h2 : 0 ≤ E.a' t ^ 2 / E.a t ^ 2 := by positivity
    have h3 : 2 * E.a'' t / E.a t < 0 := by linarith
    have h4 : 2 * E.a'' t < 0 := by
      have := (div_neg_iff.mp h3)
      rcases this with ⟨_, h⟩ | ⟨h, _⟩
      · linarith
      · exact h
    linarith
  have hanti : StrictAnti E.a' :=
    strictAnti_of_deriv_neg (fun t => by rw [(E.da' t).deriv]; exact hneg t)
  rcases lt_or_ge (E.a' 1) 0 with h1 | h1
  · exact no_neg_right E.da E.a_pos (t0 := 1) (c := -E.a' 1) (by linarith)
      (fun t ht => by have := hanti.antitone ht; linarith)
  · have h0 : 0 < E.a' 0 := lt_of_le_of_lt h1 (hanti (by norm_num : (0 : ℝ) < 1))
    exact no_pos_left E.da E.a_pos (t0 := 0) (c := E.a' 0) h0 (fun t ht => hanti.antitone ht)

/-- I1 (case rho_L >= 0): a global solution with rho_L(0) >= 0 has no positive matter density. With M = (1 + X) n(0)
    > 0, Friedmann and the dust law give a'^2 a = (8 pi G/3)(M + rho_L a^3) >= (8 pi G/3) M > 0, so a' never vanishes,
    keeps one sign (intermediate value theorem), and |a'| is bounded below on the half-line where a <= 1 -/
theorem no_global_matter_nonnegLambda {G H0 X : ℝ} (E : FPC1.EinsteinFRW G H0 X) (hL : 0 ≤ E.ρL 0)
    (hn : 0 < E.n 0) : False := by
  have hG := E.G_pos
  have hpi := Real.pi_pos
  have hX := E.X_nonneg
  set d := 8 * π * G / 3 * ((1 + X) * E.n 0) with hd
  have hdpos : 0 < d := by rw [hd]; have : 0 < 1 + X := by linarith
                           positivity
  have hlow : ∀ t, d ≤ E.a' t ^ 2 * E.a t := by
    intro t
    have hF := E.friedmann t
    have hD : E.n t = E.n 0 / E.a t ^ 3 := (ofGlobal E).dust t (mem_univ t)
    rw [hD, E.rhoL_const t] at hF
    have ha := E.a_pos t
    have e : E.a' t ^ 2 * E.a t = 8 * π * G / 3 * ((1 + X) * E.n 0 + E.ρL 0 * E.a t ^ 3) := by
      rw [div_pow] at hF
      field_simp at hF
      linear_combination hF / 3
    rw [e, hd]
    have : 0 ≤ E.ρL 0 * E.a t ^ 3 := by positivity
    have : 0 < 8 * π * G / 3 := by positivity
    nlinarith
  have hne : ∀ t, E.a' t ≠ 0 := fun t h => by
    have := hlow t; rw [h] at this; simp at this; linarith
  have hcont : Continuous E.a' := continuous_iff_continuousAt.2 fun t => (E.da' t).continuousAt
  have hsq : ∀ t, E.a t ≤ 1 → d ≤ E.a' t ^ 2 := by
    intro t ht
    have := hlow t
    have ha := E.a_pos t
    nlinarith [sq_nonneg (E.a' t)]
  rcases lt_or_gt_of_ne (hne 0) with h0 | h0
  · have hall : ∀ t, E.a' t < 0 := by
      intro t
      by_contra hc
      push Not at hc
      obtain ⟨s, hs⟩ := intermediate_value_univ 0 t hcont ⟨h0.le, hc⟩
      exact hne s hs
    have hanti : StrictAnti E.a := strictAnti_of_deriv_neg (fun t => by rw [(E.da t).deriv]; exact hall t)
    refine no_neg_right E.da E.a_pos (t0 := 0) (c := min 1 d) (lt_min one_pos hdpos) (fun t ht => ?_)
    have hat : E.a t ≤ 1 := by rw [← E.a_zero]; exact hanti.antitone ht
    have h2 := hsq t hat
    have h3 := hall t
    by_cases h1 : E.a' t ≤ -1
    · linarith [min_le_left 1 d]
    · push Not at h1
      have : E.a' t ^ 2 ≤ -E.a' t := by nlinarith
      linarith [min_le_right 1 d]
  · have hall : ∀ t, 0 < E.a' t := by
      intro t
      by_contra hc
      push Not at hc
      obtain ⟨s, hs⟩ := intermediate_value_univ t 0 hcont ⟨hc, h0.le⟩
      exact hne s hs
    have hmono : StrictMono E.a := strictMono_of_deriv_pos (fun t => by rw [(E.da t).deriv]; exact hall t)
    refine no_pos_left E.da E.a_pos (t0 := 0) (c := min 1 d) (lt_min one_pos hdpos) (fun t ht => ?_)
    have hat : E.a t ≤ 1 := by rw [← E.a_zero]; exact hmono.monotone ht
    have h2 := hsq t hat
    have h3 := hall t
    by_cases h1 : 1 ≤ E.a' t
    · linarith [min_le_left 1 d]
    · push Not at h1
      have : E.a' t ^ 2 ≤ E.a' t := by nlinarith
      linarith [min_le_right 1 d]

/-- **I1, THE DEFECT.** No global flat FRW solution of Einstein's equation in A1's sense has positive matter
    density: for every `E : FPC1.EinsteinFRW G H0 X`, n(0) is not positive. (rho_L(0) < 0 admits no global solution
    at all; rho_L(0) >= 0 with n(0) > 0 is excluded by the big bang.) -/
theorem no_global_matter {G H0 X : ℝ} (E : FPC1.EinsteinFRW G H0 X) : ¬ (0 < E.n 0) := by
  intro hn
  rcases lt_or_ge (E.ρL 0) 0 with hL | hL
  · exact no_global_negLambda E hL
  · exact no_global_matter_nonnegLambda E hL hn

/-- I1 restated: every global solution has n(0) <= 0 -/
theorem global_n_nonpos {G H0 X : ℝ} (E : FPC1.EinsteinFRW G H0 X) : E.n 0 ≤ 0 :=
  not_lt.mp (no_global_matter E)

end FPC1A13

#print axioms FPC1A13.eventually_slab
#print axioms FPC1A13.pd_congr
#print axioms FPC1A13.pd_timeOnly_on
#print axioms FPC1A13.deriv_gT_at
#print axioms FPC1A13.pd_g_at
#print axioms FPC1A13.christoffel_at
#print axioms FPC1A13.pd_T_time_at
#print axioms FPC1A13.pd_Chr_on
#print axioms FPC1A13.ricci_on
#print axioms FPC1A13.einstein_on
#print axioms FPC1A13.pd_Gup_on
#print axioms FPC1A13.bianchi_on
#print axioms FPC1A13.conservation_of_einstein_on
#print axioms FPC1A13.conservation_on
#print axioms FPC1A13.const_on
#print axioms FPC1A13.EinsteinFRWOn
#print axioms FPC1A13.EinsteinFRWOn.dm
#print axioms FPC1A13.EinsteinFRWOn.k_ne
#print axioms FPC1A13.EinsteinFRWOn.rhoL_deriv_zero
#print axioms FPC1A13.EinsteinFRWOn.rhoL_const
#print axioms FPC1A13.EinsteinFRWOn.conserved
#print axioms FPC1A13.EinsteinFRWOn.friedmann
#print axioms FPC1A13.EinsteinFRWOn.dust
#print axioms FPC1A13.EinsteinFRWOn.expansion
#print axioms FPC1A13.EinsteinFRWOn.a0_const
#print axioms FPC1A13.EinsteinFRWOn.rhoCrit_total
#print axioms FPC1A13.T8BackgroundOn
#print axioms FPC1A13.T8_background_on
#print axioms FPC1A13.ofGlobal
#print axioms FPC1A13.T8_background_ofGlobal
#print axioms FPC1A13.Mw
#print axioms FPC1A13.βw
#print axioms FPC1A13.tbw
#print axioms FPC1A13.Sw
#print axioms FPC1A13.Kw
#print axioms FPC1A13.aw
#print axioms FPC1A13.aw'
#print axioms FPC1A13.aw''
#print axioms FPC1A13.nw
#print axioms FPC1A13.nw'
#print axioms FPC1A13.Mw_pos
#print axioms FPC1A13.βw_pos
#print axioms FPC1A13.βw_sq
#print axioms FPC1A13.tbw_neg
#print axioms FPC1A13.Sw_pos
#print axioms FPC1A13.hasDerivAt_Sw
#print axioms FPC1A13.hasDerivAt_Kw
#print axioms FPC1A13.Kw_sq
#print axioms FPC1A13.aw_cube
#print axioms FPC1A13.aw_pos
#print axioms FPC1A13.aw_zero
#print axioms FPC1A13.hasDerivAt_base
#print axioms FPC1A13.hasDerivAt_aw
#print axioms FPC1A13.hasDerivAt_aw'
#print axioms FPC1A13.hasDerivAt_nw
#print axioms FPC1A13.friedmann_w
#print axioms FPC1A13.accel_w
#print axioms FPC1A13.witness
#print axioms FPC1A13.consistentOn_matter
#print axioms FPC1A13.witness_a_cube
#print axioms FPC1A13.witness_sinh_pos
#print axioms FPC1A13.witness_fields
#print axioms FPC1A13.T8_background_matter
#print axioms FPC1A13.no_pos_left
#print axioms FPC1A13.no_neg_right
#print axioms FPC1A13.accel_global
#print axioms FPC1A13.no_global_negLambda
#print axioms FPC1A13.no_global_matter_nonnegLambda
#print axioms FPC1A13.no_global_matter
#print axioms FPC1A13.global_n_nonpos
