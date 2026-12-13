import QW4EC_Form
import QW4EC_Centr

/-!
# QW5EF_Ptwise — the two blocked pointwise lemmas, PROVED (F1, F2)

Lane QW5_ELV1_FINISH, wave 2026-12-12. Criteria: `FROZEN_CRITERIA.md` (committed alone, before any
script, Lean file or build output existed in this folder). Information only: this adopts nothing and
changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

`QW4_ELV1_CENTER` (wave 2026-12-11) left ELV1 A6 item 1 OPEN at exactly two pointwise lemmas:

  `hasDerivAt_eDen_gal` — the derivative in t of the slice `s ↦ eDen A GALift ψ (emb s y)`, at EVERY
  y, the centre y = 0 included, equals `dEdt A GALift ψ (emb t y)`;
  `pdi_eDen_zero` — off the centre worldline, `pdi (eDen …) 0 z - dEdt … z = 0`.

The obstruction at the centre is real: `eDen` is NOT differentiable there (the medium `galG` is only
O(|x|) at the centre, C-c iii), so the record's `hasDerivAt_time` cannot be applied to `eDen ∘ emb`
and the 4-D partial `pdi (eDen …) 0` is junk at the centre. The resolution used here needs no
differentiability of the medium at all: along the curve `s ↦ emb s y` the medium is CONSTANT
(`GALift a0 k R0 i j (emb s y) = galG a0 k R0 i j y`, `GALift_emb`), so the slice function is a
polynomial in the finitely many scalar functions `s ↦ pdi ψ μ (emb s y)`, each differentiable in s
because ψ is C². Hence:

* F1 `hasDerivAt_eDen_gal` — proved by the product/sum rule on the slice, the medium's slice
  derivative being exactly zero;
* F2 `pdi_eDen_eq_dEdt` / `pdi_eDen_zero` — proved OFF the centre by uniqueness of the derivative
  (the record's `hasDerivAt_time` supplies the other candidate, F1 the first), which is also how the
  medium's own time-derivative terms are seen to contribute nothing.
-/

open Set Filter Topology MeasureTheory Finset

namespace QW5EF

open ELV1.D3

/-! ## F1: the pointwise slice derivative, at every point including the centre -/

/-- the medium is constant along the time slice: `GALift … i j (emb s y) = galG … i j y` -/
theorem galG_emb_const (a0 k R0 : ℝ) (i j : Fin 3) (s : ℝ) (y : Fin 3 → ℝ) :
    QW4EC.GALift a0 k R0 i j (emb s y) = galG a0 k R0 i j y :=
  QW4EC.GALift_emb a0 k R0 i j s y

/-- F1: THE POINTWISE SLICE DERIVATIVE OF THE ENERGY DENSITY, at every y, the centre included.
    The medium is held at the fixed spatial point y along the curve s ↦ (s, y); no differentiability
    of `galG` is used (none is available at the centre). -/
theorem hasDerivAt_eDen_gal {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0) (A : ℝ)
    {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ) (t : ℝ) (y : Fin 3 → ℝ) :
    HasDerivAt (fun s => eDen (fun _ => A) (QW4EC.GALift a0 k R0) ψ (emb s y))
      (QW4EC.dEdt A (QW4EC.GALift a0 k R0) ψ (emb t y)) t := by
  have hp : ∀ μ : Fin 4, HasDerivAt (fun s => pdi ψ μ (emb s y))
      (pdi (pdi ψ μ) 0 (emb t y)) t := fun μ =>
    hasDerivAt_time (differentiableAt_pdi hψ.contDiffAt μ)
  -- the slice function, written as a polynomial in the slice derivatives with CONSTANT coefficients
  have he : (fun s => eDen (fun _ => A) (QW4EC.GALift a0 k R0) ψ (emb s y)) =
      fun s => (1 / 2) * (A * (pdi ψ 0 (emb s y) * pdi ψ 0 (emb s y)) +
        ∑ i : Fin 3, ∑ j : Fin 3, galG a0 k R0 i j y *
          (pdi ψ i.succ (emb s y) * pdi ψ j.succ (emb s y))) := by
    funext s
    have hs : (∑ x : Fin 3, ∑ x_1 : Fin 3, galG a0 k R0 x x_1 y *
          pdi ψ x.succ (emb s y) * pdi ψ x_1.succ (emb s y)) =
        ∑ i : Fin 3, ∑ j : Fin 3, galG a0 k R0 i j y *
          (pdi ψ i.succ (emb s y) * pdi ψ j.succ (emb s y)) :=
      Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
    simp only [eDen, QW4EC.GALift_emb, pow_two, hs]
  rw [he]
  have hA : HasDerivAt
      (fun s => A * (pdi ψ 0 (emb s y) * pdi ψ 0 (emb s y)))
      (A * (2 * pdi ψ 0 (emb t y) * pdi (pdi ψ 0) 0 (emb t y))) t := by
    have h := ((hp 0).mul (hp 0)).const_mul A
    exact h.congr_deriv (by ring)
  have hcross : ∀ i j : Fin 3, HasDerivAt
      (fun s => galG a0 k R0 i j y * (pdi ψ i.succ (emb s y) * pdi ψ j.succ (emb s y)))
      (galG a0 k R0 i j y * (pdi (pdi ψ i.succ) 0 (emb t y) * pdi ψ j.succ (emb t y) +
        pdi ψ i.succ (emb t y) * pdi (pdi ψ j.succ) 0 (emb t y))) t := by
    intro i j
    have h := ((hp i.succ).mul (hp j.succ)).const_mul (galG a0 k R0 i j y)
    exact h.congr_deriv (by ring)
  have hsum : HasDerivAt
      (fun s => ∑ i : Fin 3, ∑ j : Fin 3, galG a0 k R0 i j y *
        (pdi ψ i.succ (emb s y) * pdi ψ j.succ (emb s y)))
      (∑ i : Fin 3, ∑ j : Fin 3, galG a0 k R0 i j y *
        (pdi (pdi ψ i.succ) 0 (emb t y) * pdi ψ j.succ (emb t y) +
          pdi ψ i.succ (emb t y) * pdi (pdi ψ j.succ) 0 (emb t y))) t := by
    refine HasDerivAt.fun_sum fun i _ => ?_
    exact HasDerivAt.fun_sum fun j _ => hcross i j
  have hall := (hA.add hsum).const_mul (1 / 2)
  refine hall.congr_deriv ?_
  unfold QW4EC.dEdt
  simp only [QW4EC.GALift_emb]

/-! ## F2: off the centre the slice derivative is the 4-D partial, and equals dEdt -/

/-- eDen is differentiable off the centre worldline (the medium is C¹ there) -/
theorem differentiableAt_eDen_gal {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0) (A : ℝ)
    {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ) {z : Fin 4 → ℝ} (hz : Fin.tail z ≠ 0) :
    DifferentiableAt ℝ (eDen (fun _ => A) (QW4EC.GALift a0 k R0) ψ) z := by
  have hp : ∀ μ : Fin 4, DifferentiableAt ℝ (pdi ψ μ) z := differentiableAt_pdi hψ.contDiffAt
  have hG : ∀ i j, DifferentiableAt ℝ (QW4EC.GALift a0 k R0 i j) z := fun i j =>
    QW4EC.GALift_differentiableAt ha hk hR0 i j hz
  unfold eDen
  refine DifferentiableAt.const_mul ?_ _
  refine DifferentiableAt.add ?_ ?_
  · exact (differentiableAt_const A).mul ((hp 0).pow 2)
  · exact DifferentiableAt.fun_sum fun i _ => DifferentiableAt.fun_sum fun j _ =>
      ((hG i j).mul (hp i.succ)).mul (hp j.succ)

/-- F2: off the centre worldline the 4-D time partial of eDen is the formal derivative `dEdt`, i.e.
    the medium's own time-derivative contributes nothing -/
theorem pdi_eDen_eq_dEdt {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0) (A : ℝ)
    {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ) {z : Fin 4 → ℝ} (hz : Fin.tail z ≠ 0) :
    pdi (eDen (fun _ => A) (QW4EC.GALift a0 k R0) ψ) 0 z =
      QW4EC.dEdt A (QW4EC.GALift a0 k R0) ψ z := by
  have hd : DifferentiableAt ℝ (eDen (fun _ => A) (QW4EC.GALift a0 k R0) ψ) z :=
    differentiableAt_eDen_gal ha hk hR0 A hψ hz
  have hdz : DifferentiableAt ℝ (eDen (fun _ => A) (QW4EC.GALift a0 k R0) ψ)
      (emb (z 0) (Fin.tail z)) := by
    rw [show emb (z 0) (Fin.tail z) = z from Fin.cons_self_tail z]
    exact hd
  have h1 : HasDerivAt (fun s => eDen (fun _ => A) (QW4EC.GALift a0 k R0) ψ (emb s (Fin.tail z)))
      (pdi (eDen (fun _ => A) (QW4EC.GALift a0 k R0) ψ) 0 (emb (z 0) (Fin.tail z))) (z 0) :=
    hasDerivAt_time hdz
  have h2 : HasDerivAt (fun s => eDen (fun _ => A) (QW4EC.GALift a0 k R0) ψ (emb s (Fin.tail z)))
      (QW4EC.dEdt A (QW4EC.GALift a0 k R0) ψ (emb (z 0) (Fin.tail z))) (z 0) :=
    hasDerivAt_eDen_gal ha hk hR0 A hψ (z 0) (Fin.tail z)
  have huniq := h1.unique h2
  rwa [show emb (z 0) (Fin.tail z) = z from Fin.cons_self_tail z] at huniq

/-- F2, zero form: the medium's own time derivative contributes nothing (the residue vanishes) -/
theorem pdi_eDen_zero {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0) (A : ℝ)
    {ψ : (Fin 4 → ℝ) → ℝ} (hψ : ContDiff ℝ 2 ψ) {z : Fin 4 → ℝ} (hz : Fin.tail z ≠ 0) :
    pdi (eDen (fun _ => A) (QW4EC.GALift a0 k R0) ψ) 0 z -
      QW4EC.dEdt A (QW4EC.GALift a0 k R0) ψ z = 0 := by
  rw [pdi_eDen_eq_dEdt ha hk hR0 A hψ hz, sub_self]

end QW5EF
