import LCC26_Colours

/-!
# LCC26, part 7: the words of T3 are not empty, and no demand in it can be dropped

(a) Every energy with a derivative has a slope of the kind asked for, and only one.
(b) An energy, a start and a motion that meet all demands of T3, with bits whose colours do turn.
(c) An energy that does NOT treat all colours alike, under which two halos do become one.

Lean checks mathematics, not nature. LCC26; information only; adopts nothing; moves no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace LCC26
noncomputable section
open Set Filter Topology Matrix
open scoped ComplexOrder

variable {K S B : Type*} [Fintype K] [DecidableEq K] [Fintype S] [DecidableEq S] [Fintype B]

/-! ## 1. The slope exists and is one -/

/-- Every energy that has a derivative along the Hermitian matrices has a slope: one Hermitian matrix at
each site with `dE = Σ_i tr (Y_i dn_i)`. -/
theorem slope_exists {E : (S → Matrix K K ℂ) → ℝ} {n : S → Matrix K K ℂ} {L : (S → Matrix K K ℂ) →L[ℝ] ℝ}
    (h : HasFDerivWithinAt E L (Herm K S) n) : ∃ Y, IsSlope E n Y := by
  -- the slope on all complex matrices, entry by entry
  set G : S → Matrix K K ℂ := fun i => Matrix.of fun b a =>
    ((L (Pi.single i (Matrix.single a b 1) : S → Matrix K K ℂ) : ℝ) : ℂ) -
      Complex.I * (L (Pi.single i (Matrix.single a b Complex.I) : S → Matrix K K ℂ) : ℝ)
    with hG
  have hL : ∀ X : S → Matrix K K ℂ, L X = ∑ i, (trace (G i * X i)).re := by
    intro X
    have e1 : X = ∑ i, ∑ a, ∑ b, Pi.single i (Matrix.single a b (X i a b)) := by
      have : X = ∑ i, Pi.single i (X i) := (Finset.univ_sum_single X).symm
      conv_lhs => rw [this]
      refine Finset.sum_congr rfl fun i _ => ?_
      have h2 : X i = ∑ a, ∑ b, Matrix.single a b (X i a b) := matrix_eq_sum_single (X i)
      conv_lhs => rw [h2]
      have h3 : ∀ M : Matrix K K ℂ, (Pi.single i M : S → Matrix K K ℂ) =
          AddMonoidHom.single (fun _ : S => Matrix K K ℂ) i M := fun _ => rfl
      rw [h3, map_sum]
      refine Finset.sum_congr rfl fun a _ => ?_
      rw [map_sum]
      rfl
    have e2 : ∀ i a b (w : ℂ), (Pi.single i (Matrix.single a b w) : S → Matrix K K ℂ) =
        w.re • (Pi.single i (Matrix.single a b 1) : S → Matrix K K ℂ) +
          w.im • (Pi.single i (Matrix.single a b Complex.I) : S → Matrix K K ℂ) := by
      intro i a b w
      rw [← Pi.single_smul, ← Pi.single_smul, ← Pi.single_add, Matrix.smul_single, Matrix.smul_single,
        ← Matrix.single_add]
      congr 2
      simp [Complex.real_smul, Complex.re_add_im]
    conv_lhs => rw [e1]
    simp only [map_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    have e3 : (trace (G i * X i)).re = ∑ b, ∑ a, (G i b a * X i a b).re := by
      simp only [trace, diag_apply, mul_apply, Complex.re_sum]
    rw [e3, Finset.sum_comm]
    refine Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun a _ => ?_
    rw [e2, map_add, map_smul, map_smul, hG]
    simp only [of_apply, smul_eq_mul, Complex.mul_re, Complex.sub_re, Complex.sub_im, Complex.mul_im,
      Complex.I_re, Complex.I_im, Complex.ofReal_re, Complex.ofReal_im]
    ring
  refine ⟨fun i => (1 / 2 : ℝ) • (G i + (G i)ᴴ), ?_, L, h, fun X hX => ?_⟩
  · intro i
    show ((1 / 2 : ℝ) • (G i + (G i)ᴴ))ᴴ = (1 / 2 : ℝ) • (G i + (G i)ᴴ)
    rw [conjTranspose_smul, conjTranspose_add, conjTranspose_conjTranspose, star_trivial, add_comm]
  · rw [hL X]
    refine Finset.sum_congr rfl fun i _ => ?_
    have h1 : (trace ((G i)ᴴ * X i)).re = (trace (G i * X i)).re := by
      have : (G i)ᴴ * X i = (X i * G i)ᴴ := by rw [conjTranspose_mul, (hX i).eq]
      rw [this, trace_conjTranspose, trace_mul_comm]
      exact Complex.conj_re _
    rw [smul_mul_assoc, trace_smul, Complex.smul_re, add_mul, trace_add, Complex.add_re, h1]
    simp only [smul_eq_mul]; ring

section
open scoped Matrix.Norms.L2Operator

omit [DecidableEq S] in
/-- The slope is one. -/
theorem slope_unique {E : (S → Matrix K K ℂ) → ℝ} {n Y Y' : S → Matrix K K ℂ} (hn : n ∈ Herm K S)
    (h : IsSlope E n Y) (h' : IsSlope E n Y') : Y = Y' := by
  obtain ⟨hY, L, hL, hL2⟩ := h
  obtain ⟨hY', L', hL', hL2'⟩ := h'
  -- the change of E along the straight way towards D = Y - Y'
  set D : S → Matrix K K ℂ := fun i => Y i - Y' i with hD
  have hDh : D ∈ Herm K S := fun i => (hY i).sub (hY' i)
  have hc : HasDerivAt (fun s : ℝ => n + s • D) D 0 := by
    have := ((hasDerivAt_id (0 : ℝ)).smul_const D).const_add n
    simpa using this
  have hmem : ∀ s : ℝ, n + s • D ∈ Herm K S := by
    intro s i
    have h1 : (s • D i).IsHermitian := by
      show (s • D i)ᴴ = s • D i
      rw [conjTranspose_smul, (hDh i).eq, star_trivial]
    exact (hn i).add h1
  have h0 : n = n + (0 : ℝ) • D := by rw [zero_smul, add_zero]
  have a1 := hL.comp_hasDerivAt_of_eq (f := fun s : ℝ => n + s • D) (0 : ℝ) hc (Eventually.of_forall hmem) h0
  have a2 := hL'.comp_hasDerivAt_of_eq (f := fun s : ℝ => n + s • D) (0 : ℝ) hc (Eventually.of_forall hmem) h0
  have a3 := a1.unique a2
  rw [hL2 D hDh, hL2' D hDh] at a3
  have a4 : ∑ i, (trace ((D i)ᴴ * D i)).re = 0 := by
    have : ∀ i, (trace ((D i)ᴴ * D i)).re = (trace (Y i * D i)).re - (trace (Y' i * D i)).re := by
      intro i
      rw [(hDh i).eq, ← Complex.sub_re, ← trace_sub, ← sub_mul]
    rw [Finset.sum_congr rfl fun i _ => this i, Finset.sum_sub_distrib, a3, sub_self]
  have hnn : ∀ i, 0 ≤ trace ((D i)ᴴ * D i) := fun i => (posSemidef_conjTranspose_mul_self (D i)).trace_nonneg
  have a5 := (Finset.sum_eq_zero_iff_of_nonneg fun i _ => (Complex.nonneg_iff.mp (hnn i)).1).mp a4
  funext i
  have a6 : trace ((D i)ᴴ * D i) = 0 :=
    Complex.ext (a5 i (Finset.mem_univ i)) (Complex.nonneg_iff.mp (hnn i)).2.symm
  exact sub_eq_zero.mp (trace_conjTranspose_mul_self_eq_zero_iff.mp a6)

end

/-! ## 2. An energy and a motion that meet all demands -/

/-- All sites feel each other: `E = (J/2) tr (Σ_i n_i)²`. -/
def allToAll (J : ℝ) (n : S → Matrix K K ℂ) : ℝ := J / 2 * (trace ((∑ i, n i) * ∑ i, n i)).re

omit [DecidableEq S] in
theorem allToAll_alike (J : ℝ) : AllColoursAlike (allToAll (K := K) (S := S) J) := by
  intro U hU n _
  have hU' : Uᴴ * U = 1 := (mem_unitaryGroup_iff'.mp hU)
  unfold allToAll
  have : ∑ i, U * n i * Uᴴ = U * (∑ i, n i) * Uᴴ := by rw [← Finset.sum_mul, ← Finset.mul_sum]
  rw [this]
  have e : U * (∑ i, n i) * Uᴴ * (U * (∑ i, n i) * Uᴴ) = U * ((∑ i, n i) * ∑ i, n i) * Uᴴ := by
    calc _ = U * (∑ i, n i) * (Uᴴ * U) * (∑ i, n i) * Uᴴ := by simp only [mul_assoc]
      _ = _ := by rw [hU', mul_one]; simp only [mul_assoc]
  rw [e, trace_mul_cycle, hU', one_mul]

section
open scoped Matrix.Norms.L2Operator

omit [DecidableEq S] in
theorem allToAll_slope (J : ℝ) {n : S → Matrix K K ℂ} (hn : n ∈ Herm K S) :
    IsSlope (allToAll J) n fun _ => J • ∑ i, n i := by
  refine ⟨fun _ => ?_, ?_⟩
  · show (J • ∑ i, n i)ᴴ = J • ∑ i, n i
    rw [conjTranspose_smul, conjTranspose_sum, star_trivial]
    exact congrArg _ (Finset.sum_congr rfl fun i _ => (hn i).eq)
  · set T : (S → Matrix K K ℂ) →L[ℝ] Matrix K K ℂ := ∑ i, ContinuousLinearMap.proj i with hT
    have hTa : ∀ X, T X = ∑ i, X i := fun X => by rw [hT]; simp
    set R : Matrix K K ℂ →L[ℝ] ℝ := LinearMap.toContinuousLinearMap
      { toFun := fun A => (trace A).re
        map_add' := fun A B => by rw [trace_add, Complex.add_re]
        map_smul' := fun r A => by rw [trace_smul, Complex.smul_re]; rfl } with hR
    have hRa : ∀ A, R A = (trace A).re := fun A => rfl
    have h1 := (T.hasFDerivAt (x := n)).mul' (T.hasFDerivAt (x := n))
    have h2 := (R.hasFDerivAt.comp n h1).const_mul (J / 2)
    refine ⟨(J / 2) • R.comp (T n • T + MulOpposite.op (T n) • T), ?_, fun X _ => ?_⟩
    · refine (h2.hasFDerivWithinAt (s := Herm K S)).congr_of_eventuallyEq ?_ ?_
      · refine Eventually.of_forall fun y => ?_
        show allToAll J y = J / 2 * R (T y * T y)
        rw [hRa, hTa]; rfl
      · show allToAll J n = J / 2 * R (T n * T n)
        rw [hRa, hTa]; rfl
    · show J / 2 * R (T n * T X + T X * T n) = _
      rw [hRa, trace_add, trace_mul_comm (T X) (T n), hTa, hTa]
      simp only [Matrix.smul_mul, trace_smul, Complex.smul_re, Complex.add_re]
      rw [← Finset.smul_sum, ← Complex.re_sum, ← trace_sum, ← Finset.mul_sum]
      simp only [smul_eq_mul]; ring

end

/-- Two bits of equal mass, one at each of two sites, whose colours turn: `(± 3/5, 4/5)` at the start. -/
def twoTurning (t : ℝ) (b : Fin 2) : Fin 2 → ℂ :=
  ![(if b = 0 then 1 else -1) * (3 / 5) * Complex.exp (-(Complex.I * (18 / 25) * t)),
    4 / 5 * Complex.exp (-(Complex.I * (32 / 25) * t))]

omit [Fintype K] [DecidableEq K] in
theorem colour_entry (r : ℝ) (c : K → ℂ) (i j : K) :
    (r • colour c) i j = r * (c i * (starRingEnd ℂ) (c j)) := by
  rw [Matrix.smul_apply, colour, vecMulVec_apply, Complex.real_smul]; rfl

omit [Fintype K] [DecidableEq K] in
theorem total_entry (m : B → ℝ) (z : B → K → ℂ) (i j : K) :
    total m z i j = ∑ b, m b * (z b i * (starRingEnd ℂ) (z b j)) := by
  unfold total
  rw [Matrix.sum_apply]
  exact Finset.sum_congr rfl fun b _ => colour_entry _ _ _ _

theorem twoTurning_total (t : ℝ) : total (fun _ : Fin 2 => (1 : ℝ)) (twoTurning t) =
    (18 / 25 : ℝ) • colour ![1, 0] + (32 / 25 : ℝ) • colour ![0, 1] := by
  have h1 : ∀ r : ℝ, Complex.exp (-(Complex.I * r * t)) * (starRingEnd ℂ) (Complex.exp (-(Complex.I * r * t))) = 1 := by
    intro r
    rw [← Complex.exp_conj, ← Complex.exp_add]
    simp [Complex.conj_ofReal]
  have a1 := h1 (18 / 25)
  have a2 := h1 (32 / 25)
  push_cast at a1 a2
  have c0 : (starRingEnd ℂ) (3 / 5) = 3 / 5 := by
    have := Complex.conj_ofReal (3 / 5); push_cast at this; exact this
  have c1 : (starRingEnd ℂ) (4 / 5) = 4 / 5 := by
    have := Complex.conj_ofReal (4 / 5); push_cast at this; exact this
  ext i j
  rw [total_entry, Matrix.add_apply, colour_entry, colour_entry, Fin.sum_univ_two]
  fin_cases i <;> fin_cases j <;>
    simp only [twoTurning, Fin.zero_eta, Fin.mk_one, Matrix.cons_val_zero, Matrix.cons_val_one, map_mul,
      map_neg, map_one, map_zero, c0, c1, ite_true, one_ne_zero, ite_false, Complex.ofReal_one]
  · push_cast
    linear_combination (18 / 25 : ℂ) * a1
  · ring
  · ring
  · push_cast
    linear_combination (32 / 25 : ℂ) * a2

/-- **The demands of T3 can be met, by bits that do turn.** -/
theorem colours_can_be_met :
    (∀ _t : ℝ, AllColoursAlike (allToAll (K := Fin 2) (S := Fin 2) 1)) ∧
    Turning 1 (fun _ : Fin 2 => (1 : ℝ)) (fun _ b => b) (fun _ => allToAll (K := Fin 2) (S := Fin 2) 1) twoTurning ∧
    (total (fun _ : Fin 2 => (1 : ℝ)) (twoTurning 0) =
      (18 / 25 : ℝ) • colour ![1, 0] + (32 / 25 : ℝ) • colour ![0, 1]) ∧
    (∃ t, ¬ ∃ l : ℂ, twoTurning t 0 = l • twoTurning 0 0) := by
  refine ⟨fun _ => allToAll_alike 1, fun t => ?_, twoTurning_total 0, ?_⟩
  · refine ⟨_, allToAll_slope 1 (dens_herm _ _ _), fun b => ?_⟩
    have hsum : ∑ i, dens (fun _ : Fin 2 => (1 : ℝ)) (fun b => b) (twoTurning t) i =
        (18 / 25 : ℝ) • colour ![1, 0] + (32 / 25 : ℝ) • colour ![0, 1] := by
      rw [← twoTurning_total t]
      unfold dens total
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun b _ => ?_
      rw [Finset.sum_ite_eq]; simp
    refine ⟨![-(Complex.I * (18 / 25)) * twoTurning t b 0, -(Complex.I * (32 / 25)) * twoTurning t b 1], ?_, ?_⟩
    · have hexp : ∀ r : ℂ, HasDerivAt (fun τ : ℝ => Complex.exp (-(Complex.I * r * τ)))
          (-(Complex.I * r) * Complex.exp (-(Complex.I * r * t))) t := by
        intro r
        have h1 : HasDerivAt (fun τ : ℝ => -(Complex.I * r * (τ : ℂ))) (-(Complex.I * r)) t := by
          have := ((Complex.ofRealCLM.hasDerivAt (x := t)).const_mul (Complex.I * r)).fun_neg
          simpa using this
        exact h1.cexp.congr_deriv (mul_comm _ _)
      rw [hasDerivAt_pi]
      intro i
      fin_cases i
      · have := (hexp (18 / 25)).const_mul ((if b = 0 then 1 else -1) * (3 / 5) : ℂ)
        refine this.congr_deriv ?_
        simp only [twoTurning, Fin.zero_eta, Matrix.cons_val_zero]; ring
      · have := (hexp (32 / 25)).const_mul (4 / 5 : ℂ)
        refine this.congr_deriv ?_
        simp only [twoTurning, Fin.mk_one, Matrix.cons_val_one, Matrix.cons_val_zero]; ring
    · have hmat : (18 / 25 : ℝ) • colour ![1, 0] + (32 / 25 : ℝ) • colour ![0, 1] =
          !![(18 / 25 : ℂ), 0; 0, 32 / 25] := by
        ext i j
        rw [Matrix.add_apply, colour_entry, colour_entry]
        fin_cases i <;> fin_cases j <;> simp
      rw [hsum, hmat, one_smul]
      funext i
      have hI : Complex.I * Complex.I = -1 := Complex.I_mul_I
      fin_cases i
      · simp [mulVec, dotProduct, Fin.sum_univ_two]
        linear_combination (-(18 / 25) * twoTurning t b 0) * hI
      · simp [mulVec, dotProduct, Fin.sum_univ_two]
        linear_combination (-(32 / 25) * twoTurning t b 1) * hI
  · -- after the time 25 π / 14 the two parts stand against each other
    refine ⟨25 * Real.pi / 14, ?_⟩
    rintro ⟨l, hl⟩
    have h0 := congrFun hl 0
    have h1 := congrFun hl 1
    simp [twoTurning] at h0 h1
    have h2 : Complex.exp (-(Complex.I * (32 / 25) * (25 * Real.pi / 14))) =
        -Complex.exp (-(Complex.I * (18 / 25) * (25 * Real.pi / 14))) := by
      rw [show -(Complex.I * (32 / 25) * (25 * (Real.pi : ℂ) / 14)) =
        -(Complex.I * (18 / 25) * (25 * Real.pi / 14)) + -(Real.pi * Complex.I) by ring, Complex.exp_add,
        Complex.exp_neg (Real.pi * Complex.I), Complex.exp_pi_mul_I]
      norm_num
    rw [h2] at h1
    have h3 := Complex.exp_ne_zero (-(Complex.I * (18 / 25) * (25 * Real.pi / 14)))
    have h4 : l = Complex.exp (-(Complex.I * (18 / 25) * (25 * Real.pi / 14))) := by
      linear_combination (-(5 / 3) : ℂ) * h0
    have h5 : l = -Complex.exp (-(Complex.I * (18 / 25) * (25 * Real.pi / 14))) := by
      linear_combination (-(5 / 4) : ℂ) * h1
    rw [h4] at h5
    exact h3 (self_eq_neg.mp h5)

/-- The demands of `one_colour_cannot_split` can be met: a halo of mass 3 in parts of mass 1 and 2. -/
theorem split_can_be_met : ∃ (N : Fin 2 → Matrix (Fin 2) (Fin 2) ℂ) (a : Fin 2 → ℂ),
    (∀ i, (N i).PosSemidef) ∧ star a ⬝ᵥ a = 1 ∧ ∑ i, N i = (3 : ℝ) • colour a := by
  refine ⟨![(1 : ℝ) • colour ![1, 0], (2 : ℝ) • colour ![1, 0]], ![1, 0], ?_, ?_, ?_⟩
  · intro i
    fin_cases i
    · exact (colour_posSemidef _).smul zero_le_one
    · exact (colour_posSemidef _).smul zero_le_two
  · simp [dotProduct, Fin.sum_univ_two]
  · rw [Fin.sum_univ_two]
    show (1 : ℝ) • colour ![1, 0] + (2 : ℝ) • colour ![1, 0] = (3 : ℝ) • colour (![1, 0] : Fin 2 → ℂ)
    rw [← add_smul]; norm_num

/-! ## 3. "Treats all colours alike" can not be dropped -/

/-- An energy that likes one mixture of colours better than others, at the second site only. -/
def oneSiteLikes (n : Fin 2 → Matrix (Fin 2) (Fin 2) ℂ) : ℝ := (trace (!![0, 1; 1, 0] * n 1)).re

/-- The first bit keeps its colour `(1, 0)`; the second goes from `(0, 1)` over to `(1, 0)`. -/
def goesOver (t : ℝ) (b : Fin 2) : Fin 2 → ℂ :=
  if b = 0 then ![1, 0] else ![-(Complex.I * Real.sin t), Real.cos t]

/-- **If the energy does not treat all colours alike, two halos can become one.** Same law, same bits; two
halos of equal mass with colours at right angles at the start; at the time `π/2` all bits are of one colour. -/
theorem without_alike_two_become_one :
    Turning 1 (fun _ : Fin 2 => (1 : ℝ)) (fun _ b => b) (fun _ => oneSiteLikes) goesOver ∧
    total (fun _ : Fin 2 => (1 : ℝ)) (goesOver 0) = (1 : ℝ) • colour ![1, 0] + (1 : ℝ) • colour ![0, 1] ∧
    (∀ b, ∃ l : ℂ, goesOver (Real.pi / 2) b = l • ![1, 0]) ∧ ¬ AllColoursAlike oneSiteLikes := by
  have hT : Turning 1 (fun _ : Fin 2 => (1 : ℝ)) (fun _ b => b) (fun _ => oneSiteLikes) goesOver := by
    intro t
    refine ⟨![0, !![0, 1; 1, 0]], ⟨?_, ?_⟩, fun b => ?_⟩
    · intro i
      fin_cases i
      · exact isHermitian_zero
      · show (!![0, 1; 1, 0] : Matrix (Fin 2) (Fin 2) ℂ)ᴴ = !![0, 1; 1, 0]
        ext i j; fin_cases i <;> fin_cases j <;> simp
    · set R : (Fin 2 → Matrix (Fin 2) (Fin 2) ℂ) →L[ℝ] ℝ := LinearMap.toContinuousLinearMap
        { toFun := oneSiteLikes
          map_add' := fun A B => by
            unfold oneSiteLikes; rw [Pi.add_apply, Matrix.mul_add, trace_add, Complex.add_re]
          map_smul' := fun r A => by
            unfold oneSiteLikes; rw [Pi.smul_apply, Matrix.mul_smul, trace_smul, Complex.smul_re]; rfl }
      refine ⟨R, ?_, fun X _ => ?_⟩
      · exact (R.hasFDerivAt (x := _)).hasFDerivWithinAt
      · show oneSiteLikes X = _
        rw [Fin.sum_univ_two]; simp [oneSiteLikes]
    · fin_cases b
      · refine ⟨0, ?_, ?_⟩
        · exact hasDerivAt_const t _
        · simp
      · refine ⟨![-(Complex.I * Real.cos t), -Real.sin t], ?_, ?_⟩
        · show HasDerivAt (fun τ : ℝ => (![-(Complex.I * Real.sin τ), (Real.cos τ : ℂ)] : Fin 2 → ℂ)) _ t
          rw [hasDerivAt_pi]
          intro i
          fin_cases i
          · exact (((Real.hasDerivAt_sin t).ofReal_comp).const_mul Complex.I).fun_neg
          · have := (Real.hasDerivAt_cos t).ofReal_comp
            simpa using this
        · funext i
          have hI : Complex.I * Complex.I = -1 := Complex.I_mul_I
          fin_cases i
          · simp [goesOver, mulVec, dotProduct, Fin.sum_univ_two, -Complex.ofReal_cos, -Complex.ofReal_sin]
            linear_combination (-(Real.cos t : ℂ)) * hI
          · simp [goesOver, mulVec, dotProduct, Fin.sum_univ_two]
  have h0 : total (fun _ : Fin 2 => (1 : ℝ)) (goesOver 0) =
      (1 : ℝ) • colour ![1, 0] + (1 : ℝ) • colour ![0, 1] := by
    simp [total, goesOver, Fin.sum_univ_two]
  have h1 : ∀ b, ∃ l : ℂ, goesOver (Real.pi / 2) b = l • ![1, 0] := by
    intro b
    fin_cases b
    · exact ⟨1, by simp [goesOver]⟩
    · refine ⟨-Complex.I, ?_⟩
      funext i; fin_cases i <;> simp [goesOver]
  refine ⟨hT, h0, h1, fun hE => ?_⟩
  exact two_halos_never_one (one_ne_zero) (fun _ => hE) hT (a := ![1, 0]) (b := ![0, 1])
    (by simp [dotProduct, Fin.sum_univ_two]) (by simp [dotProduct, Fin.sum_univ_two])
    (by simp [dotProduct, Fin.sum_univ_two]) one_pos one_pos h0 (Real.pi / 2) ⟨![1, 0], h1⟩

end
end LCC26
