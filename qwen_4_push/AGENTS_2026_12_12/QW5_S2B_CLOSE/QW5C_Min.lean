import QW5C_WLSC

/-!
# QW5_S2B_CLOSE — the direct method (F6)

`ExistsUniqueMin` needs one compactness input that the pinned Mathlib does not have: the
sequential Banach-Alaoglu / Eberlein-Smulian statement for `H a b`. It is named here, exactly,

  `WeakSeqCompact a b` : every bounded sequence in `H` has a subsequence converging in the
  duality pairing against every continuous linear functional,

and stated as a `def ... : Prop`, never as an axiom. The direct method is then carried out in
full from it:

* `Jfun_coercive`: `J = Qfun - ell` dominates `A ‖y‖^2 - ‖ell‖ ‖y‖ - B` with `A > 0`
  (coercivity F4b + Poincare on `H`);
* a minimising sequence, bounded by coercivity;
* `WeakSeqCompact` extracts the weakly convergent subsequence;
* `Qfun_subgrad` (used at a fixed `y`, not through `liminf`) makes the limit minimal,
  and `StrictConvexQ` makes it unique.
-/

noncomputable section

open MeasureTheory Filter Topology
open QW5.S2bBuild

namespace QW5.S2bClose

variable {a b : ℝ}

/-! ## The named residual -/

/-- **The one named residual**: sequential Banach-Alaoglu (Eberlein-Smulian) for `H a b` —
every bounded sequence has a subsequence converging in the duality pairing against every
continuous linear functional. Stated as a `Prop`, not assumed. -/
def WeakSeqCompact (a b : ℝ) : Prop :=
  ∀ (xn : ℕ → H a b), (∃ R : ℝ, ∀ n, ‖xn n‖ ≤ R) →
    ∃ (x : H a b) (phi : ℕ → ℕ), StrictMono phi ∧
      ∀ ell : H a b →L[ℝ] ℝ,
        Tendsto (fun n => ell (xn (phi n))) atTop (𝓝 (ell x))

/-- `WeakSeqCompact` is not a statement about the empty space: a constant sequence is bounded and
converges in the pairing (to its own value, along the identity subsequence). -/
theorem weakSeqCompact_nonvacuous (a b : ℝ) (x : H a b) :
    ∃ (xn : ℕ → H a b), (∃ R : ℝ, ∀ n, ‖xn n‖ ≤ R) ∧
      ∃ (y : H a b) (phi : ℕ → ℕ), StrictMono phi ∧
        ∀ ell : H a b →L[ℝ] ℝ,
          Tendsto (fun n => ell (xn (phi n))) atTop (𝓝 (ell y)) := by
  refine ⟨fun _ => x, ⟨‖x‖, fun n => le_rfl⟩, x, id, strictMono_id, fun ell => ?_⟩
  exact tendsto_const_nhds

/-- An `L^2` element over the zero measure has zero norm (used for the degenerate interval
`a >= b`, where `Omega = Ioo a b = empty`). -/
theorem lp_norm_eq_zero_of_measure_zero {μ : Measure ℝ} (hμ : μ = 0) (f : Lp ℝ 2 μ) :
    ‖f‖ = 0 := by
  subst hμ
  have h1 : ‖f‖ ^ 2 = ∫ x, ‖f x‖ ^ 2 ∂(0 : Measure ℝ) := lp_norm_sq f
  rw [integral_zero_measure] at h1
  exact pow_eq_zero_iff (by norm_num) |>.1 h1

/-! ## The functional and its coercivity -/

/-- The direct-method functional `J = Qfun - ell`. -/
def Jfun (K : SOB1.Coef) (ell : H a b →L[ℝ] ℝ) (y : H a b) : ℝ := Qfun K y - ell y

/-- The coercivity constant `A = (c/a0^2)/(2(1+(b-a)^2)) > 0`. -/
def coercA (K : SOB1.Coef) (a b : ℝ) : ℝ := K.c / K.a0 ^ 2 / (2 * (1 + (b - a) ^ 2))

theorem coercA_pos (K : SOB1.Coef) : 0 < coercA K a b := by
  have h1 : (0 : ℝ) < K.c / K.a0 ^ 2 := div_pos K.c_pos (pow_pos K.a0_pos 2)
  have h2 : (0 : ℝ) < 2 * (1 + (b - a) ^ 2) := by positivity
  exact div_pos h1 h2

/-- **Coercivity of `J`**: `J y >= A ‖y‖^2 - ‖ell‖ ‖y‖ - B`. -/
theorem Jfun_coercive (K : SOB1.Coef) (hab : a < b) (ell : H a b →L[ℝ] ℝ) (y : H a b) :
    coercA K a b * ‖y‖ ^ 2 - ‖ell‖ * ‖y‖ - 2 * K.c * (b - a) ≤ Jfun K ell y := by
  have hA : 0 < coercA K a b := coercA_pos K
  have hpa : ‖y‖ ^ 2 ≤ (1 + (b - a) ^ 2) * ‖grad a b y‖ ^ 2 := by
    have h1 := norm_sq_decomp y
    have h2 := poincare_H y
    nlinarith [norm_nonneg (incl a b y), norm_nonneg (grad a b y), sq_nonneg (b - a)]
  have hco := Qfun_coercive K hab y
  have hell : -‖ell‖ * ‖y‖ ≤ -ell y := by
    have h1 := opNorm_apply_le ell y
    have h2 : ell y ≤ ‖ell y‖ := by
      simpa [Real.norm_eq_abs] using le_abs_self (ell y)
    linarith
  have hmul : coercA K a b * ‖y‖ ^ 2 ≤ K.c / K.a0 ^ 2 * (‖grad a b y‖ ^ 2 / 2) := by
    have hc : 0 ≤ K.c / K.a0 ^ 2 := (div_pos K.c_pos (pow_pos K.a0_pos 2)).le
    have h1 : 2 * (1 + (b - a) ^ 2) * coercA K a b = K.c / K.a0 ^ 2 := by
      rw [coercA]
      field_simp
    rw [← h1]
    nlinarith [norm_nonneg (grad a b y)]
  simp only [Jfun]
  linarith [hco, hmul, hell]

/-! ## The direct method -/

/-- **F6, PROVED MODULO `WeakSeqCompact`**: existence and uniqueness of the minimiser. -/
theorem existsUniqueMin_of_weakSeqCompact (K : SOB1.Coef) (a b : ℝ)
    (ell : H a b →L[ℝ] ℝ) (h : WeakSeqCompact a b) : ExistsUniqueMin K a b ell := by
  by_cases hab : a < b
  · -- the substantive case
    have hA : 0 < coercA K a b := coercA_pos K
    have hBpos : 0 < 2 * K.c * (b - a) := by
      have h1 : (0:ℝ) < b - a := by linarith
      have h2 : (0:ℝ) < K.c := K.c_pos
      nlinarith
    have hmain0 := Jfun_coercive K hab ell
    -- `J` is bounded below
    have hBdd : BddBelow (Set.range (Jfun K ell)) := by
      refine ⟨-(‖ell‖ ^ 2) / (4 * coercA K a b) - 2 * K.c * (b - a), ?_⟩
      rintro _ ⟨y, rfl⟩
      have hc := hmain0 y
      have h4 : 4 * coercA K a b * (coercA K a b * ‖y‖ ^ 2 - ‖ell‖ * ‖y‖) =
          (2 * coercA K a b * ‖y‖ - ‖ell‖) ^ 2 - ‖ell‖ ^ 2 := by ring
      have h6 : (-‖ell‖ ^ 2) / (4 * coercA K a b) ≤
          coercA K a b * ‖y‖ ^ 2 - ‖ell‖ * ‖y‖ := by
        rw [div_le_iff₀ (by positivity : (0:ℝ) < 4 * coercA K a b)]
        nlinarith [h4, sq_nonneg (2 * coercA K a b * ‖y‖ - ‖ell‖)]
      linarith [hc, h6]
    have hm_le : ∀ y : H a b, sInf (Set.range (Jfun K ell)) ≤ Jfun K ell y :=
      fun y => csInf_le hBdd ⟨y, rfl⟩
    have hm0 : sInf (Set.range (Jfun K ell)) ≤ 0 := by
      have h := hm_le 0
      simpa [Jfun, Qfun_eq_zero] using h
    -- a minimising sequence
    have hex : ∀ n : ℕ, ∃ y : H a b,
        Jfun K ell y < sInf (Set.range (Jfun K ell)) + 1 / (n + 1) := by
      intro n
      have hlt : sInf (Set.range (Jfun K ell)) < sInf (Set.range (Jfun K ell)) + 1 / ((n : ℝ) + 1) := by
        have hpos : (0:ℝ) < 1 / ((n : ℝ) + 1) := by
          apply one_div_pos.mpr
          have : (0:ℝ) ≤ (n : ℝ) := Nat.cast_nonneg n
          linarith
        linarith
      obtain ⟨v, hv, hylt⟩ := exists_lt_of_csInf_lt (Set.range_nonempty _) hlt
      obtain ⟨y, rfl⟩ := hv
      exact ⟨y, hylt⟩
    choose xn hxn using hex
    -- it is bounded, by coercivity
    have hbound : ∃ R : ℝ, ∀ n, ‖xn n‖ ≤ R := by
      refine ⟨max 1 ((‖ell‖ + 2 * K.c * (b - a) + 2) / coercA K a b), fun n => ?_⟩
      by_contra hn
      push_neg at hn
      set R : ℝ := max 1 ((‖ell‖ + 2 * K.c * (b - a) + 2) / coercA K a b) with hRdef
      have hR1 : (1:ℝ) ≤ R := le_max_left _ _
      have hR2 : (‖ell‖ + 2 * K.c * (b - a) + 2) / coercA K a b ≤ R := le_max_right _ _
      have hRA : 2 * K.c * (b - a) + 2 ≤ coercA K a b * R - ‖ell‖ := by
        have h3 : coercA K a b * ((‖ell‖ + 2 * K.c * (b - a) + 2) / coercA K a b) ≤
            coercA K a b * R := mul_le_mul_of_nonneg_left hR2 hA.le
        have h4 : coercA K a b * ((‖ell‖ + 2 * K.c * (b - a) + 2) / coercA K a b) =
            ‖ell‖ + 2 * K.c * (b - a) + 2 := by
          field_simp
        linarith
      have hRpos : 0 < R := by linarith
      have hmain : (1:ℝ) ≤ coercA K a b * R ^ 2 - ‖ell‖ * R - 2 * K.c * (b - a) := by
        have h5 : coercA K a b * R ^ 2 - ‖ell‖ * R = R * (coercA K a b * R - ‖ell‖) := by ring
        have h6 : R * (2 * K.c * (b - a) + 2) ≤ R * (coercA K a b * R - ‖ell‖) :=
          mul_le_mul_of_nonneg_left hRA hRpos.le
        nlinarith [h5, h6, hR1, hBpos]
      have hnR : R < ‖xn n‖ := hn
      have hmono : coercA K a b * R ^ 2 - ‖ell‖ * R ≤
          coercA K a b * ‖xn n‖ ^ 2 - ‖ell‖ * ‖xn n‖ := by
        have h7 : 0 ≤ coercA K a b * R - ‖ell‖ := by linarith
        have h8 : 0 ≤ ‖xn n‖ - R := by linarith
        have h9 : 0 ≤ coercA K a b * (‖xn n‖ + R) - ‖ell‖ := by nlinarith [h7, h8, hA]
        have h10 : 0 ≤ (‖xn n‖ - R) * (coercA K a b * (‖xn n‖ + R) - ‖ell‖) :=
          mul_nonneg h8 h9
        nlinarith [h10, hA]
      have h1 : Jfun K ell (xn n) < sInf (Set.range (Jfun K ell)) + 1 := by
        have h2 := hxn n
        have hstep : (1:ℝ) / (n + 1) ≤ 1 := by
          rw [div_le_one (by positivity)]
          push_cast
          linarith
        linarith
      have h2 : sInf (Set.range (Jfun K ell)) ≤ 0 := hm0
      have h3 := hmain0 (xn n)
      linarith [hmain, hmono, h1, h2, h3]
    obtain ⟨x, phi, hphi, hconv⟩ := h xn hbound
    -- the functional converges to the infimum along the subsequence
    have hJtend : Tendsto (fun k => Jfun K ell (xn (phi k))) atTop
        (𝓝 (sInf (Set.range (Jfun K ell)))) := by
      have hupper : Tendsto (fun k : ℕ => sInf (Set.range (Jfun K ell)) + 1 / (k + 1)) atTop
          (𝓝 (sInf (Set.range (Jfun K ell)) + 0)) :=
        tendsto_const_nhds.add tendsto_one_div_add_atTop_nhds_zero_nat
      rw [add_zero] at hupper
      have hlow : ∀ k, sInf (Set.range (Jfun K ell)) ≤ Jfun K ell (xn (phi k)) :=
        fun k => hm_le _
      have hup : ∀ k, Jfun K ell (xn (phi k)) ≤
          sInf (Set.range (Jfun K ell)) + 1 / (k + 1) := by
        intro k
        have h1 := hxn (phi k)
        have h2 : (1:ℝ) / (phi k + 1) ≤ 1 / (k + 1) := by
          refine one_div_le_one_div_of_le (by positivity) ?_
          have hm : k + 1 ≤ phi k + 1 := Nat.succ_le_succ (hphi.id_le k)
          exact_mod_cast hm
        linarith
      exact tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds hupper hlow hup
    -- minimality, from the subgradient inequality at every fixed `y`
    have hkey : ∀ y : H a b, Jfun K ell y + subgradFun K y (x - y) - ell (x - y) ≤
        sInf (Set.range (Jfun K ell)) := by
      intro y
      have hseq : ∀ k, Jfun K ell y + subgradFun K y (xn (phi k) - y) -
          ell (xn (phi k) - y) ≤ Jfun K ell (xn (phi k)) := by
        intro k
        have hq := Qfun_subgrad K y (xn (phi k))
        have hlin : ell (xn (phi k)) - ell y = ell (xn (phi k) - y) := (map_sub ell _ _).symm
        simp only [Jfun]
        linarith
      have htend : Tendsto (fun k => Jfun K ell y + subgradFun K y (xn (phi k) - y) -
          ell (xn (phi k) - y)) atTop
          (𝓝 (Jfun K ell y + subgradFun K y (x - y) - ell (x - y))) := by
        have h1 := hconv (subgradFun K y)
        have h2 := hconv ell
        have hy : ∀ k, subgradFun K y (xn (phi k) - y) =
            subgradFun K y (xn (phi k)) - subgradFun K y y := fun k => map_sub ..
        have hz : ∀ k, ell (xn (phi k) - y) = ell (xn (phi k)) - ell y := fun k => map_sub ..
        have h3 : subgradFun K y x - subgradFun K y y = subgradFun K y (x - y) := (map_sub ..).symm
        have h4 : ell x - ell y = ell (x - y) := (map_sub ..).symm
        have h5 : Tendsto (fun k => (Jfun K ell y +
            (subgradFun K y (xn (phi k)) - subgradFun K y y)) -
              (ell (xn (phi k)) - ell y)) atTop
            (𝓝 (Jfun K ell y + (subgradFun K y x - subgradFun K y y) - (ell x - ell y))) :=
          ((h1.sub_const _).const_add _).sub (h2.sub_const _)
        rw [h3, h4] at h5
        simpa only [hy, hz] using h5
      exact le_of_tendsto_of_tendsto htend hJtend (Filter.Eventually.of_forall hseq)
    have hxmin : Jfun K ell x ≤ sInf (Set.range (Jfun K ell)) := by
      have h := hkey x
      simpa [sub_self] using h
    have hxe : Jfun K ell x = sInf (Set.range (Jfun K ell)) :=
      le_antisymm hxmin (hm_le x)
    refine ⟨x, fun y => le_trans hxmin (hm_le y), ?_⟩
    intro y hy
    by_contra hne
    have hne' : x ≠ y := fun hxy => hne hxy.symm
    have hstrict := strictConvexQ K a b x y hne'
    have hye : Jfun K ell y = sInf (Set.range (Jfun K ell)) :=
      le_antisymm (le_trans (hy x) hxe.le) (hm_le y)
    have hmid : Jfun K ell ((1 / 2 : ℝ) • (x + y)) <
        (Jfun K ell x + Jfun K ell y) / 2 := by
      have hell : ell ((1 / 2 : ℝ) • (x + y)) = (ell x + ell y) / 2 := by
        rw [map_smul, map_add]
        simp only [smul_eq_mul]
        ring
      simp only [Jfun, hell]
      linarith [hstrict]
    have hle := hm_le ((1 / 2 : ℝ) • (x + y))
    linarith [hmid, hle, hxe, hye]
  · -- degenerate interval: `Omega` is empty, `H` is a point
    have hμ : μΩ a b = 0 := by
      rw [μΩ, Set.Ioo_eq_empty hab, Measure.restrict_empty]
    have hgrad0 : ∀ y : H a b, grad a b y = 0 := by
      intro y
      exact norm_eq_zero.mp (lp_norm_eq_zero_of_measure_zero hμ (grad a b y))
    have hall : ∀ y : H a b, y = 0 := fun y => grad_injective y (hgrad0 y)
    refine ⟨0, ?_, ?_⟩
    · intro y
      exact le_of_eq (congrArg (Jfun K ell) (hall y).symm)
    · intro y _
      exact hall y

end QW5.S2bClose
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
