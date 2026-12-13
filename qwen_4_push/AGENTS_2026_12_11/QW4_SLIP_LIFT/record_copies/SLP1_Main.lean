import SLP1_Defs

/-! # SLP1 main statements (frozen). Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* FITTED. -/

noncomputable section
namespace SLP1
open Set Filter Asymptotics

/-- L1: with A = B and R = r B the bulk density is 2K times SRA1's reduced density plus the total derivative
2 (N r B)'. -/
theorem dbulk_iso {K : ℝ} (hK : K ≠ 0) (a0 Lam mu : ℝ) {N B : ℝ → ℝ} {r : ℝ} (hN : DifferentiableAt ℝ N r)
    (hB : DifferentiableAt ℝ B r) (hb : B r ≠ 0) :
    Dbulk a0 Lam mu (N r) (deriv N r) (B r) (deriv (fun t => t * B t) r) (r * B r) =
      2 * K * SRA1.lstar a0 Lam mu K r (N r) (deriv N r) (B r) (deriv B r)
        + 2 * deriv (fun t => N t * t * B t) r := by
  have hd1 : deriv (fun t => t * B t) r = B r + r * deriv B r := by
    have h : HasDerivAt (fun t => t * B t) (1 * B r + r * deriv B r) r := (hasDerivAt_id' r).mul hB.hasDerivAt
    rw [h.deriv]; ring
  have hd2 : deriv (fun t => N t * t * B t) r = deriv N r * r * B r + N r * B r + N r * r * deriv B r := by
    have h : HasDerivAt (fun t => N t * t * B t) ((deriv N r * r + N r * 1) * B r + N r * r * deriv B r) r :=
      (hN.hasDerivAt.mul (hasDerivAt_id' r)).mul hB.hasDerivAt
    rw [h.deriv]; ring
  rw [hd1, hd2]
  unfold Dbulk SRA1.lstar SRA1.lgrav SRA1.lmatstar
  set H := SRA1.legH (|deriv N r| / (a0 * N r * B r))
  set X := 1 / N r - 1
  field_simp
  ring

/-- L2: the A slot of D, divided by N, is the stated residual (a0, N, A > 0). -/
theorem dbulk_dA {a0 n a : ℝ} (ha0 : 0 < a0) (hn : 0 < n) (ha : 0 < a) (Lam mu n1 r1 rr : ℝ) :
    HasDerivAt (fun x => Dbulk a0 Lam mu n n1 x r1 rr) (n * Erad a0 Lam mu n n1 a r1 rr) a := by
  have hne : a0 * n * a ≠ 0 := by positivity
  have hu : HasDerivAt (fun x => |n1| / (a0 * n * x)) (-(|n1| / (a0 * n * a)) / a) a := by
    have h : HasDerivAt (fun x => |n1| / (a0 * n * x)) ((0 * (a0 * n * a) - |n1| * (a0 * n * 1)) / (a0 * n * a) ^ 2) a :=
      (hasDerivAt_const a |n1|).div ((hasDerivAt_id' a).const_mul (a0 * n)) (by simpa using hne)
    convert h using 1
    field_simp
    ring
  have hpos : 0 < 1 + |n1| / (a0 * n * a) := by positivity
  have hL : HasDerivAt (fun x => SRA1.legH (|n1| / (a0 * n * x)))
      (-(|n1| / (a0 * n * a)) / a - -(|n1| / (a0 * n * a)) / a / (1 + |n1| / (a0 * n * a))) a := by
    unfold SRA1.legH
    exact hu.sub ((hu.const_add 1).log hpos.ne')
  have e := hasDerivAt_id' a
  have h := ((((e.add ((hasDerivAt_const a (r1 ^ 2)).div e ha.ne')).sub ((e.const_mul Lam).mul_const (rr ^ 2))).const_mul
    n).add ((hasDerivAt_const a (2 * n1 * rr * r1)).div e ha.ne')).add (((e.const_mul n).mul_const (rr ^ 2)).mul
      ((hL.const_mul (2 * a0 ^ 2)).const_add (mu ^ 2 * (1 / n - 1) ^ 2)))
  unfold Dbulk
  refine h.congr_deriv ?_
  unfold Erad SRA1.legH
  set u := |n1| / (a0 * n * a)
  set Lg := Real.log (1 + u)
  have h1u : 1 + u ≠ 0 := hpos.ne'
  field_simp
  ring

/-- L2': the same as a quotient of Mathlib's derivative. -/
theorem erad_eq_deriv {a0 n a : ℝ} (ha0 : 0 < a0) (hn : 0 < n) (ha : 0 < a) (Lam mu n1 r1 rr : ℝ) :
    deriv (fun x => Dbulk a0 Lam mu n n1 x r1 rr) a / n = Erad a0 Lam mu n n1 a r1 rr := by
  rw [(dbulk_dA ha0 hn ha Lam mu n1 r1 rr).deriv]
  field_simp

/-- L3: log(1+u) - u/(1+u) lies in [0, u^2/2] for u >= 0. -/
theorem log_gap {u : ℝ} (hu : 0 ≤ u) :
    0 ≤ Real.log (1 + u) - u / (1 + u) ∧ Real.log (1 + u) - u / (1 + u) ≤ u ^ 2 / 2 := by
  have h1 : 0 < 1 + u := by linarith
  have hv : u / (1 + u) = 1 - (1 + u)⁻¹ := by field_simp; ring
  refine ⟨?_, ?_⟩
  · have := Real.one_sub_inv_le_log_of_pos h1
    linarith
  · set v := u / (1 + u) with hvdef
    have hv0 : 0 ≤ v := by positivity
    have hid : v + u ^ 2 / 2 + v ^ 2 / 2 - u = u ^ 4 / (2 * (1 + u) ^ 2) := by
      rw [hvdef]; field_simp; ring
    have hx0 : 0 ≤ v + u ^ 2 / 2 := by positivity
    have hq := Real.quadratic_le_exp_of_nonneg hx0
    have h4 : 0 ≤ u ^ 4 / (2 * (1 + u) ^ 2) := by positivity
    have hsq : v ^ 2 ≤ (v + u ^ 2 / 2) ^ 2 := by nlinarith [sq_nonneg u]
    have hle : 1 + u ≤ Real.exp (v + u ^ 2 / 2) := by nlinarith
    have := (Real.log_le_iff_le_exp h1).2 hle
    linarith

/-- L4a: the weak family vanishes at zeroth order. -/
theorem weak_zero (a0 Lam mu r φ ψ φ1 ψ1 : ℝ) : weak a0 Lam mu r φ ψ φ1 ψ1 0 = 0 := by
  simp [weak, Erad]

/-- L4b: first order: the derivative of the radial residual along the weak family at e = 0 is E1, for every mu and
every a0 > 0 (the law's and the clock's terms are second order; no |Phi'| << a0 assumed). -/
theorem weak_first_order {a0 : ℝ} (ha0 : 0 < a0) (Lam mu r φ ψ φ1 ψ1 : ℝ) :
    HasDerivAt (weak a0 Lam mu r φ ψ φ1 ψ1) (E1 Lam r φ1 ψ1) 0 := by
  -- the gravity part
  have e := hasDerivAt_id' (0 : ℝ)
  have hA := (e.mul_const ψ).const_sub 1
  have hN := (e.mul_const φ).const_add 1
  have hN1 := e.mul_const φ1
  have hR1 := ((e.mul_const ψ).const_sub 1).sub ((e.mul_const r).mul_const ψ1)
  have hR := hA.const_mul r
  have hL := e.mul_const Lam
  have hG : HasDerivAt (fun ε : ℝ => 1 - ((1 - ε * ψ - ε * r * ψ1) / (1 - ε * ψ)) ^ 2
      - 2 * (ε * φ1 / (1 + ε * φ)) * (r * (1 - ε * ψ)) * (1 - ε * ψ - ε * r * ψ1) / (1 - ε * ψ) ^ 2
      - ε * Lam * (r * (1 - ε * ψ)) ^ 2) _ 0 := ((((hR1.div hA (by simp)).pow 2).const_sub 1).sub
    (((((hN1.div hN (by simp)).const_mul 2).mul hR).mul hR1).div (hA.pow 2) (by simp))).sub (hL.mul (hR.pow 2))
  -- the clock and law part: bounded by s(e) e^2
  set M : ℝ → ℝ := fun ε => (r * (1 - ε * ψ)) ^ 2 * (mu ^ 2 * (1 / (1 + ε * φ) - 1) ^ 2 + 2 * a0 ^ 2 *
    (|ε * φ1| / (a0 * (1 + ε * φ) * (1 - ε * ψ)) / (1 + |ε * φ1| / (a0 * (1 + ε * φ) * (1 - ε * ψ)))
      - Real.log (1 + |ε * φ1| / (a0 * (1 + ε * φ) * (1 - ε * ψ))))) with hMdef
  set s : ℝ → ℝ := fun ε => (r * (1 - ε * ψ)) ^ 2 * (mu ^ 2 * φ ^ 2 / (1 + ε * φ) ^ 2
    + φ1 ^ 2 / ((1 + ε * φ) ^ 2 * (1 - ε * ψ) ^ 2)) with hsdef
  have key : ∀ ε, 0 < 1 + ε * φ → 0 < 1 - ε * ψ → |M ε| ≤ s ε * ε ^ 2 := by
    intro ε hn ha
    set n := 1 + ε * φ
    set a := 1 - ε * ψ
    set R := r * a
    set u := |ε * φ1| / (a0 * n * a) with hudef
    have hu0 : 0 ≤ u := by positivity
    obtain ⟨g0, g1⟩ := log_gap hu0
    have hX : (1 / n - 1) ^ 2 = ε ^ 2 * φ ^ 2 / n ^ 2 := by
      have : n - 1 = ε * φ := by simp [n]
      field_simp; nlinarith [this]
    have hu2 : u ^ 2 = ε ^ 2 * φ1 ^ 2 / (a0 ^ 2 * n ^ 2 * a ^ 2) := by
      rw [hudef, div_pow, sq_abs]; field_simp
    have hR2 : 0 ≤ R ^ 2 := sq_nonneg _
    have hMe : M ε = R ^ 2 * (mu ^ 2 * (1 / n - 1) ^ 2 + 2 * a0 ^ 2 * (u / (1 + u) - Real.log (1 + u))) := rfl
    have hse : s ε = R ^ 2 * (mu ^ 2 * φ ^ 2 / n ^ 2 + φ1 ^ 2 / (n ^ 2 * a ^ 2)) := rfl
    rw [hMe, hse, hX, abs_le]
    have hgg : 2 * a0 ^ 2 * (u / (1 + u) - Real.log (1 + u)) ≤ 0 :=
      mul_nonpos_of_nonneg_of_nonpos (by positivity) (by linarith)
    have hgl : -(ε ^ 2 * φ1 ^ 2 / (n ^ 2 * a ^ 2)) ≤ 2 * a0 ^ 2 * (u / (1 + u) - Real.log (1 + u)) := by
      have : a0 ^ 2 * u ^ 2 = ε ^ 2 * φ1 ^ 2 / (n ^ 2 * a ^ 2) := by rw [hu2]; field_simp
      nlinarith [sq_nonneg a0]
    have p1 : 0 ≤ ε ^ 2 * φ1 ^ 2 / (n ^ 2 * a ^ 2) := by positivity
    have p2 : 0 ≤ mu ^ 2 * (ε ^ 2 * φ ^ 2 / n ^ 2) := by positivity
    constructor
    · have : -(R ^ 2 * (mu ^ 2 * φ ^ 2 / n ^ 2 + φ1 ^ 2 / (n ^ 2 * a ^ 2)) * ε ^ 2) ≤
          R ^ 2 * (mu ^ 2 * (ε ^ 2 * φ ^ 2 / n ^ 2) - ε ^ 2 * φ1 ^ 2 / (n ^ 2 * a ^ 2)) := by
        have : R ^ 2 * (mu ^ 2 * φ ^ 2 / n ^ 2 + φ1 ^ 2 / (n ^ 2 * a ^ 2)) * ε ^ 2 =
            R ^ 2 * (mu ^ 2 * (ε ^ 2 * φ ^ 2 / n ^ 2) + ε ^ 2 * φ1 ^ 2 / (n ^ 2 * a ^ 2)) := by ring
        rw [this]; nlinarith [mul_nonneg hR2 p2]
      exact le_trans this (mul_le_mul_of_nonneg_left (by linarith) hR2)
    · have : R ^ 2 * (mu ^ 2 * (ε ^ 2 * φ ^ 2 / n ^ 2)) ≤
          R ^ 2 * (mu ^ 2 * φ ^ 2 / n ^ 2 + φ1 ^ 2 / (n ^ 2 * a ^ 2)) * ε ^ 2 := by
        have : R ^ 2 * (mu ^ 2 * φ ^ 2 / n ^ 2 + φ1 ^ 2 / (n ^ 2 * a ^ 2)) * ε ^ 2 =
            R ^ 2 * (mu ^ 2 * (ε ^ 2 * φ ^ 2 / n ^ 2)) + R ^ 2 * (ε ^ 2 * φ1 ^ 2 / (n ^ 2 * a ^ 2)) := by ring
        rw [this]; nlinarith [mul_nonneg hR2 p1]
      exact le_trans (mul_le_mul_of_nonneg_left (by linarith) hR2) this
  have cN : ContinuousAt (fun ε : ℝ => 1 + ε * φ) 0 := by fun_prop
  have cA : ContinuousAt (fun ε : ℝ => 1 - ε * ψ) 0 := by fun_prop
  have cR : ContinuousAt (fun ε : ℝ => r * (1 - ε * ψ)) 0 := by fun_prop
  have cs : ContinuousAt s 0 := (cR.pow 2).mul ((continuousAt_const.div (cN.pow 2) (by simp)).add
    (continuousAt_const.div ((cN.pow 2).mul (cA.pow 2)) (by simp)))
  have ev1 := continuousAt_const.eventually_lt cN (show (0 : ℝ) < 1 + 0 * φ by simp)
  have ev2 := continuousAt_const.eventually_lt cA (show (0 : ℝ) < 1 - 0 * ψ by simp)
  have ev3 := cs.eventually_lt continuousAt_const (lt_add_one (s 0))
  have hb : ∀ᶠ ε in nhds (0 : ℝ), |M ε| ≤ (s 0 + 1) * ε ^ 2 := by
    filter_upwards [ev1, ev2, ev3] with ε h1 h2 h3
    exact le_trans (key ε h1 h2) (mul_le_mul_of_nonneg_right h3.le (sq_nonneg ε))
  have hM0 : M 0 = 0 := by simp [hMdef]
  have hM : HasDerivAt M 0 0 := by
    rw [hasDerivAt_iff_isLittleO]
    simp only [hM0, sub_zero, smul_zero]
    have h1 : M =O[nhds 0] (fun x : ℝ => x ^ 2) := IsBigO.of_bound (s 0 + 1) (hb.mono fun ε h => by
      simpa [Real.norm_eq_abs, abs_of_nonneg (sq_nonneg ε)] using h)
    exact h1.trans_isLittleO (isLittleO_pow_id (by norm_num))
  have hsplit : weak a0 Lam mu r φ ψ φ1 ψ1 = fun ε => (1 - ((1 - ε * ψ - ε * r * ψ1) / (1 - ε * ψ)) ^ 2
      - 2 * (ε * φ1 / (1 + ε * φ)) * (r * (1 - ε * ψ)) * (1 - ε * ψ - ε * r * ψ1) / (1 - ε * ψ) ^ 2
      - ε * Lam * (r * (1 - ε * ψ)) ^ 2) + M ε := by
    funext ε; rfl
  rw [hsplit]
  refine (hG.add hM).congr_deriv ?_
  simp [E1]
  ring

/-- L4c: on the slip law Psi' - Phi' = Lam r/2 + c/r^2 (r != 0), E1 = 2c/r. -/
theorem E1_slip {Lam c r φ1 ψ1 : ℝ} (hr : r ≠ 0) (h : ψ1 - φ1 = Lam * r / 2 + c / r ^ 2) :
    E1 Lam r φ1 ψ1 = 2 * c / r := by
  unfold E1
  rw [h]
  field_simp
  ring

/-- L4d: on TPS1's solution family (both TPS1 equations on a preconnected admissible U) there is c with the first
integral, the first-order radial residual is 2c/r at every r in U, and it vanishes at one point of U iff c = 0;
if it vanishes on U (non-empty), the slip is Lam r/2 on U. Radial stress (baryon pressure, layers, gamma) set to 0. -/
theorem radial_fixes_c {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (mu Lam : ℝ) (ρ : ℝ → ℝ) {U : Set ℝ}
    {Φ Ψ : ℝ → ℝ} (hT : TPS1.TData U Φ Ψ) (hc : IsPreconnected U)
    (heq : ∀ r ∈ U, TPS1.EPhi a0 K mu Lam ρ Φ Ψ r = 0 ∧ TPS1.EPsi K Lam Φ Ψ r = 0) :
    ∃ c : ℝ, (∀ r ∈ U, HasDerivAt (weak a0 Lam mu r (Φ r) (Ψ r) (deriv Φ r) (deriv Ψ r)) (2 * c / r) 0) ∧
      (∀ r ∈ U, (E1 Lam r (deriv Φ r) (deriv Ψ r) = 0 ↔ c = 0)) ∧
      ((∀ r ∈ U, E1 Lam r (deriv Φ r) (deriv Ψ r) = 0) → U.Nonempty →
        ∀ r ∈ U, deriv Ψ r - deriv Φ r = Lam * r / 2) := by
  obtain ⟨_, c, hs⟩ := (TPS1.two_iff_one ha hK mu Lam ρ hT hc).1 heq
  have slip := TPS1.slip_value hT.pos hs
  have hz : ∀ r ∈ U, (E1 Lam r (deriv Φ r) (deriv Ψ r) = 0 ↔ c = 0) := by
    intro r hr
    have hr0 : r ≠ 0 := ne_of_gt (hT.pos r hr)
    rw [E1_slip hr0 (slip r hr)]
    constructor
    · intro h
      rcases div_eq_zero_iff.1 h with h | h
      · linarith
      · exact absurd h hr0
    · intro h; simp [h]
  refine ⟨c, ?_, hz, ?_⟩
  · intro r hr
    have h := weak_first_order ha Lam mu r (Φ r) (Ψ r) (deriv Φ r) (deriv Ψ r)
    rwa [E1_slip (ne_of_gt (hT.pos r hr)) (slip r hr)] at h
  · intro hE hne r hr
    obtain ⟨r0, hr0⟩ := hne
    have c0 := (hz r0 hr0).1 (hE r0 hr0)
    have := slip r hr
    rw [c0] at this
    simpa using this

/-- L5a: witness with c = 0 and Lam = 1 != 0: Phi' = -Lam r/3, Psi' = Lam r/6, first integral with c = 0 on r > 0,
E1 = 0 everywhere, and the slip Lam r/2 is not zero. -/
theorem witness_c0 :
    (∀ r ∈ Ioi (0 : ℝ), r ^ 2 * (deriv PsiS r - deriv PhiS r) = 1 * r ^ 3 / 2 + 0) ∧
      (∀ r, E1 1 r (deriv PhiS r) (deriv PsiS r) = 0) ∧ deriv PsiS 1 - deriv PhiS 1 ≠ 0 := by
  have dP : ∀ r, deriv PhiS r = -(r / 3) := by
    intro r
    have h : HasDerivAt PhiS _ r := ((hasDerivAt_pow 2 r).div_const 6).neg
    rw [h.deriv]; norm_num; ring
  have dS : ∀ r, deriv PsiS r = r / 6 := by
    intro r
    have h : HasDerivAt PsiS _ r := (hasDerivAt_pow 2 r).div_const 12
    rw [h.deriv]; norm_num; ring
  refine ⟨?_, ?_, ?_⟩
  · intro r _; rw [dP, dS]; ring
  · intro r; rw [dP, dS]; unfold E1; ring
  · rw [dP, dS]; norm_num

/-- L5b: planted c = 1 at r = 1 gives +2 in the linear expression (Lam = 0, Phi' = 0, Psi' = 1). -/
theorem witness_planted : E1 0 1 0 1 = 2 := by
  norm_num [E1]

/-- L5c: TPS1's family (both TPS1 equations, every c, Lam = 1): E1 = 2c/r; it is +2 at c = 1, r = 1 and the radial
equation at r = 1 holds iff c = 0. -/
theorem witness_cfree :
    (∀ c : ℝ, ∀ r ∈ Ioi (0 : ℝ), E1 1 r (deriv TPS1.Phiw r) (deriv (TPS1.Psiw c) r) = 2 * c / r) ∧
      E1 1 1 (deriv TPS1.Phiw 1) (deriv (TPS1.Psiw 1) 1) = 2 ∧
      ∀ c : ℝ, (E1 1 1 (deriv TPS1.Phiw 1) (deriv (TPS1.Psiw c) 1) = 0 ↔ c = 0) := by
  have h1 : ∀ c : ℝ, ∀ r ∈ Ioi (0 : ℝ), E1 1 r (deriv TPS1.Phiw r) (deriv (TPS1.Psiw c) r) = 2 * c / r := by
    intro c r hr
    have hs := TPS1.slip_value (U := Ioi (0 : ℝ)) (fun t ht => ht) (fun t ht => (TPS1.c_free.1 c t ht).2.2) r hr
    exact E1_slip (ne_of_gt hr) hs
  refine ⟨h1, ?_, ?_⟩
  · rw [h1 1 1 (by norm_num)]; norm_num
  · intro c; rw [h1 c 1 (by norm_num)]; constructor <;> intro h <;> simp_all

/-- L5d: the hypotheses of `radial_fixes_c` are met (TPS1's eqs_witness), with the radial residual's derivative
2c/r at r = 1 for every c. -/
theorem radial_fixes_c_witness (c : ℝ) :
    TPS1.TData (Ioi 0) TPS1.Phiw (TPS1.Psiw c) ∧ IsPreconnected (Ioi (0 : ℝ)) ∧
      (∀ r ∈ Ioi (0 : ℝ), TPS1.EPhi 1 1 1 1 TPS1.rhow TPS1.Phiw (TPS1.Psiw c) r = 0 ∧
        TPS1.EPsi 1 1 TPS1.Phiw (TPS1.Psiw c) r = 0) ∧
      HasDerivAt (weak 1 1 1 1 (TPS1.Phiw 1) (TPS1.Psiw c 1) (deriv TPS1.Phiw 1) (deriv (TPS1.Psiw c) 1))
        (2 * c) 0 := by
  obtain ⟨hT, hc, _, heq, _, _⟩ := TPS1.eqs_witness c
  refine ⟨hT, hc, fun r hr => ⟨(heq r hr).1, (heq r hr).2⟩, ?_⟩
  have h := weak_first_order one_pos 1 1 1 (TPS1.Phiw 1) (TPS1.Psiw c 1) (deriv TPS1.Phiw 1)
    (deriv (TPS1.Psiw c) 1)
  rwa [(witness_cfree.1 c 1 (by norm_num)), div_one] at h

end SLP1
end
