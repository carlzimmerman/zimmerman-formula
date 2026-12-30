import Mathlib

/-!
# W2A — full-record spherical static reduction: definitions and branch algebra
-/

namespace W2A

open Real

noncomputable section

/-- Record parameters: `a0 > 0`, `0 < eps < D0 < 1`. -/
structure Params where
  a0 : ℝ
  D0 : ℝ
  eps : ℝ
  a0_pos : 0 < a0
  D0_pos : 0 < D0
  D0_lt_one : D0 < 1
  eps_pos : 0 < eps
  eps_lt_D0 : eps < D0

/-- The record's right-hand side: `D = max(D0, E/(1+E)) + eps E`. -/
def rhs (D0 eps E : ℝ) : ℝ := max D0 (E / (1 + E)) + eps * E

/-- The recorded constitutive relation between `D = g_c/a0` and `E = g/a0`. -/
def Constitutive (D0 eps D E : ℝ) : Prop :=
  0 ≤ E ∧ (D < D0 → E = 0) ∧ (D0 ≤ D → D = max D0 (E / (1 + E)) + eps * E)

/-- The calm spherical static balance: `g_N = a0 (E - D)` with `0 <= D`. -/
def Static (a0 D0 eps gN D E : ℝ) : Prop :=
  Constitutive D0 eps D E ∧ 0 ≤ D ∧ gN = a0 * (E - D)

/-- `E` at the threshold: where `E/(1+E) = D0`. -/
def Ec (D0 : ℝ) : ℝ := D0 / (1 - D0)

/-- `D` at the threshold: where the `max` stops returning `D0`. -/
def Dthr (D0 eps : ℝ) : ℝ := D0 + eps * Ec D0

/-- The Newtonian pull at the threshold. -/
def gNthr (a0 D0 eps : ℝ) : ℝ := a0 * D0 * (D0 - eps) / (1 - D0)

/-- The record's general-body function `mu(x) = x/(1+x) - eps`. -/
def mu (eps x : ℝ) : ℝ := x / (1 + x) - eps

/-- The familiar outer-branch law `g_N = g^2/(a0+g) - eps g`. -/
def outerLaw (a0 eps gN g : ℝ) : Prop := gN = g ^ 2 / (a0 + g) - eps * g

/-- The active-branch value of `g_N` as a function of `E >= 0`. -/
def Gfun (p : Params) (E : ℝ) : ℝ := p.a0 * (E - rhs p.D0 p.eps E)

/-! ## Basic positivity -/

lemma one_sub_D0_pos (p : Params) : 0 < 1 - p.D0 := sub_pos.mpr p.D0_lt_one
lemma one_sub_eps_pos (p : Params) : 0 < 1 - p.eps := by linarith [p.eps_lt_D0, p.D0_lt_one]
lemma Ec_pos (p : Params) : 0 < Ec p.D0 := div_pos p.D0_pos (one_sub_D0_pos p)
lemma Ec_nonneg (p : Params) : 0 ≤ Ec p.D0 := (Ec_pos p).le
lemma Ec_mul (p : Params) : Ec p.D0 * (1 - p.D0) = p.D0 := by
  unfold Ec; field_simp [(one_sub_D0_pos p).ne']
lemma one_add_Ec (p : Params) : 1 + Ec p.D0 = 1 / (1 - p.D0) := by
  unfold Ec; field_simp [(one_sub_D0_pos p).ne']; ring
lemma Ec_sub_D0 (p : Params) : Ec p.D0 - p.D0 = Ec p.D0 * p.D0 := by
  unfold Ec; field_simp [(one_sub_D0_pos p).ne']; ring
lemma gNthr_eq (p : Params) : gNthr p.a0 p.D0 p.eps = p.a0 * (Ec p.D0 * (p.D0 - p.eps)) := by
  unfold gNthr Ec; field_simp [(one_sub_D0_pos p).ne']
lemma gNthr_pos (p : Params) : 0 < gNthr p.a0 p.D0 p.eps := by
  rw [gNthr_eq]; exact mul_pos p.a0_pos (mul_pos (Ec_pos p) (by linarith [p.eps_lt_D0]))
lemma Dthr_pos (p : Params) : 0 < Dthr p.D0 p.eps := by
  unfold Dthr; exact add_pos p.D0_pos (mul_pos p.eps_pos (Ec_pos p))
lemma D0_two_sub_D0_gt_eps (p : Params) : p.eps < p.D0 * (2 - p.D0) := by
  nlinarith [p.eps_lt_D0, p.D0_lt_one, p.D0_pos]

/-! ## Threshold algebra -/

lemma max_le_iff (p : Params) {E : ℝ} (hE : 0 ≤ E) :
    p.D0 ≤ E / (1 + E) ↔ Ec p.D0 ≤ E := by
  have h1 : 0 < 1 + E := by linarith
  unfold Ec
  rw [le_div_iff₀ h1, div_le_iff₀ (one_sub_D0_pos p)]
  constructor <;> intro h <;> nlinarith

lemma max_lt_iff (p : Params) {E : ℝ} (hE : 0 ≤ E) :
    p.D0 < E / (1 + E) ↔ Ec p.D0 < E := by
  have h1 : 0 < 1 + E := by linarith
  unfold Ec
  rw [lt_div_iff₀ h1, div_lt_iff₀ (one_sub_D0_pos p)]
  constructor <;> intro h <;> nlinarith

lemma rhs_outer_iff (p : Params) {E : ℝ} (hE : 0 ≤ E) :
    rhs p.D0 p.eps E = E / (1 + E) + p.eps * E ↔ Ec p.D0 ≤ E := by
  unfold rhs
  constructor
  · intro h
    have hmax : max p.D0 (E / (1 + E)) = E / (1 + E) := by linarith
    have hle : p.D0 ≤ E / (1 + E) := by rw [← hmax]; exact le_max_left _ _
    exact (max_le_iff p hE).mp hle
  · intro h
    have hmax : max p.D0 (E / (1 + E)) = E / (1 + E) :=
      max_eq_right ((max_le_iff p hE).mpr h)
    rw [hmax]

lemma rhs_linear_iff (p : Params) {E : ℝ} (hE : 0 ≤ E) :
    rhs p.D0 p.eps E = p.D0 + p.eps * E ↔ E ≤ Ec p.D0 := by
  unfold rhs
  constructor
  · intro h
    have hmax : max p.D0 (E / (1 + E)) = p.D0 := by linarith
    have hle : E / (1 + E) ≤ p.D0 := max_eq_left_iff.mp hmax
    by_contra hlt
    have hgt : Ec p.D0 < E := lt_of_not_ge hlt
    exact absurd ((max_lt_iff p hE).mpr hgt) (not_lt.mpr hle)
  · intro h
    have hle : E / (1 + E) ≤ p.D0 := by
      by_contra hcon
      have hgt : Ec p.D0 < E := (max_lt_iff p hE).mp (lt_of_not_ge hcon)
      linarith
    rw [max_eq_left hle]

/-! ## Pure algebra: the outer-branch identity and the mu flux -/

lemma outer_identity (p : Params) {E : ℝ} (hE : 0 ≤ E) :
    p.a0 * (E - (E / (1 + E) + p.eps * E))
      = (p.a0 * E) ^ 2 / (p.a0 + p.a0 * E) - p.eps * (p.a0 * E) := by
  have h1 : (1 : ℝ) + E ≠ 0 := by linarith
  have h2 : p.a0 + p.a0 * E ≠ 0 := by nlinarith [p.a0_pos, hE]
  field_simp [h1, h2]
  ring_nf

lemma mu_flux_eq (p : Params) {g : ℝ} (hg : 0 ≤ g) :
    mu p.eps (g / p.a0) * g = g ^ 2 / (p.a0 + g) - p.eps * g := by
  unfold mu
  have ha0 : p.a0 ≠ 0 := p.a0_pos.ne'
  have hne : p.a0 + g ≠ 0 := by nlinarith [p.a0_pos, hg]
  have h1 : 1 + g / p.a0 = (p.a0 + g) / p.a0 := by field_simp
  have h2 : (g / p.a0) / (1 + g / p.a0) * g = g ^ 2 / (p.a0 + g) := by
    rw [h1]
    field_simp [ha0, hne]
  have h3 : ((g / p.a0) / (1 + g / p.a0) - p.eps) * g
      = (g / p.a0) / (1 + g / p.a0) * g - p.eps * g := by ring
  rw [h3, h2]

/-! ## Shape of the active branch -/

lemma Gfun_of_le_Ec (p : Params) {E : ℝ} (hE : 0 ≤ E) (h : E ≤ Ec p.D0) :
    Gfun p E = p.a0 * ((1 - p.eps) * E - p.D0) := by
  unfold Gfun
  rw [rhs_linear_iff p hE |>.mpr h]
  ring

lemma Gfun_of_Ec_le (p : Params) {E : ℝ} (hE : 0 ≤ E) (h : Ec p.D0 ≤ E) :
    Gfun p E = p.a0 * (E ^ 2 / (1 + E) - p.eps * E) := by
  unfold Gfun
  rw [rhs_outer_iff p hE |>.mpr h]
  field_simp
  ring

lemma Gfun_Ec (p : Params) : Gfun p (Ec p.D0) = gNthr p.a0 p.D0 p.eps := by
  rw [Gfun_of_le_Ec p (Ec_nonneg p) le_rfl, gNthr_eq]
  have h : (1 - p.eps) * Ec p.D0 - p.D0 = Ec p.D0 * (p.D0 - p.eps) := by
    nlinarith [Ec_sub_D0 p]
  rw [h]

lemma Gfun_zero (p : Params) : Gfun p 0 = -p.a0 * p.D0 := by
  rw [Gfun_of_le_Ec p (le_refl (0 : ℝ)) (Ec_nonneg p)]
  ring

lemma Gfun_outer_sub (p : Params) {x y : ℝ} (hx : Ec p.D0 ≤ x) (hy : Ec p.D0 ≤ y)
    (hx0 : 0 ≤ x) (hy0 : 0 ≤ y) :
    Gfun p y - Gfun p x
      = p.a0 * (y - x) * (1 - 1 / ((1 + y) * (1 + x)) - p.eps) := by
  rw [Gfun_of_Ec_le p hx0 hx, Gfun_of_Ec_le p hy0 hy]
  have h1 : (1 : ℝ) + y ≠ 0 := by linarith
  have h2 : (1 : ℝ) + x ≠ 0 := by linarith
  field_simp [h1, h2]
  ring

lemma outer_bracket_ge (p : Params) {x y : ℝ} (hx : Ec p.D0 ≤ x) (hy : Ec p.D0 ≤ y) :
    p.D0 * (2 - p.D0) - p.eps ≤ 1 - 1 / ((1 + y) * (1 + x)) - p.eps := by
  have h1x : 1 + Ec p.D0 ≤ 1 + x := by linarith
  have h1y : 1 + Ec p.D0 ≤ 1 + y := by linarith
  have hpos : 0 < (1 + Ec p.D0) * (1 + Ec p.D0) := by
    have := Ec_pos p
    positivity
  have hle : (1 + Ec p.D0) * (1 + Ec p.D0) ≤ (1 + y) * (1 + x) :=
    mul_le_mul h1y h1x (by linarith [Ec_pos p]) (by linarith [Ec_pos p])
  have hle2 : 1 / ((1 + y) * (1 + x)) ≤ 1 / ((1 + Ec p.D0) * (1 + Ec p.D0)) :=
    one_div_le_one_div_of_le hpos hle
  have hval : 1 / ((1 + Ec p.D0) * (1 + Ec p.D0)) = (1 - p.D0) ^ 2 := by
    rw [one_add_Ec p]; field_simp [(one_sub_D0_pos p).ne']
  linarith

lemma Gfun_trans_lt (p : Params) {x y : ℝ} (hx : 0 ≤ x) (hxy : x < y) (hy : y ≤ Ec p.D0) :
    Gfun p x < Gfun p y := by
  have hxEc : x ≤ Ec p.D0 := le_trans hxy.le hy
  rw [Gfun_of_le_Ec p hx hxEc, Gfun_of_le_Ec p (le_trans hx hxy.le) hy]
  apply mul_lt_mul_of_pos_left _ p.a0_pos
  nlinarith [one_sub_eps_pos p]

lemma Gfun_outer_lt (p : Params) {x y : ℝ} (hx : Ec p.D0 ≤ x) (hxy : x < y) :
    Gfun p x < Gfun p y := by
  have hx0 : 0 ≤ x := le_trans (Ec_nonneg p) hx
  have hy0 : 0 ≤ y := le_trans hx0 hxy.le
  have hyx : Ec p.D0 ≤ y := le_trans hx hxy.le
  have h := Gfun_outer_sub p hx hyx hx0 hy0
  have hpos : 0 < p.a0 * (y - x) * (1 - 1 / ((1 + y) * (1 + x)) - p.eps) := by
    apply mul_pos (mul_pos p.a0_pos (by linarith))
    have := outer_bracket_ge p hx hyx
    linarith [D0_two_sub_D0_gt_eps p]
  linarith

lemma Gfun_strictMonoOn (p : Params) : StrictMonoOn (Gfun p) (Set.Ici 0) := by
  intro x hx y hy hxy
  have hx0 : 0 ≤ x := hx
  by_cases hyEc : y ≤ Ec p.D0
  · exact Gfun_trans_lt p hx0 hxy hyEc
  · have hyEc' : Ec p.D0 < y := lt_of_not_ge hyEc
    have h1 : Gfun p (Ec p.D0) ≤ Gfun p y := (Gfun_outer_lt p le_rfl hyEc').le
    by_cases hxle : x ≤ Ec p.D0
    · rcases eq_or_lt_of_le hxle with hxeq | hxlt
      · rw [hxeq]; exact Gfun_outer_lt p le_rfl hyEc'
      · have h0 := Gfun_trans_lt p hx0 hxlt le_rfl
        have h1 := (Gfun_outer_lt p le_rfl hyEc').le
        linarith
    · have hxgt : Ec p.D0 < x := lt_of_not_ge hxle
      exact Gfun_outer_lt p hxgt.le hxy


/-! ## Branch characterisation of the active branch -/

lemma Gfun_monotoneOn (p : Params) : MonotoneOn (Gfun p) (Set.Ici 0) :=
  (Gfun_strictMonoOn p).monotoneOn

lemma Gfun_injOn (p : Params) : Set.InjOn (Gfun p) (Set.Ici 0) :=
  (Gfun_strictMonoOn p).injOn

lemma Gfun_le_Ec_iff (p : Params) {E : ℝ} (hE : 0 ≤ E) :
    E ≤ Ec p.D0 ↔ Gfun p E ≤ gNthr p.a0 p.D0 p.eps := by
  constructor
  · intro h
    rw [← Gfun_Ec p]
    exact (Gfun_strictMonoOn p).monotoneOn (Set.mem_Ici.mpr hE) (Set.mem_Ici.mpr (Ec_nonneg p)) h
  · intro h
    by_contra hlt
    have hgt : Ec p.D0 < E := lt_of_not_ge hlt
    have h' := Gfun_strictMonoOn p (Set.mem_Ici.mpr (Ec_nonneg p)) (Set.mem_Ici.mpr hE) hgt
    rw [Gfun_Ec p] at h'
    linarith

lemma Gfun_Ec_le_iff (p : Params) {E : ℝ} (hE : 0 ≤ E) :
    Ec p.D0 ≤ E ↔ gNthr p.a0 p.D0 p.eps ≤ Gfun p E := by
  constructor
  · intro h
    rw [← Gfun_Ec p]
    exact (Gfun_strictMonoOn p).monotoneOn (Set.mem_Ici.mpr (Ec_nonneg p)) (Set.mem_Ici.mpr hE) h
  · intro h
    by_contra hlt
    have hgt : E < Ec p.D0 := lt_of_not_ge hlt
    have h' := Gfun_strictMonoOn p (Set.mem_Ici.mpr hE) (Set.mem_Ici.mpr (Ec_nonneg p)) hgt
    rw [Gfun_Ec p] at h'
    linarith

theorem branch_summary (p : Params) {gN E : ℝ} (hE : 0 ≤ E) (hG : Gfun p E = gN) :
    (E < Ec p.D0 ↔ gN < gNthr p.a0 p.D0 p.eps) ∧
    (E = Ec p.D0 ↔ gN = gNthr p.a0 p.D0 p.eps) ∧
    (Ec p.D0 < E ↔ gNthr p.a0 p.D0 p.eps < gN) := by
  refine ⟨?_, ?_, ?_⟩
  · constructor
    · intro h
      rw [← hG]
      have h' := Gfun_strictMonoOn p (Set.mem_Ici.mpr hE) (Set.mem_Ici.mpr (Ec_nonneg p)) h
      rwa [Gfun_Ec p] at h'
    · intro h
      by_contra hcon
      have hle : Ec p.D0 ≤ E := le_of_not_gt hcon
      rw [← hG, ← Gfun_Ec p] at h
      exact absurd h (not_lt.mpr ((Gfun_strictMonoOn p).monotoneOn
        (Set.mem_Ici.mpr (Ec_nonneg p)) (Set.mem_Ici.mpr hE) hle))
  · constructor
    · intro h
      rw [← hG, h]
      exact Gfun_Ec p
    · intro h
      have h' : Gfun p E = Gfun p (Ec p.D0) := by rw [hG, h, Gfun_Ec p]
      exact Gfun_injOn p (Set.mem_Ici.mpr hE) (Set.mem_Ici.mpr (Ec_nonneg p)) h'
  · constructor
    · intro h
      rw [← hG]
      have h' := Gfun_strictMonoOn p (Set.mem_Ici.mpr (Ec_nonneg p)) (Set.mem_Ici.mpr hE) h
      rwa [Gfun_Ec p] at h'
    · intro h
      by_contra hcon
      have hle : E ≤ Ec p.D0 := le_of_not_gt hcon
      rw [← hG, ← Gfun_Ec p] at h
      exact absurd h (not_lt.mpr ((Gfun_strictMonoOn p).monotoneOn
        (Set.mem_Ici.mpr hE) (Set.mem_Ici.mpr (Ec_nonneg p)) hle))

/-! ## The outer-branch law: exact iff, and failure below threshold -/

theorem outerLaw_iff (p : Params) {gN D E : ℝ} (hD0 : p.D0 ≤ D)
    (hS : Static p.a0 p.D0 p.eps gN D E) :
    outerLaw p.a0 p.eps gN (p.a0 * E) ↔ Ec p.D0 ≤ E := by
  obtain ⟨hC, hDnn, hgN⟩ := hS
  have hE : 0 ≤ E := hC.1
  have hEq : D = rhs p.D0 p.eps E := hC.2.2 hD0
  have h1 : gN = p.a0 * (E - rhs p.D0 p.eps E) := by rw [hgN, hEq]
  have h2 := outer_identity p hE
  have ha0 : p.a0 ≠ 0 := p.a0_pos.ne'
  unfold outerLaw
  constructor
  · intro h
    have h' : gN = p.a0 * (E - (E / (1 + E) + p.eps * E)) := by
      rw [h2]; exact h
    have h3 : p.a0 * (E - rhs p.D0 p.eps E)
        = p.a0 * (E - (E / (1 + E) + p.eps * E)) := by
      rw [← h1, h']
    have h4 := mul_left_cancel₀ ha0 h3
    have h5 : rhs p.D0 p.eps E = E / (1 + E) + p.eps * E := by linarith
    exact (rhs_outer_iff p hE).mp h5
  · intro h
    have h5 : rhs p.D0 p.eps E = E / (1 + E) + p.eps * E := (rhs_outer_iff p hE).mpr h
    rw [h1, h5, h2]

theorem outerLaw_iff_gNthr (p : Params) {gN D E : ℝ} (hD0 : p.D0 ≤ D)
    (hS : Static p.a0 p.D0 p.eps gN D E) :
    outerLaw p.a0 p.eps gN (p.a0 * E) ↔ gNthr p.a0 p.D0 p.eps ≤ gN := by
  obtain ⟨hC, hDnn, hgN⟩ := hS
  have hE : 0 ≤ E := hC.1
  have hg : gN = Gfun p E := by unfold Gfun rhs; rw [hgN, hC.2.2 hD0]
  rw [outerLaw_iff p hD0 ⟨hC, hDnn, hgN⟩, hg]
  exact Gfun_Ec_le_iff p hE

theorem outerLaw_false_below (p : Params) {gN D E : ℝ} (hD0 : p.D0 ≤ D)
    (hD : D < Dthr p.D0 p.eps) (hS : Static p.a0 p.D0 p.eps gN D E) :
    ¬ outerLaw p.a0 p.eps gN (p.a0 * E) := by
  obtain ⟨hC, hDnn, hgN⟩ := hS
  have hE : 0 ≤ E := hC.1
  have hEq : D = rhs p.D0 p.eps E := hC.2.2 hD0
  intro hout
  have hEc : Ec p.D0 ≤ E := (outerLaw_iff p hD0 ⟨hC, hDnn, hgN⟩).mp hout
  have hout' : rhs p.D0 p.eps E = E / (1 + E) + p.eps * E := (rhs_outer_iff p hE).mpr hEc
  have h1 : p.D0 ≤ E / (1 + E) := (max_le_iff p hE).mpr hEc
  have h2 : Dthr p.D0 p.eps ≤ D := by
    rw [hEq, hout']
    unfold Dthr
    have h3 : p.eps * Ec p.D0 ≤ p.eps * E := mul_le_mul_of_nonneg_left hEc p.eps_pos.le
    linarith
  linarith

theorem outer_defect (p : Params) {gN D E : ℝ} (hD0 : p.D0 ≤ D)
    (hS : Static p.a0 p.D0 p.eps gN D E) (hE : E ≤ Ec p.D0) :
    (p.a0 * E) ^ 2 / (p.a0 + p.a0 * E) - p.eps * (p.a0 * E) - gN
      = p.a0 * (p.D0 - E / (1 + E)) := by
  obtain ⟨hC, hDnn, hgN⟩ := hS
  have hE0 : 0 ≤ E := hC.1
  have hEq : D = rhs p.D0 p.eps E := hC.2.2 hD0
  have hlin : rhs p.D0 p.eps E = p.D0 + p.eps * E := (rhs_linear_iff p hE0).mpr hE
  have h1 := outer_identity p hE0
  have h2 : gN = p.a0 * (E - (p.D0 + p.eps * E)) := by rw [hgN, hEq, hlin]
  rw [← h1, h2]
  field_simp
  ring

theorem outer_defect_pos (p : Params) {gN D E : ℝ} (hD0 : p.D0 ≤ D)
    (hS : Static p.a0 p.D0 p.eps gN D E) (hE : E < Ec p.D0) :
    0 < (p.a0 * E) ^ 2 / (p.a0 + p.a0 * E) - p.eps * (p.a0 * E) - gN := by
  rw [outer_defect p hD0 hS hE.le]
  have hE0 : 0 ≤ E := hS.1.1
  have hlt : E / (1 + E) < p.D0 := by
    by_contra hge
    exact absurd ((max_le_iff p hE0).mp (not_lt.mp hge)) (not_le.mpr hE)
  exact mul_pos p.a0_pos (by linarith)

/-! ## The threshold branch is linear -/

theorem transition_E (p : Params) {gN D E : ℝ} (hD0 : p.D0 ≤ D)
    (hD : D ≤ Dthr p.D0 p.eps) (hS : Static p.a0 p.D0 p.eps gN D E) :
    E = (D - p.D0) / p.eps := by
  obtain ⟨hC, hDnn, hgN⟩ := hS
  have hE : 0 ≤ E := hC.1
  have hEq : D = rhs p.D0 p.eps E := hC.2.2 hD0
  have hleE : E ≤ Ec p.D0 := by
    by_contra hlt
    have hltE : Ec p.D0 < E := lt_of_not_ge hlt
    have hmax : max p.D0 (E / (1 + E)) = E / (1 + E) :=
      max_eq_right ((max_le_iff p hE).mpr hltE.le)
    have hgt1 : p.D0 < E / (1 + E) := (max_lt_iff p hE).mpr hltE
    have hgt2 : p.eps * Ec p.D0 < p.eps * E := mul_lt_mul_of_pos_left hltE p.eps_pos
    have hDlt : Dthr p.D0 p.eps < D := by
      rw [hEq]
      unfold rhs Dthr
      rw [hmax]
      linarith
    linarith
  have hlin : rhs p.D0 p.eps E = p.D0 + p.eps * E := (rhs_linear_iff p hE).mpr hleE
  have hD : D = p.D0 + p.eps * E := by rw [hEq, hlin]
  field_simp [p.eps_pos.ne']
  linarith

theorem transition_form (p : Params) {gN D E : ℝ} (hD0 : p.D0 ≤ D)
    (hD : D ≤ Dthr p.D0 p.eps) (hS : Static p.a0 p.D0 p.eps gN D E) :
    gN = p.a0 * ((1 - p.eps) * E - p.D0) ∧ D = p.D0 + p.eps * E := by
  obtain ⟨hC, hDnn, hgN⟩ := hS
  have hEeq := transition_E p hD0 hD ⟨hC, hDnn, hgN⟩
  have hDb : D = p.D0 + p.eps * E := by
    rw [hEeq]; field_simp [p.eps_pos.ne']; ring
  refine ⟨?_, hDb⟩
  rw [hgN, hDb]; ring

/-! ## Existence: the active inverse, the dead branch, the no-solution line -/

noncomputable def Eactive (p : Params) (gN : ℝ) : ℝ :=
  if gN ≤ gNthr p.a0 p.D0 p.eps then
    (gN + p.a0 * p.D0) / (p.a0 * (1 - p.eps))
  else
    ((p.eps + gN / p.a0) +
        Real.sqrt ((p.eps + gN / p.a0) ^ 2 + 4 * (1 - p.eps) * (gN / p.a0))) /
      (2 * (1 - p.eps))

lemma Gfun_Eactive_le (p : Params) {gN : ℝ} (hg : -p.a0 * p.D0 ≤ gN)
    (hle : gN ≤ gNthr p.a0 p.D0 p.eps) :
    Eactive p gN = (gN + p.a0 * p.D0) / (p.a0 * (1 - p.eps)) ∧
      0 ≤ Eactive p gN ∧ Eactive p gN ≤ Ec p.D0 ∧ Gfun p (Eactive p gN) = gN := by
  have hden : 0 < p.a0 * (1 - p.eps) := mul_pos p.a0_pos (one_sub_eps_pos p)
  have hE : Eactive p gN = (gN + p.a0 * p.D0) / (p.a0 * (1 - p.eps)) := by
    simp only [Eactive, hle, ↓reduceIte]
  have hnn : 0 ≤ Eactive p gN := by
    rw [hE]; exact div_nonneg (by linarith) hden.le
  have hEc : Eactive p gN ≤ Ec p.D0 := by
    rw [hE, div_le_iff₀ hden]
    have hkey : p.a0 * (1 - p.eps) * Ec p.D0 = gNthr p.a0 p.D0 p.eps + p.a0 * p.D0 := by
      have h' : (1 - p.eps) * Ec p.D0 = Ec p.D0 * (p.D0 - p.eps) + p.D0 := by
        nlinarith [Ec_sub_D0 p]
      calc p.a0 * (1 - p.eps) * Ec p.D0 = p.a0 * ((1 - p.eps) * Ec p.D0) := by ring
        _ = p.a0 * (Ec p.D0 * (p.D0 - p.eps) + p.D0) := by rw [h']
        _ = p.a0 * (Ec p.D0 * (p.D0 - p.eps)) + p.a0 * p.D0 := by ring
        _ = gNthr p.a0 p.D0 p.eps + p.a0 * p.D0 := by rw [gNthr_eq]
    nlinarith
  have hmult : (1 - p.eps) * Eactive p gN = (gN + p.a0 * p.D0) / p.a0 := by
    rw [hE]; field_simp [hden.ne', p.a0_pos.ne', (one_sub_eps_pos p).ne']
  have hG : Gfun p (Eactive p gN) = gN := by
    rw [Gfun_of_le_Ec p hnn hEc, hmult]
    field_simp [p.a0_pos.ne']; ring
  exact ⟨hE, hnn, hEc, hG⟩

lemma H_lt_H_Ec (p : Params) {E : ℝ} (h0 : 0 ≤ E) (hlt : E < Ec p.D0) :
    E ^ 2 / (1 + E) - p.eps * E < Ec p.D0 * (p.D0 - p.eps) := by
  have hEcval : Ec p.D0 ^ 2 / (1 + Ec p.D0) - p.eps * Ec p.D0
      = Ec p.D0 * (p.D0 - p.eps) := by
    have h1 : (1 : ℝ) + Ec p.D0 ≠ 0 := by linarith [Ec_pos p]
    have h2 : 1 + Ec p.D0 = 1 / (1 - p.D0) := one_add_Ec p
    rw [h2]
    field_simp [(one_sub_D0_pos p).ne']
    have h3 : Ec p.D0 * (1 - p.D0) = p.D0 := Ec_mul p
    nlinarith [h3]
  rw [← hEcval]
  have h1 : (1 : ℝ) + Ec p.D0 ≠ 0 := by linarith [Ec_pos p]
  have h2 : (1 : ℝ) + E ≠ 0 := by linarith
  have hdiff : Ec p.D0 ^ 2 / (1 + Ec p.D0) - E ^ 2 / (1 + E)
      = (Ec p.D0 - E) * (1 - 1 / ((1 + Ec p.D0) * (1 + E))) := by
    field_simp [h1, h2]
    ring
  have hpos : 0 < Ec p.D0 - E := by linarith
  have hle : 1 / ((1 + Ec p.D0) * (1 + E)) ≤ 1 / (1 + Ec p.D0) := by
    have ha : 0 < 1 + Ec p.D0 := by linarith [Ec_pos p]
    have hb : 1 + Ec p.D0 ≤ (1 + Ec p.D0) * (1 + E) := by nlinarith [Ec_pos p]
    exact one_div_le_one_div_of_le ha hb
  have hval : 1 / (1 + Ec p.D0) = 1 - p.D0 := by
    rw [one_add_Ec p]; field_simp [(one_sub_D0_pos p).ne']
  have hbracket : p.D0 - p.eps ≤ 1 - 1 / ((1 + Ec p.D0) * (1 + E)) - p.eps := by
    linarith
  have hbrpos : 0 < p.D0 - p.eps := by linarith [p.eps_lt_D0]
  have hprod : 0 < (Ec p.D0 - E) * (1 - 1 / ((1 + Ec p.D0) * (1 + E)) - p.eps) :=
    mul_pos hpos (lt_of_lt_of_le hbrpos hbracket)
  linarith

lemma Gfun_Eactive_gt (p : Params) {gN : ℝ} (hgt : gNthr p.a0 p.D0 p.eps < gN) :
    0 ≤ Eactive p gN ∧ Ec p.D0 ≤ Eactive p gN ∧ Gfun p (Eactive p gN) = gN := by
  have hle : ¬ gN ≤ gNthr p.a0 p.D0 p.eps := not_le.mpr hgt
  have hgn_pos : 0 < gN := lt_trans (gNthr_pos p) hgt
  have hx : 0 < gN / p.a0 := div_pos hgn_pos p.a0_pos
  have hc : 0 < 1 - p.eps := one_sub_eps_pos p
  set x : ℝ := gN / p.a0 with hxdef
  set b : ℝ := p.eps + x with hbdef
  set r : ℝ := Real.sqrt (b ^ 2 + 4 * (1 - p.eps) * x) with hrdef
  have hdisc : 0 ≤ b ^ 2 + 4 * (1 - p.eps) * x := by
    have h4 : 0 < 4 * (1 - p.eps) * x := by positivity
    nlinarith [sq_nonneg b]
  have hsq : r ^ 2 = b ^ 2 + 4 * (1 - p.eps) * x := Real.sq_sqrt hdisc
  have hb : 0 < b := by rw [hbdef]; linarith [p.eps_pos]
  have hEdef : Eactive p gN = (b + r) / (2 * (1 - p.eps)) := by
    simp only [Eactive, hle, ↓reduceIte]
    rw [hbdef, hrdef, hxdef]
  have hEpos : 0 < Eactive p gN := by
    rw [hEdef]
    apply div_pos _ (by positivity)
    have := Real.sqrt_nonneg (b ^ 2 + 4 * (1 - p.eps) * x)
    linarith
  have hnn := hEpos.le
  have hcne : (1 - p.eps) ≠ 0 := hc.ne'
  have hquad : (1 - p.eps) * (Eactive p gN) ^ 2 = b * Eactive p gN + x := by
    rw [hEdef]
    field_simp [hcne]
    nlinarith [hsq]
  have hq2 : p.a0 * (1 - p.eps) * (Eactive p gN) ^ 2
      = p.a0 * p.eps * Eactive p gN + gN * (1 + Eactive p gN) := by
    have hq := hquad
    rw [hbdef, hxdef] at hq
    have h := congrArg (fun t => p.a0 * t) hq
    field_simp [p.a0_pos.ne'] at h
    nlinarith [h]
  have hrel : gN / p.a0
      = (Eactive p gN) ^ 2 / (1 + Eactive p gN) - p.eps * Eactive p gN := by
    have h1 : (1 : ℝ) + Eactive p gN ≠ 0 := by linarith
    rw [div_eq_iff p.a0_pos.ne']
    field_simp [h1]
    nlinarith [hq2]
  have hEcE : Ec p.D0 ≤ Eactive p gN := by
    by_contra hcon
    have hlt : Eactive p gN < Ec p.D0 := lt_of_not_ge hcon
    have hfrac : Eactive p gN / (1 + Eactive p gN) < p.D0 := by
      by_contra hge
      exact absurd ((max_le_iff p hnn).mp (not_lt.mp hge)) (not_le.mpr hlt)
    have hstep : (Eactive p gN) ^ 2 / (1 + Eactive p gN)
        = Eactive p gN * (Eactive p gN / (1 + Eactive p gN)) := by
      field_simp
    have h1 : Eactive p gN * (Eactive p gN / (1 + Eactive p gN))
        ≤ Ec p.D0 * (Eactive p gN / (1 + Eactive p gN)) :=
      mul_le_mul_of_nonneg_right hlt.le (by positivity)
    have h2 : Ec p.D0 * (Eactive p gN / (1 + Eactive p gN)) < Ec p.D0 * p.D0 :=
      mul_lt_mul_of_pos_left hfrac (Ec_pos p)
    have h3 : p.eps * Eactive p gN < p.eps * Ec p.D0 :=
      mul_lt_mul_of_pos_left hlt p.eps_pos
    have hexp : Ec p.D0 * (p.D0 - p.eps) = Ec p.D0 * p.D0 - p.eps * Ec p.D0 := by ring
    have hbound : gN / p.a0 < Ec p.D0 * (p.D0 - p.eps) := by
      rw [hrel]
      exact H_lt_H_Ec p hnn hlt
    have hlt2 : gN < gNthr p.a0 p.D0 p.eps := by
      rw [gNthr_eq]
      have h := (div_lt_iff₀ p.a0_pos).mp hbound
      linarith
    linarith
  have hG : Gfun p (Eactive p gN) = gN := by
    rw [Gfun_of_Ec_le p hnn hEcE, ← hrel]
    field_simp [p.a0_pos.ne']
  exact ⟨hnn, hEcE, hG⟩

lemma Eactive_spec (p : Params) {gN : ℝ} (hg : -p.a0 * p.D0 ≤ gN) :
    0 ≤ Eactive p gN ∧ Gfun p (Eactive p gN) = gN := by
  by_cases hle : gN ≤ gNthr p.a0 p.D0 p.eps
  · obtain ⟨_, hnn, _, hG⟩ := Gfun_Eactive_le p hg hle
    exact ⟨hnn, hG⟩
  · have hgt : gNthr p.a0 p.D0 p.eps < gN := lt_of_not_ge hle
    obtain ⟨hnn, _, hG⟩ := Gfun_Eactive_gt p hgt
    exact ⟨hnn, hG⟩

theorem active_unique (p : Params) {gN E : ℝ} (hE : 0 ≤ E) (hG : Gfun p E = gN) :
    E = Eactive p gN := by
  have hg : -p.a0 * p.D0 ≤ gN := by
    rw [← hG, ← Gfun_zero p]
    exact (Gfun_strictMonoOn p).monotoneOn (Set.mem_Ici.mpr (le_refl (0 : ℝ)))
      (Set.mem_Ici.mpr hE) hE
  have hspec := Eactive_spec p hg
  exact Gfun_injOn p (Set.mem_Ici.mpr hE) (Set.mem_Ici.mpr hspec.1) (by rw [hG, hspec.2])

theorem active_exists_unique (p : Params) {gN : ℝ} (hg : -p.a0 * p.D0 ≤ gN) :
    ∃! E : ℝ, 0 ≤ E ∧ Gfun p E = gN := by
  refine ⟨Eactive p gN, Eactive_spec p hg, ?_⟩
  intro E hE
  exact active_unique p hE.1 hE.2

theorem active_is_static (p : Params) {gN : ℝ} (hg : -p.a0 * p.D0 ≤ gN) :
    Static p.a0 p.D0 p.eps gN (rhs p.D0 p.eps (Eactive p gN)) (Eactive p gN) := by
  have hspec := Eactive_spec p hg
  have hE : 0 ≤ Eactive p gN := hspec.1
  have hG : Gfun p (Eactive p gN) = gN := hspec.2
  have hD0le : p.D0 ≤ rhs p.D0 p.eps (Eactive p gN) := by
    unfold rhs
    have h1 : p.D0 ≤ max p.D0 (Eactive p gN / (1 + Eactive p gN)) := le_max_left _ _
    nlinarith [mul_nonneg p.eps_pos.le hE]
  refine ⟨⟨hE, ?_, ?_⟩, ?_, ?_⟩
  · intro hlt; linarith
  · intro _; rfl
  · linarith [p.D0_pos, hD0le]
  · unfold Gfun at hG; linarith [hG]

theorem static_E_zero (p : Params) {gN D E : ℝ} (hS : Static p.a0 p.D0 p.eps gN D E)
    (hE : E = 0) : 0 ≤ D ∧ D ≤ p.D0 ∧ gN = -p.a0 * D := by
  obtain ⟨hC, hDnn, hgN⟩ := hS
  refine ⟨hDnn, ?_, ?_⟩
  · by_contra hlt
    have hD0le : p.D0 ≤ D := (lt_of_not_ge hlt).le
    have h := hC.2.2 hD0le
    rw [hE] at h
    have hmax : max p.D0 ((0 : ℝ) / (1 + 0)) + p.eps * 0 = p.D0 := by
      rw [zero_div, mul_zero, add_zero, max_eq_left p.D0_pos.le]
    rw [hmax] at h
    linarith
  · rw [hgN, hE]; ring

theorem static_no_below (p : Params) {gN D E : ℝ} (hS : Static p.a0 p.D0 p.eps gN D E) :
    -p.a0 * p.D0 ≤ gN := by
  obtain ⟨hC, hDnn, hgN⟩ := hS
  rcases eq_or_lt_of_le hC.1 with hE0 | hEpos
  · have hDb : D ≤ p.D0 := (static_E_zero p ⟨hC, hDnn, hgN⟩ hE0.symm).2.1
    have : gN = -p.a0 * D := by rw [hgN, hE0.symm]; ring
    nlinarith [p.a0_pos, hDnn, hDb]
  · have hD0le : p.D0 ≤ D := by
      by_contra hlt
      exact absurd (hC.2.1 (not_le.mp hlt)) (ne_of_gt hEpos)
    have hg : gN = Gfun p E := by unfold Gfun rhs; rw [hgN, hC.2.2 hD0le]
    have hmono := (Gfun_strictMonoOn p).monotoneOn (Set.mem_Ici.mpr (le_refl (0 : ℝ)))
      (Set.mem_Ici.mpr hC.1) hC.1
    rw [Gfun_zero p] at hmono
    rw [hg]; linarith

theorem static_pos_E (p : Params) {gN D E : ℝ} (hS : Static p.a0 p.D0 p.eps gN D E)
    (hE : 0 < E) : p.D0 ≤ D ∧ D = rhs p.D0 p.eps E ∧ gN = Gfun p E := by
  obtain ⟨hC, hDnn, hgN⟩ := hS
  have hD0le : p.D0 ≤ D := by
    by_contra hlt
    exact absurd (hC.2.1 (not_le.mp hlt)) (ne_of_gt hE)
  refine ⟨hD0le, hC.2.2 hD0le, ?_⟩
  unfold Gfun rhs; rw [hgN, hC.2.2 hD0le]

theorem static_unique_pos (p : Params) {gN : ℝ} (hg : 0 < gN) {D E : ℝ}
    (hS : Static p.a0 p.D0 p.eps gN D E) :
    D = rhs p.D0 p.eps (Eactive p gN) ∧ E = Eactive p gN := by
  have hEne : E ≠ 0 := by
    intro h0
    have hz := static_E_zero p hS h0
    rw [hz.2.2] at hg
    nlinarith [hz.1, p.a0_pos]
  have hEpos : 0 < E := lt_of_le_of_ne hS.1.1 (Ne.symm hEne)
  have hgt := static_pos_E p hS hEpos
  have hEeq : E = Eactive p gN := active_unique p hS.1.1 hgt.2.2.symm
  refine ⟨?_, hEeq⟩
  rw [← hEeq]; exact hgt.2.1

theorem dead_branch (p : Params) {gN : ℝ} (h1 : -p.a0 * p.D0 ≤ gN) (h2 : gN ≤ 0) :
    Static p.a0 p.D0 p.eps gN (-gN / p.a0) 0 := by
  have hDnn : 0 ≤ -gN / p.a0 := div_nonneg (by linarith) p.a0_pos.le
  have hDle : -gN / p.a0 ≤ p.D0 := by
    rw [div_le_iff₀ p.a0_pos]; linarith
  refine ⟨⟨le_refl 0, ?_, ?_⟩, hDnn, ?_⟩
  · intro _; rfl
  · intro hDge
    have hDeq : -gN / p.a0 = p.D0 := le_antisymm hDle hDge
    rw [hDeq]
    have hmax : max p.D0 ((0 : ℝ) / (1 + 0)) + p.eps * 0 = p.D0 := by
      rw [zero_div, mul_zero, add_zero, max_eq_left p.D0_pos.le]
    exact hmax.symm
  · field_simp [p.a0_pos.ne']; ring

theorem static_two_of_neg (p : Params) {gN : ℝ} (h1 : -p.a0 * p.D0 < gN) (h2 : gN ≤ 0) :
    Static p.a0 p.D0 p.eps gN (-gN / p.a0) 0 ∧
    Static p.a0 p.D0 p.eps gN (rhs p.D0 p.eps (Eactive p gN)) (Eactive p gN) ∧
    0 < Eactive p gN := by
  have hge : -p.a0 * p.D0 ≤ gN := le_of_lt h1
  have hdead := dead_branch p hge h2
  have hact := active_is_static p hge
  have hle : gN ≤ gNthr p.a0 p.D0 p.eps := by linarith [gNthr_pos p]
  have hEact : 0 < Eactive p gN := by
    rw [(Gfun_Eactive_le p hge hle).1]
    apply div_pos _ (mul_pos p.a0_pos (one_sub_eps_pos p))
    linarith
  exact ⟨hdead, hact, hEact⟩

theorem static_exists_iff (p : Params) (gN : ℝ) :
    (∃ D E, Static p.a0 p.D0 p.eps gN D E) ↔ -p.a0 * p.D0 ≤ gN := by
  constructor
  · rintro ⟨D, E, hS⟩
    exact static_no_below p hS
  · intro hg
    exact ⟨_, _, active_is_static p hg⟩

end

end W2A
