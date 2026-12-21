import Mathlib

/-!
# SHO10 MUTATE: every theorem after the line MUTATED TWINS is wrong and must fail. Ways out for the zero-energy postulate P1

Units: accelerations in a0.  x = total pull g, y = Newtonian pull gN = x mu(x) (flux),
`boost mu x = x (1 - mu x)` = extra pull p = x - y.
`P1P2 kappa mu` states the two postulates together (P1: the sector has zero energy where gravity is
Newtonian; P2: its zero-field energy is the dark energy).  They are NOT proved here.
Physical premises are hypotheses or definitions with a comment naming them.
-/

open Set MeasureTheory Filter Topology

noncomputable section

namespace SHO10

/-- Extra pull in units of a0. -/
def boost (mu : ℝ → ℝ) (x : ℝ) : ℝ := x * (1 - mu x)

/-- `D` is the finite vacuum number 2 Int_0^inf x (1 - mu) dx. -/
def IsDelta (mu : ℝ → ℝ) (D : ℝ) : Prop :=
  IntegrableOn (boost mu) (Ioi 0) ∧ 2 * ∫ x in Ioi (0:ℝ), boost mu x = D

/-- PREMISES P1 and P2 in the form derived in SHO1: the vacuum number exists and is 8 pi / kappa^2. -/
def P1P2 (kappa : ℝ) (mu : ℝ → ℝ) : Prop := IsDelta mu (8 * Real.pi / kappa ^ 2)

/-! ## A. The class theorem -/

lemma not_integrable_of_floor {f : ℝ → ℝ} {x0 c : ℝ} (hx0 : 0 ≤ x0) (hc : 0 < c)
    (h : ∀ x, x0 < x → c ≤ f x) : ¬ IntegrableOn f (Ioi 0) := by
  intro hI
  have h1 : IntegrableOn f (Ioi x0) := hI.mono_set (Ioi_subset_Ioi hx0)
  have h2 : IntegrableOn (fun _ : ℝ => c) (Ioi x0) := by
    refine Integrable.mono' h1 aestronglyMeasurable_const ?_
    refine (ae_restrict_iff' measurableSet_Ioi).mpr (Eventually.of_forall fun x hx => ?_)
    rw [Real.norm_eq_abs, abs_of_pos hc]; exact h x hx
  rw [integrableOn_const_iff] at h2
  rcases h2 with h2 | h2
  · exact hc.ne' (by simpa using h2)
  · simp at h2

/-- A pull that never falls and is positive somewhere leaves no kappa. -/
theorem rising_pull_no_kappa {mu : ℝ → ℝ} (hmono : MonotoneOn (boost mu) (Ioi 0))
    (hb : ∃ x0, 0 < x0 ∧ mu x0 < 1) : ¬ ∃ kappa : ℝ, 0 < kappa ∧ P1P2 kappa mu := by
  rintro ⟨kappa, _, hI, _⟩
  obtain ⟨x0, hx0, hm⟩ := hb
  refine not_integrable_of_floor (x0 := x0) (c := boost mu x0) hx0.le ?_ ?_ hI
  · unfold boost; exact mul_pos hx0 (by linarith)
  · intro x hx; exact hmono hx0 (hx0.trans hx) hx.le

/-- Comparison of static states: whatever the fields (any number, any non-linearity, any state space
`S`), the pull of a state that minimises `E - y q` never falls when the source flux `y` rises. -/
theorem min_state_pull_rises {S : Type*} {E q : S → ℝ} {y1 y2 : ℝ} {s1 s2 : S} (hy : y1 < y2)
    (h1 : ∀ t, E s1 - y1 * q s1 ≤ E t - y1 * q t)
    (h2 : ∀ t, E s2 - y2 * q s2 ≤ E t - y2 * q t) : q s1 ≤ q s2 := by
  have a := h1 s2
  have b := h2 s1
  by_contra hc
  push Not at hc
  nlinarith [mul_pos (sub_pos.mpr hy) (sub_pos.mpr hc)]

/-- **Class theorem, carriers beside Newton (M3c, M5a, M5b).**
PREMISES: (C1) `hmin`: the carrier's static state at total pull x is a minimum of its energy
`E - y q`, y = x mu(x) the source flux (linear source); (C2) `hpull`: the extra pull is `q` of that
state.  Then the extra pull never falls with x, and no kappa > 0 satisfies P1 and P2. -/
theorem class_carrier_no_kappa {S : Type*} {E q : S → ℝ} {mu : ℝ → ℝ} {s : ℝ → S}
    (hmin : ∀ x, 0 < x → ∀ t, E (s x) - (x * mu x) * q (s x) ≤ E t - (x * mu x) * q t)
    (hpull : ∀ x, 0 < x → boost mu x = q (s x))
    (hb : ∃ x0, 0 < x0 ∧ mu x0 < 1) :
    MonotoneOn (boost mu) (Ioi 0) ∧ ¬ ∃ kappa : ℝ, 0 < kappa ∧ P1P2 kappa mu := by
  have hmono : MonotoneOn (boost mu) (Ioi 0) := by
    intro a ha b hb' hab
    by_contra hc
    push Not at hc
    have e : ∀ x, x * mu x = x - boost mu x := fun x => by unfold boost; ring
    have hy : a * mu a < b * mu b := by rw [e, e]; linarith
    have := min_state_pull_rises hy (hmin a ha) (hmin b hb')
    rw [← hpull a ha, ← hpull b hb'] at this
    linarith
  exact ⟨hmono, rising_pull_no_kappa hmono hb⟩

/-- **Class theorem, positive stiffness form (M5a).**  PREMISE: spherical flux law `w p = gN` of one
elliptic carrier, `w` strictly increasing on [0, inf). -/
theorem elliptic_carrier_no_kappa {w mu : ℝ → ℝ} (hw : StrictMonoOn w (Ici 0))
    (hle : ∀ x, 0 < x → mu x ≤ 1)
    (hflux : ∀ x, 0 < x → w (boost mu x) = x * mu x)
    (hb : ∃ x0, 0 < x0 ∧ mu x0 < 1) : ¬ ∃ kappa : ℝ, 0 < kappa ∧ P1P2 kappa mu := by
  refine rising_pull_no_kappa ?_ hb
  have h0 : ∀ x, 0 < x → boost mu x ∈ Ici (0:ℝ) := fun x hx =>
    mul_nonneg hx.le (by linarith [hle x hx])
  intro a ha b hb' hab
  by_contra hc
  push Not at hc
  have h := hw (h0 b hb') (h0 a ha) hc
  rw [hflux a ha, hflux b hb'] at h
  have e : ∀ x, x * mu x = x - boost mu x := fun x => by unfold boost; ring
  rw [e, e] at h; linarith

/-- **Class theorem, fields driven by the clock's acceleration (adopted form, M3c).**
PREMISE: the state maximises `x q - W` (stable auxiliary or moving fields, linear coupling). -/
theorem class_clock_driven_no_kappa {S : Type*} {W q : S → ℝ} {mu : ℝ → ℝ} {s : ℝ → S}
    (hmax : ∀ x, 0 < x → ∀ t, x * q t - W t ≤ x * q (s x) - W (s x))
    (hpull : ∀ x, 0 < x → boost mu x = q (s x))
    (hb : ∃ x0, 0 < x0 ∧ mu x0 < 1) : ¬ ∃ kappa : ℝ, 0 < kappa ∧ P1P2 kappa mu := by
  refine rising_pull_no_kappa ?_ hb
  intro a ha b hb' hab
  rcases hab.eq_or_lt with h | h
  · rw [h]
  · rw [hpull a ha, hpull b hb']
    exact min_state_pull_rises (E := W) h (fun t => by linarith [hmax a ha t])
      (fun t => by linarith [hmax b hb' t])

/-- **Same, coupling quadratic in the acceleration (M3c).**  PREMISE: the state maximises
`chi x^2/2 - U`, with 1 - mu = chi.  Then mu never rises (so the low-field law is lost too) and no
kappa is left. -/
theorem class_dielectric_no_kappa {S : Type*} {U chi : S → ℝ} {mu : ℝ → ℝ} {s : ℝ → S}
    (hmax : ∀ x, 0 < x → ∀ t, x ^ 2 / 2 * chi t - U t ≤ x ^ 2 / 2 * chi (s x) - U (s x))
    (hpull : ∀ x, 0 < x → 1 - mu x = chi (s x))
    (hle : ∀ x, 0 < x → mu x ≤ 1)
    (hb : ∃ x0, 0 < x0 ∧ mu x0 < 1) :
    AntitoneOn mu (Ioi 0) ∧ ¬ ∃ kappa : ℝ, 0 < kappa ∧ P1P2 kappa mu := by
  have hanti : AntitoneOn mu (Ioi 0) := by
    intro a ha b hb' hab
    rcases hab.eq_or_lt with h | h
    · rw [h]
    · have ha' : (0:ℝ) < a := ha
      have := min_state_pull_rises (E := U) (q := chi) (y1 := a ^ 2 / 2) (y2 := b ^ 2 / 2)
        (s1 := s a) (s2 := s b) (by nlinarith) (fun t => by linarith [hmax a ha t])
        (fun t => by linarith [hmax b hb' t])
      rw [← hpull a ha, ← hpull b hb'] at this
      linarith
  refine ⟨hanti, rising_pull_no_kappa ?_ hb⟩
  intro a ha b hb' hab
  exact mul_le_mul hab (by linarith [hanti ha hb' hab]) (by linarith [hle a ha]) (le_of_lt hb')

/-- **Class theorem, clock health (M3a, M6a).**  PREMISES: clock stiffness along the field,
2 p'(x), and across it, 2 p/x, are not negative.  Then mu ≤ 1 everywhere, and with any extra pull
at all no kappa is left. -/
theorem clock_health_no_kappa {mu : ℝ → ℝ}
    (hdiff : DifferentiableOn ℝ (boost mu) (Ioi 0))
    (hlong : ∀ x, 0 < x → 0 ≤ 2 * deriv (boost mu) x)
    (hacross : ∀ x, 0 < x → 0 ≤ 2 * boost mu x / x) :
    (∀ x, 0 < x → mu x ≤ 1) ∧
      ((∃ x0, 0 < x0 ∧ mu x0 < 1) → ¬ ∃ kappa : ℝ, 0 < kappa ∧ P1P2 kappa mu) := by
  constructor
  · intro x hx
    have h := hacross x hx
    have e : 2 * boost mu x / x = 2 * (1 - mu x) := by unfold boost; field_simp
    rw [e] at h; linarith
  · intro hb
    refine rising_pull_no_kappa ?_ hb
    apply monotoneOn_of_deriv_nonneg (convex_Ioi 0) hdiff.continuousOn
    · rwa [interior_Ioi]
    · rw [interior_Ioi]; intro x hx; linarith [hlong x hx]

/-! ## B. M3a: a many-valued W is a legitimate action, and it is the J form again -/

/-- L = x P - s P + G(s), G' = p, is stationary in (P, s) exactly at s = x, P = p(x).
No condition on p: it may rise and fall. -/
theorem auxiliary_scalar_gives_any_law {G p : ℝ → ℝ} (hG : ∀ s, HasDerivAt G (p s) s) (x P s : ℝ) :
    (HasDerivAt (fun P' => x * P' - s * P' + G s) 0 P ∧
      HasDerivAt (fun s' => x * P - s' * P + G s') 0 s) ↔ (s = x ∧ P = p x) := by
  have h1 : HasDerivAt (fun P' => x * P' - s * P' + G s) (x - s) P := by
    simpa using (((hasDerivAt_id P).const_mul x).sub ((hasDerivAt_id P).const_mul s)).add_const (G s)
  have h2 : HasDerivAt (fun s' => x * P - s' * P + G s') (-P + p s) s := by
    have h := (((hasDerivAt_id s).mul_const P).const_sub (x * P)).add (hG s)
    rw [one_mul] at h
    exact h
  constructor
  · rintro ⟨a, b⟩
    have e1 := h1.unique a
    have e2 := h2.unique b
    have : s = x := by linarith
    subst this
    exact ⟨rfl, by linarith⟩
  · rintro ⟨rfl, rfl⟩
    constructor
    · convert h1 using 1; ring
    · convert h2 using 1; ring

/-! ## C. M4: the length term -/

/-- Clock stiffness at wavenumber k when the law's slope is d and the length term is on. -/
def stiff (d L k : ℝ) : ℝ := 2 * d / (1 + d * (L ^ 2 * k ^ 2 / 2))

/-- On the falling branch (d < 0) the mode is healthy (0 < a < 2) exactly when
L^2 k^2 / 2 > 1 + 1/|d|: long waves are never protected. -/
theorem falling_branch_health {d L k : ℝ} (hd : d < 0) (hne : 1 + d * (L ^ 2 * k ^ 2 / 2) ≠ 0) :
    (0 < stiff d L k ∧ stiff d L k < 2) ↔ 1 + 1 / (-d) < L ^ 2 * k ^ 2 / 2 := by
  unfold stiff
  set m := L ^ 2 * k ^ 2 / 2 with hm
  have e : 1 + 1 / (-d) < m ↔ 1 + d * m < d := by
    have hd' : 0 < -d := by linarith
    rw [show 1 + 1 / (-d) = (-d + 1) / (-d) by rw [add_div, div_self hd'.ne'], div_lt_iff₀ hd']
    constructor <;> intro h <;> linarith
  rw [e]
  rcases lt_or_gt_of_ne hne with h | h
  · constructor
    · rintro ⟨_, h2⟩
      rw [div_lt_iff_of_neg h] at h2; linarith
    · intro h2
      refine ⟨div_pos_of_neg_of_neg (by linarith) h, ?_⟩
      rw [div_lt_iff_of_neg h]; linarith
  · constructor
    · rintro ⟨h1, _⟩
      have : 2 * d / (1 + d * m) < 0 := div_neg_of_neg_of_pos (by linarith) h
      linarith
    · intro h2; linarith

/-- **No L protects a tail.**  Near a point mass x ~ r^-2, so a tail p ~ x^-m has slope
|d| = C r^(2m+2).  For every L there is a radius inside which waves of every length down to
any chosen fraction `eps` of the radius (k r = 1/eps) are unhealthy. -/
theorem tail_never_protected {C L eps : ℝ} {m : ℕ} (hC : 0 < C) (heps : 0 < eps) (hm : 0 < m) :
    ∃ r0 > 0, ∀ r, 0 < r → r < r0 →
      L ^ 2 * (1 / (eps * r)) ^ 2 / 2 ≤ 1 + 1 / (C * r ^ (2 * m + 2)) := by
  refine ⟨min 1 (2 * eps ^ 2 / (C * (L ^ 2 + 1))), by positivity, ?_⟩
  intro r hr hr0
  have h1 : r < 1 := hr0.trans_le (min_le_left _ _)
  have h2 : r < 2 * eps ^ 2 / (C * (L ^ 2 + 1)) := hr0.trans_le (min_le_right _ _)
  rw [lt_div_iff₀ (by positivity)] at h2
  have h3 : r ^ (2 * m) ≤ r := by
    calc r ^ (2 * m) ≤ r ^ 1 := pow_le_pow_of_le_one hr.le h1.le (by omega)
      _ = r := pow_one r
  have h4 : L ^ 2 * (C * r ^ (2 * m)) ≤ 2 * eps ^ 2 := by
    have : L ^ 2 * (C * r ^ (2 * m)) ≤ L ^ 2 * (C * r) := by gcongr
    have h5 : 0 ≤ C * r := by positivity
    nlinarith
  have h6 : L ^ 2 * (1 / (eps * r)) ^ 2 / 2 ≤ 1 / (C * r ^ (2 * m + 2)) := by
    rw [show L ^ 2 * (1 / (eps * r)) ^ 2 / 2 = L ^ 2 / (2 * eps ^ 2 * r ^ 2) by field_simp,
      div_le_div_iff₀ (by positivity) (by positivity)]
    calc L ^ 2 * (C * r ^ (2 * m + 2)) = L ^ 2 * (C * r ^ (2 * m)) * r ^ 2 := by ring
      _ ≤ 2 * eps ^ 2 * r ^ 2 := by gcongr
      _ = 1 * (2 * eps ^ 2 * r ^ 2) := by ring
  linarith

/-- **M4d, no balanced wall.**  At every shared value q of P the law branch W = -q - ln(1-q) lies above
the end branch W = X q - (X - ln(1+X)) (its tangent at the end point), so the ended state always
has the lower energy. -/
theorem no_balanced_wall {X q : ℝ} (hX : 0 < X) (hq1 : q < 1) (hq : q ≠ X / (1 + X)) :
    X * q - (X - Real.log (1 + X)) < -q - Real.log (1 - q) := by
  have h1 : (0:ℝ) < 1 + X := by linarith
  have h2 : (0:ℝ) < 1 - q := by linarith
  have h3 : (1 + X) * (1 - q) ≠ 1 := by
    intro h; apply hq; field_simp; linarith
  have h := Real.log_lt_sub_one_of_pos (mul_pos h1 h2) h3
  rw [Real.log_mul h1.ne' h2.ne'] at h
  nlinarith

/-! ## D. M5d/M5f/M6c: an attractive scalar and a repulsive vector.  Delta is finite and free -/

/-- Pull of the scalar: sqrt(gN) at low field, level at 1 a0. -/
def ps (y : ℝ) : ℝ := (y ^ (3/2 : ℝ) / (1 + y ^ (3/2 : ℝ))) ^ (1/3 : ℝ)

/-- Push of a Born-Infeld vector of strength c relative to gravity, level at the same 1 a0
(PREMISE: equal levels, put in by hand). -/
def pv (c y : ℝ) : ℝ := c * y / √(1 + c ^ 2 * y ^ 2)

/-- Sector Lagrangian measured from zero field, as a function of gN = y. -/
def Lam (c y : ℝ) : ℝ :=
  2 * ((1 + y ^ (3/2 : ℝ)) ^ (2/3 : ℝ) - 1 - (√(1 + c ^ 2 * y ^ 2) - 1) / c) + (ps y - pv c y) ^ 2

lemma ps_strictMono : StrictMonoOn ps (Ici 0) := by
  intro a ha b hb hab
  have ha' : (0:ℝ) ≤ a := ha
  have h1 : a ^ (3/2 : ℝ) < b ^ (3/2 : ℝ) := Real.rpow_lt_rpow ha' hab (by norm_num)
  have h0 : 0 ≤ a ^ (3/2 : ℝ) := Real.rpow_nonneg ha' _
  unfold ps
  apply Real.rpow_lt_rpow (by positivity) _ (by norm_num)
  rw [div_lt_div_iff₀ (by positivity) (by linarith)]
  nlinarith

lemma pv_hasDeriv (c y : ℝ) :
    HasDerivAt (pv c) (c / (√(1 + c ^ 2 * y ^ 2)) ^ 3) y := by
  have hpos : 0 < 1 + c ^ 2 * y ^ 2 := by positivity
  have hs : 0 < √(1 + c ^ 2 * y ^ 2) := Real.sqrt_pos.mpr hpos
  have hsq := Real.sq_sqrt hpos.le
  have hi : HasDerivAt (fun y : ℝ => 1 + c ^ 2 * y ^ 2) (c ^ 2 * (2 * y)) y := by
    simpa using ((hasDerivAt_pow 2 y).const_mul (c ^ 2)).const_add 1
  have h : HasDerivAt (pv c) _ y := ((hasDerivAt_id y).const_mul c).div (hi.sqrt hpos.ne') hs.ne'
  refine h.congr_deriv ?_
  simp only [id]
  generalize √(1 + c ^ 2 * y ^ 2) = S at *
  field_simp
  linear_combination c * hsq

lemma pv_strictMono {c : ℝ} (hc : 0 < c) : StrictMono (pv c) := by
  apply strictMono_of_deriv_pos
  intro y
  rw [(pv_hasDeriv c y).deriv]; positivity

/-- Total pull rises with gN when 0 < c < 1. -/
lemma total_strictMono {c : ℝ} (hc : 0 < c) (hc1 : c < 1) :
    StrictMonoOn (fun y => y + ps y - pv c y) (Ici 0) := by
  have h1 : StrictMono (fun y => y - pv c y) := by
    apply strictMono_of_deriv_pos
    intro y
    have h : HasDerivAt (fun y => y - pv c y) (1 - c / (√(1 + c ^ 2 * y ^ 2)) ^ 3) y :=
      (hasDerivAt_id y).sub (pv_hasDeriv c y)
    rw [h.deriv]
    have hs : 1 ≤ √(1 + c ^ 2 * y ^ 2) := by
      rw [Real.one_le_sqrt]; nlinarith [sq_nonneg (c * y)]
    have h3 : 1 ≤ (√(1 + c ^ 2 * y ^ 2)) ^ 3 := one_le_pow₀ hs
    have : c / (√(1 + c ^ 2 * y ^ 2)) ^ 3 < 1 := by rw [div_lt_one (by positivity)]; linarith
    linarith
  intro a ha b hb hab
  have := ps_strictMono ha hb hab
  have := h1 hab
  simp only at *
  linarith

lemma scalar_energy_hasDeriv {y : ℝ} (hy : 0 < y) :
    HasDerivAt (fun y : ℝ => (1 + y ^ (3/2 : ℝ)) ^ (2/3 : ℝ)) (ps y) y := by
  have hu : 0 < y ^ (3/2 : ℝ) := Real.rpow_pos_of_pos hy _
  have hi : HasDerivAt (fun y : ℝ => 1 + y ^ (3/2 : ℝ)) ((3/2 : ℝ) * y ^ ((3/2 : ℝ) - 1)) y :=
    (Real.hasDerivAt_rpow_const (Or.inl hy.ne')).const_add 1
  have h := hi.rpow_const (p := (2/3 : ℝ)) (Or.inl (by positivity))
  convert h using 1
  have e1 : ((3/2 : ℝ) - 1) = 3/2 * (1/3) := by norm_num
  have e2 : ((2/3 : ℝ) - 1) = -(1/3) := by norm_num
  unfold ps
  rw [e1, e2, Real.rpow_mul hy.le, Real.div_rpow hu.le (by positivity),
    Real.rpow_neg (by positivity)]
  field_simp

lemma ps_differentiableAt {y : ℝ} (hy : 0 < y) : DifferentiableAt ℝ ps y := by
  have hu : 0 < y ^ (3/2 : ℝ) := Real.rpow_pos_of_pos hy _
  have h1 : DifferentiableAt ℝ (fun y : ℝ => y ^ (3/2 : ℝ)) y :=
    (Real.hasDerivAt_rpow_const (Or.inl hy.ne')).differentiableAt
  unfold ps
  exact (h1.div (h1.const_add 1) (by positivity : (1:ℝ) + y ^ (3/2 : ℝ) ≠ 0)).rpow_const
    (Or.inl (by positivity : y ^ (3/2 : ℝ) / (1 + y ^ (3/2 : ℝ)) ≠ 0))

/-- dLam = 2 p dx with p = ps - pv and x = y + p: `Lam` really is the running value of
2 Int x(1-mu) dx along the law. -/
theorem Lam_is_running_delta {c y : ℝ} (hc : 0 < c) (hy : 0 < y) :
    HasDerivAt (Lam c)
      (2 * (ps y - pv c y) * deriv (fun t => t + (ps t - pv c t)) y) y := by
  have hpos : 0 < 1 + c ^ 2 * y ^ 2 := by positivity
  have hi : HasDerivAt (fun y : ℝ => 1 + c ^ 2 * y ^ 2) (c ^ 2 * (2 * y)) y := by
    simpa using ((hasDerivAt_pow 2 y).const_mul (c ^ 2)).const_add 1
  have hv : HasDerivAt (fun y : ℝ => (√(1 + c ^ 2 * y ^ 2) - 1) / c) (pv c y) y := by
    have h := ((hi.sqrt hpos.ne').sub_const 1).div_const c
    have e : pv c y = c ^ 2 * (2 * y) / (2 * √(1 + c ^ 2 * y ^ 2)) / c := by unfold pv; field_simp
    rw [e]; exact h
  have hp : HasDerivAt (fun t => ps t - pv c t) (deriv ps y - c / (√(1 + c ^ 2 * y ^ 2)) ^ 3) y :=
    (ps_differentiableAt hy).hasDerivAt.sub (pv_hasDeriv c y)
  have hx := (hasDerivAt_id y).add hp
  have hx' : deriv (fun t => t + (ps t - pv c t)) y
      = 1 + (deriv ps y - c / (√(1 + c ^ 2 * y ^ 2)) ^ 3) := hx.deriv
  rw [hx']
  have h : HasDerivAt (Lam c) _ y :=
    (((((scalar_energy_hasDeriv hy).sub_const 1).sub hv).const_mul 2).add (hp.pow 2))
  refine h.congr_deriv ?_
  push_cast
  ring

lemma ps_tendsto : Tendsto ps atTop (𝓝 1) := by
  have h1 : Tendsto (fun y : ℝ => y ^ (3/2 : ℝ)) atTop atTop := tendsto_rpow_atTop (by norm_num)
  have h2 : Tendsto (fun u : ℝ => u / (1 + u)) atTop (𝓝 1) := by
    have h3 : Tendsto (fun u : ℝ => 1 - (1 + u)⁻¹) atTop (𝓝 (1 - 0)) :=
      tendsto_const_nhds.sub (tendsto_inv_atTop_zero.comp (tendsto_atTop_add_const_left _ 1 tendsto_id))
    rw [sub_zero] at h3
    refine h3.congr' ?_
    filter_upwards [eventually_gt_atTop 0] with u hu
    have : 1 + u ≠ 0 := by positivity
    field_simp; ring
  have h4 := (h2.comp h1).rpow_const (p := (1/3 : ℝ)) (Or.inl one_ne_zero)
  rw [Real.one_rpow] at h4
  exact h4

/-- √(1+z²) - z → 0. -/
lemma sqrt_gap : Tendsto (fun z : ℝ => √(1 + z ^ 2) - z) atTop (𝓝 0) := by
  refine squeeze_zero' (g := fun z : ℝ => z⁻¹) ?_ ?_ tendsto_inv_atTop_zero
  · filter_upwards [eventually_gt_atTop 0] with z hz
    have : z ≤ √(1 + z ^ 2) := Real.le_sqrt_of_sq_le (by linarith)
    linarith
  · filter_upwards [eventually_gt_atTop 0] with z hz
    have h : √(1 + z ^ 2) ≤ z + z⁻¹ := by
      rw [Real.sqrt_le_left (by positivity)]
      have e : (z + z⁻¹) ^ 2 = z ^ 2 + 2 + (z⁻¹) ^ 2 := by field_simp; ring
      rw [e]; nlinarith [sq_nonneg (z⁻¹)]
    linarith

lemma pv_tendsto {c : ℝ} (hc : 0 < c) : Tendsto (pv c) atTop (𝓝 1) := by
  have hz : Tendsto (fun y : ℝ => c * y) atTop atTop := tendsto_id.const_mul_atTop hc
  have h : Tendsto (fun z : ℝ => z / √(1 + z ^ 2)) atTop (𝓝 1) := by
    have h1 : Tendsto (fun z : ℝ => 1 - (√(1 + z ^ 2) - z)) atTop (𝓝 (1 - 0)) :=
      tendsto_const_nhds.sub sqrt_gap
    rw [sub_zero] at h1
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' h1 tendsto_const_nhds ?_ ?_
    · filter_upwards [eventually_gt_atTop 0] with z hz
      have hs : 1 ≤ √(1 + z ^ 2) := by rw [Real.one_le_sqrt]; nlinarith
      have hs2 : z ≤ √(1 + z ^ 2) := Real.le_sqrt_of_sq_le (by linarith)
      rw [le_div_iff₀ (by linarith)]
      nlinarith
    · filter_upwards [eventually_gt_atTop 0] with z hz
      have hs2 : z ≤ √(1 + z ^ 2) := Real.le_sqrt_of_sq_le (by linarith)
      rw [div_le_one (by linarith)]; exact hs2
  refine (h.comp hz).congr fun y => ?_
  simp only [Function.comp, pv, mul_pow]

/-- (1 + y^(3/2))^(2/3) - y → 0. -/
lemma scalar_energy_gap : Tendsto (fun y : ℝ => (1 + y ^ (3/2 : ℝ)) ^ (2/3 : ℝ) - y) atTop (𝓝 0) := by
  have hlim : Tendsto (fun y : ℝ => y ^ (-(1/2) : ℝ)) atTop (𝓝 0) :=
    tendsto_rpow_neg_atTop (by norm_num)
  refine squeeze_zero' ?_ ?_ hlim
  · filter_upwards [eventually_gt_atTop 0] with y hy
    have h : (y ^ (3/2 : ℝ)) ^ (2/3 : ℝ) ≤ (1 + y ^ (3/2 : ℝ)) ^ (2/3 : ℝ) :=
      Real.rpow_le_rpow (by positivity) (by linarith) (by norm_num)
    rw [← Real.rpow_mul hy.le, show (3/2 : ℝ) * (2/3) = 1 by norm_num, Real.rpow_one] at h
    linarith
  · filter_upwards [eventually_gt_atTop 0] with y hy
    -- 1 + y^(3/2) = y^(3/2) (1 + t), t = y^(-3/2), and (1+t)^(2/3) ≤ 1 + (2/3) t
    have hu : 0 < y ^ (3/2 : ℝ) := Real.rpow_pos_of_pos hy _
    have ht : 0 < y ^ (-(3/2) : ℝ) := Real.rpow_pos_of_pos hy _
    have e1 : 1 + y ^ (3/2 : ℝ) = y ^ (3/2 : ℝ) * (1 + y ^ (-(3/2) : ℝ)) := by
      rw [mul_add, mul_one, ← Real.rpow_add hy]; norm_num; ring
    have e2 : (y ^ (3/2 : ℝ)) ^ (2/3 : ℝ) = y := by
      rw [← Real.rpow_mul hy.le, show (3/2 : ℝ) * (2/3) = 1 by norm_num, Real.rpow_one]
    have hB : (1 + y ^ (-(3/2) : ℝ)) ^ (2/3 : ℝ) ≤ 1 + 2/3 * y ^ (-(3/2) : ℝ) :=
      rpow_one_add_le_one_add_mul_self (by linarith) (by norm_num) (by norm_num)
    have e3 : y * y ^ (-(3/2) : ℝ) = y ^ (-(1/2) : ℝ) := by
      nth_rewrite 1 [← Real.rpow_one y]
      rw [← Real.rpow_add hy]; norm_num
    rw [e1, Real.mul_rpow hu.le (by positivity), e2]
    have h5 := mul_le_mul_of_nonneg_left hB hy.le
    have h6 : 0 < y ^ (-(1/2) : ℝ) := Real.rpow_pos_of_pos hy _
    nlinarith

theorem Lam_limit {c : ℝ} (hc : 0 < c) : Tendsto (Lam c) atTop (𝓝 (2 * (1 / c - 1))) := by
  have hz : Tendsto (fun y : ℝ => c * y) atTop atTop := tendsto_id.const_mul_atTop hc
  have h1 := (sqrt_gap.comp hz).div_const c
  have h2 := ps_tendsto.sub (pv_tendsto hc)
  have h := ((((scalar_energy_gap.sub h1).add_const (1 / c - 1)).const_mul 2).add (h2.pow 2))
  have e : (2 * (0 - 0 / c + (1 / c - 1)) + (1 - 1) ^ 2 : ℝ) = 2 * (1 / c - 1) := by ring
  rw [e] at h
  refine h.congr fun y => ?_
  simp only [Lam, Function.comp, mul_pow]
  field_simp
  ring

/-- **The healthy way out selects nothing.**  For every kappa > 0 there is a vector strength
0 < c < 1 such that: both carriers are elliptic (each pull rises with gN), the total pull rises with
gN, the extra pull dies at high acceleration, `Lam` starts at 0, runs as 2 p dx, and ends at
8 pi / kappa^2, which is P1 and P2. -/
theorem two_carriers_every_kappa {kappa : ℝ} (hk : 0 < kappa) :
    ∃ c, 0 < c ∧ c < 1 ∧ StrictMonoOn ps (Ici 0) ∧ StrictMono (pv c) ∧
      StrictMonoOn (fun y => y + ps y - pv c y) (Ici 0) ∧
      Tendsto (fun y => ps y - pv c y) atTop (𝓝 0) ∧
      Lam c 0 = 0 ∧
      (∀ y, 0 < y → HasDerivAt (Lam c)
        (2 * (ps y - pv c y) * deriv (fun t => t + (ps t - pv c t)) y) y) ∧
      Tendsto (Lam c) atTop (𝓝 (8 * Real.pi / kappa ^ 2)) := by
  have hpi := Real.pi_pos
  set c := kappa ^ 2 / (4 * Real.pi + kappa ^ 2) with hcdef
  have hc : 0 < c := by positivity
  have hc1 : c < 1 := by rw [hcdef, div_lt_one (by positivity)]; linarith
  refine ⟨c, hc, hc1, ps_strictMono, pv_strictMono hc, total_strictMono hc hc1, ?_, ?_,
    fun y hy => Lam_is_running_delta hc hy, ?_⟩
  · simpa using ps_tendsto.sub (pv_tendsto hc)
  · simp [Lam, ps, pv]
  · have h := Lam_limit hc
    have e : 2 * (1 / c - 1) = 8 * Real.pi / kappa ^ 2 := by rw [hcdef]; field_simp; ring
    rwa [e] at h

/-- A vector exactly as strong as gravity leaves no vacuum energy at all. -/
theorem equal_strength_no_vacuum : Tendsto (Lam 1) atTop (𝓝 0) := by
  have h := Lam_limit (c := 1) one_pos
  norm_num at h; exact h

/-! ## E. M7: moving the zero of energy -/

/-- Zero of energy at x = X for the adopted law: Delta = 2 (X - ln(1+X)).  Any point below 24.9 a0
gives kappa above 0.71, outside the window. -/
theorem zero_point_kappa_floor {X kappa : ℝ} (hX : 0 < X) (hX' : X ≤ 24.9) (hk : 0 < kappa)
    (h : kappa ^ 2 * (2 * (X - Real.log (1 + X))) = 8 * Real.pi) : 0.71 < kappa := by
  have hl : 0 < Real.log (1 + X) := Real.log_pos (by linarith)
  have hpi := Real.pi_gt_d2
  by_contra hc
  push Not at hc
  have h1 : kappa ^ 2 ≤ 0.71 ^ 2 := by gcongr
  have h2 : kappa ^ 2 * (2 * (X - Real.log (1 + X))) < kappa ^ 2 * (2 * 24.9) := by
    apply mul_lt_mul_of_pos_left _ (by positivity); linarith
  nlinarith

/-! ## MUTATED TWINS (the true theorems above are kept, so each failure is its own) -/

theorem rising_pull_no_kappa_MUT {mu : ℝ → ℝ} (hmono : MonotoneOn (boost mu) (Ioi 0))
    (hb : ∃ x0, 0 < x0 ∧ mu x0 < 1) : ∃ kappa : ℝ, 0 < kappa ∧ P1P2 kappa mu := by
  rintro ⟨kappa, _, hI, _⟩
  obtain ⟨x0, hx0, hm⟩ := hb
  refine not_integrable_of_floor (x0 := x0) (c := boost mu x0) hx0.le ?_ ?_ hI
  · unfold boost; exact mul_pos hx0 (by linarith)
  · intro x hx; exact hmono hx0 (hx0.trans hx) hx.le

theorem min_state_pull_rises_MUT {S : Type*} {E q : S → ℝ} {y1 y2 : ℝ} {s1 s2 : S} (hy : y1 < y2)
    (h1 : ∀ t, E s1 - y1 * q s1 ≤ E t - y1 * q t)
    (h2 : ∀ t, E s2 - y2 * q s2 ≤ E t - y2 * q t) : q s2 ≤ q s1 := by
  have a := h1 s2
  have b := h2 s1
  by_contra hc
  push Not at hc
  nlinarith [mul_pos (sub_pos.mpr hy) (sub_pos.mpr hc)]

theorem class_carrier_no_kappa_MUT {S : Type*} {E q : S → ℝ} {mu : ℝ → ℝ} {s : ℝ → S}
    (hmin : ∀ x, 0 < x → ∀ t, E (s x) - (x * mu x) * q (s x) ≤ E t - (x * mu x) * q t)
    (hpull : ∀ x, 0 < x → boost mu x = q (s x))
    (hb : ∃ x0, 0 < x0 ∧ mu x0 < 1) :
    AntitoneOn (boost mu) (Ioi 0) ∧ ¬ ∃ kappa : ℝ, 0 < kappa ∧ P1P2 kappa mu := by
  have hmono : MonotoneOn (boost mu) (Ioi 0) := by
    intro a ha b hb' hab
    by_contra hc
    push Not at hc
    have e : ∀ x, x * mu x = x - boost mu x := fun x => by unfold boost; ring
    have hy : a * mu a < b * mu b := by rw [e, e]; linarith
    have := min_state_pull_rises hy (hmin a ha) (hmin b hb')
    rw [← hpull a ha, ← hpull b hb'] at this
    linarith
  exact ⟨hmono, rising_pull_no_kappa hmono hb⟩

theorem elliptic_carrier_no_kappa_MUT {w mu : ℝ → ℝ} (hw : StrictAntiOn w (Ici 0))
    (hle : ∀ x, 0 < x → mu x ≤ 1)
    (hflux : ∀ x, 0 < x → w (boost mu x) = x * mu x)
    (hb : ∃ x0, 0 < x0 ∧ mu x0 < 1) : ¬ ∃ kappa : ℝ, 0 < kappa ∧ P1P2 kappa mu := by
  refine rising_pull_no_kappa ?_ hb
  have h0 : ∀ x, 0 < x → boost mu x ∈ Ici (0:ℝ) := fun x hx =>
    mul_nonneg hx.le (by linarith [hle x hx])
  intro a ha b hb' hab
  by_contra hc
  push Not at hc
  have h := hw (h0 b hb') (h0 a ha) hc
  rw [hflux a ha, hflux b hb'] at h
  have e : ∀ x, x * mu x = x - boost mu x := fun x => by unfold boost; ring
  rw [e, e] at h; linarith

theorem class_clock_driven_no_kappa_MUT {S : Type*} {W q : S → ℝ} {mu : ℝ → ℝ} {s : ℝ → S}
    (hmax : ∀ x, 0 < x → ∀ t, x * q (s x) - W (s x) ≤ x * q t - W t)
    (hpull : ∀ x, 0 < x → boost mu x = q (s x))
    (hb : ∃ x0, 0 < x0 ∧ mu x0 < 1) : ¬ ∃ kappa : ℝ, 0 < kappa ∧ P1P2 kappa mu := by
  refine rising_pull_no_kappa ?_ hb
  intro a ha b hb' hab
  rcases hab.eq_or_lt with h | h
  · rw [h]
  · rw [hpull a ha, hpull b hb']
    exact min_state_pull_rises (E := W) h (fun t => by linarith [hmax a ha t])
      (fun t => by linarith [hmax b hb' t])

theorem class_dielectric_no_kappa_MUT {S : Type*} {U chi : S → ℝ} {mu : ℝ → ℝ} {s : ℝ → S}
    (hmax : ∀ x, 0 < x → ∀ t, x ^ 2 / 2 * chi t - U t ≤ x ^ 2 / 2 * chi (s x) - U (s x))
    (hpull : ∀ x, 0 < x → 1 - mu x = chi (s x))
    (hle : ∀ x, 0 < x → mu x ≤ 1)
    (hb : ∃ x0, 0 < x0 ∧ mu x0 < 1) :
    MonotoneOn mu (Ioi 0) ∧ ¬ ∃ kappa : ℝ, 0 < kappa ∧ P1P2 kappa mu := by
  have hanti : AntitoneOn mu (Ioi 0) := by
    intro a ha b hb' hab
    rcases hab.eq_or_lt with h | h
    · rw [h]
    · have ha' : (0:ℝ) < a := ha
      have := min_state_pull_rises (E := U) (q := chi) (y1 := a ^ 2 / 2) (y2 := b ^ 2 / 2)
        (s1 := s a) (s2 := s b) (by nlinarith) (fun t => by linarith [hmax a ha t])
        (fun t => by linarith [hmax b hb' t])
      rw [← hpull a ha, ← hpull b hb'] at this
      linarith
  refine ⟨hanti, rising_pull_no_kappa ?_ hb⟩
  intro a ha b hb' hab
  exact mul_le_mul hab (by linarith [hanti ha hb' hab]) (by linarith [hle a ha]) (le_of_lt hb')

theorem clock_health_no_kappa_MUT {mu : ℝ → ℝ}
    (hdiff : DifferentiableOn ℝ (boost mu) (Ioi 0))
    (hlong : ∀ x, 0 < x → 2 * deriv (boost mu) x ≤ 0)
    (hacross : ∀ x, 0 < x → 0 ≤ 2 * boost mu x / x) :
    (∀ x, 0 < x → mu x ≤ 1) ∧
      ((∃ x0, 0 < x0 ∧ mu x0 < 1) → ¬ ∃ kappa : ℝ, 0 < kappa ∧ P1P2 kappa mu) := by
  constructor
  · intro x hx
    have h := hacross x hx
    have e : 2 * boost mu x / x = 2 * (1 - mu x) := by unfold boost; field_simp
    rw [e] at h; linarith
  · intro hb
    refine rising_pull_no_kappa ?_ hb
    apply monotoneOn_of_deriv_nonneg (convex_Ioi 0) hdiff.continuousOn
    · rwa [interior_Ioi]
    · rw [interior_Ioi]; intro x hx; linarith [hlong x hx]

theorem auxiliary_scalar_gives_any_law_MUT {G p : ℝ → ℝ} (hG : ∀ s, HasDerivAt G (p s) s) (x P s : ℝ) :
    (HasDerivAt (fun P' => x * P' - s * P' + G s) 0 P ∧
      HasDerivAt (fun s' => x * P - s' * P + G s') 0 s) ↔ (s = x ∧ P = -p x) := by
  have h1 : HasDerivAt (fun P' => x * P' - s * P' + G s) (x - s) P := by
    simpa using (((hasDerivAt_id P).const_mul x).sub ((hasDerivAt_id P).const_mul s)).add_const (G s)
  have h2 : HasDerivAt (fun s' => x * P - s' * P + G s') (-P + p s) s := by
    have h := (((hasDerivAt_id s).mul_const P).const_sub (x * P)).add (hG s)
    rw [one_mul] at h
    exact h
  constructor
  · rintro ⟨a, b⟩
    have e1 := h1.unique a
    have e2 := h2.unique b
    have : s = x := by linarith
    subst this
    exact ⟨rfl, by linarith⟩
  · rintro ⟨rfl, rfl⟩
    constructor
    · convert h1 using 1; ring
    · convert h2 using 1; ring

theorem falling_branch_health_MUT {d L k : ℝ} (hd : d < 0) (hne : 1 + d * (L ^ 2 * k ^ 2 / 2) ≠ 0) :
    (0 < stiff d L k ∧ stiff d L k < 2) ↔ L ^ 2 * k ^ 2 / 2 < 1 + 1 / (-d) := by
  unfold stiff
  set m := L ^ 2 * k ^ 2 / 2 with hm
  have e : 1 + 1 / (-d) < m ↔ 1 + d * m < d := by
    have hd' : 0 < -d := by linarith
    rw [show 1 + 1 / (-d) = (-d + 1) / (-d) by rw [add_div, div_self hd'.ne'], div_lt_iff₀ hd']
    constructor <;> intro h <;> linarith
  rw [e]
  rcases lt_or_gt_of_ne hne with h | h
  · constructor
    · rintro ⟨_, h2⟩
      rw [div_lt_iff_of_neg h] at h2; linarith
    · intro h2
      refine ⟨div_pos_of_neg_of_neg (by linarith) h, ?_⟩
      rw [div_lt_iff_of_neg h]; linarith
  · constructor
    · rintro ⟨h1, _⟩
      have : 2 * d / (1 + d * m) < 0 := div_neg_of_neg_of_pos (by linarith) h
      linarith
    · intro h2; linarith

theorem tail_never_protected_MUT {C L eps : ℝ} {m : ℕ} (hC : 0 < C) (heps : 0 < eps) (hm : 0 < m) :
    ∃ r0 > 0, ∀ r, 0 < r → r < r0 →
      L ^ 2 * (1 / (eps * r)) ^ 2 / 2 ≥ 1 + 1 / (C * r ^ (2 * m + 2)) := by
  refine ⟨min 1 (2 * eps ^ 2 / (C * (L ^ 2 + 1))), by positivity, ?_⟩
  intro r hr hr0
  have h1 : r < 1 := hr0.trans_le (min_le_left _ _)
  have h2 : r < 2 * eps ^ 2 / (C * (L ^ 2 + 1)) := hr0.trans_le (min_le_right _ _)
  rw [lt_div_iff₀ (by positivity)] at h2
  have h3 : r ^ (2 * m) ≤ r := by
    calc r ^ (2 * m) ≤ r ^ 1 := pow_le_pow_of_le_one hr.le h1.le (by omega)
      _ = r := pow_one r
  have h4 : L ^ 2 * (C * r ^ (2 * m)) ≤ 2 * eps ^ 2 := by
    have : L ^ 2 * (C * r ^ (2 * m)) ≤ L ^ 2 * (C * r) := by gcongr
    have h5 : 0 ≤ C * r := by positivity
    nlinarith
  have h6 : L ^ 2 * (1 / (eps * r)) ^ 2 / 2 ≤ 1 / (C * r ^ (2 * m + 2)) := by
    rw [show L ^ 2 * (1 / (eps * r)) ^ 2 / 2 = L ^ 2 / (2 * eps ^ 2 * r ^ 2) by field_simp,
      div_le_div_iff₀ (by positivity) (by positivity)]
    calc L ^ 2 * (C * r ^ (2 * m + 2)) = L ^ 2 * (C * r ^ (2 * m)) * r ^ 2 := by ring
      _ ≤ 2 * eps ^ 2 * r ^ 2 := by gcongr
      _ = 1 * (2 * eps ^ 2 * r ^ 2) := by ring
  linarith

theorem no_balanced_wall_MUT {X q : ℝ} (hX : 0 < X) (hq1 : q < 1) (hq : q ≠ X / (1 + X)) :
    X * q - (X - Real.log (1 + X)) > -q - Real.log (1 - q) := by
  have h1 : (0:ℝ) < 1 + X := by linarith
  have h2 : (0:ℝ) < 1 - q := by linarith
  have h3 : (1 + X) * (1 - q) ≠ 1 := by
    intro h; apply hq; field_simp; linarith
  have h := Real.log_lt_sub_one_of_pos (mul_pos h1 h2) h3
  rw [Real.log_mul h1.ne' h2.ne'] at h
  nlinarith

theorem Lam_is_running_delta_MUT {c y : ℝ} (hc : 0 < c) (hy : 0 < y) :
    HasDerivAt (Lam c)
      (4 * (ps y - pv c y) * deriv (fun t => t + (ps t - pv c t)) y) y := by
  have hpos : 0 < 1 + c ^ 2 * y ^ 2 := by positivity
  have hi : HasDerivAt (fun y : ℝ => 1 + c ^ 2 * y ^ 2) (c ^ 2 * (2 * y)) y := by
    simpa using ((hasDerivAt_pow 2 y).const_mul (c ^ 2)).const_add 1
  have hv : HasDerivAt (fun y : ℝ => (√(1 + c ^ 2 * y ^ 2) - 1) / c) (pv c y) y := by
    have h := ((hi.sqrt hpos.ne').sub_const 1).div_const c
    have e : pv c y = c ^ 2 * (2 * y) / (2 * √(1 + c ^ 2 * y ^ 2)) / c := by unfold pv; field_simp
    rw [e]; exact h
  have hp : HasDerivAt (fun t => ps t - pv c t) (deriv ps y - c / (√(1 + c ^ 2 * y ^ 2)) ^ 3) y :=
    (ps_differentiableAt hy).hasDerivAt.sub (pv_hasDeriv c y)
  have hx := (hasDerivAt_id y).add hp
  have hx' : deriv (fun t => t + (ps t - pv c t)) y
      = 1 + (deriv ps y - c / (√(1 + c ^ 2 * y ^ 2)) ^ 3) := hx.deriv
  rw [hx']
  have h : HasDerivAt (Lam c) _ y :=
    (((((scalar_energy_hasDeriv hy).sub_const 1).sub hv).const_mul 2).add (hp.pow 2))
  refine h.congr_deriv ?_
  push_cast
  ring

theorem Lam_limit_MUT {c : ℝ} (hc : 0 < c) : Tendsto (Lam c) atTop (𝓝 (2 * (1 / c + 1))) := by
  have hz : Tendsto (fun y : ℝ => c * y) atTop atTop := tendsto_id.const_mul_atTop hc
  have h1 := (sqrt_gap.comp hz).div_const c
  have h2 := ps_tendsto.sub (pv_tendsto hc)
  have h := ((((scalar_energy_gap.sub h1).add_const (1 / c - 1)).const_mul 2).add (h2.pow 2))
  have e : (2 * (0 - 0 / c + (1 / c - 1)) + (1 - 1) ^ 2 : ℝ) = 2 * (1 / c - 1) := by ring
  rw [e] at h
  refine h.congr fun y => ?_
  simp only [Lam, Function.comp, mul_pow]
  field_simp
  ring

theorem two_carriers_every_kappa_MUT {kappa : ℝ} (hk : 0 < kappa) :
    ∃ c, 0 < c ∧ c < 1 ∧ StrictMonoOn ps (Ici 0) ∧ StrictMono (pv c) ∧
      StrictMonoOn (fun y => y + ps y - pv c y) (Ici 0) ∧
      Tendsto (fun y => ps y - pv c y) atTop (𝓝 0) ∧
      Lam c 0 = 0 ∧
      (∀ y, 0 < y → HasDerivAt (Lam c)
        (2 * (ps y - pv c y) * deriv (fun t => t + (ps t - pv c t)) y) y) ∧
      Tendsto (Lam c) atTop (𝓝 (4 * Real.pi / kappa ^ 2)) := by
  have hpi := Real.pi_pos
  set c := kappa ^ 2 / (4 * Real.pi + kappa ^ 2) with hcdef
  have hc : 0 < c := by positivity
  have hc1 : c < 1 := by rw [hcdef, div_lt_one (by positivity)]; linarith
  refine ⟨c, hc, hc1, ps_strictMono, pv_strictMono hc, total_strictMono hc hc1, ?_, ?_,
    fun y hy => Lam_is_running_delta hc hy, ?_⟩
  · simpa using ps_tendsto.sub (pv_tendsto hc)
  · simp [Lam, ps, pv]
  · have h := Lam_limit hc
    have e : 2 * (1 / c - 1) = 8 * Real.pi / kappa ^ 2 := by rw [hcdef]; field_simp; ring
    rwa [e] at h

theorem equal_strength_no_vacuum_MUT : Tendsto (Lam 1) atTop (𝓝 1) := by
  have h := Lam_limit (c := 1) one_pos
  norm_num at h; exact h

theorem zero_point_kappa_floor_MUT {X kappa : ℝ} (hX : 0 < X) (hX' : X ≤ 24.9) (hk : 0 < kappa)
    (h : kappa ^ 2 * (2 * (X - Real.log (1 + X))) = 8 * Real.pi) : kappa < 0.71 := by
  have hl : 0 < Real.log (1 + X) := Real.log_pos (by linarith)
  have hpi := Real.pi_gt_d2
  by_contra hc
  push Not at hc
  have h1 : kappa ^ 2 ≤ 0.71 ^ 2 := by gcongr
  have h2 : kappa ^ 2 * (2 * (X - Real.log (1 + X))) < kappa ^ 2 * (2 * 24.9) := by
    apply mul_lt_mul_of_pos_left _ (by positivity); linarith
  nlinarith

end SHO10
