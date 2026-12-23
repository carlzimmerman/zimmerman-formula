import Mathlib
/-! HEQ4: the halo at rest under the threshold clock, round case. Pulls in units of a0. x: pull of the ordinary matter. D: flux of the cold charge (its own pull).
    The push E balances the pull x + D. flux(E) = max(D0, E/(1+E)). Information only; adopts nothing; kappa = 1/2 is fitted, and no footing enters. -/
namespace HEQ4
open Set

/-- charge at rest with the push on: flux of the push = own flux, push = whole pull -/
def Rest (D0 x D : ℝ) : Prop := D = max D0 ((x + D) / (1 + (x + D)))

/-- R1. At a given pull of the ordinary matter there is at most one flux at which charge can rest. -/
theorem rest_unique {D0 x D1 D2 : ℝ} (h0 : 0 < D0) (hx : 0 ≤ x) (h1 : Rest D0 x D1) (h2 : Rest D0 x D2) : D1 = D2 := by
  have key : ∀ {a b : ℝ}, Rest D0 x a → Rest D0 x b → ¬ a < b := by
    intro a b ha hb hab
    have a0 : D0 ≤ a := ha ▸ le_max_left _ _
    have b0 : D0 ≤ b := hb ▸ le_max_left _ _
    have pa : 0 < 1 + (x + a) := by linarith
    have pb : 0 < 1 + (x + b) := by linarith
    have fa : (x + a) / (1 + (x + a)) ≤ a := by rw [Rest] at ha; exact (le_max_right D0 _).trans_eq ha.symm
    rcases max_choice D0 ((x + b) / (1 + (x + b))) with m | m
    · rw [Rest, m] at hb; linarith
    · rw [Rest, m] at hb
      rw [div_le_iff₀ pa] at fa
      rw [eq_div_iff pb.ne'] at hb
      nlinarith [mul_pos (sub_pos.2 hab) (h0.trans_le a0), mul_pos (sub_pos.2 hab) (h0.trans_le b0), mul_nonneg hx (sub_pos.2 hab).le]
  exact le_antisymm (not_lt.1 (key h2 h1)) (not_lt.1 (key h1 h2))

/-- R2. There is always one: the law's flux or the limit, whichever is larger. -/
theorem rest_exists {D0 x : ℝ} (h0 : 0 < D0) (hx : 0 ≤ x) : ∃ D, Rest D0 x D := by
  set s := Real.sqrt (x ^ 2 + 4 * x)
  have s2 : s ^ 2 = x ^ 2 + 4 * x := Real.sq_sqrt (by positivity)
  have s0 : 0 ≤ s := Real.sqrt_nonneg _
  have sx : x ≤ s := Real.le_sqrt_of_sq_le (by nlinarith)
  by_cases c : D0 ≤ (s - x) / 2
  · refine ⟨(s - x) / 2, ?_⟩
    have e : (x + (s - x) / 2) / (1 + (x + (s - x) / 2)) = (s - x) / 2 := by
      rw [div_eq_iff (by linarith)]; nlinarith
    rw [Rest, e, max_eq_right c]
  · refine ⟨D0, ?_⟩
    rw [Rest, max_eq_left]
    rw [div_le_iff₀ (by linarith)]
    push Not at c
    nlinarith

/-- R3. Where the flux is above the limit, the pull obeys the law. -/
theorem rest_is_law {D0 x D : ℝ} (hx : 0 ≤ x) (h : Rest D0 x D) (ov : D0 < D) (pos : 0 ≤ D) : (x + D) ^ 2 = x * (1 + (x + D)) := by
  rcases max_choice D0 ((x + D) / (1 + (x + D))) with m | m
  · rw [Rest, m] at h; linarith
  · rw [Rest, m, eq_div_iff (by linarith)] at h; linarith

/-- R4. The charge that rests inside r, D r^2, rises with r for a galaxy whose ordinary mass inside r, m, does not fall. -/
theorem cap_rises {D0 m1 m2 r1 r2 D1 D2 : ℝ} (h0 : 0 < D0) (hm : 0 < m1) (mm : m1 ≤ m2) (hr : 0 < r1) (rr : r1 < r2)
    (h1 : Rest D0 (m1 / r1 ^ 2) D1) (h2 : Rest D0 (m2 / r2 ^ 2) D2) : D1 * r1 ^ 2 < D2 * r2 ^ 2 := by
  by_contra bad
  push Not at bad
  have R1 : 0 < r1 ^ 2 := by positivity
  have R2 : 0 < r2 ^ 2 := by have := hr.trans rr; positivity
  have RR : r1 ^ 2 < r2 ^ 2 := by nlinarith
  have d1 : D0 ≤ D1 := h1 ▸ le_max_left _ _
  have d2 : D0 ≤ D2 := h2 ▸ le_max_left _ _
  have p1 : 0 < D1 := h0.trans_le d1
  have p2 : 0 < D2 := h0.trans_le d2
  have lt : D2 < D1 := by
    by_contra q; push Not at q
    nlinarith [mul_le_mul_of_nonneg_right q R1.le, mul_pos p2 (sub_pos.2 RR)]
  set x1 := m1 / r1 ^ 2 with ex1
  set x2 := m2 / r2 ^ 2 with ex2
  have e1 : x1 * r1 ^ 2 = m1 := by rw [ex1]; exact div_mul_cancel₀ _ R1.ne'
  have e2 : x2 * r2 ^ 2 = m2 := by rw [ex2]; exact div_mul_cancel₀ _ R2.ne'
  have x1p : 0 < x1 := by positivity
  have x2p : 0 < x2 := by have := hm.trans_le mm; positivity
  rcases max_choice D0 ((x1 + D1) / (1 + (x1 + D1))) with m | m
  · rw [Rest, m] at h1; linarith
  · rw [Rest, m, eq_div_iff (by linarith)] at h1
    have q2 : (x2 + D2) / (1 + (x2 + D2)) ≤ D2 := by rw [Rest] at h2; exact (le_max_right D0 _).trans_eq h2.symm
    rw [div_le_iff₀ (by linarith)] at q2
    have a1 : D1 ^ 2 = x1 * (1 - D1) := by linarith
    have a2 : x2 * (1 - D2) ≤ D2 ^ 2 := by linarith
    have u1 : 0 < 1 - D1 := by by_contra q; push Not at q; nlinarith [mul_nonneg x1p.le (neg_nonneg.2 q), pow_pos p1 2]
    -- multiply out with r1^2, r2^2
    have b1 : (D1 * r1 ^ 2) ^ 2 = m1 * (1 - D1) * r1 ^ 2 := by rw [← e1]; linear_combination (r1 ^ 2) ^ 2 * a1
    have b2 : m2 * (1 - D2) * r2 ^ 2 ≤ (D2 * r2 ^ 2) ^ 2 := by
      rw [← e2]; nlinarith [mul_le_mul_of_nonneg_right a2 (sq_nonneg (r2 ^ 2))]
    have b3 : (D2 * r2 ^ 2) ^ 2 ≤ (D1 * r1 ^ 2) ^ 2 := pow_le_pow_left₀ (by positivity) bad 2
    have b4 : m1 * (1 - D1) * r1 ^ 2 < m2 * (1 - D2) * r2 ^ 2 := by
      calc m1 * (1 - D1) * r1 ^ 2 < m1 * (1 - D1) * r2 ^ 2 := by have := mul_pos hm u1; nlinarith
        _ ≤ m2 * (1 - D2) * r2 ^ 2 := by
          apply mul_le_mul_of_nonneg_right _ R2.le
          exact mul_le_mul mm (by linarith) u1.le (hm.le.trans mm)
    linarith

/-- R5, one_rest_halo. c r: the charge that rests inside r (R1, R2), rising with r (R4). K: the places that hold charge, with the centre; Q r: the charge inside r.
    If all charge is at rest, then out to the last place that holds any, the charge inside r is c r. So there is no gap, and what lies outside r does not matter. -/
theorem one_rest_halo {c Q : ℝ → ℝ} {K : Set ℝ} (hc : StrictMonoOn c (Ici 0)) (closed : IsClosed K) (sub : K ⊆ Ici 0) (centre : (0 : ℝ) ∈ K)
    (still : ∀ r ∈ K, Q r = c r) (empty : ∀ a b, a < b → Ioo a b ∩ K = ∅ → Q a = Q b) {r b : ℝ} (hr : 0 ≤ r) (hb : b ∈ K) (rb : r ≤ b) : Q r = c r := by
  by_cases k : r ∈ K
  · exact still r k
  have A := (closed.inter isClosed_Iic).csSup_mem (s := K ∩ Iic r) ⟨0, centre, hr⟩ ⟨r, fun _ h => h.2⟩
  have B := (closed.inter isClosed_Ici).csInf_mem (s := K ∩ Ici r) ⟨b, hb, rb⟩ ⟨r, fun _ h => h.2⟩
  set u := sSup (K ∩ Iic r)
  set v := sInf (K ∩ Ici r)
  have ur : u < r := lt_of_le_of_ne A.2 (fun e => k (e ▸ A.1))
  have rv : r < v := lt_of_le_of_ne B.2 (fun e => k (e ▸ B.1))
  have none : Ioo u v ∩ K = ∅ := by
    ext t; simp only [mem_inter_iff, mem_Ioo, mem_empty_iff_false, iff_false]
    rintro ⟨⟨h1, h2⟩, h3⟩
    rcases le_total t r with q | q
    · exact absurd (le_csSup (s := K ∩ Iic r) ⟨r, fun _ h => h.2⟩ ⟨h3, q⟩) (not_le.2 h1)
    · exact absurd (csInf_le (s := K ∩ Ici r) ⟨r, fun _ h => h.2⟩ ⟨h3, q⟩) (not_le.2 h2)
  have e := empty u v (ur.trans rv) none
  rw [still u A.1, still v B.1] at e
  exact absurd e (hc (sub A.1) (sub B.1) (ur.trans rv)).ne

/-- R6, surplus_does_not_pull. Two halos of one galaxy, whatever they hold in all: the same charge inside r, so the same pull, wherever both reach. -/
theorem surplus_does_not_pull {c Q Q' : ℝ → ℝ} {K K' : Set ℝ} (hc : StrictMonoOn c (Ici 0)) (cl : IsClosed K) (cl' : IsClosed K') (sb : K ⊆ Ici 0) (sb' : K' ⊆ Ici 0)
    (ce : (0 : ℝ) ∈ K) (ce' : (0 : ℝ) ∈ K') (st : ∀ r ∈ K, Q r = c r) (st' : ∀ r ∈ K', Q' r = c r)
    (em : ∀ a b, a < b → Ioo a b ∩ K = ∅ → Q a = Q b) (em' : ∀ a b, a < b → Ioo a b ∩ K' = ∅ → Q' a = Q' b)
    {r b b' : ℝ} (hr : 0 ≤ r) (hb : b ∈ K) (hb' : b' ∈ K') (rb : r ≤ b) (rb' : r ≤ b') : Q r = Q' r :=
  (one_rest_halo hc cl sb ce st em hr hb rb).trans (one_rest_halo hc cl' sb' ce' st' em' hr hb' rb').symm

/-- net outward pull on a shell with charge q and ordinary mass m inside, s = 1/r^2 -/
noncomputable def net (D0 q m s : ℝ) : ℝ := (if s * q ≤ D0 then 0 else s * q / (1 - s * q)) - s * q - s * m

/-- R7, one_place. Every shell has one place to rest: further in it is pushed out, further out it is pulled in. (Inside s q = 1 the push has no bound.)
    Limits: the ordinary mass m inside the shell is held fixed as the shell moves, and for D0 of 1 or more the first half is empty: no s meets its conditions. -/
theorem one_place {D0 q m : ℝ} (h0 : 0 < D0) (hq : 0 < q) (hm : 0 < m) :
    ∃ s0, 0 < s0 ∧ (∀ s, s0 < s → s * q < 1 → 0 < net D0 q m s) ∧ (∀ s, 0 < s → s < s0 → s * q < 1 → net D0 q m s < 0) := by
  have hd : 0 < q ^ 2 + m * q := by positivity
  refine ⟨max (D0 / q) (m / (q ^ 2 + m * q)), lt_max_of_lt_left (by positivity), ?_, ?_⟩
  · intro s hs h1
    obtain ⟨a, b⟩ := max_lt_iff.1 hs
    rw [div_lt_iff₀ hq] at a
    rw [div_lt_iff₀ hd] at b
    have sp : 0 < s := by by_contra n; push Not at n; nlinarith [mul_nonneg (neg_nonneg.2 n) hd.le]
    have u : 0 < 1 - s * q := by linarith
    have e : net D0 q m s = s * (s * (q ^ 2 + m * q) - m) / (1 - s * q) := by
      rw [net, ite_eq_right (not_le.2 a)]; field_simp; ring
    rw [e]; exact div_pos (mul_pos sp (by linarith)) u
  · intro s sp hs h1
    have u : 0 < 1 - s * q := by linarith
    by_cases c : s * q ≤ D0
    · rw [net, ite_eq_left c]; nlinarith [mul_pos sp hq, mul_pos sp hm]
    · have b : s < m / (q ^ 2 + m * q) := by
        rcases lt_max_iff.1 hs with q1 | q1
        · rw [lt_div_iff₀ hq] at q1; exact absurd q1.le c
        · exact q1
      rw [lt_div_iff₀ hd] at b
      have e : net D0 q m s = s * (s * (q ^ 2 + m * q) - m) / (1 - s * q) := by
        rw [net, ite_eq_right c]; field_simp; ring
      rw [e]; exact div_neg_of_neg_of_pos (mul_neg_of_pos_of_neg sp (by linarith)) u

/-- R8, sticking_loses. Two shells that stick keep their momentum and never gain energy; they lose some unless they moved alike. -/
theorem sticking_loses {m1 m2 v1 v2 V : ℝ} (h1 : 0 < m1) (h2 : 0 < m2) (mom : (m1 + m2) * V = m1 * v1 + m2 * v2) :
    (m1 + m2) * V ^ 2 / 2 = m1 * v1 ^ 2 / 2 + m2 * v2 ^ 2 / 2 - m1 * m2 / (m1 + m2) * (v1 - v2) ^ 2 / 2 := by
  have hs : 0 < m1 + m2 := by linarith
  have e : V = (m1 * v1 + m2 * v2) / (m1 + m2) := by rw [eq_div_iff hs.ne']; linarith
  subst e; field_simp; ring
end HEQ4
#print axioms HEQ4.rest_unique
#print axioms HEQ4.rest_exists
#print axioms HEQ4.rest_is_law
#print axioms HEQ4.cap_rises
#print axioms HEQ4.one_rest_halo
#print axioms HEQ4.surplus_does_not_pull
#print axioms HEQ4.one_place
#print axioms HEQ4.sticking_loses
