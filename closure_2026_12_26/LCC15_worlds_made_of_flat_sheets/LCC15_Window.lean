import LCC15_Test
/-! Two pulls that are both balanced round the circle, one nowhere below the other: if they are not both zero, the fluxes behind them cannot differ by much more than the weights do. And: what tests read bounds the slope. -/
open MeasureTheory Set Filter Topology
namespace LCC15
variable {A : ℝ}

/-- the largest value is taken -/
lemma top_at (hA : 0 < A) {f : ℝ → ℝ} (hc : Continuous f) (hp : Function.Periodic f A) : ∃ y, ∀ x, f x ≤ f y := by
  obtain ⟨a, _, top⟩ := isCompact_Icc.exists_isMaxOn (nonempty_Icc.2 hA.le) hc.continuousOn (f := f)
  exact ⟨a, fun z => by obtain ⟨y, hy, e⟩ := inbox hA hp z; rw [e]; exact top hy⟩

/-- what is at least a on a window sums to at least a times the window's width -/
lemma win_low {f : ℝ → ℝ} (hc : Continuous f) (hp : Function.Periodic f A) (h0 : ∀ x, 0 ≤ f x) {y s a : ℝ} (s0 : 0 ≤ s) (s1 : 2 * s ≤ A) (h : ∀ x, |x - y| ≤ s → a ≤ f x) : 2 * s * a ≤ Rd A f := by
  have e : Rd A f = ∫ x in (y - s)..(y - s + A), f x := by
    unfold Rd; have := hp.intervalIntegral_add_eq 0 (y - s); rwa [zero_add] at this
  have a1 : ∫ x in (y - s)..(y + s), f x ≤ ∫ x in (y - s)..(y - s + A), f x :=
    intervalIntegral.integral_mono_interval le_rfl (by linarith) (by linarith) (.of_forall fun x => h0 x) (ii hc _ _)
  have a2 : ∫ _ in (y - s)..(y + s), a ≤ ∫ x in (y - s)..(y + s), f x :=
    intervalIntegral.integral_mono_on (by linarith) (ii continuous_const _ _) (ii hc _ _) fun x hx => h x (abs_le.2 ⟨by linarith [hx.1], by linarith [hx.2]⟩)
  rw [intervalIntegral.integral_const, smul_eq_mul] at a2
  rw [e]; linarith

section two
variable {g1 g2 m1 m2 : ℝ → ℝ} {L m0 w s T : ℝ}
/-- TWO BALANCED PULLS, g1 nowhere above g2, and apart by s where one of them pulls hard: both zero, or s is no larger than a number times w, the difference of the weights -/
lemma window (hA : 0 < A) (c1 : Continuous g1) (c2 : Continuous g2) (d1 : Continuous m1) (d2 : Continuous m2) (p1 : Function.Periodic g1 A) (p2 : Function.Periodic g2 A) (q1 : Function.Periodic m1 A) (q2 : Function.Periodic m2 A)
    (hL : 0 < L) (l1 : ∀ x y, |x - y| ≤ A / 2 → |g1 x - g1 y| ≤ L * |x - y|) (l2 : ∀ x y, |x - y| ≤ A / 2 → |g2 x - g2 y| ≤ L * |x - y|) (h0 : 0 < m0) (h1 : ∀ x, m0 ≤ m1 x) (h2 : ∀ x, m0 ≤ m2 x)
    (hw : ∀ x, |m2 x - m1 x| ≤ w) (z1 : Rd A (fun x => m1 x * g1 x) = 0) (z2 : Rd A (fun x => m2 x * g2 x) = 0) (le : ∀ x, g1 x ≤ g2 x) (hs : 0 < s)
    (up : ∀ x, 0 < g2 x → min (g2 x) s ≤ g2 x - g1 x) (lo : ∀ x, g1 x < 0 → min (-g1 x) s ≤ g2 x - g1 x) (hT : 0 ≤ T) (b1 : ∀ x, |g1 x| ≤ T) (b2 : ∀ x, |g2 x| ≤ T) :
    (∀ x, g1 x = 0 ∧ g2 x = 0) ∨ m0 * s ≤ 2 * (L + T / A) * A * w := by
  by_cases z : ∀ x, g1 x = 0 ∧ g2 x = 0
  · exact .inl z
  refine .inr ?_
  obtain ⟨y1, t1⟩ := top_at hA c2 p2
  obtain ⟨y2, t2⟩ := top_at hA c1.neg fun x => by simp only [Pi.neg_apply, p1 x]
  simp only [Pi.neg_apply] at t2
  -- one of them pulls at least s
  have big : s ≤ g2 y1 ∨ s ≤ -g1 y2 := by
    by_contra n; push Not at n
    apply z
    have a : ∀ x, 0 ≤ g2 x := fun x => by
      by_contra h; push Not at h
      have k := lo x ((le x).trans_lt h)
      have : s ≤ -g1 x := by
        rcases min_choice (-g1 x) s with e | e
        · rw [e] at k; linarith
        · rw [← e]; exact min_le_left _ _
      linarith [t2 x, n.2]
    have b : ∀ x, g1 x ≤ 0 := fun x => by
      by_contra h; push Not at h
      have k := up x (h.trans_le (le x))
      have : s ≤ g2 x := by
        rcases min_choice (g2 x) s with e | e
        · rw [e] at k; linarith
        · rw [← e]; exact min_le_left _ _
      linarith [t1 x, n.1]
    have e2 := Rd_zero hA (d2.mul c2) (fun x => by simp only [Pi.mul_apply, q2 x, p2 x]) (fun x => mul_nonneg (h0.le.trans (h2 x)) (a x)) z2
    have e1 := Rd_zero hA (f := fun x => m1 x * -g1 x) (by fun_prop) (fun x => by simp only [q1 x, p1 x]) (fun x => mul_nonneg (h0.le.trans (h1 x)) (neg_nonneg.2 (b x)))
      (by rw [show (fun x => m1 x * -g1 x) = fun x => -(m1 x * g1 x) from funext fun x => by ring, Rd_neg, z1, neg_zero])
    intro x
    have m1p := h0.trans_le (h1 x); have m2p := h0.trans_le (h2 x)
    have := e1 x; have := e2 x
    simp only [Pi.mul_apply, mul_eq_zero, m1p.ne', m2p.ne', false_or, neg_eq_zero] at *
    exact ⟨by assumption, by assumption⟩
  -- the larger of the two peaks
  have L' : 0 < L + T / A := by positivity
  have fin : ∀ {G : ℝ} {y : ℝ} {m g : ℝ → ℝ}, s ≤ G → G ≤ T → Continuous m → Function.Periodic m A → (∀ x, m0 ≤ m x) → (∀ x, |x - y| ≤ G / (2 * (L + T / A)) → s / 2 ≤ g2 x - g1 x) → Rd A (fun x => m x * (g2 x - g1 x)) ≤ w * G * A →
      m0 * s ≤ 2 * (L + T / A) * A * w := fun {G y m g} sG GT cm pm hm hh hR => by
    have G0 : 0 < G := hs.trans_le sG
    have k := win_low (A := A) (f := fun x => m x * (g2 x - g1 x)) (by fun_prop) (fun x => by simp only [pm x, p1 x, p2 x]) (fun x => mul_nonneg (h0.le.trans (hm x)) (sub_nonneg.2 (le x)))
      (y := y) (s := G / (2 * (L + T / A))) (a := m0 * (s / 2)) (by positivity) (by
        rw [mul_div_assoc', div_le_iff₀ (by positivity)]
        have : T / A * A = T := div_mul_cancel₀ _ hA.ne'
        nlinarith [mul_pos hA hL]) fun x hx => mul_le_mul (hm x) (hh x hx) (by positivity) (h0.le.trans (hm x))
    have e : 2 * (G / (2 * (L + T / A))) * (m0 * (s / 2)) = G * (m0 * s) / (2 * (L + T / A)) := by field_simp
    rw [e, div_le_iff₀ (by positivity)] at k
    have : G * (m0 * s) ≤ G * (2 * (L + T / A) * A * w) := by nlinarith
    exact le_of_mul_le_mul_left this G0
  have dT : ∀ {G x y : ℝ}, G ≤ T → |x - y| ≤ G / (2 * (L + T / A)) → |x - y| ≤ A / 2 ∧ L * |x - y| ≤ G / 2 := fun {G x y} GT h => by
    have e : |x - y| * (2 * (L + T / A)) ≤ G := (le_div_iff₀ (by positivity)).1 h
    have n := abs_nonneg (x - y)
    have t : 0 ≤ T / A := by positivity
    constructor
    · have : |x - y| ≤ T / (2 * (L + T / A)) := h.trans (div_le_div_of_nonneg_right GT (by positivity))
      refine this.trans ?_
      rw [div_le_iff₀ (by positivity)]
      have : T / A * A = T := div_mul_cancel₀ _ hA.ne'
      nlinarith [mul_pos hA hL]
    · nlinarith [mul_nonneg n t]
  have w0 : 0 ≤ w := (abs_nonneg _).trans (hw 0)
  rcases le_total (-g1 y2) (g2 y1) with c | c
  · -- the upper pull has the peak
    have G1 : s ≤ g2 y1 := big.elim id fun h => h.trans c
    have gT := (le_abs_self _).trans (b2 y1)
    refine fin (y := y1) (g := g1) G1 gT d1 q1 h1 (fun x hx => ?_) ?_
    · obtain ⟨e1, e2⟩ := dT gT hx
      have := abs_le.1 (l2 x y1 e1)
      have h : g2 y1 / 2 ≤ g2 x := by linarith [this.1]
      have := up x (by linarith)
      refine le_trans (le_min ?_ ?_) this <;> linarith
    · have e : Rd A (fun x => m1 x * (g2 x - g1 x)) = -Rd A fun x => (m2 x - m1 x) * g2 x := by
        rw [show (fun x => m1 x * (g2 x - g1 x)) = fun x => (m2 x * g2 x - (m2 x - m1 x) * g2 x) - m1 x * g1 x from funext fun x => by ring, Rd_sub (by fun_prop) (by fun_prop), Rd_sub (by fun_prop) (by fun_prop), z1, z2]; ring
      rw [e]
      refine (neg_le_abs _).trans ((Rd_le hA.le (by fun_prop) (g := fun _ => w * g2 y1) continuous_const fun x => ?_).trans_eq (by rw [Rd_const]; ring))
      rw [abs_mul]
      refine mul_le_mul (hw x) (abs_le.2 ⟨?_, t1 x⟩) (abs_nonneg _) w0
      linarith [t2 x, le x]
  · have G1 : s ≤ -g1 y2 := big.elim (fun h => h.trans c) id
    have gT := (neg_le_abs _).trans (b1 y2)
    refine fin (y := y2) (g := g1) G1 gT d2 q2 h2 (fun x hx => ?_) ?_
    · obtain ⟨e1, e2⟩ := dT gT hx
      have := abs_le.1 (l1 x y2 e1)
      have h : -g1 y2 / 2 ≤ -g1 x := by linarith [this.2]
      have := lo x (by linarith)
      refine le_trans (le_min ?_ ?_) this <;> linarith
    · have e : Rd A (fun x => m2 x * (g2 x - g1 x)) = -Rd A fun x => (m2 x - m1 x) * g1 x := by
        rw [show (fun x => m2 x * (g2 x - g1 x)) = fun x => (m2 x * g2 x - (m2 x - m1 x) * g1 x) - m1 x * g1 x from funext fun x => by ring, Rd_sub (by fun_prop) (by fun_prop), Rd_sub (by fun_prop) (by fun_prop), z1, z2]; ring
      rw [e]
      refine (neg_le_abs _).trans ((Rd_le hA.le (by fun_prop) (g := fun _ => w * -g1 y2) continuous_const fun x => ?_).trans_eq (by rw [Rd_const]; ring))
      rw [abs_mul]
      refine mul_le_mul (hw x) (abs_le.2 ⟨?_, ?_⟩) (abs_nonneg _) w0
      · linarith [t2 x]
      · linarith [t1 x, le x]
end two

/-- what tests that are nowhere below zero read is at most M times their sum: nowhere above M -/
lemma le_weak (hA : 0 < A) {f : ℝ → ℝ} (hc : Continuous f) (hp : Function.Periodic f A) {M : ℝ} (h : ∀ g : ℝ → ℝ, Continuous g → Function.Periodic g A → (∀ x, 0 ≤ g x) → Rd A (fun x => f x * g x) ≤ M * Rd A g) (x : ℝ) : f x ≤ M := by
  set u : ℝ → ℝ := fun z => max (f z - M) 0 with hu
  have cu : Continuous u := (hc.sub continuous_const).max continuous_const
  have pu : Function.Periodic u A := fun z => by simp only [hu, hp z]
  have a := h u cu pu fun z => le_max_right _ _
  have e : Rd A (fun x => u x ^ 2) = Rd A (fun x => f x * u x) - M * Rd A u := by
    rw [← Rd_mul, ← Rd_sub (by fun_prop) (by fun_prop)]
    refine Rd_congr fun x => ?_
    rcases le_total (f x - M) 0 with k | k
    · simp only [hu, max_eq_right k]; ring
    · simp only [hu, max_eq_left k]; ring
  have z := Rd_zero hA (f := fun x => u x ^ 2) (by fun_prop) (fun z => by simp only [pu z]) (fun z => sq_nonneg _) (le_antisymm (by rw [e]; linarith) (Rd_nonneg hA.le fun z => sq_nonneg _)) x
  have : u x = 0 := by simpa using z
  have := le_max_left (f x - M) 0
  have k : f x - M ≤ u x := this
  linarith

/-- WHAT TESTS READ BOUNDS THE SLOPE: if the sum of f against the slope of every test is at most K times the sum of the test's size, f is nowhere steeper than K -/
lemma lip_weak (hA : 0 < A) {f : ℝ → ℝ} (hc : Continuous f) (hp : Function.Periodic f A) {K : ℝ} (h : ∀ φ φ', Tst A φ φ' → |Rd A (fun x => f x * φ' x)| ≤ K * Rd A fun x => |φ x|) (x y : ℝ) : |f x - f y| ≤ K * |x - y| := by
  have key : ∀ s, 0 ≤ s → ∀ z, |f (z + s) - f (z - s)| ≤ K * (2 * s) := fun s s0 => by
    have rd : ∀ g : ℝ → ℝ, Continuous g → Function.Periodic g A → (∀ x, 0 ≤ g x) → |Rd A fun x => (f (x + s) - f (x - s)) * g x| ≤ K * (2 * s) * Rd A g := fun g cg pg g0 => by
      have a := h _ _ (win_tst cg pg s)
      have w0 : ∀ y, |win g s y| = win g s y := fun y => abs_of_nonneg (intervalIntegral.integral_nonneg (by linarith) fun z _ => g0 z)
      simp only [w0, win_sum cg pg s] at a
      have e1 := Rd_shift (A := A) (f := fun x => f (x - s) * g x) (fun x => by simp only [pg x, show x + A - s = x - s + A by ring, hp (x - s)]) s
      have e2 := Rd_shift (A := A) (f := fun x => f (x + s) * g x) (fun x => by simp only [pg x, show x + A + s = x + s + A by ring, hp (x + s)]) (-s)
      simp only [add_sub_cancel_right, ← sub_eq_add_neg] at e1 e2
      have e : Rd A (fun x => (f (x + s) - f (x - s)) * g x) = -Rd A fun x => f x * (g (x + s) - g (x - s)) := by
        rw [show (fun x => (f (x + s) - f (x - s)) * g x) = fun x => f (x + s) * g x - f (x - s) * g x from funext fun x => by ring, show (fun x => f x * (g (x + s) - g (x - s))) = fun x => f x * g (x + s) - f x * g (x - s) from funext fun x => by ring,
          Rd_sub (by fun_prop) (by fun_prop), Rd_sub (by fun_prop) (by fun_prop), e1]
        rw [show Rd A (fun x => f (x + s) * g x) = Rd A fun x => f x * g (x - s) from by
          rw [← e2]; exact Rd_congr fun x => by rw [sub_add_cancel]]
        ring
      rw [e, abs_neg]; exact a.trans_eq (by ring)
    intro z
    have c' : Continuous fun x => f (x + s) - f (x - s) := by fun_prop
    have p' : Function.Periodic (fun x => f (x + s) - f (x - s)) A := fun x => by simp only [show x + A + s = x + s + A by ring, show x + A - s = x - s + A by ring, hp (x + s), hp (x - s)]
    refine abs_le.2 ⟨?_, le_weak hA c' p' (fun g cg pg g0 => (le_abs_self _).trans (rd g cg pg g0)) z⟩
    have := le_weak hA (f := fun x => -(f (x + s) - f (x - s))) (M := K * (2 * s)) c'.neg (fun x => by have := p' x; simp only at this; simp only [this]) (fun g cg pg g0 => by
      refine le_trans ?_ (rd g cg pg g0)
      rw [show (fun x => -(f (x + s) - f (x - s)) * g x) = fun x => -((f (x + s) - f (x - s)) * g x) from funext fun x => by ring, Rd_neg]; exact neg_le_abs _) z
    linarith
  wlog l : y ≤ x generalizing x y
  · rw [abs_sub_comm, abs_sub_comm x]; exact this y x (le_of_not_ge l)
  have k := key ((x - y) / 2) (by linarith) ((x + y) / 2)
  rw [show (x + y) / 2 + (x - y) / 2 = x by ring, show (x + y) / 2 - (x - y) / 2 = y by ring, show 2 * ((x - y) / 2) = x - y by ring] at k
  rwa [abs_of_nonneg (sub_nonneg.2 l)]

variable {k : ℕ}
/-- where matter is nowhere crowded for tests above zero, it is not for the size of any test -/
lemma dens_abs (hA : 0 ≤ A) {m X : Fin k → ℝ → ℝ} (m0 : ∀ j q, 0 ≤ m j q) (mc : ∀ j, Continuous (m j)) (cX : ∀ j, Continuous (X j)) {R : ℝ} (R0 : 0 ≤ R) (dens : ∀ φ φ', Tst A φ φ' → (∀ x, 0 ≤ φ x) → ∑ j, Rd A (fun q => m j q * φ (X j q)) ≤ R * Rd A φ) {φ φ' : ℝ → ℝ} (h : Tst A φ φ') :
    ∑ j, Rd A (fun q => m j q * |φ (X j q)|) ≤ R * Rd A fun x => |φ x| := by
  refine le_of_forall_pos_le_add fun d d0 => ?_
  have cφ := h.cont; have c' := h.c
  obtain ⟨n, n0, hn⟩ : ∃ n : ℝ, 0 < n ∧ R * (A * n) ≤ d := by
    refine ⟨d / (R * A + 1), by positivity, ?_⟩
    rw [show R * (A * (d / (R * A + 1))) = R * A * d / (R * A + 1) by ring, div_le_iff₀ (by positivity)]
    nlinarith [mul_nonneg R0 hA]
  have pos : ∀ x, 0 < φ x ^ 2 + n ^ 2 := fun x => by positivity
  have T : Tst A (fun x => √(φ x ^ 2 + n ^ 2)) fun x => φ x * φ' x / √(φ x ^ 2 + n ^ 2) := by
    refine ⟨fun x => ?_, (cφ.mul c').div (by fun_prop) fun x => (Real.sqrt_pos.2 (pos x)).ne', fun x => by simp only [h.p x]⟩
    have a0 : HasDerivAt (fun x => φ x ^ 2 + n ^ 2) (2 * φ x * φ' x) x := (((h.d x).pow 2).add_const (n ^ 2)).congr_deriv (by push_cast; ring)
    refine (a0.sqrt (pos x).ne').congr_deriv ?_
    have := (Real.sqrt_pos.2 (pos x)).ne'
    field_simp
  have a := dens _ _ T fun x => Real.sqrt_nonneg _
  have lo : ∀ x, |φ x| ≤ √(φ x ^ 2 + n ^ 2) := fun x => Real.abs_le_sqrt (by nlinarith [sq_nonneg n])
  have hi : ∀ x, √(φ x ^ 2 + n ^ 2) ≤ |φ x| + n := fun x => Real.sqrt_le_iff.2 ⟨by positivity, by nlinarith [sq_abs (φ x), mul_nonneg (abs_nonneg (φ x)) n0.le]⟩
  have b : ∑ j, Rd A (fun q => m j q * |φ (X j q)|) ≤ ∑ j, Rd A fun q => m j q * √(φ (X j q) ^ 2 + n ^ 2) := Finset.sum_le_sum fun j _ => by
    have := mc j; have := cX j
    exact Rd_mono hA (by fun_prop) (by fun_prop) fun q => mul_le_mul_of_nonneg_left (lo _) (m0 j q)
  have c : Rd A (fun x => √(φ x ^ 2 + n ^ 2)) ≤ Rd A (fun x => |φ x|) + A * n := by
    rw [← Rd_const, ← Rd_add cφ.abs continuous_const]; exact Rd_mono hA (by fun_prop) (by fun_prop) hi
  have := mul_le_mul_of_nonneg_left c R0
  linarith
end LCC15
