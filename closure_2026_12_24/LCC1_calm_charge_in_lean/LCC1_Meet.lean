import LCC1_Statement
/-! T8 to T12: meetings at any speed. -/
open Set
open scoped RealInnerProductSpace
namespace LCC1

/-! ### the metric -/
lemma dot_comm (a b : Four) : dot a b = dot b a := by simp only [dot, real_inner_comm, mul_comm]
lemma dot_add_left (a b c : Four) : dot (a + b) c = dot a c + dot b c := by simp only [dot, Prod.fst_add, Prod.snd_add, inner_add_left]; ring
lemma dot_smul_left (r : ℝ) (a c : Four) : dot (r • a) c = r * dot a c := by
  simp only [dot, Prod.smul_fst, Prod.smul_snd, real_inner_smul_left, smul_eq_mul]; ring
lemma dot_sub_left (a b c : Four) : dot (a - b) c = dot a c - dot b c := by simp only [dot, Prod.fst_sub, Prod.snd_sub, inner_sub_left]; ring
lemma dot_add_right (a b c : Four) : dot c (a + b) = dot c a + dot c b := by rw [dot_comm, dot_add_left, dot_comm a, dot_comm b]
lemma dot_smul_right (r : ℝ) (a c : Four) : dot c (r • a) = r * dot c a := by rw [dot_comm, dot_smul_left, dot_comm a]
lemma dot_sub_right (a b c : Four) : dot c (a - b) = dot c a - dot c b := by rw [dot_comm, dot_sub_left, dot_comm a, dot_comm b]

/-- two four-velocities: gamma is at least one, and one only if they are the same -/
lemma gam {U V : Four} (hU : Vel U) (hV : Vel V) : 1 ≤ -dot U V ∧ (-dot U V = 1 → U = V) := by
  obtain ⟨a, x⟩ := U
  obtain ⟨b, y⟩ := V
  obtain ⟨h1, h2⟩ := hU
  obtain ⟨h3, h4⟩ := hV
  simp only [dot, real_inner_self_eq_norm_sq] at *
  have c := real_inner_le_norm x y
  have nx := norm_nonneg x
  have ny := norm_nonneg y
  have key : (a * b) ^ 2 = (1 + ‖x‖ * ‖y‖) ^ 2 + (‖x‖ - ‖y‖) ^ 2 := by
    have e1 : a ^ 2 = 1 + ‖x‖ ^ 2 := by linarith
    have e2 : b ^ 2 = 1 + ‖y‖ ^ 2 := by linarith
    rw [mul_pow, e1, e2]; ring
  have low : 1 + ‖x‖ * ‖y‖ ≤ a * b := by
    apply le_of_sq_le_sq _ (by positivity); rw [key]; nlinarith [sq_nonneg (‖x‖ - ‖y‖)]
  refine ⟨by linarith, fun e => ?_⟩
  have e3 : a * b = 1 + ‖x‖ * ‖y‖ := by linarith
  have e4 : ⟪x, y⟫ = ‖x‖ * ‖y‖ := by linarith
  have e5 : ‖x‖ = ‖y‖ := by
    have : (‖x‖ - ‖y‖) ^ 2 = 0 := by rw [e3] at key; linarith
    linarith [pow_eq_zero_iff (two_ne_zero) |>.1 this]
  have e6 : x = y := by
    have : ‖x - y‖ ^ 2 = 0 := by rw [norm_sub_sq_real, e4, e5]; ring
    exact sub_eq_zero.1 (norm_eq_zero.1 (pow_eq_zero_iff two_ne_zero |>.1 this))
  have e7 : a = b := by
    rw [e6] at h1
    have : a ^ 2 = b ^ 2 := by linarith
    exact (pow_left_inj₀ h2.le h4.le two_ne_zero).1 this
  rw [e6, e7]

/-- what lies across a timelike momentum is spacelike -/
lemma across {Q k : Four} (hQ : dot Q Q < 0) (h : dot k Q = 0) : 0 ≤ dot k k ∧ (dot k k = 0 → k = 0) := by
  obtain ⟨t, q⟩ := Q
  obtain ⟨s, x⟩ := k
  simp only [dot, real_inner_self_eq_norm_sq] at *
  have c := abs_real_inner_le_norm x q
  have e : s * t = ⟪x, q⟫ := by linarith
  have c2 : (s * t) ^ 2 ≤ (‖x‖ * ‖q‖) ^ 2 := by rw [e]; exact sq_le_sq' (by linarith [neg_le_of_abs_le c]) (le_of_abs_le c)
  have tq : ‖q‖ ^ 2 < t ^ 2 := by nlinarith
  have t0 : 0 < t ^ 2 := lt_of_le_of_lt (by positivity) tq
  have m : ‖x‖ ^ 2 * (t ^ 2 - ‖q‖ ^ 2) ≤ (‖x‖ ^ 2 - s ^ 2) * t ^ 2 := by nlinarith
  have m0 : 0 ≤ ‖x‖ ^ 2 * (t ^ 2 - ‖q‖ ^ 2) := mul_nonneg (by positivity) (by linarith)
  have p : 0 ≤ ‖x‖ ^ 2 - s ^ 2 := nonneg_of_mul_nonneg_left (m0.trans m) t0
  refine ⟨by linarith, fun z => ?_⟩
  have z1 : ‖x‖ ^ 2 - s ^ 2 = 0 := by linarith
  rw [z1, zero_mul] at m
  have z2 : ‖x‖ ^ 2 = 0 := by
    rcases mul_eq_zero.1 (le_antisymm m m0) with u | u
    · exact u
    · linarith
  have z3 : x = 0 := norm_eq_zero.1 (pow_eq_zero_iff two_ne_zero |>.1 z2)
  have z4 : s = 0 := pow_eq_zero_iff two_ne_zero |>.1 (by linarith : s ^ 2 = 0)
  rw [z3, z4]; rfl

lemma future {Q x : Four} (hQ : dot Q Q < 0) (h0 : 0 < Q.1) (hx : dot x x < 0) (h : dot x Q < 0) : 0 < x.1 := by
  obtain ⟨t, q⟩ := Q
  obtain ⟨s, x⟩ := x
  simp only [dot, real_inner_self_eq_norm_sq] at *
  by_contra bad
  push Not at bad
  have c := neg_le_of_abs_le (abs_real_inner_le_norm x q)
  have a1 : ‖q‖ < t := lt_of_pow_lt_pow_left₀ 2 h0.le (by nlinarith)
  have a2 : ‖x‖ < -s := lt_of_pow_lt_pow_left₀ 2 (by linarith) (by nlinarith)
  nlinarith [norm_nonneg x, norm_nonneg q, mul_le_mul a2.le a1.le (norm_nonneg q) (by linarith)]

lemma vel_neg {U V : Four} (hU : Vel U) (hV : Vel V) : dot U V < 0 := by linarith [(gam hU hV).1]

lemma perp_dot {Q : Four} (hQ : dot Q Q ≠ 0) (x : Four) : dot (perp Q x) Q = 0 := by
  rw [perp, dot_sub_left, dot_smul_left]; field_simp; ring
lemma perp_add (Q x y : Four) : perp Q (x + y) = perp Q x + perp Q y := by simp only [perp, dot_add_left, add_div]; module
lemma perp_sub (Q x y : Four) : perp Q (x - y) = perp Q x - perp Q y := by simp only [perp, dot_sub_left, sub_div]; module
lemma perp_smul (Q : Four) (r : ℝ) (x : Four) : perp Q (r • x) = r • perp Q x := by simp only [perp, dot_smul_left, mul_div_assoc]; module
lemma perp_self {Q : Four} (hQ : dot Q Q ≠ 0) : perp Q Q = 0 := by rw [perp, div_self hQ]; module

/-- a sum of two timelike future momenta is timelike and future -/
lemma sum_time {A B : ℝ} {U V : Four} (hA : 0 < A) (hB : 0 < B) (hU : Vel U) (hV : Vel V) :
    dot (A • U + B • V) (A • U + B • V) = -(A ^ 2 + B ^ 2 + 2 * (-dot U V) * A * B) ∧ dot (A • U + B • V) (A • U + B • V) < 0 ∧ 0 < (A • U + B • V).1 := by
  have e : dot (A • U + B • V) (A • U + B • V) = -(A ^ 2 + B ^ 2 + 2 * (-dot U V) * A * B) := by
    simp only [dot_add_left, dot_add_right, dot_smul_left, dot_smul_right, hU.1, hV.1, dot_comm V U]; ring
  refine ⟨e, ?_, ?_⟩
  · rw [e]; have := (gam hU hV).1; have := mul_pos hA hB; nlinarith [sq_nonneg A, sq_nonneg B]
  · have h1 := hU.2; have h2 := hV.2
    simp only [Prod.fst_add, Prod.smul_fst, smul_eq_mul]; positivity

/-- taking apart: two bits with total Q; the energies of the two in the frame of Q add up to its size -/
lemma apart {A B : ℝ} {V1 V2 Q k : Four} (hA : 0 < A) (hB : 0 < B) (h1 : Vel V1) (h2 : Vel V2) (t : A • V1 + B • V2 = Q) (hk : perp Q (A • V1) = k) :
    √(A ^ 2 + dot k k) + √(B ^ 2 + dot k k) = √(-dot Q Q) ∧ A • V1 = (√(A ^ 2 + dot k k) / √(-dot Q Q)) • Q + k ∧
      B • V2 = (√(B ^ 2 + dot k k) / √(-dot Q Q)) • Q - k := by
  obtain ⟨-, n, -⟩ := sum_time hA hB h1 h2
  rw [t] at n
  have hw : 0 < √(-dot Q Q) := Real.sqrt_pos.2 (by linarith)
  have hw2 : √(-dot Q Q) ^ 2 = -dot Q Q := Real.sq_sqrt (by linarith)
  set w := √(-dot Q Q)
  have kQ : dot k Q = 0 := hk ▸ perp_dot n.ne _
  set al := dot (A • V1) Q / dot Q Q with hal
  have e1 : A • V1 = al • Q + k := by rw [← hk, perp]; module
  have e2 : B • V2 = (1 - al) • Q - k := by
    have : B • V2 = Q - A • V1 := by rw [← t]; module
    rw [this, e1]; module
  have s1 : dot (A • V1) Q < 0 := by
    rw [← t, dot_add_right, dot_smul_left, dot_smul_left, dot_smul_right, dot_smul_right, h1.1]; have := vel_neg h1 h2; nlinarith [mul_pos hA hB, mul_pos hA hA]
  have s2 : dot (B • V2) Q < 0 := by
    rw [← t, dot_add_right, dot_smul_left, dot_smul_left, dot_smul_right, dot_smul_right, h2.1]; have := vel_neg h2 h1; nlinarith [mul_pos hA hB, mul_pos hB hB]
  have p1 : 0 < al := div_pos_of_neg_of_neg s1 n
  have p2 : 0 < 1 - al := by
    rw [e2, dot_sub_left, dot_smul_left, kQ] at s2
    by_contra bad; push Not at bad; nlinarith
  have q1 : √(A ^ 2 + dot k k) = al * w := by
    have : dot (A • V1) (A • V1) = -A ^ 2 := by rw [dot_smul_left, dot_smul_right, h1.1]; ring
    rw [e1] at this
    simp only [dot_add_left, dot_add_right, dot_smul_left, dot_smul_right, kQ, dot_comm Q k] at this
    rw [show A ^ 2 + dot k k = (al * w) ^ 2 by rw [mul_pow, hw2]; linarith]
    exact Real.sqrt_sq (by positivity)
  have q2 : √(B ^ 2 + dot k k) = (1 - al) * w := by
    have : dot (B • V2) (B • V2) = -B ^ 2 := by rw [dot_smul_left, dot_smul_right, h2.1]; ring
    rw [e2] at this
    simp only [dot_sub_left, dot_sub_right, dot_smul_left, dot_smul_right, kQ, dot_comm Q k] at this
    rw [show B ^ 2 + dot k k = ((1 - al) * w) ^ 2 by rw [mul_pow, hw2]; linarith]
    exact Real.sqrt_sq (by positivity)
  refine ⟨by rw [q1, q2]; ring, ?_, ?_⟩
  · rw [q1, mul_div_assoc, div_self hw.ne', mul_one]; exact e1
  · rw [q2, mul_div_assoc, div_self hw.ne', mul_one]; exact e2

/-- putting together: for given masses and a given motion across Q there are two such bits -/
lemma build {A B : ℝ} {Q k : Four} (hA : 0 < A) (hB : 0 < B) (n : dot Q Q < 0) (h0 : 0 < Q.1) (kQ : dot k Q = 0)
    (e : √(A ^ 2 + dot k k) + √(B ^ 2 + dot k k) = √(-dot Q Q)) :
    ∃ V1 V2, Vel V1 ∧ Vel V2 ∧ A • V1 + B • V2 = Q ∧ perp Q (A • V1) = k := by
  have kk := (across n kQ).1
  have hw : 0 < √(-dot Q Q) := Real.sqrt_pos.2 (by linarith)
  have hw2 : √(-dot Q Q) ^ 2 = -dot Q Q := Real.sq_sqrt (by linarith)
  set w := √(-dot Q Q)
  have go : ∀ {A : ℝ} {k : Four}, 0 < A → dot k Q = 0 → 0 ≤ dot k k → Vel (A⁻¹ • ((√(A ^ 2 + dot k k) / w) • Q + k)) := by
    intro A k hA kQ kk
    have hs : √(A ^ 2 + dot k k) ^ 2 = A ^ 2 + dot k k := Real.sq_sqrt (by positivity)
    have hp : 0 < √(A ^ 2 + dot k k) := Real.sqrt_pos.2 (by positivity)
    set E := √(A ^ 2 + dot k k)
    have a1 : dot (A⁻¹ • ((E / w) • Q + k)) (A⁻¹ • ((E / w) • Q + k)) = -1 := by
      simp only [dot_add_left, dot_add_right, dot_smul_left, dot_smul_right, kQ, dot_comm Q k]
      have : dot Q Q = -w ^ 2 := by linarith
      rw [this]; field_simp; linear_combination (-w) * hs
    refine ⟨a1, future n h0 (by rw [a1]; norm_num) ?_⟩
    simp only [dot_add_left, dot_smul_left, kQ, add_zero]
    have : 0 < A⁻¹ * (E / w) := by positivity
    nlinarith
  have kQ' : dot (-k) Q = 0 := by rw [← neg_one_smul ℝ k, dot_smul_left, kQ, mul_zero]
  have kk' : dot (-k) (-k) = dot k k := by rw [← neg_one_smul ℝ k, dot_smul_left, dot_smul_right]; ring
  have v2 := go hB kQ' (kk'.symm ▸ kk)
  rw [kk'] at v2
  refine ⟨_, _, go hA kQ kk, v2, ?_, ?_⟩
  · rw [smul_smul, smul_smul, mul_inv_cancel₀ hA.ne', mul_inv_cancel₀ hB.ne', one_smul, one_smul]
    have : √(A ^ 2 + dot k k) / w + √(B ^ 2 + dot k k) / w = 1 := by rw [← add_div, e, div_self hw.ne']
    calc _ = (√(A ^ 2 + dot k k) / w + √(B ^ 2 + dot k k) / w) • Q := by module
      _ = Q := by rw [this, one_smul]
  · rw [smul_smul, mul_inv_cancel₀ hA.ne', one_smul, perp_add, perp_smul, perp_self n.ne, perp, kQ]; simp

lemma cancel {r : ℝ} (hr : r ≠ 0) {a b : Four} (h : r • a = r • b) : a = b := smul_right_injective Four hr h

/-! ### touches -/

lemma sqrt_lt_sqrt' {a b c : ℝ} (h0 : 0 < a) (h : a < b) (hc : 0 ≤ c) : √(a ^ 2 + c) < √(b ^ 2 + c) :=
  Real.sqrt_lt_sqrt (by positivity) (by nlinarith)

theorem t8 : T8 := by
  intro q m1 M1 m2 M2 U1 U2 q0 q1 hm1 hM1 hm2 hM2 hU1 hU2
  obtain ⟨-, n, h0⟩ := sum_time hM1 hM2 hU1 hU2
  set Q := M1 • U1 + M2 • U2 with hQ
  set k0 := perp Q (M1 • U1) with hk0
  obtain ⟨b1, b2, b3⟩ := apart hM1 hM2 hU1 hU2 hQ.symm hk0.symm
  have kQ0 : dot k0 Q = 0 := perp_dot n.ne _
  obtain ⟨kk0, kz⟩ := across n kQ0
  set w := √(-dot Q Q) with hw
  have wp : 0 < w := Real.sqrt_pos.2 (by linarith)
  set k := (1 - q) • k0 with hk
  have kkk : dot k k = (1 - q) ^ 2 * dot k0 k0 := by rw [hk, dot_smul_left, dot_smul_right]; ring
  have kk : 0 ≤ dot k k := by rw [kkk]; positivity
  have kle : dot k k ≤ dot k0 k0 := by rw [kkk]; nlinarith [mul_nonneg q0 (by linarith : (0:ℝ) ≤ 2 - q)]
  have kQ : dot k Q = 0 := by rw [hk, dot_smul_left, kQ0, mul_zero]
  let h : ℝ → ℝ := fun d => √((M1 + m1 * d) ^ 2 + dot k k) + √((M2 + m2 * d) ^ 2 + dot k k)
  have mono : ∀ {d d'}, d < d' → 0 < M1 + m1 * d → 0 < M2 + m2 * d → h d < h d' := fun {d d'} l a b =>
    add_lt_add (sqrt_lt_sqrt' a (by nlinarith) kk) (sqrt_lt_sqrt' b (by nlinarith) kk)
  have h00 : h 0 ≤ w := by
    rw [← b1]; simp only [h, mul_zero, add_zero]
    exact add_le_add (Real.sqrt_le_sqrt (by linarith)) (Real.sqrt_le_sqrt (by linarith))
  have key : ∀ d V1 V2, IsTouch q m1 M1 m2 M2 U1 U2 d V1 V2 → h d = w ∧ (M1 + m1 * d) • V1 = (√((M1 + m1 * d) ^ 2 + dot k k) / w) • Q + k ∧
      (M2 + m2 * d) • V2 = (√((M2 + m2 * d) ^ 2 + dot k k) / w) • Q - k := fun d V1 V2 t => apart t.mass1 t.mass2 t.vel1 t.vel2 t.total t.shrink
  have pos : ∀ d V1 V2, IsTouch q m1 M1 m2 M2 U1 U2 d V1 V2 → 0 ≤ d := by
    intro d V1 V2 t
    by_contra bad; push Not at bad
    have := mono bad t.mass1 t.mass2
    linarith [(key d V1 V2 t).1]
  refine ⟨?_, fun d V1 V2 t => ⟨pos d V1 V2 t, fun hq ne => ?_, fun kap y n' => ?_⟩⟩
  · have hc : Continuous h := by fun_prop
    have top : w ≤ h (w / m1) := by
      have e1 : m1 * (w / m1) = w := by field_simp
      have : w ≤ √((M1 + m1 * (w / m1)) ^ 2 + dot k k) := by
        rw [e1]; apply Real.le_sqrt_of_sq_le; nlinarith
      exact this.trans (le_add_of_nonneg_right (Real.sqrt_nonneg _))
    obtain ⟨d, hd, e⟩ := intermediate_value_Icc (by positivity : (0:ℝ) ≤ w / m1) hc.continuousOn ⟨h00, top⟩
    have a1 : 0 < M1 + m1 * d := by have := hd.1; positivity
    have a2 : 0 < M2 + m2 * d := by have := hd.1; positivity
    obtain ⟨V1, V2, v1, v2, t, p⟩ := build a1 a2 n h0 kQ e
    refine ⟨(d, V1, V2), ⟨a1, a2, v1, v2, t, p⟩, ?_⟩
    rintro ⟨d', V1', V2'⟩ t'
    obtain ⟨c1, c2, c3⟩ := key _ _ _ t'
    obtain ⟨g1, g2, g3⟩ := key d V1 V2 ⟨a1, a2, v1, v2, t, p⟩
    have hdd : d' = d := by
      rcases lt_trichotomy d' d with l | l | l
      · have := mono l t'.mass1 t'.mass2; dsimp only at c1; linarith
      · exact l
      · have := mono l a1 a2; dsimp only at c1; linarith
    dsimp only at c2 c3
    rw [hdd] at c2 c3
    have f1 : V1' = V1 := cancel a1.ne' (c2.trans g2.symm)
    have f2 : V2' = V2 := cancel a2.ne' (c3.trans g3.symm)
    rw [hdd, f1, f2]
  · have k0ne : dot k0 k0 ≠ 0 := by
      intro z
      have k00 := kz z
      rw [k00] at b2 b3
      have z0 : dot (0 : Four) 0 = 0 := by simp [dot]
      simp only [z0, add_zero, sub_zero, Real.sqrt_sq hM1.le, Real.sqrt_sq hM2.le] at b2 b3
      have f1 : U1 = w⁻¹ • Q := cancel hM1.ne' (by rw [b2, smul_smul]; rfl)
      have f2 : U2 = w⁻¹ • Q := cancel hM2.ne' (by rw [b3, smul_smul]; rfl)
      exact ne (f1.trans f2.symm)
    have k0pos : 0 < dot k0 k0 := lt_of_le_of_ne kk0 (Ne.symm k0ne)
    have : dot k k < dot k0 k0 := by rw [kkk]; nlinarith [mul_pos hq (by linarith : (0:ℝ) < 2 - q)]
    have lt : h 0 < w := by
      rw [← b1]; simp only [h, mul_zero, add_zero]
      exact add_lt_add (Real.sqrt_lt_sqrt (by positivity) (by linarith)) (Real.sqrt_lt_sqrt (by positivity) (by linarith))
    refine lt_of_le_of_ne (pos d V1 V2 t) fun z => ?_
    have := (key d V1 V2 t).1
    rw [← z] at this; linarith
  · have := t.total
    unfold mom
    linear_combination (norm := module) this

/-! ### breakings -/

lemma both {A B g : ℝ} (hA : 0 < A) (hB : 0 < B) (hg : 1 ≤ g) {w : ℝ} (hw : 0 < w) (e : A ^ 2 + B ^ 2 + 2 * g * A * B = w ^ 2) :
    √(A ^ 2 + A ^ 2 * B ^ 2 * (g ^ 2 - 1) / w ^ 2) + √(B ^ 2 + A ^ 2 * B ^ 2 * (g ^ 2 - 1) / w ^ 2) = w := by
  have e1 : A ^ 2 + A ^ 2 * B ^ 2 * (g ^ 2 - 1) / w ^ 2 = (A * (A + g * B) / w) ^ 2 := by
    field_simp; rw [← e]; ring
  have e2 : B ^ 2 + A ^ 2 * B ^ 2 * (g ^ 2 - 1) / w ^ 2 = (B * (B + g * A) / w) ^ 2 := by
    field_simp; rw [← e]; ring
  rw [e1, e2, Real.sqrt_sq (by positivity), Real.sqrt_sq (by positivity)]
  field_simp; rw [← e]; ring

lemma sq_grow {A B A' B' g : ℝ} (hA : 0 < A) (hB : 0 < B) (hg : 1 ≤ g) (h1 : A ≤ A') (h2 : B ≤ B') (h3 : A + B < A' + B') :
    A ^ 2 + B ^ 2 + 2 * g * A * B < A' ^ 2 + B' ^ 2 + 2 * g * A' * B' := by
  have x : A * B ≤ A' * B' := mul_le_mul h1 h2 hB.le (hA.le.trans h1)
  have y : (A + B) ^ 2 < (A' + B') ^ 2 := by apply pow_lt_pow_left₀ h3 (by positivity) two_ne_zero
  nlinarith [mul_nonneg (by linarith : (0:ℝ) ≤ g - 1) (sub_nonneg.2 x)]

lemma size_lt {A B a b e : ℝ} (hA : 0 < A) (hB : 0 < B) (ha : 0 < a) (he : 0 < e) (l : a < b) :
    √(A ^ 2 + a ^ 2 * e) + √(B ^ 2 + a ^ 2 * e) < √(A ^ 2 + b ^ 2 * e) + √(B ^ 2 + b ^ 2 * e) := by
  have h : a ^ 2 * e < b ^ 2 * e := mul_lt_mul_of_pos_right (pow_lt_pow_left₀ l ha.le two_ne_zero) he
  exact add_lt_add (Real.sqrt_lt_sqrt (by positivity) (by linarith)) (Real.sqrt_lt_sqrt (by positivity) (by linarith))

lemma size_unique {A B a b e : ℝ} (hA : 0 < A) (hB : 0 < B) (ha : 0 < a) (hb : 0 < b) (he : 0 < e)
    (h : √(A ^ 2 + a ^ 2 * e) + √(B ^ 2 + a ^ 2 * e) = √(A ^ 2 + b ^ 2 * e) + √(B ^ 2 + b ^ 2 * e)) : a = b := by
  rcases lt_trichotomy a b with l | l | l
  · exact absurd h (size_lt hA hB ha he l).ne
  · exact l
  · exact absurd h (size_lt hA hB hb he l).ne'

lemma share_lt {M1 M2 c1 c2 g s s' : ℝ} (h1 : 0 < M1) (h2 : 0 < M2) (c10 : 0 ≤ c1) (c20 : 0 ≤ c2) (c : 0 < c1 + c2) (hg : 1 ≤ g) (hs : 0 ≤ s) (l : s < s') :
    (M1 + s * c1) ^ 2 + (M2 + s * c2) ^ 2 + 2 * g * (M1 + s * c1) * (M2 + s * c2) <
      (M1 + s' * c1) ^ 2 + (M2 + s' * c2) ^ 2 + 2 * g * (M1 + s' * c1) * (M2 + s' * c2) := by
  refine sq_grow (by positivity) (by positivity) hg ?_ ?_ ?_
  · linarith [mul_le_mul_of_nonneg_right l.le c10]
  · linarith [mul_le_mul_of_nonneg_right l.le c20]
  · linarith [mul_lt_mul_of_pos_right l c]

lemma share_unique {M1 M2 c1 c2 g s s' : ℝ} (h1 : 0 < M1) (h2 : 0 < M2) (c10 : 0 ≤ c1) (c20 : 0 ≤ c2) (c : 0 < c1 + c2) (hg : 1 ≤ g) (hs : 0 ≤ s) (hs' : 0 ≤ s')
    (h : (M1 + s * c1) ^ 2 + (M2 + s * c2) ^ 2 + 2 * g * (M1 + s * c1) * (M2 + s * c2) =
      (M1 + s' * c1) ^ 2 + (M2 + s' * c2) ^ 2 + 2 * g * (M1 + s' * c1) * (M2 + s' * c2)) : s = s' := by
  rcases lt_trichotomy s s' with l | l | l
  · exact absurd h (share_lt h1 h2 c10 c20 c hg hs l).ne
  · exact l
  · exact absurd h (share_lt h1 h2 c10 c20 c hg hs' l).ne'

set_option maxHeartbeats 1600000 in
theorem t9 : T9 := by
  intro m1 M1 f1 m2 M2 f2 y n U1 U2 hm1 hM1 hm2 hM2 hf1 hf2 hf hy hn hU1 hU2 ne
  have f10 : 0 ≤ f1 := by rcases hf1 with h | h <;> rw [h]; norm_num
  have f20 : 0 ≤ f2 := by rcases hf2 with h | h <;> rw [h]; norm_num
  set g := -dot U1 U2 with hg
  have g1 : 1 < g := lt_of_le_of_ne (gam hU1 hU2).1 fun e => ne ((gam hU1 hU2).2 e.symm)
  set c1 := m1 * f1 * y with hc1
  set c2 := m2 * f2 * y with hc2
  have c10 : 0 ≤ c1 := by positivity
  have c20 : 0 ≤ c2 := by positivity
  have cpos : 0 < c1 + c2 := by
    rcases hf1 with h | h
    · have : f2 = 1 := by rcases hf2 with h' | h'; · exact absurd (by rw [h, h']; norm_num) hf
                          · exact h'
      rw [hc2, this]; have : 0 < m2 * 1 * y := by positivity
      linarith
    · rw [hc1, h]; have : 0 < m1 * 1 * y := by positivity
      linarith
  set Q := M1 • U1 + M2 • U2 + ((m1 * f1 + m2 * f2) * y) • n with hQ
  have hc : (m1 * f1 + m2 * f2) * y = c1 + c2 := by rw [hc1, hc2]; ring
  obtain ⟨p1, p2, p3⟩ := sum_time hM1 hM2 hU1 hU2
  have Pn : dot (M1 • U1 + M2 • U2) n < 0 := by
    rw [dot_add_left, dot_smul_left, dot_smul_left]; have := vel_neg hU1 hn; have := vel_neg hU2 hn; nlinarith
  have QQ : dot Q Q = dot (M1 • U1 + M2 • U2) (M1 • U1 + M2 • U2) - (c1 + c2) ^ 2 + 2 * (c1 + c2) * dot (M1 • U1 + M2 • U2) n := by
    rw [hQ, hc]; generalize M1 • U1 + M2 • U2 = P
    simp only [dot_add_left, dot_add_right, dot_smul_left, dot_smul_right, hn.1, dot_comm n P]; ring
  have n0 : dot Q Q < 0 := by rw [QQ]; nlinarith
  have h0 : 0 < Q.1 := by
    rw [hQ, Prod.fst_add, Prod.smul_fst, smul_eq_mul, hc]; have := hn.2; positivity
  set w := √(-dot Q Q) with hw
  have wp : 0 < w := Real.sqrt_pos.2 (by linarith)
  have w2 : w ^ 2 = -dot Q Q := Real.sq_sqrt (by linarith)
  have start : M1 ^ 2 + M2 ^ 2 + 2 * g * M1 * M2 < w ^ 2 := by rw [w2, QQ, p1]; nlinarith
  have ma : ∀ s, M1 + m1 * (s * f1 * y) = M1 + s * c1 := fun s => by rw [hc1]; ring
  have mb : ∀ s, M2 + m2 * (s * f2 * y) = M2 + s * c2 := fun s => by rw [hc2]; ring
  set e0 := perp Q (U1 - U2) with he0
  have e0Q : dot e0 Q = 0 := perp_dot n0.ne _
  -- the line of the motion does not vanish
  have e0ne : e0 ≠ 0 := by
    intro z
    have d1 : U1 - U2 = (dot (U1 - U2) Q / dot Q Q) • Q := by rw [he0, perp] at z; exact sub_eq_zero.1 z
    have d2 : dot (U1 - U2) (U1 + U2) = 0 := by simp only [dot_sub_left, dot_add_right, hU1.1, hU2.1, dot_comm U2 U1]; ring
    have d3 : dot (U1 - U2) (U1 - U2) = 2 * g - 2 := by simp only [dot_sub_left, dot_sub_right, hU1.1, hU2.1, dot_comm U2 U1]; ring
    rw [d1] at d3
    simp only [dot_smul_left, dot_smul_right] at d3
    nlinarith [sq_nonneg (dot (U1 - U2) Q / dot Q Q)]
  have ee : 0 < dot e0 e0 := lt_of_le_of_ne (across n0 e0Q).1 fun z => e0ne ((across n0 e0Q).2 z.symm)
  -- what every outcome obeys
  have key : ∀ s V1 V2, IsBreak m1 M1 f1 m2 M2 f2 y n U1 U2 s V1 V2 → (M1 + s * c1) ^ 2 + (M2 + s * c2) ^ 2 + 2 * g * (M1 + s * c1) * (M2 + s * c2) = w ^ 2 := by
    intro s V1 V2 t
    have a1 := t.mass1; have a2 := t.mass2; have tt := t.total
    rw [ma] at a1 tt; rw [mb] at a2 tt
    have := (sum_time a1 a2 t.vel1 t.vel2).1
    rw [tt, t.speed] at this
    rw [w2]; linarith
  have pos : ∀ s V1 V2, IsBreak m1 M1 f1 m2 M2 f2 y n U1 U2 s V1 V2 → 0 < s := by
    intro s V1 V2 t
    by_contra bad; push Not at bad
    have a1 := t.mass1; have a2 := t.mass2
    rw [ma] at a1; rw [mb] at a2
    have k := key s V1 V2 t
    rcases bad.eq_or_lt with z | z
    · rw [z] at k; simp only [zero_mul, add_zero] at k; linarith
    · have := sq_grow (g := g) a1 a2 g1.le (by nlinarith : M1 + s * c1 ≤ M1) (by nlinarith : M2 + s * c2 ≤ M2) (by nlinarith)
      linarith
  have side : ∀ s V1 V2, IsBreak m1 M1 f1 m2 M2 f2 y n U1 U2 s V1 V2 → ∃ r : ℝ, 0 < r ∧ perp Q ((M1 + s * c1) • V1) = r • e0 := by
    intro s V1 V2 t
    obtain ⟨k, hk, l⟩ := t.line
    have a1 := t.mass1; have a2 := t.mass2; have tt := t.total
    rw [ma] at a1 tt; rw [mb] at a2 tt
    set A := M1 + s * c1; set B := M2 + s * c2
    have z : A • perp Q V1 + B • perp Q V2 = 0 := by rw [← perp_smul, ← perp_smul, ← perp_add, tt]; exact perp_self n0.ne
    have l' : perp Q V1 - perp Q V2 = k • e0 := by rw [← perp_sub]; exact l
    have AB : 0 < A + B := add_pos a1 a2
    refine ⟨A * B * k / (A + B), div_pos (mul_pos (mul_pos a1 a2) hk) AB, ?_⟩
    rw [perp_smul]
    have : (A + B) • perp Q V1 = (B * k) • e0 := by
      rw [mul_smul, ← l']; linear_combination (norm := module) z
    refine cancel AB.ne' ?_
    rw [smul_smul, smul_smul, show (A + B) * (A * B * k / (A + B)) = A * (B * k) by field_simp, mul_comm (A + B) A, mul_smul, mul_smul A, this]
  refine ⟨?_, fun s V1 V2 t => ⟨pos s V1 V2 t, fun kap => ?_⟩⟩
  · -- there is one
    let h : ℝ → ℝ := fun s => (M1 + s * c1) ^ 2 + (M2 + s * c2) ^ 2 + 2 * g * (M1 + s * c1) * (M2 + s * c2)
    have hcont : Continuous h := by fun_prop
    have top : w ^ 2 ≤ h (w / (c1 + c2)) := by
      have s0 : 0 ≤ w / (c1 + c2) := by positivity
      have e1 : w / (c1 + c2) * c1 + w / (c1 + c2) * c2 = w := by field_simp
      have x1 := mul_nonneg s0 c10; have x2 := mul_nonneg s0 c20
      set u := w / (c1 + c2) * c1; set v := w / (c1 + c2) * c2
      have : w ^ 2 ≤ (M1 + u + (M2 + v)) ^ 2 := pow_le_pow_left₀ wp.le (by linarith) 2
      have : 0 ≤ (g - 1) * ((M1 + u) * (M2 + v)) := mul_nonneg (by linarith) (by positivity)
      simp only [h]; nlinarith
    obtain ⟨s, hs, e⟩ := intermediate_value_Icc (by positivity : (0:ℝ) ≤ w / (c1 + c2)) hcont.continuousOn ⟨(by simp only [h, zero_mul, add_zero]; exact start.le : h 0 ≤ w ^ 2), top⟩
    have a1 : 0 < M1 + s * c1 := by have := mul_nonneg hs.1 c10; linarith
    have a2 : 0 < M2 + s * c2 := by have := mul_nonneg hs.1 c20; linarith
    set A := M1 + s * c1 with hA
    set B := M2 + s * c2 with hB
    set kk := A ^ 2 * B ^ 2 * (g ^ 2 - 1) / w ^ 2 with hkk
    have kkp : 0 < kk := by have : 0 < g ^ 2 - 1 := by nlinarith
                            positivity
    set r := √(kk / dot e0 e0) with hr
    have rp : 0 < r := Real.sqrt_pos.2 (by positivity)
    have r2 : dot (r • e0) (r • e0) = kk := by
      rw [dot_smul_left, dot_smul_right, ← mul_assoc, ← pow_two, Real.sq_sqrt (by positivity)]; field_simp
    have sumE : √(A ^ 2 + dot (r • e0) (r • e0)) + √(B ^ 2 + dot (r • e0) (r • e0)) = √(-dot Q Q) := by
      rw [r2]; exact both a1 a2 g1.le wp e
    obtain ⟨V1, V2, v1, v2, t, p⟩ := build a1 a2 n0 h0 (by rw [dot_smul_left, e0Q, mul_zero]) sumE
    have ok : IsBreak m1 M1 f1 m2 M2 f2 y n U1 U2 s V1 V2 := by
      refine ⟨by rw [ma]; exact a1, by rw [mb]; exact a2, v1, v2, by rw [ma, mb]; exact t, ?_, ?_⟩
      · have x := (sum_time a1 a2 v1 v2).1
        rw [t] at x
        have x2 : A ^ 2 + B ^ 2 + 2 * g * A * B = A ^ 2 + B ^ 2 + 2 * (-dot V1 V2) * A * B := by
          have := e; simp only [h] at this; rw [this, w2]; linarith
        have : A * B * (g - (-dot V1 V2)) = 0 := by linarith
        rcases mul_eq_zero.1 this with z | z
        · exact absurd z (by positivity)
        · linarith
      · refine ⟨r / A + r / B, by positivity, ?_⟩
        rw [perp_smul] at p
        have q1 : perp Q V1 = (r / A) • e0 := by
          refine cancel a1.ne' ?_
          rw [p, smul_smul, mul_div_cancel₀ r a1.ne']
        have q2 : perp Q V2 = -((r / B) • e0) := by
          have z : A • perp Q V1 + B • perp Q V2 = 0 := by rw [← perp_smul, ← perp_smul, ← perp_add, t]; exact perp_self n0.ne
          rw [p] at z
          refine cancel a2.ne' ?_
          rw [smul_neg, smul_smul, mul_div_cancel₀ r a2.ne']; exact (neg_eq_of_add_eq_zero_right z).symm
        rw [perp_sub, q1, q2]; module
    refine ⟨(s, V1, V2), ok, ?_⟩
    rintro ⟨s', V1', V2'⟩ t'
    dsimp only at t'
    have ks := key _ _ _ t'
    have ps := pos _ _ _ t'
    have hss : s' = s := share_unique hM1 hM2 c10 c20 cpos g1.le ps.le hs.1 (ks.trans e.symm)
    subst hss
    obtain ⟨r', rp', l'⟩ := side _ _ _ t'
    have tt := t'.total
    rw [ma, mb] at tt
    obtain ⟨x1, x2, x3⟩ := apart a1 a2 t'.vel1 t'.vel2 tt l'
    obtain ⟨z1, z2, z3⟩ := apart a1 a2 v1 v2 t p
    have rr : r' = r := by
      have e1 : dot (r' • e0) (r' • e0) = r' ^ 2 * dot e0 e0 := by rw [dot_smul_left, dot_smul_right]; ring
      have e2 : dot (r • e0) (r • e0) = r ^ 2 * dot e0 e0 := by rw [dot_smul_left, dot_smul_right]; ring
      rw [e1] at x1; rw [e2] at z1
      exact size_unique a1 a2 rp' rp ee (x1.trans z1.symm)
    rw [rr] at x2 x3
    have f1 : V1' = V1 := cancel a1.ne' (x2.trans z2.symm)
    have f2 : V2' = V2 := cancel a2.ne' (x3.trans z3.symm)
    rw [f1, f2]
  · have := t.total
    unfold mom
    linear_combination (norm := module) this

/-! ### frames, and slow bits -/

theorem t10 : T10 := by
  intro B hB hV
  have hp : ∀ P x, perp (B P) (B x) = B (perp P x) := fun P x => by simp only [perp, hB, map_sub, map_smul]
  constructor
  · intro q m1 M1 m2 M2 U1 U2 d V1 V2 t
    refine ⟨t.mass1, t.mass2, hV _ t.vel1, hV _ t.vel2, ?_, ?_⟩
    · simp only [← map_smul, ← map_add, t.total]
    · simp only [← map_smul, ← map_add, hp, t.shrink]
  · intro m1 M1 f1 m2 M2 f2 y n U1 U2 s V1 V2 t
    obtain ⟨k, hk, l⟩ := t.line
    refine ⟨t.mass1, t.mass2, hV _ t.vel1, hV _ t.vel2, ?_, by rw [hB, hB, t.speed], k, hk, ?_⟩
    · simp only [← map_smul, ← map_add, t.total]
    · simp only [← map_smul, ← map_add, ← map_sub, hp, l]

theorem t11 : T11 := by
  intro q d U1 U2 V1 V2 q0 q1 hU1 hU2 t
  obtain ⟨p1, n, -⟩ := sum_time one_pos one_pos hU1 hU2
  obtain ⟨b1, -, -⟩ := apart one_pos one_pos hU1 hU2 rfl rfl
  obtain ⟨a1, -, -⟩ := apart t.mass1 t.mass2 t.vel1 t.vel2 t.total t.shrink
  set Q := (1:ℝ) • U1 + (1:ℝ) • U2
  set k0 := perp Q ((1:ℝ) • U1)
  have kk := (across n (perp_dot n.ne ((1:ℝ) • U1))).1
  have e : dot ((1 - q) • k0) ((1 - q) • k0) = (1 - q) ^ 2 * dot k0 k0 := by rw [dot_smul_left, dot_smul_right]; ring
  rw [e, ← b1] at a1
  have a2 : √((1 + 1 * d) ^ 2 + (1 - q) ^ 2 * dot k0 k0) = √(1 ^ 2 + dot k0 k0) := by linarith
  have a3 := (Real.sqrt_inj (by positivity) (by positivity)).1 a2
  have b2 : 4 * (1 ^ 2 + dot k0 k0) = -dot Q Q := by
    have : (2 * √(1 ^ 2 + dot k0 k0)) ^ 2 = √(-dot Q Q) ^ 2 := by rw [← b1]; ring
    rw [mul_pow, Real.sq_sqrt (by positivity), Real.sq_sqrt (by linarith)] at this; linarith
  have m := t.mass1
  symm
  rw [show 1 + q * (2 - q) * (-dot U1 U2 - 1) / 2 = (1 + d) ^ 2 by rw [p1] at b2; nlinarith]
  exact Real.sqrt_sq (by linarith)

theorem t12 : T12 := by
  intro q v1 v2
  refine ⟨by module, by module, ?_⟩
  simp only [← real_inner_self_eq_norm_sq, inner_sub_left, inner_sub_right, real_inner_smul_left, real_inner_smul_right, real_inner_comm v1 v2]
  ring

end LCC1
