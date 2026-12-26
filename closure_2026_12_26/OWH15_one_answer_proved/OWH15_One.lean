import OWH15_Law
import OWH15_Tools
/-! OWH15, proofs, part 3: one answer (U1), no ripple of its own (U3). Information only; adopts nothing; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open MeasureTheory Set
open scoped RealInnerProductSpace
namespace OWH15

/-! ### the arithmetic -/

lemma quad {m q p U G : ℝ} (hm : 0 < m) (hq : 0 ≤ q) (hp : 0 ≤ p) (hG : 0 ≤ G) (h : m * U ^ 2 ≤ q * U * G + p * G ^ 2) :
    U ≤ (q / m + √(p / m)) * G := by
  by_contra c; push Not at c
  have hr : √(p / m) ^ 2 = p / m := Real.sq_sqrt (div_nonneg hp hm.le)
  have r0 : 0 ≤ √(p / m) := Real.sqrt_nonneg _
  have a : √(p / m) * G < U - q / m * G := by linarith
  have b : √(p / m) * G ≤ U := by have := mul_nonneg (div_nonneg hq hm.le) hG; linarith
  have r1 := mul_nonneg r0 hG
  have Up : 0 < U := lt_of_le_of_lt (mul_nonneg (add_nonneg (div_nonneg hq hm.le) r0) hG) c
  have d : (√(p / m) * G) * (√(p / m) * G) < U * (U - q / m * G) := (mul_le_mul_of_nonneg_right b r1).trans_lt (mul_lt_mul_of_pos_left a Up)
  have e : p / m * G ^ 2 < U * (U - q / m * G) := by rw [← hr]; nlinarith
  have f := mul_lt_mul_of_pos_left e hm
  have g : m * (p / m * G ^ 2) = p * G ^ 2 := by field_simp
  have k : m * (U * (U - q / m * G)) = m * U ^ 2 - q * U * G := by field_simp
  rw [g, k] at f; linarith

lemma numbers (L : Law) {a C nu m M y G n2 Sg T A J0 J1 J2 J3 H : ℝ} (ha : 0 < a) (hC : 0 ≤ C) (hnu : 0 ≤ nu) (hm : 0 < m) (hM : m ≤ M) (hy : 0 ≤ y)
    (hG : 0 ≤ G) (hS : 0 ≤ Sg) (hA : 0 ≤ A)
    (h1 : n2 ≤ C ^ 2 * G ^ 2) (h2 : a * m * Sg ≤ 2 * y * (2 * L.D0 * J0 + J1) + 2 * nu * y * n2) (h3 : J0 ^ 2 ≤ n2 * G ^ 2) (h4 : J1 ^ 2 ≤ 4 * Sg * G ^ 2)
    (h5 : T ≤ Sg / (2 * m)) (h6 : L.eps * A ≤ T) (h7 : J2 ^ 2 ≤ A * (M * (2 * L.D0 ^ 2 * n2 + 4 * Sg))) (h8 : G ^ 2 ≤ 2 * a ^ 2 * J2 + 3 * (a * nu) * |J3|)
    (h9 : J3 ^ 2 ≤ C ^ 2 * H * n2) (hH : 0 ≤ H) (h10 : √H ≤ a * (√(M * A) + √(Sg / (2 * L.eps)))) :
    G ^ 2 ≤ theta L m M y (a * L.D0 * C) (a * nu * C ^ 2) * G ^ 2 ∧ a * √Sg ≤ lean m y (a * L.D0 * C) (a * nu * C ^ 2) * G := by
  have hM0 : 0 < M := hm.trans_le hM
  have hD := L.hD
  have he := L.he
  set d := a * L.D0 * C with hd
  set n := a * nu * C ^ 2 with hn
  have d0 : 0 ≤ d := by positivity
  have n0 : 0 ≤ n := by positivity
  set U := a * √Sg with hU
  have U0 : 0 ≤ U := by positivity
  have U2 : U ^ 2 = a ^ 2 * Sg := by rw [hU, mul_pow, Real.sq_sqrt hS]
  set u := lean m y d n with hu
  have u0 : 0 ≤ u := by rw [hu, lean]; positivity
  have j0 : J0 ≤ C * G ^ 2 := by
    refine (abs_le_of_sq_le_sq' (h3.trans ?_) (by positivity)).2
    calc n2 * G ^ 2 ≤ C ^ 2 * G ^ 2 * G ^ 2 := by gcongr
      _ = _ := by ring
  have j1 : J1 ≤ 2 * √Sg * G := by
    refine (abs_le_of_sq_le_sq' (h4.trans (le_of_eq ?_)) (by positivity)).2
    rw [mul_pow, mul_pow, Real.sq_sqrt hS]; ring
  have key : U ≤ u * G := by
    have q := quad (m := m) (q := 4 * y) (p := 4 * y * d + 2 * y * n) (U := U) (G := G) hm (by positivity) (by positivity) hG (by
      calc m * U ^ 2 = a * (a * m * Sg) := by rw [U2]; ring
        _ ≤ a * (2 * y * (2 * L.D0 * (C * G ^ 2) + 2 * √Sg * G) + 2 * nu * y * (C ^ 2 * G ^ 2)) := by
            refine mul_le_mul_of_nonneg_left (h2.trans ?_) ha.le
            gcongr
        _ = 4 * y * U * G + (4 * y * d + 2 * y * n) * G ^ 2 := by rw [hU, hd, hn]; ring)
    exact q
  refine ⟨?_, key⟩
  have a1 : A ≤ Sg / (2 * m * L.eps) := by
    rw [le_div_iff₀ (by positivity)]
    have := h6.trans h5
    rw [le_div_iff₀ (by positivity)] at this; linarith
  have Ug : U ^ 2 ≤ (u * G) ^ 2 := pow_le_pow_left₀ U0 key 2
  -- the first part
  have b1 : a ^ 2 * J2 ≤ √(M / (m * L.eps)) * u * √(d ^ 2 + 2 * u ^ 2) * G ^ 2 := by
    refine (abs_le_of_sq_le_sq' ?_ (by positivity)).2
    have r : (√(M / (m * L.eps)) * u * √(d ^ 2 + 2 * u ^ 2) * G ^ 2) ^ 2 = M / (m * L.eps) * (u * G) ^ 2 * ((d ^ 2 + 2 * u ^ 2) * G ^ 2) := by
      rw [mul_pow, mul_pow, mul_pow, Real.sq_sqrt (by positivity), Real.sq_sqrt (by positivity)]; ring
    rw [r]
    calc (a ^ 2 * J2) ^ 2 = a ^ 4 * J2 ^ 2 := by ring
      _ ≤ a ^ 4 * (Sg / (2 * m * L.eps) * (M * (2 * L.D0 ^ 2 * (C ^ 2 * G ^ 2) + 4 * Sg))) := by
          refine mul_le_mul_of_nonneg_left (h7.trans ?_) (by positivity)
          have x1 : M * (2 * L.D0 ^ 2 * n2 + 4 * Sg) ≤ M * (2 * L.D0 ^ 2 * (C ^ 2 * G ^ 2) + 4 * Sg) := by gcongr
          exact (mul_le_mul_of_nonneg_left x1 hA).trans (mul_le_mul_of_nonneg_right a1 (by positivity))
      _ = M / (m * L.eps) * (a ^ 2 * Sg) * (d ^ 2 * G ^ 2 + 2 * (a ^ 2 * Sg)) := by rw [hd]; field_simp; ring
      _ = M / (m * L.eps) * U ^ 2 * (d ^ 2 * G ^ 2 + 2 * U ^ 2) := by rw [U2]
      _ ≤ M / (m * L.eps) * (u * G) ^ 2 * (d ^ 2 * G ^ 2 + 2 * (u * G) ^ 2) := by gcongr
      _ = _ := by ring
  -- the second part
  have c1 : |J3| ≤ C * √H * (C * G) := by
    refine abs_le_of_sq_le_sq (h9.trans ?_) (by positivity)
    calc C ^ 2 * H * n2 ≤ C ^ 2 * H * (C ^ 2 * G ^ 2) := by gcongr
      _ = _ := by rw [mul_pow, mul_pow, mul_pow, Real.sq_sqrt hH]
  have c2 : a * √(M * A) ≤ √(M / (2 * m * L.eps)) * (u * G) := by
    have s : M * A ≤ M / (2 * m * L.eps) * Sg := by
      calc M * A ≤ M * (Sg / (2 * m * L.eps)) := mul_le_mul_of_nonneg_left a1 hM0.le
        _ = _ := by ring
    calc a * √(M * A) ≤ a * √(M / (2 * m * L.eps) * Sg) := mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt s) ha.le
      _ = √(M / (2 * m * L.eps)) * U := by rw [Real.sqrt_mul (by positivity), hU]; ring
      _ ≤ _ := by gcongr
  have c3 : a * √(Sg / (2 * L.eps)) ≤ √(1 / (2 * L.eps)) * (u * G) := by
    calc a * √(Sg / (2 * L.eps)) = a * √(1 / (2 * L.eps) * Sg) := by congr 2; ring
      _ = √(1 / (2 * L.eps)) * U := by rw [Real.sqrt_mul (by positivity), hU]; ring
      _ ≤ _ := by gcongr
  have c4 : √H ≤ (√(1 / (2 * L.eps)) + √(M / (2 * m * L.eps))) * (u * G) := by
    refine h10.trans ?_; rw [mul_add]; linarith
  have c5 : 3 * (a * nu) * |J3| ≤ 3 * n * (√(1 / (2 * L.eps)) + √(M / (2 * m * L.eps))) * u * G ^ 2 := by
    calc 3 * (a * nu) * |J3| ≤ 3 * (a * nu) * (C * ((√(1 / (2 * L.eps)) + √(M / (2 * m * L.eps))) * (u * G)) * (C * G)) := by
          refine mul_le_mul_of_nonneg_left (c1.trans ?_) (by positivity)
          gcongr
      _ = _ := by rw [hn]; ring
  rw [theta, ← hu]
  calc G ^ 2 ≤ 2 * (a ^ 2 * J2) + 3 * (a * nu) * |J3| := by linarith
    _ ≤ 2 * (√(M / (m * L.eps)) * u * √(d ^ 2 + 2 * u ^ 2) * G ^ 2) + 3 * n * (√(1 / (2 * L.eps)) + √(M / (2 * m * L.eps))) * u * G ^ 2 := by linarith
    _ = _ := by ring

/-! ### one answer on its own -/

variable {Ω : Type} [MeasurableSpace Ω] {S : Slice Ω} {L : Law} {G : Given S} {a nu b : ℝ}

lemma disp_meas (L : Law) : Measurable L.disp := by unfold Law.disp; fun_prop

lemma disp_le (L : Law) {e K : ℝ} (he : 0 ≤ e) (h : e ≤ K) : L.disp e ≤ L.D0 + 1 + L.eps * K := by
  have : e / (1 + e) ≤ 1 := by rw [div_le_one (by linarith)]; linarith
  have h2 : max L.D0 (e / (1 + e)) ≤ L.D0 + 1 := max_le (by linarith) (by linarith [L.hD])
  have := mul_le_mul_of_nonneg_left h L.he.le
  rw [Law.disp]; linarith

namespace Answer
variable (X : Answer S L G a nu b)

/-- twice the push's energy without the law's own part: push times flux -/
noncomputable def en (x : Ω) : ℝ := ‖X.F x‖ * L.disp ‖X.F x‖

lemma en_nonneg (x : Ω) : 0 ≤ X.en x := mul_nonneg (norm_nonneg _) (disp_pos L (norm_nonneg _)).le

lemma goodF (ha : 0 < a) {m : ℝ} (hm : 0 < m) (h : ∀ x, m ≤ (X.N : Ω → ℝ) x) : GoodV X.F := by
  have e : X.F = fun x => (-(a * (X.N : Ω → ℝ) x))⁻¹ • S.grad X.Y x := by
    funext x
    have : -(a * (X.N : Ω → ℝ) x) ≠ 0 := neg_ne_zero.2 (mul_pos ha (X.pos x)).ne'
    rw [X.slope x, smul_smul, inv_mul_cancel₀ this, one_smul]
  obtain ⟨K, hK⟩ := S.gbdd X.Y
  rw [e]
  refine ⟨(((S.meas X.N).const_mul a).neg.inv).smul (S.gmeas X.Y), (a * m)⁻¹ * K, fun x => ?_⟩
  have p := mul_pos ha (X.pos x)
  rw [norm_smul, norm_inv, norm_neg, Real.norm_of_nonneg p.le]
  exact mul_le_mul (inv_anti₀ (mul_pos ha hm) (mul_le_mul_of_nonneg_left (h x) ha.le)) (hK x) (norm_nonneg _) (inv_nonneg.2 (mul_pos ha hm).le)

lemma good_disp (h : GoodV X.F) : Good fun x => L.disp ‖X.F x‖ := by
  obtain ⟨m, K, hK⟩ := h
  exact ⟨(disp_meas L).comp m.norm, L.D0 + 1 + L.eps * K, fun x => by rw [abs_of_nonneg (disp_pos L (norm_nonneg _)).le]; exact disp_le L (norm_nonneg _) (hK x)⟩

lemma goodP (h : GoodV X.F) : GoodV X.P := by
  obtain ⟨_, K, hK⟩ := X.good_disp h
  exact ⟨X.mP, K, fun x => (X.fits x).norm.trans ((le_abs_self _).trans (hK x))⟩

lemma good_en (h : GoodV X.F) : Good X.en := h.norm.mul (X.good_disp h)

lemma good_wt (h : GoodV X.F) : Good fun x => L.wt ‖X.F x‖ := by
  obtain ⟨K, hK⟩ := (X.good_en h).2
  refine ⟨wt_meas L h.1.norm fun x => norm_nonneg _, K, fun x => ?_⟩
  rw [abs_of_nonneg (wt_nonneg L (norm_nonneg _))]
  have := wt_sub_le L le_rfl (norm_nonneg (X.F x))
  have z : L.wt 0 = 0 := by simp [Law.wt]
  have q := (le_abs_self _).trans (hK x)
  rw [en] at q; rw [z] at this; nlinarith

/-- LEAN: the push can lean on a change of the clock only as far as its potential is deep -/
lemma leans (hF : GoodV X.F) (hnu : 0 ≤ nu) {y c : ℝ} (hY : ∀ x, c ≤ (X.Y : Ω → ℝ) x ∧ (X.Y : Ω → ℝ) x ≤ c + y) (n : S.Fn) :
    ∫ x, a * ((X.N : Ω → ℝ) x * X.en x) * (n : Ω → ℝ) x ^ 2 ∂S.vol ≤ ∫ x, (2 * y * (|(n : Ω → ℝ) x| * (‖X.P x‖ * ‖S.grad n x‖)) + nu * y * (n : Ω → ℝ) x ^ 2) ∂S.vol := by
  let f : S.Fn := (X.Y - algebraMap ℝ S.Fn (c + y)) * (n * n)
  have fx : ∀ x, (f : Ω → ℝ) x = ((X.Y : Ω → ℝ) x - (c + y)) * ((n : Ω → ℝ) x * (n : Ω → ℝ) x) := fun x => rfl
  have g := X.gauss f
  have p : ∀ x, ⟪X.P x, S.grad f x⟫ = 2 * (((X.Y : Ω → ℝ) x - (c + y)) * (n : Ω → ℝ) x * ⟪X.P x, S.grad n x⟫) - a * ((X.N : Ω → ℝ) x * X.en x) * (n : Ω → ℝ) x ^ 2 := fun x => by
    have e1 : S.grad f x = ((X.Y : Ω → ℝ) x - (c + y)) • ((n : Ω → ℝ) x • S.grad n x + (n : Ω → ℝ) x • S.grad n x) + ((n : Ω → ℝ) x * (n : Ω → ℝ) x) • S.grad X.Y x := by
      show S.grad ((X.Y - algebraMap ℝ S.Fn (c + y)) * (n * n)) x = _
      rw [S.leib, S.leib, S.grad_shift]; rfl
    rw [e1, X.slope x, inner_add_right, real_inner_smul_right, inner_add_right, real_inner_smul_right, real_inner_smul_right, real_inner_smul_right, (X.fits x).inner, en]; ring
  have gn := S.good n
  have gP := X.goodP hF
  have g1 : Good fun x => 2 * (((X.Y : Ω → ℝ) x - (c + y)) * (n : Ω → ℝ) x * ⟪X.P x, S.grad n x⟫) :=
    (Good.const 2).mul ((((S.good X.Y).sub (Good.const _)).mul gn).mul (gP.inner (S.goodg n)))
  have g2 : Good fun x => a * ((X.N : Ω → ℝ) x * X.en x) * (n : Ω → ℝ) x ^ 2 := ((Good.const a).mul ((S.good X.N).mul (X.good_en hF))).mul gn.sq
  simp only [p] at g
  rw [integral_sub g1.int g2.int] at g
  have i3 : Integrable (fun x => (G.s x - nu) * (f : Ω → ℝ) x) S.vol := (S.good f).int_mul (G.is.sub (integrable_const nu))
  have h : ∫ x, a * ((X.N : Ω → ℝ) x * X.en x) * (n : Ω → ℝ) x ^ 2 ∂S.vol = ∫ x, (2 * (((X.Y : Ω → ℝ) x - (c + y)) * (n : Ω → ℝ) x * ⟪X.P x, S.grad n x⟫) + (G.s x - nu) * (f : Ω → ℝ) x) ∂S.vol := by
    rw [integral_add g1.int i3]; linarith
  rw [h]
  refine integral_mono (g1.int.add i3) (((Good.const (2 * y)).mul (gn.abs.mul (gP.norm.mul (S.goodg n).norm))).add ((Good.const (nu * y)).mul gn.sq)).int fun x => ?_
  obtain ⟨y1, y2⟩ := hY x
  have t0 : |(X.Y : Ω → ℝ) x - (c + y)| ≤ y := abs_le.2 ⟨by linarith, by linarith⟩
  have t1 : ((X.Y : Ω → ℝ) x - (c + y)) * (n : Ω → ℝ) x * ⟪X.P x, S.grad n x⟫ ≤ y * (|(n : Ω → ℝ) x| * (‖X.P x‖ * ‖S.grad n x‖)) := by
    calc _ ≤ |((X.Y : Ω → ℝ) x - (c + y)) * (n : Ω → ℝ) x * ⟪X.P x, S.grad n x⟫| := le_abs_self _
      _ = |(X.Y : Ω → ℝ) x - (c + y)| * (|(n : Ω → ℝ) x| * |⟪X.P x, S.grad n x⟫|) := by rw [abs_mul, abs_mul]; ring
      _ ≤ _ := mul_le_mul t0 (mul_le_mul_of_nonneg_left (abs_real_inner_le_norm _ _) (abs_nonneg _)) (by positivity) ((abs_nonneg _).trans t0)
  have t2 : (G.s x - nu) * (((X.Y : Ω → ℝ) x - (c + y)) * ((n : Ω → ℝ) x * (n : Ω → ℝ) x)) ≤ nu * y * (n : Ω → ℝ) x ^ 2 := by
    have s0 := G.hs x
    have q := sq_nonneg ((n : Ω → ℝ) x)
    have r1 : 0 ≤ G.s x * (c + y - (X.Y : Ω → ℝ) x) := mul_nonneg s0 (by linarith)
    have r2 : nu * (c + y - (X.Y : Ω → ℝ) x) ≤ nu * y := mul_le_mul_of_nonneg_left (by linarith) hnu
    have r3 : (G.s x - nu) * ((X.Y : Ω → ℝ) x - (c + y)) ≤ nu * y := by nlinarith
    calc _ = (G.s x - nu) * ((X.Y : Ω → ℝ) x - (c + y)) * (n : Ω → ℝ) x ^ 2 := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_right r3 q
  show 2 * (((X.Y : Ω → ℝ) x - (c + y)) * (n : Ω → ℝ) x * ⟪X.P x, S.grad n x⟫) + (G.s x - nu) * (f : Ω → ℝ) x ≤ 2 * y * (|(n : Ω → ℝ) x| * (‖X.P x‖ * ‖S.grad n x‖)) + nu * y * (n : Ω → ℝ) x ^ 2
  rw [fx]; linarith
end Answer

/-! ### two answers -/

set_option maxHeartbeats 2000000 in
theorem u1 : U1 := by
  intro Ω _ S L G a nu b m M y X Z ha hnu hb hm hy hX hZ hmean hth
  obtain ⟨X1, cX, X2⟩ := hX
  obtain ⟨Z1, cZ, Z2⟩ := hZ
  by_cases hv : S.vol = 0
  · simp [hv]
  have hM : m ≤ M := by
    have : NeZero S.vol := ⟨hv⟩
    obtain ⟨x⟩ : Nonempty Ω := by
      by_contra e; rw [not_nonempty_iff] at e; exact hv (Measure.eq_zero_of_isEmpty _)
    exact (X1 x).1.trans (X1 x).2
  have hM0 : 0 < M := hm.trans_le hM
  have gF := X.goodF ha hm fun x => (X1 x).1
  have gF' := Z.goodF ha hm fun x => (Z1 x).1
  have gP := X.goodP gF
  have gP' := Z.goodP gF'
  have ge := X.good_en gF
  have ge' := Z.good_en gF'
  have gN := S.good X.N
  have gN' := S.good Z.N
  let n : S.Fn := X.N - Z.N
  let h : S.Fn := X.Y - Z.Y
  have nx : ∀ x, (n : Ω → ℝ) x = (X.N : Ω → ℝ) x - (Z.N : Ω → ℝ) x := fun x => rfl
  have hx : ∀ x, (h : Ω → ℝ) x = (X.Y : Ω → ℝ) x - (Z.Y : Ω → ℝ) x := fun x => rfl
  have gn := S.good n
  have gh := S.good h
  have gdn := S.goodg n
  have gdh := S.goodg h
  have mean : ∫ x, (n : Ω → ℝ) x ∂S.vol = 0 := by simp only [nx]; rw [integral_sub gN.int gN'.int, hmean, sub_self]
  let B : Ω → ℝ := fun x => 1 / 2 * ((X.N : Ω → ℝ) x + (Z.N : Ω → ℝ) x)
  let Q : Ω → ℝ := fun x => X.en x + Z.en x
  let dF : Ω → ℝ := fun x => ‖X.F x - Z.F x‖
  let tau : Ω → ℝ := fun x => ⟪X.P x - Z.P x, X.F x - Z.F x⟫
  let mx : Ω → ℝ := fun x => max ‖X.P x‖ ‖Z.P x‖
  let up : Ω → ℝ := fun x => L.up ‖X.F x‖ + L.up ‖Z.F x‖
  have gB : Good B := (Good.const _).mul (gN.add gN')
  have gQ : Good Q := ge.add ge'
  have gdF : Good dF := (gF.sub gF').norm
  have gtau : Good tau := (gP.sub gP').inner (gF.sub gF')
  have gmx : Good mx := gP.norm.max gP'.norm
  have gup : Good up := ((X.good_disp gF).sub (Good.const _)).add ((Z.good_disp gF').sub (Good.const _))
  have Bm : ∀ x, m ≤ B x := fun x => by have := (X1 x).1; have := (Z1 x).1; simp only [B]; linarith
  have BM : ∀ x, B x ≤ M := fun x => by have := (X1 x).2; have := (Z1 x).2; simp only [B]; linarith
  have B0 : ∀ x, 0 < B x := fun x => hm.trans_le (Bm x)
  have Q0 : ∀ x, 0 ≤ Q x := fun x => add_nonneg (X.en_nonneg x) (Z.en_nonneg x)
  have dF0 : ∀ x, 0 ≤ dF x := fun x => norm_nonneg _
  have mx0 : ∀ x, 0 ≤ mx x := fun x => (norm_nonneg _).trans (le_max_left _ _)
  have up0 : ∀ x, 0 ≤ up x := fun x => add_nonneg (up_nonneg L (norm_nonneg _)) (up_nonneg L (norm_nonneg _))
  have st : ∀ x, L.eps * dF x ^ 2 ≤ tau x := fun x => steep (X.fits x) (Z.fits x)
  have tau0 : ∀ x, 0 ≤ tau x := fun x => (mul_nonneg L.he.le (sq_nonneg _)).trans (st x)
  have upsq : ∀ x, up x ^ 2 ≤ 4 * Q x := fun x => by
    have p := up_sq L (norm_nonneg (X.F x)); have q := up_sq L (norm_nonneg (Z.F x))
    simp only [up, Q, Answer.en]; nlinarith [sq_nonneg (L.up ‖X.F x‖ - L.up ‖Z.F x‖)]
  have Pup : ∀ x, ‖X.P x‖ + ‖Z.P x‖ ≤ 2 * L.D0 + up x := fun x => by
    have p := (X.fits x).norm; have q := (Z.fits x).norm; simp only [up, Law.up]; linarith
  have mxsq : ∀ x, mx x ^ 2 ≤ 2 * L.D0 ^ 2 + 4 * Q x := fun x => by
    have one : ∀ {F P : Vec}, L.Fits F P → ‖F‖ * L.disp ‖F‖ ≤ Q x → ‖P‖ ^ 2 ≤ 2 * L.D0 ^ 2 + 4 * Q x := fun {F P} f q => by
      have p1 : ‖P‖ ≤ L.D0 + L.up ‖F‖ := by rw [Law.up]; linarith [f.norm]
      have p2 := pow_le_pow_left₀ (norm_nonneg P) p1 2
      nlinarith [up_sq L (norm_nonneg F), sq_nonneg (L.D0 - L.up ‖F‖)]
    rcases max_choice ‖X.P x‖ ‖Z.P x‖ with c | c
    · simp only [mx, c]; exact one (X.fits x) (by have := Z.en_nonneg x; simp only [Q, Answer.en] at *; linarith)
    · simp only [mx, c]; exact one (Z.fits x) (by have := X.en_nonneg x; simp only [Q, Answer.en] at *; linarith)
  -- sums
  set G2 := ∫ x, ‖S.grad n x‖ ^ 2 ∂S.vol with hG2
  have G20 : 0 ≤ G2 := integral_nonneg fun x => sq_nonneg _
  set Gr := √G2 with hGr
  have Gr2 : Gr ^ 2 = G2 := Real.sq_sqrt G20
  set n2 := ∫ x, (n : Ω → ℝ) x ^ 2 ∂S.vol with hn2
  set Sg := ∫ x, Q x * (n : Ω → ℝ) x ^ 2 ∂S.vol with hSg
  set T := ∫ x, B x * tau x ∂S.vol with hT
  set A := ∫ x, B x * dF x ^ 2 ∂S.vol with hA
  set J0 := ∫ x, |(n : Ω → ℝ) x| * ‖S.grad n x‖ ∂S.vol with hJ0
  set J1 := ∫ x, |(n : Ω → ℝ) x| * ‖S.grad n x‖ * up x ∂S.vol with hJ1
  set J2 := ∫ x, B x * dF x * (mx x * |(n : Ω → ℝ) x|) ∂S.vol with hJ2
  set J3 := ∫ x, (h : Ω → ℝ) x * (n : Ω → ℝ) x ∂S.vol with hJ3
  set H := ∫ x, ‖S.grad h x‖ ^ 2 ∂S.vol with hH
  have Sg0 : 0 ≤ Sg := integral_nonneg fun x => mul_nonneg (Q0 x) (sq_nonneg _)
  have A0 : 0 ≤ A := integral_nonneg fun x => mul_nonneg (B0 x).le (sq_nonneg _)
  have H0 : 0 ≤ H := integral_nonneg fun x => sq_nonneg _
  have k1 : n2 ≤ S.C ^ 2 * Gr ^ 2 := by rw [Gr2]; exact S.poinc n mean
  have k2 : a * m * Sg ≤ 2 * y * (2 * L.D0 * J0 + J1) + 2 * nu * y * n2 := by
    have l1 := X.leans gF hnu X2 n
    have l2 := Z.leans gF' hnu Z2 n
    have g1 : Good fun x => a * ((X.N : Ω → ℝ) x * X.en x) * (n : Ω → ℝ) x ^ 2 := ((Good.const a).mul (gN.mul ge)).mul gn.sq
    have g2 : Good fun x => a * ((Z.N : Ω → ℝ) x * Z.en x) * (n : Ω → ℝ) x ^ 2 := ((Good.const a).mul (gN'.mul ge')).mul gn.sq
    have r : ∀ {P : Ω → Vec}, GoodV P → Good fun x => 2 * y * (|(n : Ω → ℝ) x| * (‖P x‖ * ‖S.grad n x‖)) + nu * y * (n : Ω → ℝ) x ^ 2 := fun gP =>
      ((Good.const (2 * y)).mul (gn.abs.mul (gP.norm.mul gdn.norm))).add ((Good.const (nu * y)).mul gn.sq)
    calc a * m * Sg = ∫ x, a * m * (Q x * (n : Ω → ℝ) x ^ 2) ∂S.vol := by rw [integral_const_mul]
      _ ≤ ∫ x, (a * ((X.N : Ω → ℝ) x * X.en x) * (n : Ω → ℝ) x ^ 2 + a * ((Z.N : Ω → ℝ) x * Z.en x) * (n : Ω → ℝ) x ^ 2) ∂S.vol := by
          refine integral_mono ((Good.const _).mul (gQ.mul gn.sq)).int (g1.add g2).int fun x => ?_
          have p1 := mul_le_mul_of_nonneg_right (X1 x).1 (X.en_nonneg x)
          have p2 := mul_le_mul_of_nonneg_right (Z1 x).1 (Z.en_nonneg x)
          have p3 := mul_le_mul_of_nonneg_left (add_le_add p1 p2) (mul_nonneg ha.le (sq_nonneg ((n : Ω → ℝ) x)))
          show a * m * ((X.en x + Z.en x) * (n : Ω → ℝ) x ^ 2) ≤ _
          calc _ = a * (n : Ω → ℝ) x ^ 2 * (m * X.en x + m * Z.en x) := by ring
            _ ≤ _ := p3
            _ = _ := by ring
      _ = _ := integral_add g1.int g2.int
      _ ≤ _ := add_le_add l1 l2
      _ = _ := (integral_add (r gP).int (r gP').int).symm
      _ ≤ ∫ x, (2 * y * (2 * L.D0 * (|(n : Ω → ℝ) x| * ‖S.grad n x‖) + |(n : Ω → ℝ) x| * ‖S.grad n x‖ * up x) + 2 * nu * y * (n : Ω → ℝ) x ^ 2) ∂S.vol := by
          refine integral_mono ((r gP).add (r gP')).int
            (((Good.const (2 * y)).mul (((Good.const (2 * L.D0)).mul (gn.abs.mul gdn.norm)).add ((gn.abs.mul gdn.norm).mul gup))).add ((Good.const (2 * nu * y)).mul gn.sq)).int fun x => ?_
          have p := mul_le_mul_of_nonneg_left (Pup x) (show 0 ≤ 2 * y * (|(n : Ω → ℝ) x| * ‖S.grad n x‖) by positivity)
          show 2 * y * (|(n : Ω → ℝ) x| * (‖X.P x‖ * ‖S.grad n x‖)) + nu * y * (n : Ω → ℝ) x ^ 2 + (2 * y * (|(n : Ω → ℝ) x| * (‖Z.P x‖ * ‖S.grad n x‖)) + nu * y * (n : Ω → ℝ) x ^ 2) ≤ _
          calc _ = 2 * y * (|(n : Ω → ℝ) x| * ‖S.grad n x‖) * (‖X.P x‖ + ‖Z.P x‖) + 2 * nu * y * (n : Ω → ℝ) x ^ 2 := by ring
            _ ≤ 2 * y * (|(n : Ω → ℝ) x| * ‖S.grad n x‖) * (2 * L.D0 + up x) + 2 * nu * y * (n : Ω → ℝ) x ^ 2 := by linarith
            _ = _ := by ring
      _ = _ := by
          rw [integral_add ((Good.const (2 * y)).mul (((Good.const (2 * L.D0)).mul (gn.abs.mul gdn.norm)).add ((gn.abs.mul gdn.norm).mul gup))).int ((Good.const (2 * nu * y)).mul gn.sq).int,
            integral_const_mul, integral_const_mul, integral_add ((Good.const (2 * L.D0)).mul (gn.abs.mul gdn.norm)).int ((gn.abs.mul gdn.norm).mul gup).int, integral_const_mul]
  have k3 : J0 ^ 2 ≤ n2 * Gr ^ 2 := by
    rw [Gr2]; exact cs (μ := S.vol) gn.sq gdn.norm.sq (gn.abs.mul gdn.norm) (fun x => sq_nonneg _) (fun x => sq_nonneg _) fun x => by rw [mul_pow, sq_abs]
  have k4 : J1 ^ 2 ≤ 4 * Sg * Gr ^ 2 := by
    have e4 : 4 * Sg = ∫ x, 4 * (Q x * (n : Ω → ℝ) x ^ 2) ∂S.vol := (integral_const_mul _ _).symm
    rw [Gr2, e4]
    refine cs (μ := S.vol) ((Good.const 4).mul (gQ.mul gn.sq)) gdn.norm.sq ((gn.abs.mul gdn.norm).mul gup) (fun x => mul_nonneg (by norm_num) (mul_nonneg (Q0 x) (sq_nonneg _))) (fun x => sq_nonneg _) fun x => ?_
    calc (|(n : Ω → ℝ) x| * ‖S.grad n x‖ * up x) ^ 2 = up x ^ 2 * ((n : Ω → ℝ) x ^ 2 * ‖S.grad n x‖ ^ 2) := by rw [mul_pow, mul_pow, sq_abs]; ring
      _ ≤ 4 * Q x * ((n : Ω → ℝ) x ^ 2 * ‖S.grad n x‖ ^ 2) := mul_le_mul_of_nonneg_right (upsq x) (by positivity)
      _ = _ := by ring
  -- the slope of the potentials' difference
  have sl : ∀ x, S.grad h x = -(a * B x) • (X.F x - Z.F x) + -(a * (n : Ω → ℝ) x) • ((1 / 2 : ℝ) • (X.F x + Z.F x)) := fun x => by
    rw [show S.grad h x = S.grad X.Y x - S.grad Z.Y x from S.grad_sub _ _ x, X.slope, Z.slope, nx]; simp only [B]; module
  have k5 : T ≤ Sg / (2 * m) := by
    have g1 := X.gauss h
    have g2 := Z.gauss h
    have e0 : ∫ x, ⟪X.P x - Z.P x, S.grad h x⟫ ∂S.vol = 0 := by
      simp only [inner_sub_left]; rw [integral_sub (gP.inner gdh).int (gP'.inner gdh).int, g1, g2, sub_self]
    let c : Ω → ℝ := fun x => (n : Ω → ℝ) x * ⟪X.P x - Z.P x, (1 / 2 : ℝ) • (X.F x + Z.F x)⟫
    have gc : Good c := gn.mul ((gP.sub gP').inner (GoodV.smul (Good.const _) (gF.add gF')))
    have e1 : ∀ x, ⟪X.P x - Z.P x, S.grad h x⟫ = -a * (B x * tau x + c x) := fun x => by
      rw [sl, inner_add_right, real_inner_smul_right, real_inner_smul_right]; simp only [tau, c]; ring
    simp only [e1] at e0
    rw [integral_const_mul, integral_add (gB.mul gtau).int gc.int] at e0
    have e2 : T = -∫ x, c x ∂S.vol := by
      rcases mul_eq_zero.1 e0 with z | z
      · exact absurd z (neg_ne_zero.2 ha.ne')
      · linarith [z]
    have e3 : -∫ x, c x ∂S.vol ≤ ∫ x, (1 / 2 * (B x * tau x) + 1 / (4 * m) * (Q x * (n : Ω → ℝ) x ^ 2)) ∂S.vol := by
      rw [← integral_neg]
      refine integral_mono gc.neg.int (((Good.const _).mul (gB.mul gtau)).add ((Good.const _).mul (gQ.mul gn.sq))).int fun x => ?_
      have cr := cross (X.fits x) (Z.fits x)
      have p1 : 0 ≤ B x * tau x := mul_nonneg (B0 x).le (tau0 x)
      have p2 : 0 ≤ Q x * (n : Ω → ℝ) x ^ 2 := mul_nonneg (Q0 x) (sq_nonneg _)
      refine (abs_le_of_sq_le_sq' (a := -c x) ?_ (by positivity)).2
      calc (-c x) ^ 2 = (n : Ω → ℝ) x ^ 2 * ⟪X.P x - Z.P x, (1 / 2 : ℝ) • (X.F x + Z.F x)⟫ ^ 2 := by simp only [c]; ring
        _ ≤ (n : Ω → ℝ) x ^ 2 * (1 / 2 * tau x * Q x) := mul_le_mul_of_nonneg_left cr (sq_nonneg _)
        _ = 1 / 2 * (m * tau x) * (Q x * (n : Ω → ℝ) x ^ 2) / m := by field_simp
        _ ≤ 1 / 2 * (B x * tau x) * (Q x * (n : Ω → ℝ) x ^ 2) / m := by gcongr; exacts [tau0 x, Bm x]
        _ = 4 * (1 / 2 * (B x * tau x)) * (1 / (4 * m) * (Q x * (n : Ω → ℝ) x ^ 2)) := by field_simp
        _ ≤ _ := by nlinarith [sq_nonneg (1 / 2 * (B x * tau x) - 1 / (4 * m) * (Q x * (n : Ω → ℝ) x ^ 2))]
    rw [integral_add ((Good.const _).mul (gB.mul gtau)).int ((Good.const _).mul (gQ.mul gn.sq)).int, integral_const_mul, integral_const_mul, ← e2] at e3
    have e4 : T ≤ 2 * (1 / (4 * m) * Sg) := by linarith
    calc T ≤ _ := e4
      _ = _ := by field_simp; ring
  have k6 : L.eps * A ≤ T := by
    rw [← integral_const_mul]
    refine integral_mono ((Good.const _).mul (gB.mul gdF.sq)).int (gB.mul gtau).int fun x => ?_
    have := mul_le_mul_of_nonneg_left (st x) (B0 x).le
    show L.eps * (B x * dF x ^ 2) ≤ B x * tau x
    linarith
  have k7 : J2 ^ 2 ≤ A * (M * (2 * L.D0 ^ 2 * n2 + 4 * Sg)) := by
    have c1 : J2 ^ 2 ≤ A * ∫ x, B x * (mx x * |(n : Ω → ℝ) x|) ^ 2 ∂S.vol :=
      cs (μ := S.vol) (gB.mul gdF.sq) (gB.mul (gmx.mul gn.abs).sq) ((gB.mul gdF).mul (gmx.mul gn.abs)) (fun x => mul_nonneg (B0 x).le (sq_nonneg _)) (fun x => mul_nonneg (B0 x).le (sq_nonneg _)) fun x => by
        apply le_of_eq; ring
    refine c1.trans (mul_le_mul_of_nonneg_left ?_ A0)
    calc ∫ x, B x * (mx x * |(n : Ω → ℝ) x|) ^ 2 ∂S.vol ≤ ∫ x, M * (2 * L.D0 ^ 2 * (n : Ω → ℝ) x ^ 2 + 4 * (Q x * (n : Ω → ℝ) x ^ 2)) ∂S.vol := by
          refine integral_mono (gB.mul (gmx.mul gn.abs).sq).int ((Good.const M).mul (((Good.const _).mul gn.sq).add ((Good.const 4).mul (gQ.mul gn.sq)))).int fun x => ?_
          show B x * (mx x * |(n : Ω → ℝ) x|) ^ 2 ≤ M * (2 * L.D0 ^ 2 * (n : Ω → ℝ) x ^ 2 + 4 * (Q x * (n : Ω → ℝ) x ^ 2))
          rw [mul_pow, sq_abs]
          have p := mul_le_mul_of_nonneg_right (mxsq x) (sq_nonneg ((n : Ω → ℝ) x))
          calc B x * (mx x ^ 2 * (n : Ω → ℝ) x ^ 2) ≤ M * (mx x ^ 2 * (n : Ω → ℝ) x ^ 2) := mul_le_mul_of_nonneg_right (BM x) (by positivity)
            _ ≤ M * ((2 * L.D0 ^ 2 + 4 * Q x) * (n : Ω → ℝ) x ^ 2) := mul_le_mul_of_nonneg_left p hM0.le
            _ = _ := by ring
      _ = _ := by rw [integral_const_mul, integral_add ((Good.const _).mul gn.sq).int ((Good.const 4).mul (gQ.mul gn.sq)).int, integral_const_mul, integral_const_mul]
  -- the clock
  have k8 : Gr ^ 2 ≤ 2 * a ^ 2 * J2 + 3 * (a * nu) * |J3| := by
    have u := X.clock n
    have u' := Z.clock n
    rw [mean, mul_zero] at u u'
    have gw := X.good_wt gF
    have gw' := Z.good_wt gF'
    have t : ∀ {N Y w : Ω → ℝ}, Good N → Good Y → Good w → Integrable (fun x => (G.w x * N x + 2 * a ^ 2 * N x * w x + b * (a * nu) * Y x) * (n : Ω → ℝ) x) S.vol := fun gN gY gw => by
      have := ((gN.mul gn).int_mul G.iw).add ((((((Good.const (2 * a ^ 2)).mul gN).mul gw).add ((Good.const (b * (a * nu))).mul gY)).mul gn).int)
      refine this.congr (ae_of_all _ fun x => ?_)
      simp only [Pi.add_apply]; ring
    have t1 := t gN (S.good X.Y) gw
    have t2 := t gN' (S.good Z.Y) gw'
    have v := integral_sub t2 t1
    have v2 := integral_sub ((S.goodg X.N).inner gdn |>.int (μ := S.vol)) ((S.goodg Z.N).inner gdn |>.int)
    have k : ∀ x, ⟪S.grad X.N x, S.grad n x⟫ - ⟪S.grad Z.N x, S.grad n x⟫ = ‖S.grad n x‖ ^ 2 := fun x => by
      rw [← inner_sub_left, ← real_inner_self_eq_norm_sq, show S.grad n x = S.grad X.N x - S.grad Z.N x from S.grad_sub _ _ x]
    simp only [k] at v2
    have m1 := integral_mono (t2.sub t1) (((Good.const (2 * a ^ 2)).mul ((gB.mul gdF).mul (gmx.mul gn.abs))).add ((Good.const (-(b * (a * nu)))).mul (gh.mul gn))).int fun x => by
      have wd := abs_le.1 (weight (X.fits x) (Z.fits x))
      have w0 := wt_nonneg L (norm_nonneg (X.F x))
      have w0' := wt_nonneg L (norm_nonneg (Z.F x))
      have q := sq_nonneg ((n : Ω → ℝ) x)
      have r1 : -(mx x * dF x * |(n : Ω → ℝ) x|) ≤ (L.wt ‖X.F x‖ - L.wt ‖Z.F x‖) * (n : Ω → ℝ) x := by
        have := neg_abs_le ((L.wt ‖X.F x‖ - L.wt ‖Z.F x‖) * (n : Ω → ℝ) x)
        rw [abs_mul] at this
        have := mul_le_mul_of_nonneg_right (weight (X.fits x) (Z.fits x)) (abs_nonneg ((n : Ω → ℝ) x))
        show -(max ‖X.P x‖ ‖Z.P x‖ * ‖X.F x - Z.F x‖ * |(n : Ω → ℝ) x|) ≤ _
        linarith
      have r2 := mul_le_mul_of_nonneg_left r1 (B0 x).le
      have r3 : 0 ≤ 1 / 2 * (L.wt ‖X.F x‖ + L.wt ‖Z.F x‖) * (n : Ω → ℝ) x ^ 2 := mul_nonneg (by linarith) q
      have r4 : 0 ≤ G.w x * (n : Ω → ℝ) x ^ 2 := mul_nonneg (G.hw x) q
      have r5 : ((X.N : Ω → ℝ) x * L.wt ‖X.F x‖ - (Z.N : Ω → ℝ) x * L.wt ‖Z.F x‖) * (n : Ω → ℝ) x
          = B x * ((L.wt ‖X.F x‖ - L.wt ‖Z.F x‖) * (n : Ω → ℝ) x) + 1 / 2 * (L.wt ‖X.F x‖ + L.wt ‖Z.F x‖) * (n : Ω → ℝ) x ^ 2 := by simp only [B, nx]; ring
      have r6 : -(B x * dF x * (mx x * |(n : Ω → ℝ) x|)) ≤ ((X.N : Ω → ℝ) x * L.wt ‖X.F x‖ - (Z.N : Ω → ℝ) x * L.wt ‖Z.F x‖) * (n : Ω → ℝ) x := by rw [r5]; linarith
      have r7 := mul_le_mul_of_nonneg_left r6 (show 0 ≤ 2 * a ^ 2 by positivity)
      show (G.w x * (Z.N : Ω → ℝ) x + 2 * a ^ 2 * (Z.N : Ω → ℝ) x * L.wt ‖Z.F x‖ + b * (a * nu) * (Z.Y : Ω → ℝ) x) * (n : Ω → ℝ) x
          - (G.w x * (X.N : Ω → ℝ) x + 2 * a ^ 2 * (X.N : Ω → ℝ) x * L.wt ‖X.F x‖ + b * (a * nu) * (X.Y : Ω → ℝ) x) * (n : Ω → ℝ) x
          ≤ 2 * a ^ 2 * (B x * dF x * (mx x * |(n : Ω → ℝ) x|)) + -(b * (a * nu)) * ((h : Ω → ℝ) x * (n : Ω → ℝ) x)
      have r8 : (G.w x * (Z.N : Ω → ℝ) x + 2 * a ^ 2 * (Z.N : Ω → ℝ) x * L.wt ‖Z.F x‖ + b * (a * nu) * (Z.Y : Ω → ℝ) x) * (n : Ω → ℝ) x
          - (G.w x * (X.N : Ω → ℝ) x + 2 * a ^ 2 * (X.N : Ω → ℝ) x * L.wt ‖X.F x‖ + b * (a * nu) * (X.Y : Ω → ℝ) x) * (n : Ω → ℝ) x
          = -(G.w x * (n : Ω → ℝ) x ^ 2) - 2 * a ^ 2 * (((X.N : Ω → ℝ) x * L.wt ‖X.F x‖ - (Z.N : Ω → ℝ) x * L.wt ‖Z.F x‖) * (n : Ω → ℝ) x) - b * (a * nu) * ((h : Ω → ℝ) x * (n : Ω → ℝ) x) := by
        rw [hx, nx]; ring
      rw [r8]; linarith
    have m2 : ∫ x, (2 * a ^ 2 * (B x * dF x * (mx x * |(n : Ω → ℝ) x|)) + -(b * (a * nu)) * ((h : Ω → ℝ) x * (n : Ω → ℝ) x)) ∂S.vol = 2 * a ^ 2 * J2 + -(b * (a * nu)) * J3 := by
      rw [integral_add ((Good.const _).mul ((gB.mul gdF).mul (gmx.mul gn.abs))).int ((Good.const _).mul (gh.mul gn)).int, integral_const_mul, integral_const_mul]
    have m3 : -(b * (a * nu)) * J3 ≤ 3 * (a * nu) * |J3| := by
      have an : 0 ≤ a * nu := mul_nonneg ha.le hnu
      calc _ ≤ |-(b * (a * nu)) * J3| := le_abs_self _
        _ = |b| * (a * nu) * |J3| := by rw [abs_mul, abs_neg, abs_mul, abs_of_nonneg an]
        _ ≤ _ := by gcongr
    have m4 : G2 ≤ 2 * a ^ 2 * J2 + -(b * (a * nu)) * J3 := by
      rw [← m2]
      refine le_trans (le_of_eq ?_) m1
      calc G2 = (∫ x, ⟪S.grad X.N x, S.grad n x⟫ ∂S.vol) - ∫ x, ⟪S.grad Z.N x, S.grad n x⟫ ∂S.vol := v2
        _ = _ := by linarith
        _ = _ := v.symm
    rw [Gr2]; linarith
  have k9 : J3 ^ 2 ≤ S.C ^ 2 * H * n2 := S.pair h n mean
  have k10 : √H ≤ a * (√(M * A) + √(Sg / (2 * L.eps))) := by
    let p : Ω → ℝ := fun x => B x * dF x
    let q : Ω → ℝ := fun x => |(n : Ω → ℝ) x| * ‖(1 / 2 : ℝ) • (X.F x + Z.F x)‖
    have gp : Good p := gB.mul gdF
    have gq : Good q := gn.abs.mul (GoodV.smul (Good.const _) (gF.add gF')).norm
    have p0 : ∀ x, 0 ≤ p x := fun x => mul_nonneg (B0 x).le (dF0 x)
    have q0 : ∀ x, 0 ≤ q x := fun x => by positivity
    have i1 : ∫ x, p x ^ 2 ∂S.vol ≤ M * A := by
      rw [← integral_const_mul]
      refine integral_mono gp.sq.int ((Good.const M).mul (gB.mul gdF.sq)).int fun x => ?_
      show (B x * dF x) ^ 2 ≤ M * (B x * dF x ^ 2)
      have := mul_le_mul_of_nonneg_right (BM x) (mul_nonneg (B0 x).le (sq_nonneg (dF x)))
      calc _ = B x * (B x * dF x ^ 2) := by ring
        _ ≤ _ := this
    have i2 : ∫ x, q x ^ 2 ∂S.vol ≤ Sg / (2 * L.eps) := by
      rw [div_eq_inv_mul, ← integral_const_mul]
      refine integral_mono gq.sq.int ((Good.const _).mul (gQ.mul gn.sq)).int fun x => ?_
      have one : ∀ F : Vec, L.eps * ‖F‖ ^ 2 ≤ ‖F‖ * L.disp ‖F‖ := fun F => by
        have : L.eps * ‖F‖ ≤ L.disp ‖F‖ := by rw [disp_eq]; linarith [D0_le_stp L ‖F‖, L.hD]
        nlinarith [norm_nonneg F]
      have s : ‖(1 / 2 : ℝ) • (X.F x + Z.F x)‖ ^ 2 ≤ 1 / 2 * (‖X.F x‖ ^ 2 + ‖Z.F x‖ ^ 2) := by
        rw [norm_smul, mul_pow, Real.norm_of_nonneg (by norm_num)]
        have := pow_le_pow_left₀ (norm_nonneg _) (norm_add_le (X.F x) (Z.F x)) 2
        nlinarith [sq_nonneg (‖X.F x‖ - ‖Z.F x‖)]
      have s2 : ‖(1 / 2 : ℝ) • (X.F x + Z.F x)‖ ^ 2 ≤ (2 * L.eps)⁻¹ * Q x := by
        rw [← div_eq_inv_mul, le_div_iff₀ (mul_pos two_pos L.he)]
        have := one (X.F x); have := one (Z.F x); have := mul_le_mul_of_nonneg_right s L.he.le
        simp only [Q, Answer.en]; linarith
      show (|(n : Ω → ℝ) x| * ‖(1 / 2 : ℝ) • (X.F x + Z.F x)‖) ^ 2 ≤ (2 * L.eps)⁻¹ * (Q x * (n : Ω → ℝ) x ^ 2)
      rw [mul_pow, sq_abs]
      calc _ ≤ (n : Ω → ℝ) x ^ 2 * ((2 * L.eps)⁻¹ * Q x) := mul_le_mul_of_nonneg_left s2 (sq_nonneg _)
        _ = _ := by ring
    have i3 := cs (μ := S.vol) gp.sq gq.sq (gp.mul gq) (fun x => sq_nonneg _) (fun x => sq_nonneg _) fun x => by rw [mul_pow]
    have Ip : 0 ≤ ∫ x, p x ^ 2 ∂S.vol := integral_nonneg fun x => sq_nonneg _
    have Iq : 0 ≤ ∫ x, q x ^ 2 ∂S.vol := integral_nonneg fun x => sq_nonneg _
    have i4 : ∫ x, p x * q x ∂S.vol ≤ √(M * A) * √(Sg / (2 * L.eps)) := by
      refine (abs_le_of_sq_le_sq' (i3.trans ?_) (by positivity)).2
      rw [mul_pow, Real.sq_sqrt (by positivity), Real.sq_sqrt (div_nonneg Sg0 (mul_pos two_pos L.he).le)]
      exact mul_le_mul i1 i2 Iq (by positivity)
    rw [Real.sqrt_le_left (by positivity)]
    calc H ≤ ∫ x, a ^ 2 * (p x ^ 2 + 2 * (p x * q x) + q x ^ 2) ∂S.vol := by
          refine integral_mono gdh.norm.sq.int ((Good.const (a ^ 2)).mul ((gp.sq.add ((Good.const 2).mul (gp.mul gq))).add gq.sq)).int fun x => ?_
          have e : ‖S.grad h x‖ ≤ a * (p x + q x) := by
            rw [sl]
            have s1 : ∀ v : Vec, ‖-(a * B x) • v‖ = a * B x * ‖v‖ := fun v => by rw [norm_smul, norm_neg, Real.norm_of_nonneg (mul_nonneg ha.le (B0 x).le)]
            have s2 : ∀ v : Vec, ‖-(a * (n : Ω → ℝ) x) • v‖ = a * |(n : Ω → ℝ) x| * ‖v‖ := fun v => by rw [norm_smul, norm_neg, Real.norm_eq_abs, abs_mul, abs_of_pos ha]
            refine (norm_add_le _ _).trans (le_of_eq ?_)
            rw [s1, s2]; simp only [p, q, dF]; ring
          show ‖S.grad h x‖ ^ 2 ≤ a ^ 2 * (p x ^ 2 + 2 * (p x * q x) + q x ^ 2)
          calc _ ≤ (a * (p x + q x)) ^ 2 := pow_le_pow_left₀ (norm_nonneg _) e 2
            _ = _ := by ring
      _ = a ^ 2 * (∫ x, p x ^ 2 ∂S.vol + 2 * ∫ x, p x * q x ∂S.vol + ∫ x, q x ^ 2 ∂S.vol) := by
          rw [integral_const_mul, integral_add (gp.sq.add ((Good.const 2).mul (gp.mul gq))).int gq.sq.int, integral_add gp.sq.int ((Good.const 2).mul (gp.mul gq)).int, integral_const_mul]
      _ ≤ a ^ 2 * (M * A + 2 * (√(M * A) * √(Sg / (2 * L.eps))) + Sg / (2 * L.eps)) := by gcongr
      _ = (a * (√(M * A) + √(Sg / (2 * L.eps)))) ^ 2 := by
          have w1 := Real.sq_sqrt (show 0 ≤ M * A by positivity)
          have w2 := Real.sq_sqrt (show 0 ≤ Sg / (2 * L.eps) from div_nonneg Sg0 (mul_pos two_pos L.he).le)
          have w3 : ∀ s t : ℝ, (a * (s + t)) ^ 2 = a ^ 2 * (s ^ 2 + 2 * (s * t) + t ^ 2) := fun s t => by ring
          rw [w3, w1, w2]
  obtain ⟨e1, e2⟩ := numbers L ha S.hC hnu hm hM hy (Real.sqrt_nonneg G2) Sg0 A0 k1 k2 k3 k4 k5 k6 k7 k8 k9 H0 k10
  have z0 : Gr ^ 2 ≤ 0 := by
    by_contra c; push Not at c
    have := mul_lt_mul_of_pos_right hth c; linarith
  have z1 : Gr = 0 := pow_eq_zero_iff two_ne_zero |>.1 (le_antisymm z0 (sq_nonneg _))
  have z2 := S.nil mean (by rw [← hG2, ← Gr2]; exact z0)
  have z3 : Sg = 0 := by
    rw [← hGr, z1, mul_zero] at e2
    have : √Sg = 0 := le_antisymm (by by_contra c; push Not at c; have := mul_pos ha c; linarith) (Real.sqrt_nonneg _)
    exact (Real.sqrt_eq_zero Sg0).1 this
  have z4 : A = 0 := by
    have : L.eps * A ≤ 0 := k6.trans (k5.trans (by rw [z3, zero_div]))
    exact le_antisymm (by by_contra c; push Not at c; have := mul_pos L.he c; linarith) A0
  rw [hA, integral_eq_zero_iff_of_nonneg (fun x => mul_nonneg (B0 x).le (sq_nonneg _)) (gB.mul gdF.sq).int] at z4
  have f1 : ∀ᵐ x ∂S.vol, (X.N : Ω → ℝ) x = (Z.N : Ω → ℝ) x := z2.mono fun x hx => by rw [nx] at hx; linarith
  have f2 : ∀ᵐ x ∂S.vol, X.F x = Z.F x := z4.mono fun x hx => by
    have hx : B x * dF x ^ 2 = 0 := hx
    rcases mul_eq_zero.1 hx with c | c
    · exact absurd c (B0 x).ne'
    · exact sub_eq_zero.1 (norm_eq_zero.1 (pow_eq_zero_iff two_ne_zero |>.1 c))
  refine ⟨f1, f2, ?_, ?_⟩
  · filter_upwards [f1, f2] with x h1 h2
    rw [X.slope, Z.slope, h1, h2]
  · filter_upwards [f2] with x h2 h3
    have p := X.fits x
    have q := Z.fits x
    rw [← h2] at q
    rcases p with p | p
    · exact absurd p.1 h3
    · rcases q with q | q
      · exact absurd q.1 h3
      · rw [p.2, q.2]

theorem u3 : U3 := by
  intro Ω _ T S L G a nu b m M y X Z h t ht
  obtain ⟨h1, h2, h3, h4, h5, h6, h7, h8, h9⟩ := h t ht
  obtain ⟨a1, a2, _⟩ := u1 Ω (S t) (L t) (G t) (a t) (nu t) (b t) (m t) (M t) (y t) (X t) (Z t) h1 h2 h3 h4 h5 h6 h7 h8 h9
  filter_upwards [a1, a2] with x p q using ⟨p, q⟩

end OWH15
