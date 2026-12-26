import OWH15_One
import OWH15_Rest
import OWH15_Statement_2
/-! OWH15, proofs, part 5: with the energy condition, one answer at any depth (V1 to V4, H1). Information only; adopts nothing; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open MeasureTheory Set
open scoped RealInnerProductSpace
namespace OWH15

lemma Law.Fits.norm_eq {L : Law} {F P : Vec} (h : L.Fits F P) (h0 : F ≠ 0) : ‖P‖ = L.disp ‖F‖ := by
  rcases h with ⟨h, _⟩ | ⟨_, h⟩
  · exact absurd h h0
  · have : ‖F‖ ≠ 0 := norm_ne_zero_iff.2 h0
    rw [h, norm_smul, Real.norm_eq_abs, abs_of_nonneg (div_nonneg (disp_pos L (norm_nonneg F)).le (norm_nonneg F))]; field_simp

lemma wt_zero (L : Law) : L.wt 0 = 0 := by simp [Law.wt]

lemma en_eq {L : Law} {F P : Vec} (h : L.Fits F P) : L.en F P = ‖F‖ * L.disp ‖F‖ - L.wt ‖F‖ := by
  rcases eq_or_ne F 0 with h0 | h0
  · simp [Law.en, h0]
  · rw [Law.en, h.norm_eq h0, mul_comm]

lemma disp_inj (L : Law) {e f : ℝ} (he : 0 ≤ e) (hf : 0 ≤ f) (h : L.disp e = L.disp f) : e = f := by
  rcases lt_trichotomy e f with o | o | o
  · have := disp_mono L he o.le; have := mul_pos L.he (sub_pos.2 o); linarith
  · exact o
  · have := disp_mono L hf o.le; have := mul_pos L.he (sub_pos.2 o); linarith

theorem v1 : V1 := by
  intro L E h0 h1 F P h
  rcases eq_or_ne F 0 with z | z
  · have hp : ‖P‖ ≤ L.D0 := by have := h.norm; rwa [z, norm_zero, disp_zero] at this
    rw [en_eq h, z, norm_zero, wt_zero, zero_mul, sub_zero]
    symm
    have : ∫ t in (0 : ℝ)..‖P‖, E t = ∫ _ in (0 : ℝ)..‖P‖, (0 : ℝ) := intervalIntegral.integral_congr fun t ht => by
      rw [uIcc_of_le (norm_nonneg P)] at ht; exact h0 t (ht.2.trans hp)
    rw [this, intervalIntegral.integral_zero]
  · have e := h.norm_eq z
    have big : L.D0 < ‖P‖ := by
      rw [e, disp_eq]; have := D0_le_stp L ‖F‖; have := mul_pos L.he (norm_pos_iff.2 z); linarith
    obtain ⟨p, q⟩ := h1 _ big
    have same : E ‖P‖ = ‖F‖ := disp_inj L p.le (norm_nonneg F) (q.trans e)
    have u := u0 L E h0 h1 ‖P‖ (norm_nonneg P)
    rw [same] at u; rw [Law.en, u]; ring

/-- the energy grows with the push -/
lemma en_lt (L : Law) {e f : ℝ} (hf : 0 ≤ f) (h : f < e) : f * L.disp f - L.wt f < e * L.disp e - L.wt e := by
  have one : ∀ {e f : ℝ}, 0 ≤ f → f ≤ e → f * L.disp f - L.wt f + L.eps * f * (e - f) ≤ e * L.disp e - L.wt e := fun {e f} hf h => by
    have a := wt_sub_le L hf h
    have b := mul_le_mul_of_nonneg_left (disp_mono L hf h) hf
    nlinarith
  have a := one hf (show f ≤ (e + f) / 2 by linarith)
  have b := one (show 0 ≤ (e + f) / 2 by linarith) (show (e + f) / 2 ≤ e by linarith)
  have c : 0 ≤ L.eps * f * ((e + f) / 2 - f) := mul_nonneg (mul_nonneg L.he.le hf) (by linarith)
  have d : 0 < L.eps * ((e + f) / 2) * (e - (e + f) / 2) := mul_pos (mul_pos L.he (by linarith)) (by linarith)
  linarith

lemma same_size {L : Law} {F P F' P' : Vec} (h : L.Fits F P) (h' : L.Fits F' P') (e : L.en F P = L.en F' P') : ‖F‖ = ‖F'‖ := by
  rw [en_eq h, en_eq h'] at e
  rcases lt_trichotomy ‖F‖ ‖F'‖ with o | o | o
  · have := en_lt L (norm_nonneg F) o; linarith
  · exact o
  · have := en_lt L (norm_nonneg F') o; linarith

lemma wt_low (L : Law) {e : ℝ} (he : 0 ≤ e) : L.eps * e ^ 2 ≤ 2 * L.wt e := by
  have : ∫ t in (0 : ℝ)..e, L.eps * t ≤ L.wt e := intervalIntegral.integral_mono_on he (Continuous.intervalIntegrable (by fun_prop) _ _) (disp_int L le_rfl he) fun t _ => by
    rw [disp_eq]; have := D0_le_stp L t; have := L.hD; linarith
  rw [intervalIntegral.integral_const_mul, integral_id] at this; nlinarith

variable {Ω : Type} [MeasurableSpace Ω]

lemma slope_good {S : Slice Ω} {N Y : S.Fn} {F : Ω → Vec} {a m : ℝ} (ha : 0 < a) (hm : 0 < m) (h : ∀ x, m ≤ (N : Ω → ℝ) x) (hs : ∀ x, S.grad Y x = -(a * (N : Ω → ℝ) x) • F x) : GoodV F := by
  have p : ∀ x, 0 < a * (N : Ω → ℝ) x := fun x => mul_pos ha (hm.trans_le (h x))
  have e : F = fun x => (-(a * (N : Ω → ℝ) x))⁻¹ • S.grad Y x := by
    funext x; rw [hs x, smul_smul, inv_mul_cancel₀ (neg_ne_zero.2 (p x).ne'), one_smul]
  obtain ⟨K, hK⟩ := S.gbdd Y
  rw [e]
  refine ⟨(((S.meas N).const_mul a).neg.inv).smul (S.gmeas Y), (a * m)⁻¹ * K, fun x => ?_⟩
  rw [norm_smul, norm_inv, norm_neg, Real.norm_of_nonneg (p x).le]
  exact mul_le_mul (inv_anti₀ (mul_pos ha hm) (mul_le_mul_of_nonneg_left (h x) ha.le)) (hK x) (norm_nonneg _) (inv_nonneg.2 (mul_pos ha hm).le)

lemma flux_good {L : Law} {F P : Ω → Vec} (hF : GoodV F) (mP : Measurable P) (f : ∀ x, L.Fits (F x) (P x)) : GoodV P := by
  obtain ⟨_, K, hK⟩ := hF
  exact ⟨mP, L.D0 + 1 + L.eps * K, fun x => (f x).norm.trans (disp_le L (norm_nonneg _) (hK x))⟩

theorem v2 : V2 := by
  intro Ω _ S L G a nu N N' Y Y' F F' P P' ha hm mP mP' f f' s s' g g' en
  obtain ⟨m, hm, low⟩ := hm
  have gF := slope_good ha hm (fun x => (low x).1) s
  have gF' := slope_good ha hm (fun x => (low x).2) s'
  have gP := flux_good gF mP f
  have gP' := flux_good gF' mP' f'
  let J : Ω → ℝ := fun x => ⟪P x - P' x, (N : Ω → ℝ) x • F x - (N' : Ω → ℝ) x • F' x⟫
  have gJ : Good J := (gP.sub gP').inner ((GoodV.smul (S.good N) gF).sub (GoodV.smul (S.good N') gF'))
  have pt : ∀ x, 0 ≤ J x ∧ (J x = 0 → F x = F' x) := fun x => by
    have sz := same_size (f x) (f' x) (en x)
    rcases eq_or_ne (F x) 0 with z | z
    · have z' : F' x = 0 := by rw [← norm_eq_zero, ← sz, z, norm_zero]
      have e : J x = 0 := by simp only [J, z, z', smul_zero, sub_zero, inner_zero_right]
      exact ⟨e.ge, fun _ => z.trans z'.symm⟩
    · have z' : F' x ≠ 0 := by rw [← norm_ne_zero_iff, ← sz]; exact norm_ne_zero_iff.2 z
      have p : P x = (L.disp ‖F x‖ / ‖F x‖) • F x := (f x).resolve_left (fun h => z h.1) |>.2
      have p' : P' x = (L.disp ‖F x‖ / ‖F x‖) • F' x := by rw [sz]; exact (f' x).resolve_left (fun h => z' h.1) |>.2
      have c : 0 < L.disp ‖F x‖ / ‖F x‖ := div_pos (disp_pos L (norm_nonneg _)) (norm_pos_iff.2 z)
      have k : 0 < (N : Ω → ℝ) x + (N' : Ω → ℝ) x := by have := (low x).1; have := (low x).2; linarith
      have e : J x = L.disp ‖F x‖ / ‖F x‖ * (((N : Ω → ℝ) x + (N' : Ω → ℝ) x) / 2) * ‖F x - F' x‖ ^ 2 := by
        simp only [J]
        rw [p, p', ← smul_sub, real_inner_smul_left, inner_sub_right, inner_sub_left, inner_sub_left, real_inner_smul_right, real_inner_smul_right, real_inner_smul_right, real_inner_smul_right,
          real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq, real_inner_comm (F x) (F' x), norm_sub_sq_real, ← sz]; ring
      have q : 0 < L.disp ‖F x‖ / ‖F x‖ * (((N : Ω → ℝ) x + (N' : Ω → ℝ) x) / 2) := mul_pos c (by linarith)
      rw [e]
      refine ⟨mul_nonneg q.le (sq_nonneg _), fun h => ?_⟩
      rcases mul_eq_zero.1 h with h | h
      · exact absurd h q.ne'
      · exact sub_eq_zero.1 (norm_eq_zero.1 (pow_eq_zero_iff two_ne_zero |>.1 h))
  have z : ∫ x, J x ∂S.vol = 0 := by
    have gd := S.goodg (Y - Y')
    have i := integral_sub (gP.inner gd).int (gP'.inner gd |>.int (μ := S.vol))
    rw [g, g', sub_self] at i
    have e : ∀ x, ⟪P x, S.grad (Y - Y') x⟫ - ⟪P' x, S.grad (Y - Y') x⟫ = -a * J x := fun x => by
      rw [← inner_sub_left, S.grad_sub, s, s', show -(a * (N : Ω → ℝ) x) • F x - -(a * (N' : Ω → ℝ) x) • F' x = -a • ((N : Ω → ℝ) x • F x - (N' : Ω → ℝ) x • F' x) by module, real_inner_smul_right]
    simp only [e] at i
    rw [integral_const_mul] at i
    exact (mul_eq_zero.1 i).resolve_left (neg_ne_zero.2 ha.ne')
  rw [integral_eq_zero_iff_of_nonneg (fun x => (pt x).1) gJ.int] at z
  exact z.mono fun x hx => (pt x).2 hx

lemma deep_num {eps k G2 H J : ℝ} (he : 0 < eps) (hk : 0 ≤ k) (hG : 0 ≤ G2) (hH : 0 ≤ H) (h1 : J ^ 2 ≤ H * G2) (h2 : G2 + eps * H ≤ k * |J|) (h3 : k < 2 * √eps) : G2 = 0 := by
  have j : |J| ≤ √H * √G2 := by
    rw [← Real.sqrt_mul hH]; exact Real.abs_le_sqrt h1
  set p := √G2
  set r := √H
  have p0 : 0 ≤ p := Real.sqrt_nonneg _
  have r0 : 0 ≤ r := Real.sqrt_nonneg _
  have p2 : p ^ 2 = G2 := Real.sq_sqrt hG
  have r2 : r ^ 2 = H := Real.sq_sqrt hH
  have e2 : √eps ^ 2 = eps := Real.sq_sqrt he.le
  have a : p ^ 2 + √eps ^ 2 * r ^ 2 ≤ k * (r * p) := by rw [p2, r2, e2]; exact h2.trans (mul_le_mul_of_nonneg_left j hk)
  have rp := mul_nonneg r0 p0
  have b : (2 * √eps - k) * (r * p) ≤ 0 := by nlinarith [sq_nonneg (p - √eps * r)]
  have c : r * p = 0 := le_antisymm (by by_contra c; push Not at c; have := mul_pos (sub_pos.2 h3) c; linarith) rp
  rw [c, mul_zero] at a
  rw [← p2]; have := mul_nonneg (sq_nonneg √eps) (sq_nonneg r); exact le_antisymm (by linarith) (sq_nonneg _)

theorem v3 : V3 := by
  intro Ω _ S L G a nu b X Z ha hnu hb hm hmean hen hth
  have same := v2 Ω S L G a nu X.N Z.N X.Y Z.Y X.F Z.F X.P Z.P ha hm X.mP Z.mP X.fits Z.fits X.slope Z.slope X.gauss Z.gauss hen
  obtain ⟨m, hm, low⟩ := hm
  have gF := X.goodF ha hm fun x => (low x).1
  have gF' := Z.goodF ha hm fun x => (low x).2
  let n : S.Fn := X.N - Z.N
  let h : S.Fn := X.Y - Z.Y
  have nx : ∀ x, (n : Ω → ℝ) x = (X.N : Ω → ℝ) x - (Z.N : Ω → ℝ) x := fun x => rfl
  have hx : ∀ x, (h : Ω → ℝ) x = (X.Y : Ω → ℝ) x - (Z.Y : Ω → ℝ) x := fun x => rfl
  have gn := S.good n
  have gh := S.good h
  have gdn := S.goodg n
  have gdh := S.goodg h
  have mean : ∫ x, (n : Ω → ℝ) x ∂S.vol = 0 := by simp only [nx]; rw [integral_sub (S.good X.N).int (S.good Z.N).int, hmean, sub_self]
  set G2 := ∫ x, ‖S.grad n x‖ ^ 2 ∂S.vol with hG2
  set H := ∫ x, ‖S.grad h x‖ ^ 2 ∂S.vol with hH
  set J := ∫ x, (h : Ω → ℝ) x * (n : Ω → ℝ) x ∂S.vol with hJ
  have G20 : 0 ≤ G2 := integral_nonneg fun x => sq_nonneg _
  have H0 : 0 ≤ H := integral_nonneg fun x => sq_nonneg _
  have an : 0 ≤ a * nu := mul_nonneg ha.le hnu
  have sl : ∀ᵐ x ∂S.vol, S.grad h x = -(a * (n : Ω → ℝ) x) • X.F x := same.mono fun x e => by
    rw [show S.grad h x = S.grad X.Y x - S.grad Z.Y x from S.grad_sub _ _ x, X.slope, Z.slope, ← e, nx]; module
  have k : G2 + L.eps * H ≤ 3 * (a * nu) * |J| := by
    have u := X.clock n
    have u' := Z.clock n
    rw [mean, mul_zero] at u u'
    have t : ∀ {N Y w : Ω → ℝ}, Good N → Good Y → Good w → Integrable (fun x => (G.w x * N x + 2 * a ^ 2 * N x * w x + b * (a * nu) * Y x) * (n : Ω → ℝ) x) S.vol := fun gN gY gw => by
      have := ((gN.mul gn).int_mul G.iw).add ((((((Good.const (2 * a ^ 2)).mul gN).mul gw).add ((Good.const (b * (a * nu))).mul gY)).mul gn).int)
      refine this.congr (ae_of_all _ fun x => ?_)
      simp only [Pi.add_apply]; ring
    have t1 := t (S.good X.N) (S.good X.Y) (X.good_wt gF)
    have t2 := t (S.good Z.N) (S.good Z.Y) (Z.good_wt gF')
    have v := integral_sub t2 t1
    have v2 := integral_sub ((S.goodg X.N).inner gdn |>.int (μ := S.vol)) ((S.goodg Z.N).inner gdn |>.int)
    have k : ∀ x, ⟪S.grad X.N x, S.grad n x⟫ - ⟪S.grad Z.N x, S.grad n x⟫ = ‖S.grad n x‖ ^ 2 := fun x => by
      rw [← inner_sub_left, ← real_inner_self_eq_norm_sq, show S.grad n x = S.grad X.N x - S.grad Z.N x from S.grad_sub _ _ x]
    simp only [k] at v2
    have m1 := integral_mono_ae (t2.sub t1) (((Good.const (-L.eps)).mul gdh.norm.sq).add ((Good.const (-(b * (a * nu)))).mul (gh.mul gn))).int (by
      filter_upwards [same, sl] with x e1 e2
      have q := sq_nonneg ((n : Ω → ℝ) x)
      have r1 : ‖S.grad h x‖ ^ 2 = a ^ 2 * (n : Ω → ℝ) x ^ 2 * ‖X.F x‖ ^ 2 := by rw [e2, norm_smul, norm_neg, mul_pow, Real.norm_eq_abs, sq_abs]; ring
      have r2 := mul_le_mul_of_nonneg_left (wt_low L (norm_nonneg (X.F x))) (show 0 ≤ a ^ 2 * (n : Ω → ℝ) x ^ 2 by positivity)
      have r3 : 0 ≤ G.w x * (n : Ω → ℝ) x ^ 2 := mul_nonneg (G.hw x) q
      show (G.w x * (Z.N : Ω → ℝ) x + 2 * a ^ 2 * (Z.N : Ω → ℝ) x * L.wt ‖Z.F x‖ + b * (a * nu) * (Z.Y : Ω → ℝ) x) * (n : Ω → ℝ) x
          - (G.w x * (X.N : Ω → ℝ) x + 2 * a ^ 2 * (X.N : Ω → ℝ) x * L.wt ‖X.F x‖ + b * (a * nu) * (X.Y : Ω → ℝ) x) * (n : Ω → ℝ) x
          ≤ -L.eps * ‖S.grad h x‖ ^ 2 + -(b * (a * nu)) * ((h : Ω → ℝ) x * (n : Ω → ℝ) x)
      rw [← e1, r1]
      have r4 : (G.w x * (Z.N : Ω → ℝ) x + 2 * a ^ 2 * (Z.N : Ω → ℝ) x * L.wt ‖X.F x‖ + b * (a * nu) * (Z.Y : Ω → ℝ) x) * (n : Ω → ℝ) x
          - (G.w x * (X.N : Ω → ℝ) x + 2 * a ^ 2 * (X.N : Ω → ℝ) x * L.wt ‖X.F x‖ + b * (a * nu) * (X.Y : Ω → ℝ) x) * (n : Ω → ℝ) x
          = -(G.w x * (n : Ω → ℝ) x ^ 2) - a ^ 2 * (n : Ω → ℝ) x ^ 2 * (2 * L.wt ‖X.F x‖) - b * (a * nu) * ((h : Ω → ℝ) x * (n : Ω → ℝ) x) := by rw [hx, nx]; ring
      rw [r4]; linarith)
    have m2 : ∫ x, (-L.eps * ‖S.grad h x‖ ^ 2 + -(b * (a * nu)) * ((h : Ω → ℝ) x * (n : Ω → ℝ) x)) ∂S.vol = -L.eps * H + -(b * (a * nu)) * J := by
      rw [integral_add ((Good.const _).mul gdh.norm.sq).int ((Good.const _).mul (gh.mul gn)).int, integral_const_mul, integral_const_mul]
    have m3 : -(b * (a * nu)) * J ≤ 3 * (a * nu) * |J| := by
      calc _ ≤ |-(b * (a * nu)) * J| := le_abs_self _
        _ = |b| * (a * nu) * |J| := by rw [abs_mul, abs_neg, abs_mul, abs_of_nonneg an]
        _ ≤ _ := by gcongr
    have m4 : G2 ≤ -L.eps * H + -(b * (a * nu)) * J := by
      rw [← m2]
      refine le_trans (le_of_eq ?_) m1
      calc G2 = (∫ x, ⟪S.grad X.N x, S.grad n x⟫ ∂S.vol) - ∫ x, ⟪S.grad Z.N x, S.grad n x⟫ ∂S.vol := v2
        _ = _ := by linarith
        _ = _ := v.symm
    linarith
  -- against the size of the slice
  have p : J ^ 2 ≤ (S.C ^ 2) ^ 2 * (H * G2) := by
    calc J ^ 2 ≤ S.C ^ 2 * H * ∫ x, (n : Ω → ℝ) x ^ 2 ∂S.vol := S.pair h n mean
      _ ≤ S.C ^ 2 * H * (S.C ^ 2 * G2) := mul_le_mul_of_nonneg_left (S.poinc n mean) (by positivity)
      _ = _ := by ring
  have z : G2 = 0 := by
    have h1 : |J| ≤ S.C ^ 2 * √(H * G2) := by
      refine abs_le_of_sq_le_sq (p.trans (le_of_eq ?_)) (by positivity)
      rw [mul_pow, Real.sq_sqrt (mul_nonneg H0 G20)]
    refine deep_num (eps := L.eps) (k := 3 * (a * nu * S.C ^ 2)) (J := √(H * G2)) L.he (by positivity) G20 H0 (by rw [Real.sq_sqrt (mul_nonneg H0 G20)]) (k.trans ?_) hth
    rw [abs_of_nonneg (Real.sqrt_nonneg _)]
    calc 3 * (a * nu) * |J| ≤ 3 * (a * nu) * (S.C ^ 2 * √(H * G2)) := by gcongr
      _ = _ := by ring
  have n0 := S.nil mean (by rw [← hG2, z])
  have f1 : ∀ᵐ x ∂S.vol, (X.N : Ω → ℝ) x = (Z.N : Ω → ℝ) x := n0.mono fun x hx => by rw [nx] at hx; linarith
  refine ⟨f1, same, ?_, ?_⟩
  · filter_upwards [f1, same] with x h1 h2
    rw [X.slope, Z.slope, h1, h2]
  · filter_upwards [same] with x h2 h3
    have p := (X.fits x).resolve_left fun h => h3 h.1
    have q := (Z.fits x).resolve_left fun h => h3 (h2.trans h.1)
    rw [p.2, q.2, h2]

theorem v4 : V4 := by
  intro L O q he hO hq h
  have s : 547 / 10000 < √L.eps := by rw [he]; exact Real.lt_sqrt_of_sq_lt (by norm_num)
  have pi := Real.pi_gt_d4
  have p2 : (98690 / 10000 : ℝ) < Real.pi ^ 2 := by nlinarith
  have e : 3 * (3 / 2 * O * (q / (2 * Real.pi)) ^ 2) = 9 / 8 * (O * q ^ 2) / Real.pi ^ 2 := by field_simp; ring
  have b : O * q ^ 2 ≤ 957 / 1000 := by
    rcases h with ⟨h1, h2⟩ | ⟨h1, h2⟩
    · have := pow_le_pow_left₀ hq h2 2
      calc _ ≤ 85 / 100 * 1 ^ 2 := mul_le_mul h1 this (sq_nonneg _) (by norm_num)
        _ ≤ _ := by norm_num
    · have := pow_le_pow_left₀ hq h2 2
      calc _ ≤ 265 / 1000 * (19 / 10) ^ 2 := mul_le_mul h1 this (sq_nonneg _) (by norm_num)
        _ ≤ _ := by norm_num
  rw [e, div_lt_iff₀ (by positivity)]; nlinarith

theorem h1 : ¬ H1 := by
  intro h
  obtain ⟨Z, hN, hY, hF, hP⟩ := u2 ℝ ring law1 void 1 0 0 2 (flat 0 (by simp)) two_pos
  have n1 : ∀ x, ((flat 0 (by simp)).N : ℝ → ℝ) x = 1 := fun x => rfl
  have := h ℝ ring law1 void 1 0 0 (flat 0 (by simp)) Z one_pos le_rfl (by simp) ⟨1, one_pos, fun x => by rw [hN, n1]; norm_num⟩ (fun x => by rw [hF, hP])
    (by simp [law1])
  obtain ⟨x, hx⟩ := ring_ex this
  rw [hN, n1] at hx; norm_num at hx

end OWH15
