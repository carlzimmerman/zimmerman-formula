import OWH15_Statement
/-! OWH15, proofs, part 2: sums over a slice; the push for each halo (U7). Information only; adopts nothing; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open MeasureTheory Set
open scoped RealInnerProductSpace
namespace OWH15

variable {Ω : Type} [MeasurableSpace Ω]

/-- bounded and measurable -/
def Good (f : Ω → ℝ) : Prop := Measurable f ∧ ∃ K, ∀ x, |f x| ≤ K
def GoodV (F : Ω → Vec) : Prop := Measurable F ∧ ∃ K, ∀ x, ‖F x‖ ≤ K

namespace Good
variable {f g : Ω → ℝ}
lemma const (c : ℝ) : Good fun _ : Ω => c := ⟨measurable_const, |c|, fun _ => le_rfl⟩
lemma add (hf : Good f) (hg : Good g) : Good fun x => f x + g x := by
  obtain ⟨m, K, h⟩ := hf; obtain ⟨m', K', h'⟩ := hg
  exact ⟨m.add m', K + K', fun x => (abs_add_le _ _).trans (add_le_add (h x) (h' x))⟩
lemma mul (hf : Good f) (hg : Good g) : Good fun x => f x * g x := by
  obtain ⟨m, K, h⟩ := hf; obtain ⟨m', K', h'⟩ := hg
  exact ⟨m.mul m', K * K', fun x => by rw [abs_mul]; exact mul_le_mul (h x) (h' x) (abs_nonneg _) ((abs_nonneg _).trans (h x))⟩
lemma neg (hf : Good f) : Good fun x => -f x := by
  obtain ⟨m, K, h⟩ := hf; exact ⟨m.neg, K, fun x => by rw [abs_neg]; exact h x⟩
lemma sub (hf : Good f) (hg : Good g) : Good fun x => f x - g x := by simpa only [sub_eq_add_neg] using hf.add hg.neg
lemma sq (hf : Good f) : Good fun x => f x ^ 2 := by simpa only [pow_two] using hf.mul hf
lemma abs (hf : Good f) : Good fun x => |f x| := by
  obtain ⟨m, K, h⟩ := hf; exact ⟨m.abs, K, fun x => by rw [abs_abs]; exact h x⟩
lemma max (hf : Good f) (hg : Good g) : Good fun x => max (f x) (g x) := by
  obtain ⟨m, K, h⟩ := hf; obtain ⟨m', K', h'⟩ := hg
  exact ⟨m.max m', Max.max K K', fun x => abs_max_le_max_abs_abs.trans (max_le_max (h x) (h' x))⟩
lemma int {μ : Measure Ω} [IsFiniteMeasure μ] (hf : Good f) : Integrable f μ := by
  obtain ⟨m, K, h⟩ := hf; exact Integrable.of_bound m.aestronglyMeasurable K (ae_of_all _ h)
lemma int_mul {μ : Measure Ω} {w : Ω → ℝ} (hw : Integrable w μ) (hf : Good f) : Integrable (fun x => w x * f x) μ := by
  obtain ⟨m, K, h⟩ := hf; exact hw.mul_bdd m.aestronglyMeasurable (ae_of_all _ h)
end Good

namespace GoodV
variable {F G : Ω → Vec} {f : Ω → ℝ}
lemma norm (hF : GoodV F) : Good fun x => ‖F x‖ := by
  obtain ⟨m, K, h⟩ := hF; exact ⟨m.norm, K, fun x => by rw [abs_norm]; exact h x⟩
lemma add (hF : GoodV F) (hG : GoodV G) : GoodV fun x => F x + G x := by
  obtain ⟨m, K, h⟩ := hF; obtain ⟨m', K', h'⟩ := hG
  exact ⟨m.add m', K + K', fun x => (norm_add_le _ _).trans (add_le_add (h x) (h' x))⟩
lemma smul (hf : Good f) (hF : GoodV F) : GoodV fun x => f x • F x := by
  obtain ⟨m, K, h⟩ := hf; obtain ⟨m', K', h'⟩ := hF
  exact ⟨m.smul m', K * K', fun x => by rw [norm_smul]; exact mul_le_mul (h x) (h' x) (norm_nonneg _) ((abs_nonneg _).trans (h x))⟩
lemma sub (hF : GoodV F) (hG : GoodV G) : GoodV fun x => F x - G x := by
  obtain ⟨m, K, h⟩ := hF; obtain ⟨m', K', h'⟩ := hG
  exact ⟨m.sub m', K + K', fun x => (norm_sub_le _ _).trans (add_le_add (h x) (h' x))⟩
lemma inner (hF : GoodV F) (hG : GoodV G) : Good fun x => ⟪F x, G x⟫ := by
  obtain ⟨m, K, h⟩ := hF; obtain ⟨m', K', h'⟩ := hG
  exact ⟨m.inner m', K * K', fun x => (abs_real_inner_le_norm _ _).trans (mul_le_mul (h x) (h' x) (norm_nonneg _) ((norm_nonneg _).trans (h x)))⟩
end GoodV

/-- Cauchy and Schwarz, without a root -/
lemma cs {μ : Measure Ω} [IsFiniteMeasure μ] {f g h : Ω → ℝ} (hf : Good f) (hg : Good g) (hh : Good h) (f0 : ∀ x, 0 ≤ f x) (g0 : ∀ x, 0 ≤ g x)
    (H : ∀ x, h x ^ 2 ≤ f x * g x) : (∫ x, h x ∂μ) ^ 2 ≤ (∫ x, f x ∂μ) * ∫ x, g x ∂μ := by
  have := discrim_le_zero (a := ∫ x, f x ∂μ) (b := 2 * ∫ x, h x ∂μ) (c := ∫ x, g x ∂μ) fun t => by
    have e : (∫ x, f x ∂μ) * (t * t) + 2 * (∫ x, h x ∂μ) * t + ∫ x, g x ∂μ = ∫ x, (f x * (t * t) + h x * (2 * t) + g x) ∂μ := by
      rw [integral_add ((hf.mul (.const _)).add (hh.mul (.const _))).int hg.int, integral_add (hf.mul (.const _)).int (hh.mul (.const _)).int, integral_mul_const, integral_mul_const]; ring
    rw [e]
    refine integral_nonneg fun x => ?_
    show 0 ≤ f x * (t * t) + h x * (2 * t) + g x
    rcases eq_or_lt_of_le (f0 x) with z | z
    · have : h x = 0 := by have := H x; rw [← z, zero_mul] at this; exact pow_eq_zero_iff two_ne_zero |>.1 (le_antisymm this (sq_nonneg _))
      rw [← z, this]; simpa using g0 x
    · refine le_of_mul_le_mul_left ?_ z
      nlinarith [sq_nonneg (f x * t + h x), H x]
  rw [discrim] at this; nlinarith

instance (S : Slice Ω) : IsFiniteMeasure S.vol := S.fin

namespace Slice
variable (S : Slice Ω)
lemma good (f : S.Fn) : Good (f : Ω → ℝ) := ⟨S.meas f, S.bdd f⟩
lemma goodg (f : S.Fn) : GoodV (S.grad f) := ⟨S.gmeas f, S.gbdd f⟩
lemma grad_one (x : Ω) : S.grad 1 x = 0 := by
  have := S.leib 1 1 x
  rw [mul_one] at this
  have h : ((1 : S.Fn) : Ω → ℝ) x = 1 := rfl
  rw [h, one_smul] at this; simpa using this
lemma grad_const (c : ℝ) (x : Ω) : S.grad (algebraMap ℝ S.Fn c) x = 0 := by
  rw [Algebra.algebraMap_eq_smul_one, map_smul, Pi.smul_apply, S.grad_one, smul_zero]
lemma grad_sub (f g : S.Fn) (x : Ω) : S.grad (f - g) x = S.grad f x - S.grad g x := by rw [map_sub]; rfl
lemma grad_shift (f : S.Fn) (c : ℝ) (x : Ω) : S.grad (f - algebraMap ℝ S.Fn c) x = S.grad f x := by rw [S.grad_sub, S.grad_const, sub_zero]

/-- no slope and no mean: nothing -/
lemma nil {n : S.Fn} (h0 : ∫ x, (n : Ω → ℝ) x ∂S.vol = 0) (h : ∫ x, ‖S.grad n x‖ ^ 2 ∂S.vol ≤ 0) : ∀ᵐ x ∂S.vol, (n : Ω → ℝ) x = 0 := by
  have a := S.poinc n h0
  have b : ∫ x, (n : Ω → ℝ) x ^ 2 ∂S.vol = 0 := le_antisymm (a.trans (mul_nonpos_of_nonneg_of_nonpos (sq_nonneg _) h)) (integral_nonneg fun x => sq_nonneg _)
  rw [integral_eq_zero_iff_of_nonneg (fun x => sq_nonneg _) (S.good n).sq.int] at b
  filter_upwards [b] with x hx
  exact pow_eq_zero_iff two_ne_zero |>.1 hx

/-- against something without a mean only the slope counts -/
lemma pair (f n : S.Fn) (h0 : ∫ x, (n : Ω → ℝ) x ∂S.vol = 0) :
    (∫ x, (f : Ω → ℝ) x * (n : Ω → ℝ) x ∂S.vol) ^ 2 ≤ S.C ^ 2 * (∫ x, ‖S.grad f x‖ ^ 2 ∂S.vol) * ∫ x, (n : Ω → ℝ) x ^ 2 ∂S.vol := by
  by_cases hv : S.vol = 0
  · simp [hv]
  have v : 0 < S.vol.real univ := by
    rw [Measure.real, ENNReal.toReal_pos_iff]
    exact ⟨pos_iff_ne_zero.2 (Measure.measure_univ_ne_zero.2 hv), measure_lt_top _ _⟩
  set c := (∫ x, (f : Ω → ℝ) x ∂S.vol) / S.vol.real univ
  let g : S.Fn := f - algebraMap ℝ S.Fn c
  have gx : ∀ x, (g : Ω → ℝ) x = (f : Ω → ℝ) x - c := fun x => rfl
  have g0 : ∫ x, (g : Ω → ℝ) x ∂S.vol = 0 := by
    simp only [gx]
    rw [integral_sub (S.good f).int (Good.const c).int, integral_const, smul_eq_mul]; simp only [c]; field_simp; ring
  have e : ∫ x, (f : Ω → ℝ) x * (n : Ω → ℝ) x ∂S.vol = ∫ x, (g : Ω → ℝ) x * (n : Ω → ℝ) x ∂S.vol := by
    have : ∀ x, (g : Ω → ℝ) x * (n : Ω → ℝ) x = (f : Ω → ℝ) x * (n : Ω → ℝ) x - c * (n : Ω → ℝ) x := fun x => by rw [gx]; ring
    simp only [this]
    rw [integral_sub ((S.good f).mul (S.good n)).int ((Good.const c).mul (S.good n)).int, integral_const_mul, h0]; ring
  have p := S.poinc g g0
  have q : ∀ x, S.grad g x = S.grad f x := fun x => S.grad_shift f c x
  simp only [q] at p
  rw [e]
  have r := cs (μ := S.vol) (S.good g).sq (S.good n).sq ((S.good g).mul (S.good n)) (fun x => sq_nonneg _) (fun x => sq_nonneg _) (fun x => by rw [mul_pow])
  exact r.trans (mul_le_mul_of_nonneg_right p (integral_nonneg fun x => sq_nonneg _))
end Slice

/-! ### U7: a push for each halo -/

theorem u7 : U7 := by
  intro Ω _ S w q B n b q0 B0 N N' Y Y' kap kap' hw iw iq hq mB hB hq0 hB0 hn hb X X' hm ht
  have gB : GoodV B := ⟨mB, B0, hB⟩
  let d : S.Fn := N - N'
  let e : S.Fn := Y - Y'
  have dx : ∀ x, (d : Ω → ℝ) x = (N : Ω → ℝ) x - (N' : Ω → ℝ) x := fun x => rfl
  have ex : ∀ x, (e : Ω → ℝ) x = (Y : Ω → ℝ) x - (Y' : Ω → ℝ) x := fun x => rfl
  have d0 : ∫ x, (d : Ω → ℝ) x ∂S.vol = 0 := by
    simp only [dx]; rw [integral_sub (S.good N).int (S.good N').int, hm, sub_self]
  have gd := S.good d
  have ge := S.good e
  have gdd := S.goodg d
  have gde := S.goodg e
  set n2 := ∫ x, (d : Ω → ℝ) x ^ 2 ∂S.vol with hn2
  set G2 := ∫ x, ‖S.grad d x‖ ^ 2 ∂S.vol with hG2
  set H := ∫ x, ‖S.grad e x‖ ^ 2 ∂S.vol with hH
  have n20 : 0 ≤ n2 := integral_nonneg fun x => sq_nonneg _
  have G20 : 0 ≤ G2 := integral_nonneg fun x => sq_nonneg _
  have H0 : 0 ≤ H := integral_nonneg fun x => sq_nonneg _
  have po : n2 ≤ S.C ^ 2 * G2 := S.poinc d d0
  -- the potential follows the clock
  have a1 : H = ∫ x, -((d : Ω → ℝ) x * ⟪B x, S.grad e x⟫) ∂S.vol := by
    have u := X.1 e
    have u' := X'.1 e
    have i1 := ((S.goodg Y).add (GoodV.smul (S.good N) gB)).inner gde |>.int (μ := S.vol)
    have i2 := ((S.goodg Y').add (GoodV.smul (S.good N') gB)).inner gde |>.int (μ := S.vol)
    have v := integral_sub i1 i2
    rw [u, u', sub_zero] at v
    have j1 := gde.norm.sq.int (μ := S.vol)
    have j2 := (gd.mul (gB.inner gde)).int (μ := S.vol)
    have k : ∀ x, ⟪S.grad Y x + (N : Ω → ℝ) x • B x, S.grad e x⟫ - ⟪S.grad Y' x + (N' : Ω → ℝ) x • B x, S.grad e x⟫ = ‖S.grad e x‖ ^ 2 + (d : Ω → ℝ) x * ⟪B x, S.grad e x⟫ := fun x => by
      rw [← inner_sub_left, ← real_inner_self_eq_norm_sq, ← real_inner_smul_left, ← inner_add_left]
      congr 1; rw [show S.grad e x = S.grad Y x - S.grad Y' x from S.grad_sub Y Y' x, dx, sub_smul]; abel
    simp only [k] at v
    rw [integral_add j1 j2] at v
    rw [integral_neg]; linarith
  have a2 : H ^ 2 ≤ B0 ^ 2 * n2 * H := by
    have r := cs (μ := S.vol) ((Good.const (B0 ^ 2)).mul gd.sq) gde.norm.sq (gd.mul (gB.inner gde)).neg (fun x => by positivity) (fun x => sq_nonneg _) fun x => by
      have h1 := abs_real_inner_le_norm (B x) (S.grad e x)
      have h2 : |⟪B x, S.grad e x⟫| ≤ B0 * ‖S.grad e x‖ := h1.trans (mul_le_mul_of_nonneg_right (hB x) (norm_nonneg _))
      have h3 : ⟪B x, S.grad e x⟫ ^ 2 ≤ (B0 * ‖S.grad e x‖) ^ 2 := sq_le_sq' (abs_le.1 h2).1 (abs_le.1 h2).2
      have h4 := mul_le_mul_of_nonneg_left h3 (sq_nonneg ((d : Ω → ℝ) x))
      nlinarith
    rw [← a1, integral_const_mul] at r; exact r
  have a3 : H ≤ B0 ^ 2 * n2 := by
    rcases eq_or_lt_of_le H0 with z | z
    · rw [← z]; positivity
    · exact le_of_mul_le_mul_right (by rw [← pow_two]; exact a2) z
  have a4 : |∫ x, (e : Ω → ℝ) x * (d : Ω → ℝ) x ∂S.vol| ≤ S.C * B0 * n2 := by
    refine abs_le_of_sq_le_sq ((S.pair e d d0).trans ?_) (mul_nonneg (mul_nonneg S.hC hB0) n20)
    calc S.C ^ 2 * H * n2 ≤ S.C ^ 2 * (B0 ^ 2 * n2) * n2 := by gcongr
      _ = _ := by ring
  -- the clock
  have c1 : G2 ≤ q0 * n2 + 3 * n * (S.C * B0 * n2) := by
    have u := X.2 d
    have u' := X'.2 d
    rw [d0, mul_zero] at u u'
    have wq := iw.add iq
    have t : ∀ (N Y : S.Fn), Integrable (fun x => ((w x + q x) * (N : Ω → ℝ) x + b * n * (Y : Ω → ℝ) x) * (d : Ω → ℝ) x) S.vol := fun N Y => by
      have := (((S.good N).mul gd).int_mul wq).add (((Good.const (b * n)).mul (S.good Y)).mul gd).int
      refine this.congr (ae_of_all _ fun x => ?_)
      simp only [Pi.add_apply]; ring
    have v := integral_sub (t N Y) (t N' Y')
    have v2 := integral_sub ((S.goodg N).inner gdd |>.int (μ := S.vol)) ((S.goodg N').inner gdd |>.int)
    have k : ∀ x, ⟪S.grad N x, S.grad d x⟫ - ⟪S.grad N' x, S.grad d x⟫ = ‖S.grad d x‖ ^ 2 := fun x => by
      rw [← inner_sub_left, ← real_inner_self_eq_norm_sq, show S.grad d x = S.grad N x - S.grad N' x from S.grad_sub N N' x]
    simp only [k] at v2
    have k' : G2 = -∫ x, (((w x + q x) * (N : Ω → ℝ) x + b * n * (Y : Ω → ℝ) x) * (d : Ω → ℝ) x - ((w x + q x) * (N' : Ω → ℝ) x + b * n * (Y' : Ω → ℝ) x) * (d : Ω → ℝ) x) ∂S.vol := by
      rw [v]; linarith
    rw [k', ← integral_neg]
    have m1 : ∫ x, -(((w x + q x) * (N : Ω → ℝ) x + b * n * (Y : Ω → ℝ) x) * (d : Ω → ℝ) x - ((w x + q x) * (N' : Ω → ℝ) x + b * n * (Y' : Ω → ℝ) x) * (d : Ω → ℝ) x) ∂S.vol
        ≤ ∫ x, (q0 * (d : Ω → ℝ) x ^ 2 + -(b * n) * ((e : Ω → ℝ) x * (d : Ω → ℝ) x)) ∂S.vol := by
      refine integral_mono ((t N Y).sub (t N' Y')).neg (((Good.const q0).mul gd.sq).add ((Good.const _).mul (ge.mul gd))).int fun x => ?_
      have := mul_nonneg (show 0 ≤ w x + q x + q0 by linarith [hw x, hq x]) (sq_nonneg ((d : Ω → ℝ) x))
      simp only [ex]; rw [dx] at *; nlinarith
    refine m1.trans ?_
    rw [integral_add ((Good.const q0).mul gd.sq).int ((Good.const _).mul (ge.mul gd)).int, integral_const_mul, integral_const_mul]
    have : -(b * n) * (∫ x, (e : Ω → ℝ) x * (d : Ω → ℝ) x ∂S.vol) ≤ 3 * n * (S.C * B0 * n2) := by
      calc _ ≤ |-(b * n) * (∫ x, (e : Ω → ℝ) x * (d : Ω → ℝ) x ∂S.vol)| := le_abs_self _
        _ = |b| * n * |∫ x, (e : Ω → ℝ) x * (d : Ω → ℝ) x ∂S.vol| := by rw [abs_mul, abs_neg, abs_mul, abs_of_nonneg hn]
        _ ≤ 3 * n * (S.C * B0 * n2) := by gcongr
    linarith
  have c2 : G2 ≤ (q0 + 3 * n * B0 * S.C) * S.C ^ 2 * G2 := by
    have p : 0 ≤ q0 + 3 * n * B0 * S.C := by have := S.hC; positivity
    calc G2 ≤ (q0 + 3 * n * B0 * S.C) * n2 := by linarith
      _ ≤ (q0 + 3 * n * B0 * S.C) * (S.C ^ 2 * G2) := mul_le_mul_of_nonneg_left po p
      _ = _ := by ring
  have c3 : G2 ≤ 0 := by
    by_contra c; push Not at c
    have := mul_lt_mul_of_pos_right ht c; linarith
  have n0 := S.nil d0 c3
  refine ⟨n0.mono fun x hx => by rw [dx] at hx; linarith, ?_⟩
  have h0 : H = 0 := by
    have : n2 ≤ 0 := po.trans (mul_nonpos_of_nonneg_of_nonpos (sq_nonneg _) c3)
    exact le_antisymm (a3.trans (mul_nonpos_of_nonneg_of_nonpos (sq_nonneg _) this)) H0
  rw [hH, integral_eq_zero_iff_of_nonneg (fun x => sq_nonneg _) gde.norm.sq.int] at h0
  filter_upwards [h0] with x hx
  have : S.grad e x = 0 := norm_eq_zero.1 (pow_eq_zero_iff two_ne_zero |>.1 hx)
  rw [show S.grad e x = S.grad Y x - S.grad Y' x from S.grad_sub Y Y' x] at this
  exact sub_eq_zero.1 this

end OWH15
