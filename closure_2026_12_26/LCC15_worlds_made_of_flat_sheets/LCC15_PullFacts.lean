import LCC15_PullFacts1
/-! The pull along a flux that goes up or down only: how it and its energy move with flux and threshold.
All of it comes from two facts: gs p = S p - S (-p) with S the pull of LCC1, and the energy Ws p = W p + W (-p) has the slope gs. -/
open MeasureTheory Set
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
open LCC9 (door)

namespace Aux
/-- the push's numbers with the threshold d -/
def at_ (c : Par) {d : ℝ} (hd : 0 < d) : Par := { c with D0 := d, h0 := hd }

lemma gs_eq (c : Par) {d : ℝ} (hd : 0 < d) (p : ℝ) : gs c d p = (at_ c hd).slope p - (at_ c hd).slope (-p) := rfl

lemma slope_neg0 (c : Par) {p : ℝ} (hp : p ≤ 0) : c.slope p = 0 := LCC9.slope_under c (hp.trans (LCC9.door_pos c).le)

lemma gs_up (c : Par) {d : ℝ} (hd : 0 < d) {p : ℝ} (hp : 0 ≤ p) : gs c d p = (at_ c hd).slope p := by
  rw [gs_eq c hd, slope_neg0 _ (neg_nonpos.2 hp), sub_zero]

lemma gs_dn (c : Par) {d : ℝ} (hd : 0 < d) {p : ℝ} (hp : p ≤ 0) : gs c d p = -(at_ c hd).slope (-p) := by
  rw [gs_eq c hd, slope_neg0 _ hp, zero_sub]

lemma Ws_eq (c : Par) {d : ℝ} (hd : 0 < d) (p : ℝ) : Ws c d p = (at_ c hd).W p + (at_ c hd).W (-p) := by
  have z : ∀ {x : ℝ}, x ≤ 0 → (at_ c hd).W x = 0 := fun h => LCC9.W_flat _ (h.trans (LCC9.door_pos _).le)
  change (at_ c hd).W |p| = _
  rcases le_total 0 p with h | h
  · rw [abs_of_nonneg h, z (neg_nonpos.2 h), add_zero]
  · rw [abs_of_nonpos h, z h, zero_add]

/-- the pull is the energy's slope -/
lemma Ws_der (c : Par) {d : ℝ} (hd : 0 < d) (p : ℝ) : HasDerivAt (Ws c d) (gs c d p) p := by
  rw [show Ws c d = fun p => (at_ c hd).W p + (at_ c hd).W (-p) from funext (Ws_eq c hd), gs_eq c hd]
  have h := ((at_ c hd).W_deriv (-p)).comp p (hasDerivAt_neg p)
  exact (((at_ c hd).W_deriv p).add h).congr_deriv (by ring)

/-- a function that falls towards q from both sides is lowest there -/
lemma lowest {F F' : ℝ → ℝ} (h : ∀ s, HasDerivAt F (F' s) s) {q : ℝ} (h1 : ∀ s, q ≤ s → 0 ≤ F' s) (h2 : ∀ s, s ≤ q → F' s ≤ 0) (z : ℝ) : F q ≤ F z := by
  have C : Continuous F := continuous_iff_continuousAt.2 fun s => (h s).continuousAt
  rcases le_total q z with l | l
  · refine monotoneOn_of_deriv_nonneg (convex_Ici q) C.continuousOn (fun s _ => (h s).differentiableAt.differentiableWithinAt) (fun s hs => ?_) self_mem_Ici l l
    rw [(h s).deriv]; exact h1 s (interior_subset hs)
  · refine antitoneOn_of_deriv_nonpos (convex_Iic q) C.continuousOn (fun s _ => (h s).differentiableAt.differentiableWithinAt) (fun s hs => ?_) l self_mem_Iic l
    rw [(h s).deriv]; rw [interior_Iic] at hs; exact h2 s (le_of_lt hs)

/-- how far the push moves with the threshold alone -/
lemma gs_thr (c : Par) {d d' : ℝ} (hd : 0 < d) (hd' : 0 < d') (p : ℝ) : |gs c d' p - gs c d p| ≤ c.a0 / c.eps * |d' - d| := by
  have key : ∀ x : ℝ, |c.a0 * push d' c.eps x - c.a0 * push d c.eps x| ≤ c.a0 / c.eps * |d' - d| := fun x => by
    have n := push_near c.he hd hd' x x
    rw [sub_self, abs_zero, add_zero] at n
    rw [← mul_sub, abs_mul, abs_of_pos c.ha, div_mul_eq_mul_div, mul_div_assoc]
    exact mul_le_mul_of_nonneg_left n c.ha.le
  rcases le_total 0 p with h | h
  · rw [gs_up c hd h, gs_up c hd' h]; exact key _
  · rw [gs_dn c hd h, gs_dn c hd' h, neg_sub_neg, abs_sub_comm]; exact key _

/-- a flux larger by the change of the threshold gives at least the same push -/
lemma push_shift {eps d d' D D' : ℝ} (he : 0 < eps) (hd : 0 < d) (hd' : 0 < d') (h : |d' - d| ≤ D' - D) : push d eps D ≤ push d' eps D' := by
  obtain ⟨_, _, a3⟩ := push_spec hd he D
  obtain ⟨b1, b2, b3⟩ := push_spec hd' he D'
  have l := le_abs_self (d' - d)
  generalize push d eps D = x at *; generalize push d' eps D' = y at *
  by_contra bad
  push Not at bad
  have e := a3 (b1.trans_lt bad)
  have pos := mul_pos he (sub_pos.2 bad)
  have gap := flux_gap (D0 := d) (eps := eps) b1 bad.le
  rcases b1.eq_or_lt with z | z
  · have := b2 z.symm
    have : d + eps * y ≤ flux d eps y := by unfold flux; linarith [le_max_left d (y / (1 + y))]
    rw [← z] at this gap pos; linarith
  · have f := b3 z
    have : max d' (y / (1 + y)) ≤ max d (y / (1 + y)) + |d' - d| :=
      max_le (by linarith [le_max_left d (y / (1 + y))]) (by linarith [le_max_right d (y / (1 + y)), abs_nonneg (d' - d)])
    unfold flux at *; linarith
end Aux
open Aux

variable (c : Par) {d d' : ℝ} (hd : 0 < d) (hd' : 0 < d') (p q : ℝ)
theorem gs_zero : gs c d 0 = 0 := by simp [gs]
theorem gs_neg : gs c d (-p) = -gs c d p := by simp only [gs, neg_neg]; ring
include hd
theorem gs_abs : |gs c d p| = c.a0 * push d c.eps (4 * Real.pi * c.G * |p| / c.a0) := by
  change _ = (at_ c hd).slope |p|
  rcases le_total 0 p with h | h
  · rw [gs_up c hd h, abs_of_nonneg h, abs_of_nonneg ((at_ c hd).slope_nonneg _)]
  · rw [gs_dn c hd h, abs_of_nonpos h, abs_neg, abs_of_nonneg ((at_ c hd).slope_nonneg _)]
omit hd in
theorem gs_law (w : Law) (m : ℝ) : (w.par m).slope |p| = |gs w.c (w.thr m) p| := (gs_abs w.c (w.pos m) p).symm
theorem gs_mul : gs c d p * p = |gs c d p| * |p| := by
  rw [← abs_mul, abs_of_nonneg]
  rcases le_total 0 p with h | h
  · rw [gs_up c hd h]; exact mul_nonneg ((at_ c hd).slope_nonneg _) h
  · rw [gs_dn c hd h]; exact mul_nonneg_of_nonpos_of_nonpos (neg_nonpos.2 ((at_ c hd).slope_nonneg _)) h
theorem gs_mono : Monotone (gs c d) := fun p q h => by
  rw [gs_eq c hd, gs_eq c hd]
  linarith [(at_ c hd).slope_mono h, (at_ c hd).slope_mono (neg_le_neg h)]

/-- at one threshold the pull rises at most this fast -/
private lemma gs_rise {p q : ℝ} (h : p ≤ q) : gs c d q - gs c d p ≤ 4 * Real.pi * c.G / c.eps * (q - p) := by
  have s : ∀ {x y : ℝ}, x ≤ y → (at_ c hd).slope y - (at_ c hd).slope x ≤ 4 * Real.pi * c.G / c.eps * (y - x) := fun h => ((at_ c hd).slope_step h).2
  rcases le_total 0 p with a | a
  · rw [gs_up c hd a, gs_up c hd (a.trans h)]; exact s h
  rcases le_total q 0 with b | b
  · rw [gs_dn c hd a, gs_dn c hd b]; linarith [s (neg_le_neg h)]
  · have u := s b
    have v := s (neg_nonneg.2 a)
    rw [(at_ c hd).slope_zero] at u v
    rw [gs_dn c hd a, gs_up c hd b]; linarith
include hd' in
theorem gs_lip : |gs c d' q - gs c d p| ≤ (c.a0 * |d' - d| + 4 * Real.pi * c.G * |q - p|) / c.eps := by
  have a := gs_thr c hd hd' q
  have b : |gs c d q - gs c d p| ≤ 4 * Real.pi * c.G / c.eps * |q - p| := by
    rcases le_total p q with h | h
    · rw [abs_of_nonneg (sub_nonneg.2 (gs_mono c hd h)), abs_of_nonneg (sub_nonneg.2 h)]; exact gs_rise c hd h
    · rw [abs_sub_comm, abs_sub_comm q, abs_of_nonneg (sub_nonneg.2 (gs_mono c hd h)), abs_of_nonneg (sub_nonneg.2 h)]; exact gs_rise c hd h
  have t := abs_sub_le (gs c d' q) (gs c d q) (gs c d p)
  rw [add_div, mul_div_right_comm, mul_div_right_comm]; linarith
theorem gs_cont : Continuous (gs c d) := by
  have := (at_ c hd).slope_cont
  exact this.sub (this.comp continuous_neg)
theorem gs_steep {p q : ℝ} (h : p ≤ q) (h0 : 0 < gs c d q) : min (gs c d q) (4 * Real.pi * c.G / (1 + c.eps) * (q - p)) ≤ gs c d q - gs c d p := by
  have _ := h0 -- not needed by the proof
  rcases le_or_gt (gs c d p) 0 with a | a
  · exact (min_le_left _ _).trans (by linarith)
  · have p0 : 0 ≤ p := by
      by_contra n
      have := gs_mono c hd (not_le.1 n).le
      rw [gs_zero] at this; linarith
    refine (min_le_right _ _).trans ?_
    rw [gs_up c hd p0] at a ⊢; rw [gs_up c hd (p0.trans h)]
    refine LCC9.steep (at_ c hd) ?_ h
    by_contra n
    exact a.ne' (LCC9.slope_under _ (not_le.1 n).le)
theorem gs_steep' {p q : ℝ} (h : p ≤ q) (h0 : gs c d p < 0) : min (-gs c d p) (4 * Real.pi * c.G / (1 + c.eps) * (q - p)) ≤ gs c d q - gs c d p := by
  have := gs_steep c hd (neg_le_neg h) (by rw [gs_neg]; linarith)
  rw [gs_neg, gs_neg, show -p - -q = q - p by ring] at this
  linarith
include hd' in
theorem gs_shift {p q : ℝ} (h : c.a0 * |d' - d| ≤ 4 * Real.pi * c.G * (q - p)) : gs c d p ≤ gs c d' q := by
  have e : |d' - d| ≤ 4 * Real.pi * c.G * q / c.a0 - 4 * Real.pi * c.G * p / c.a0 := by
    rw [← sub_div, le_div_iff₀ c.ha]; linarith
  have e' : |d - d'| ≤ 4 * Real.pi * c.G * -p / c.a0 - 4 * Real.pi * c.G * -q / c.a0 := by
    rw [← sub_div, le_div_iff₀ c.ha, abs_sub_comm]; linarith
  have a := mul_le_mul_of_nonneg_left (push_shift c.he hd hd' e) c.ha.le
  have b := mul_le_mul_of_nonneg_left (push_shift c.he hd' hd e') c.ha.le
  unfold gs; linarith
theorem Ws_cont : Continuous (Ws c d) := continuous_iff_continuousAt.2 fun p => (Ws_der c hd p).continuousAt

/-- the energy lies above its tangents -/
private lemma tangent : gs c d p * (q - p) ≤ Ws c d q - Ws c d p := by
  have := lowest (F := fun s => Ws c d s - gs c d p * s) (F' := fun s => gs c d s - gs c d p) (q := p)
    (fun s => ((Ws_der c hd s).sub ((hasDerivAt_id s).const_mul (gs c d p))).congr_deriv (by simp))
    (fun s h => sub_nonneg.2 (gs_mono c hd h)) (fun s h => sub_nonpos.2 (gs_mono c hd h)) q
  linarith
/-- and below its tangents with a bowl added -/
private lemma bowl_up : Ws c d q - Ws c d p ≤ gs c d p * (q - p) + 4 * Real.pi * c.G / c.eps / 2 * (q - p) ^ 2 := by
  have := lowest (F := fun s => gs c d p * s + 4 * Real.pi * c.G / c.eps / 2 * (s - p) ^ 2 - Ws c d s) (F' := fun s => gs c d p + 4 * Real.pi * c.G / c.eps * (s - p) - gs c d s) (q := p)
    (fun s => ((((hasDerivAt_id s).const_mul (gs c d p)).add ((((hasDerivAt_id s).sub_const p).pow 2).const_mul (4 * Real.pi * c.G / c.eps / 2))).sub (Ws_der c hd s)).congr_deriv (by simp; ring))
    (fun s h => by linarith [gs_rise c hd h]) (fun s h => by linarith [gs_rise c hd h]) q
  simp only [sub_self] at this
  linarith
theorem Ws_convex : c.eps / (8 * Real.pi * c.G) * (gs c d q - gs c d p) ^ 2 ≤ Ws c d q - Ws c d p - gs c d p * (q - p) := by
  have hG := c.hG
  have he := c.he
  have hpi := Real.pi_pos
  have a := bowl_up c hd q (q - c.eps / (4 * Real.pi * c.G) * (gs c d q - gs c d p))
  have b := tangent c hd p (q - c.eps / (4 * Real.pi * c.G) * (gs c d q - gs c d p))
  generalize Ws c d (q - c.eps / (4 * Real.pi * c.G) * (gs c d q - gs c d p)) = z at *
  generalize gs c d q = x at *; generalize gs c d p = y at *
  have e : 4 * Real.pi * c.G / c.eps / 2 * (q - c.eps / (4 * Real.pi * c.G) * (x - y) - q) ^ 2 = c.eps / (8 * Real.pi * c.G) * (x - y) ^ 2 := by field_simp; ring
  have e2 : c.eps / (4 * Real.pi * c.G) = 2 * (c.eps / (8 * Real.pi * c.G)) := by field_simp; ring
  rw [e] at a; rw [e2] at a b
  linarith
include hd' in
theorem Ws_thr : |Ws c d' p - Ws c d p| ≤ c.a0 / c.eps * |d' - d| * |p| := by
  have := convex_univ.norm_image_sub_le_of_norm_hasDerivWithin_le (f := fun s => Ws c d' s - Ws c d s) (f' := fun s => gs c d' s - gs c d s) (C := c.a0 / c.eps * |d' - d|)
    (fun s _ => ((Ws_der c hd' s).sub (Ws_der c hd s)).hasDerivWithinAt) (fun s _ => gs_thr c hd hd' s) (mem_univ 0) (mem_univ p)
  simpa [Ws, Wr] using this

/-- the energy is at most this share of the pull squared -/
private lemma Ws_sq : Ws c d p ≤ (1 + c.eps) / (4 * Real.pi * c.G) * |gs c d p| ^ 2 := by
  have hG := c.hG
  have he := c.he
  have hpi := Real.pi_pos
  have r := LCC9.door_pos (at_ c hd)
  have e : |gs c d p| = (at_ c hd).slope |p| := gs_abs c hd p
  change (at_ c hd).W |p| ≤ _
  rw [e]
  rcases le_total |p| (door (at_ c hd)) with h | h
  · rw [LCC9.W_flat _ h]; positivity
  · have s := LCC9.steep (at_ c hd) le_rfl h
    have t := tangent c hd |p| (door (at_ c hd))
    have w0 : Ws c d (door (at_ c hd)) = 0 := by
      change (at_ c hd).W |door (at_ c hd)| = 0
      rw [abs_of_pos r]; exact LCC9.W_flat _ le_rfl
    have w1 : Ws c d |p| = (at_ c hd).W |p| := by change (at_ c hd).W |(|p|)| = _; rw [abs_abs]
    rw [w0, w1, gs_up c hd (abs_nonneg p)] at t
    rw [LCC9.slope_door, sub_zero] at s
    have n := (at_ c hd).slope_nonneg |p|
    generalize (at_ c hd).slope |p| = x at *
    have s' : |p| - door (at_ c hd) ≤ (1 + c.eps) / (4 * Real.pi * c.G) * x := by
      have := mul_le_mul_of_nonneg_left s (show 0 ≤ (1 + c.eps) / (4 * Real.pi * c.G) by positivity)
      refine le_trans (le_of_eq ?_) this
      change _ = (1 + c.eps) / (4 * Real.pi * c.G) * (4 * Real.pi * c.G / (1 + c.eps) * _)
      field_simp
    have := mul_le_mul_of_nonneg_left s' n
    linarith
/-- one side of Ws_by -/
private lemma Ws_up {p q : ℝ} (h : p ≤ q) : Ws c d q - Ws c d p ≤ (1 + c.eps) / (4 * Real.pi * c.G) * (|gs c d p| + |gs c d q|) * (gs c d q - gs c d p) := by
  have hG := c.hG
  have he := c.he
  have hpi := Real.pi_pos
  have C : 0 < (1 + c.eps) / (4 * Real.pi * c.G) := by positivity
  have t := tangent c hd q p
  have m := sub_nonneg.2 (gs_mono c hd h)
  have r := sub_nonneg.2 h
  have A := abs_nonneg (gs c d p)
  rcases le_or_gt (gs c d q) 0 with a | a
  · have : 0 ≤ (1 + c.eps) / (4 * Real.pi * c.G) * (|gs c d p| + |gs c d q|) * (gs c d q - gs c d p) := by positivity
    linarith [mul_nonneg (neg_nonneg.2 a) r]
  rw [abs_of_pos a]
  rcases min_le_iff.1 (gs_steep c hd h a) with s | s
  · have w0 : 0 ≤ Ws c d p := LCC9.W_nonneg (at_ c hd) _
    have w1 := Ws_sq c hd q
    rw [abs_of_pos a] at w1
    have : gs c d q ^ 2 ≤ (|gs c d p| + gs c d q) * (gs c d q - gs c d p) := by rw [pow_two]; exact mul_le_mul (by linarith) s a.le (by linarith)
    have := mul_le_mul_of_nonneg_left this C.le
    linarith
  · have s' : q - p ≤ (1 + c.eps) / (4 * Real.pi * c.G) * (gs c d q - gs c d p) := by
      refine le_trans (le_of_eq ?_) (mul_le_mul_of_nonneg_left s C.le)
      field_simp
    have u := mul_le_mul_of_nonneg_left s' a.le
    have v := mul_nonneg (mul_nonneg C.le A) m
    linarith
omit hd in
private lemma Ws_neg : Ws c d (-p) = Ws c d p := by unfold Ws; rw [abs_neg]
private lemma Ws_both {p q : ℝ} (h : p ≤ q) : |Ws c d q - Ws c d p| ≤ (1 + c.eps) / (4 * Real.pi * c.G) * (|gs c d p| + |gs c d q|) * |gs c d q - gs c d p| := by
  have a := Ws_up c hd h
  have b := Ws_up c hd (neg_le_neg h)
  rw [Ws_neg, Ws_neg, gs_neg, gs_neg, abs_neg, abs_neg] at b
  rw [abs_of_nonneg (sub_nonneg.2 (gs_mono c hd h)), abs_le]
  constructor <;> linarith
theorem Ws_by : |Ws c d q - Ws c d p| ≤ (1 + c.eps) / (4 * Real.pi * c.G) * (|gs c d p| + |gs c d q|) * |gs c d q - gs c d p| := by
  rcases le_total p q with h | h
  · exact Ws_both c hd h
  · rw [abs_sub_comm, abs_sub_comm (gs c d q), add_comm |gs c d p|]; exact Ws_both c hd h
theorem Hs_nonneg : 0 ≤ Hs c d p := by
  have := tangent c hd p 0
  have z : Ws c d 0 = 0 := by simp [Ws, Wr]
  unfold Hs; linarith
include hd' in
theorem Hs_by : |Hs c d' q - Hs c d p| ≤ (|p| + |q|) * (|gs c d' q - gs c d p| + 3 * c.a0 / c.eps * |d' - d|) := by
  have a1 := tangent c hd p q
  have a2 := tangent c hd q p
  have g1 := gs_thr c hd hd' q
  have w1 := Ws_thr c hd hd' q
  have t : |gs c d q - gs c d p| ≤ |gs c d' q - gs c d p| + c.a0 / c.eps * |d' - d| := by
    have := abs_sub_le (gs c d q) (gs c d' q) (gs c d p); rw [abs_sub_comm (gs c d q) (gs c d' q)] at this; linarith
  have K0 : 0 ≤ c.a0 / c.eps * |d' - d| := (abs_nonneg _).trans g1
  have e : 3 * c.a0 / c.eps * |d' - d| = 3 * (c.a0 / c.eps * |d' - d|) := by ring
  have s : |Hs c d q - Hs c d p| ≤ (|p| + |q|) * |gs c d q - gs c d p| := by
    have u := abs_mul (gs c d q - gs c d p) q ▸ le_abs_self ((gs c d q - gs c d p) * q)
    have v := abs_mul (gs c d q - gs c d p) p ▸ neg_abs_le ((gs c d q - gs c d p) * p)
    have m1 := mul_nonneg (abs_nonneg (gs c d q - gs c d p)) (abs_nonneg p)
    have m2 := mul_nonneg (abs_nonneg (gs c d q - gs c d p)) (abs_nonneg q)
    unfold Hs; rw [abs_le]; constructor <;> linarith
  have r : |Hs c d' q - Hs c d q| ≤ 2 * (c.a0 / c.eps * |d' - d|) * |q| := by
    have u : |(gs c d' q - gs c d q) * q| ≤ c.a0 / c.eps * |d' - d| * |q| := by rw [abs_mul]; exact mul_le_mul_of_nonneg_right g1 (abs_nonneg q)
    rw [abs_le] at u w1
    unfold Hs; rw [abs_le]; constructor <;> linarith [u.1, u.2, w1.1, w1.2]
  have f := abs_sub_le (Hs c d' q) (Hs c d q) (Hs c d p)
  have P := abs_nonneg p
  have Q := abs_nonneg q
  have x := mul_le_mul_of_nonneg_left t (add_nonneg P Q)
  have y := mul_nonneg K0 P
  rw [e]; linarith
theorem p_by : 4 * Real.pi * c.G * |p| ≤ c.a0 * d + (1 + c.eps) * |gs c d p| := by
  have ha := c.ha
  obtain ⟨x0, x1, x2⟩ := push_spec hd c.he (4 * Real.pi * c.G * |p| / c.a0)
  rw [gs_abs c hd]
  have e : 4 * Real.pi * c.G * |p| = c.a0 * (4 * Real.pi * c.G * |p| / c.a0) := by field_simp
  have k : 4 * Real.pi * c.G * |p| / c.a0 ≤ d + (1 + c.eps) * push d c.eps (4 * Real.pi * c.G * |p| / c.a0) := by
    generalize push d c.eps (4 * Real.pi * c.G * |p| / c.a0) = x at *
    rcases x0.eq_or_lt with z | z
    · have := x1 z.symm; rw [← z]; linarith
    · have a : x / (1 + x) ≤ x := div_le_self x0 (by linarith)
      have b : max d (x / (1 + x)) ≤ d + x := max_le (by linarith) (by linarith)
      rw [x2 z, flux]; linarith
  have := mul_le_mul_of_nonneg_left k ha.le
  linarith
theorem Ts_der : HasDerivAt (fun x => Ws c x p) (Ts c d p) d := (Ts_has c hd p).differentiableAt.hasDerivAt

/-- the slope in the threshold by the pull -/
private lemma Ts_eq : Ts c d p = -(c.a0 ^ 2 / (4 * Real.pi * c.G) * cut d (|gs c d p| / c.a0)) := by
  have ha := c.ha.ne'
  have hG := c.hG.ne'
  have hpi := Real.pi_ne_zero
  have e : |gs c d p| / c.a0 = push d c.eps (c.k * |p|) := by
    rw [gs_abs c hd, mul_div_cancel_left₀ _ ha, Par.k, div_mul_eq_mul_div]
  have f : c.a0 / c.k = c.a0 ^ 2 / (4 * Real.pi * c.G) := by unfold Par.k; field_simp
  rw [e, ← f]; exact (Ts_has c hd p).deriv
theorem Ts_le : |Ts c d p| ≤ c.a0 / (4 * Real.pi * c.G) * |gs c d p| := by
  have ha := c.ha
  have hG := c.hG
  have hpi := Real.pi_pos
  obtain ⟨a, b, _⟩ := cut_spec hd (div_nonneg (abs_nonneg (gs c d p)) ha.le)
  have C : 0 ≤ c.a0 ^ 2 / (4 * Real.pi * c.G) := by positivity
  rw [Ts_eq c hd, abs_neg, abs_of_nonneg (mul_nonneg C a)]
  refine (mul_le_mul_of_nonneg_left b C).trans (le_of_eq ?_)
  field_simp
include hd' in
theorem Ts_by : |Ts c d' q - Ts c d p| ≤ c.a0 ^ 2 / (4 * Real.pi * c.G) * (1 + |gs c d p| / c.a0) * (1 + |gs c d' q| / c.a0) * (|d' - d| + |gs c d' q - gs c d p| / c.a0) := by
  have ha := c.ha
  have hG := c.hG
  have hpi := Real.pi_pos
  have C : 0 ≤ c.a0 ^ 2 / (4 * Real.pi * c.G) := by positivity
  have x0 := div_nonneg (abs_nonneg (gs c d p)) ha.le
  have y0 := div_nonneg (abs_nonneg (gs c d' q)) ha.le
  have n := cut_near (d := d) (d' := d') x0 y0
  have s : |(|gs c d' q| / c.a0 - |gs c d p| / c.a0)| ≤ |gs c d' q - gs c d p| / c.a0 := by
    rw [← sub_div, abs_div, abs_of_pos ha]; exact div_le_div_of_nonneg_right (abs_abs_sub_abs_le_abs_sub _ _) ha.le
  have n' := n.trans (mul_le_mul_of_nonneg_left (add_le_add_right s |d' - d|) (by positivity))
  rw [Ts_eq c hd, Ts_eq c hd', neg_sub_neg, ← mul_sub, abs_mul, abs_of_nonneg C, abs_sub_comm]
  refine (mul_le_mul_of_nonneg_left n' C).trans (le_of_eq (by ring))
end LCC15
