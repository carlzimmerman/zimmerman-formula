import LCC23_Statement
import LCC23_Fit
import LCC22_Lone
/-! THE WORLD MEETS EVERY LINE OF `Galaxy`. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC23
open LCC1 LCC3 LCC21 LCC22
open LCC2 hiding far
open LCC13 hiding far
open LCC19 (Acts)
/-! ### by size -/
section
variable {d e c1 c3 : ℝ} {Zc Zh : ℝ → ℝ} {t2 : ℝ} (n : Nums e d)
include n
lemma Op_gt {L u Z : ℝ} (f : Fine d e L u Z) : d < Op e Z := by
  have Z0 := f.Z0
  have a : d ≤ Z / (1 + Z) := by rw [le_div_iff₀ (by linarith)]; exact f.law
  have := mul_pos n.e0 Z0; unfold Op; linarith
lemma Z_lo {L u Z : ℝ} (f : Fine d e L u Z) : d / (1 - d) ≤ Z := by rw [div_le_iff₀ (d_1 n)]; linarith [f.law]
variable (h : Parts d e c1 c3 Zc Zh t2)
include h
omit n in
lemma q_gap {t : ℝ} (h1 : c1 < t) (h2 : t < t2) : wq d e c1 c3 Zc Zh t2 t = 0 := by unfold wq; rw [ite_eq_right (not_le.2 h1), ite_eq_left h2]
omit n in
lemma q_out {t : ℝ} (h3 : c3 < t) : wq d e c1 c3 Zc Zh t2 t = 0 := by
  unfold wq; rw [ite_eq_right (not_le.2 (h.c12.trans (h.t23.trans h3))), ite_eq_right (not_lt.2 (h.t23.trans h3).le), ite_eq_right (not_le.2 h3)]
omit n in
lemma q_halo {t : ℝ} (h2 : t2 ≤ t) (h3 : t ≤ c3) : wq d e c1 c3 Zc Zh t2 t = qz d e 1 (kept t2 c3 t) (Zh t) ∧ wp d e c1 c3 Zc Zh t2 t = wq d e c1 c3 Zc Zh t2 t := by
  have q := h.c12.trans_le h2
  exact ⟨by unfold wq; rw [ite_eq_right (not_le.2 q), ite_eq_right (not_lt.2 h2), ite_eq_left h3], by unfold wp; rw [ite_eq_right (not_le.2 q), one_mul]⟩
omit n h in
lemma q_core {t : ℝ} (h1 : t ≤ c1) : wq d e c1 c3 Zc Zh t2 t = qz d e 2 (kept 0 c1 t) (Zc t) ∧ wp d e c1 c3 Zc Zh t2 t = 2 * wq d e c1 c3 Zc Zh t2 t :=
  ⟨ite_eq_left h1, by unfold wp; rw [ite_eq_left h1]⟩
lemma in_gap {t : ℝ} (h1 : c1 < t) (h2 : t ≤ t2) : Zh t2 ≤ wZ d e c1 c3 Zc Zh t2 t ∧ Op e (Zh t2) ≤ wO e c1 c3 Zc Zh t2 t := by
  have t0 := h.E.c0.trans h1
  have a : Op e (Zh t2) ≤ wO e c1 c3 Zc Zh t2 t := by
    rw [(val2 n h h1 h2).2.2, ← h.O2]; exact div_le_div_of_nonneg_left (V1 n h).P0.le (pow_pos t0 2) (pow_le_pow_left₀ t0.le h2 2)
  exact ⟨by have := push_mono n a; rwa [goh n h] at this, a⟩
lemma strong_t {t : ℝ} (h3 : t ≤ c3) : d / (1 - d) ≤ wZ d e c1 c3 Zc Zh t2 t := by
  rcases le_or_gt t c1 with q | q
  · rw [(val1 n h q).2.2.2]; exact Z_lo n (h.Fc t)
  rcases le_or_gt t t2 with r | r
  · exact (Z_lo n (Fh2 h)).trans (in_gap n h q r).1
  · rw [(val3 n h r.le h3).2.2.2]; exact Z_lo n (h.Fh t)
lemma acts_t {t : ℝ} (t0 : 0 < t) : d < wO e c1 c3 Zc Zh t2 t ↔ t < T4 d e c3 Zh := by
  have T := T4_gt n h
  rcases le_or_gt t c3 with s | s
  · refine iff_of_true ?_ (s.trans_lt T)
    rcases le_or_gt t c1 with q | q
    · rw [(val1 n h q).2.2.1]; exact Op_gt n (h.Fc t)
    rcases le_or_gt t t2 with r | r
    · exact (Op_gt n (Fh2 h)).trans_le (in_gap n h q r).2
    · rw [(val3 n h r.le s).2.2.1]; exact Op_gt n (h.Fh t)
  · rw [(val4 n h s.le).2.2]
    exact ⟨fun q => by by_contra b; exact absurd (no_push n h (not_lt.1 b)) (not_le.2 q), fun q => yes_push n h t0 q⟩
lemma Pa_bd : 749 / 1000 * c1 ^ 2 ≤ Pa e c1 Zc ∧ Pa e c1 Zc ≤ 82 / 100 * c1 ^ 2 := by
  obtain ⟨a, -⟩ := O_bd n h.E; have b := Op_le n h.E.f.Z0.le h.E.f.Z3; have c := pow_pos h.E.c0 2
  unfold Pa; constructor <;> nlinarith
lemma law_t {t : ℝ} (ht : t ∈ Icc t2 c3) : |sg e 1 (Zh t) - Pa e c1 Zc / t ^ 2| ≤ 2 * t := by
  have t0 := (t20 h).trans_le ht.1; have tq := pow_pos t0 2
  have a := h.law t ht
  have b : t ^ 2 * sg e 1 (Zh t) - c1 ^ 2 * Op e (Zc c1) = t ^ 2 * (sg e 1 (Zh t) - Pa e c1 Zc / t ^ 2) := by unfold Pa; field_simp
  rw [b, abs_mul, abs_of_pos tq] at a
  exact le_of_mul_le_mul_left (by linarith) tq
/-- the fourth power of a circling body's speed -/
lemma flat_t {t : ℝ} (ht : t ∈ Icc t2 c3) : 19 / 20 * Pa e c1 Zc ≤ (t * (Zh t / 1) / Sz d e 1 (kept t2 c3 t) (Zh t)) ^ 2 ∧ (t * (Zh t / 1) / Sz d e 1 (kept t2 c3 t) (Zh t)) ^ 2 ≤ 6 / 5 * (Pa e c1 Zc * (1 + Zh t)) := by
  have t0 := (t20 h).trans_le ht.1; have tq := pow_pos t0 2; have d0 := n.d0
  have f := h.Fh t; have X0 := f.Z0; have l := f.law
  obtain ⟨s1, s2⟩ := S_bd n f
  have a := abs_le.1 (h.law t ht)
  obtain ⟨p1, p2⟩ := Pa_bd n h
  have b : (d * t) ^ 2 ≤ (4 / 5 * c1) ^ 2 := pow_le_pow_left₀ (by positivity) ((mul_le_mul_of_nonneg_left ht.2 d0.le).trans h.c31) 2
  have b1 := mul_le_mul_of_nonneg_left (ht.2.trans h.c3d) tq.le
  have g : (1 + Zh t) * (1 * sg e 1 (Zh t)) = (1 - 1 ^ 2 * e) * Zh t ^ 2 - (1 ^ 2 - (1 - 1 ^ 2 * e)) * Zh t := sg_eq one_pos X0.le
  have eX : 7 * (e * Zh t) ≤ sg e 1 (Zh t) := by
    refine le_of_mul_le_mul_left ?_ (by linarith : 0 < 1 + Zh t)
    have := mul_le_mul_of_nonneg_left l X0.le
    have := mul_nonneg (mul_nonneg X0.le (by linarith : 0 ≤ 1 + Zh t)) (sub_nonneg.2 n.ed)
    nlinarith
  rw [div_one, div_pow, mul_pow]
  change _ ≤ _ ∧ _ at a
  have P0 : c1 ^ 2 * Op e (Zc c1) = Pa e c1 Zc := rfl
  rw [P0] at a
  generalize Sz d e 1 (kept t2 c3 t) (Zh t) = S at *; generalize sg e 1 (Zh t) = s at *; generalize Pa e c1 Zc = P at *; generalize Zh t = X at *
  have small : 2 * t ^ 3 ≤ 175 / 10000 * P := by nlinarith
  have key : t ^ 2 * X ^ 2 = (1 + X) * (t ^ 2 * s + t ^ 2 * (e * X)) := by linear_combination (-(t ^ 2)) * g
  have eX' := mul_le_mul_of_nonneg_left eX tq.le
  have e0 : 0 ≤ t ^ 2 * (e * X) := mul_nonneg tq.le (mul_nonneg n.e0.le X0.le)
  have PP : 0 < P := by nlinarith [pow_pos h.E.c0 2]
  have S2 : 98 / 100 ≤ S ^ 2 := by nlinarith
  have S3 : S ^ 2 ≤ 1 := by nlinarith
  have Sp : 0 < S ^ 2 := by linarith
  constructor
  · rw [le_div_iff₀ Sp, key]
    have u : 9825 / 10000 * P ≤ t ^ 2 * s + t ^ 2 * (e * X) := by linarith [a.1]
    have v := mul_le_mul (by linarith : (1 : ℝ) ≤ 1 + X) u (by positivity) (by linarith)
    have := mul_le_mul_of_nonneg_left S3 (by positivity : 0 ≤ 19 / 20 * P); linarith
  · rw [div_le_iff₀ Sp, key]
    have u : t ^ 2 * s + t ^ 2 * (e * X) ≤ 1163 / 1000 * P := by linarith [a.2]
    have v := mul_le_mul_of_nonneg_left u (by linarith : 0 ≤ 1 + X)
    have := mul_le_mul_of_nonneg_left S2 (mul_nonneg PP.le (by linarith : 0 ≤ 1 + X)); nlinarith
end
/-! ### by distance -/
section
variable {w : Law} {mu0 : ℝ} {a : Dat} {K : Set ℝ} {dS dX dO : ℝ → ℝ} (H : Fit w mu0 a K dS dX dO)
include H
lemma area_t (r : ℝ) : area (a.ball w mu0) r = a.τ r / a.lam := by
  show r * a.B r = _
  have := tB H r; have l := H.l0.ne'; rw [eq_div_iff l]; linear_combination this
lemma at_R (t : ℝ) : a.τ (a.R t) = t := H.forth t
lemma le_R {r t : ℝ} : r ≤ a.R t ↔ a.τ r ≤ t := by rw [← H.mono.le_iff_le, at_R H]
lemma lt_R {r t : ℝ} : r < a.R t ↔ a.τ r < t := by rw [← H.mono.lt_iff_lt, at_R H]
lemma ge_R {r t : ℝ} : a.R t ≤ r ↔ t ≤ a.τ r := by rw [← H.mono.le_iff_le, at_R H]
lemma gt_R {r t : ℝ} : a.R t < r ↔ t < a.τ r := by rw [← H.mono.lt_iff_lt, at_R H]
lemma R_pos {t : ℝ} (t0 : 0 < t) : 0 < a.R t := (H.pos _).1 (by rw [at_R H]; exact t0)
lemma pull_push {r : ℝ} (hr : 0 < r) : (a.ball w mu0).pull r = a.x r / a.B r ∧ (a.ball w mu0).push r = a.z r / a.B r := by
  have N0 := (N_pos H r).ne'; have B0 := (B_pos H r).ne'
  have e : (fun s => a.N s * a.y s) = fun s => a.Y (a.τ s) := funext fun s => by have := (N_pos H s).ne'; unfold Dat.y; field_simp
  constructor
  · show deriv a.N r / (a.N r * a.B r) = _
    rw [(N_D H hr).deriv]; field_simp
  · show -deriv (fun s => a.N s * a.y s) r / (a.N r * a.B r) = _
    rw [e, (NY_D H hr).deriv]; field_simp
lemma pull_t {r : ℝ} (hr : 0 < r) : (a.ball w mu0).pull r = a.lam * a.X (a.τ r) ∧ (a.ball w mu0).push r = a.lam * a.Z (a.τ r) := by
  obtain ⟨p1, p2⟩ := pull_push H hr
  have B0 := (B_pos H r).ne'
  rw [p1, p2]; unfold Dat.x Dat.z; constructor <;> field_simp
lemma circ_t {r : ℝ} (hr : 0 < r) : circ (a.ball w mu0) r = √(a.τ r * a.X (a.τ r) / a.S (a.τ r)) := by
  have t0 := t_pos H hr; have N0 := (N_pos H r).ne'; have B0 := (B_pos H r).ne'; have b := tB H r
  show √(r * deriv a.N r / a.N r / (1 + r * deriv a.B r / a.B r)) = _
  have e1 : r * (a.N r * a.x r) / a.N r = a.τ r * a.X (a.τ r) := by
    rw [show r * (a.N r * a.x r) / a.N r = r * a.x r by field_simp]; unfold Dat.x; linear_combination a.X (a.τ r) * b
  have e2 : 1 + r * (-(a.B r * a.u r)) / a.B r = a.S (a.τ r) := by
    rw [show r * (-(a.B r * a.u r)) / a.B r = -(r * a.u r) by field_simp, H.prof.sS _ t0.le]; unfold Dat.u; linear_combination (-(a.s (a.τ r))) * b
  rw [(N_D H hr).deriv, (B_D H hr).deriv, e1, e2]
end
lemma alg1 {r b l g T S q : ℝ} (hl : l ≠ 0) (hg : g ≠ 0) (hT : T ≠ 0) (h : r * b = T) : 4 * Real.pi * r ^ 2 * (b ^ 3 * (S * (2 * q)) / (l * g * T) - b ^ 3 * (S * q) / (l * g * T)) = 4 * Real.pi * r * b ^ 2 * (S * q) / (l * g) := by
  subst h; have r0 := left_ne_zero_of_mul hT; have b0 := right_ne_zero_of_mul hT; field_simp; ring
lemma alg2 {r b l g T S q : ℝ} (hr : r ≠ 0) (h : r * b = T) : 4 * Real.pi / (l * g) * (T * q * (T * S / r)) = 4 * Real.pi * r * b ^ 2 * (S * q) / (l * g) := by
  subst h; field_simp
section
variable {w : Law} {mu0 c1 c3 : ℝ} {Zc Zh : ℝ → ℝ} {t2 : ℝ} {τ : ℝ → ℝ}
set_option hygiene false in
local notation "dd" => w.thr mu0
set_option hygiene false in
local notation "ee" => w.c.eps
set_option hygiene false in
local notation "aa" => wd4 (w.thr mu0) w.c.eps c1 c3 Zc Zh t2 w.c.a0 τ
set_option hygiene false in
local notation "TT4" => T4 (w.thr mu0) w.c.eps c3 Zh
variable (n : Nums w.c.eps (w.thr mu0)) (h : Parts (w.thr mu0) w.c.eps c1 c3 Zc Zh t2)
  (H : Fit w mu0 aa {c1, t2, c3} (deriv (wS dd ee c1 c3 Zc Zh t2)) (deriv (wX dd ee c1 c3 Zc Zh t2)) (deriv (wO ee c1 c3 Zc Zh t2)))
include n h H
lemma acts_w (e : Event) : Acts w ((aa).ball w mu0).story e ↔ 0 < far e ∧ far e < (aa).R TT4 := by
  have E := eqs H
  have g0 := gg_pos w; have a0 := w.c.ha; have T0 := w.pos mu0
  have dr : LCC9.door (w.par mu0) = w.c.a0 * w.thr mu0 / gg w := rfl
  show LCC9.door (w.par mu0) < len (((aa).ball w mu0).story.F.g e) (((aa).ball w mu0).P (far e) • out e) ↔ _
  rw [dr, story_g, len_round]
  rcases (far_nn e).eq_or_lt with z | z
  · have o : out e = 0 := by unfold out; rw [← z, inv_zero, zero_smul]
    rw [o, smul_zero]; simp only [PiLp.zero_apply]
    have p0 : 0 < w.c.a0 * w.thr mu0 / gg w := by positivity
    constructor
    · intro q; simp at q; exact absurd q (not_lt.2 p0.le)
    · intro q; exact absurd q.1 (by rw [← z]; exact lt_irrefl _)
  · have v : √(((aa).ball w mu0).B (far e) ^ 2 * ((((aa).ball w mu0).P (far e) • out e) 0 ^ 2 + (((aa).ball w mu0).P (far e) • out e) 1 ^ 2 + (((aa).ball w mu0).P (far e) • out e) 2 ^ 2)) = (aa).F w (far e) / (aa).B (far e) ^ 2 := by
      have := pz_val (o := out e) (E.pos (far e)).2 (E.F0 _ z) (out_sq z); rw [← E.P] at this; exact this
    have t0 := (H.pos (far e)).2 z
    have q : (aa).F w (far e) / (aa).B (far e) ^ 2 = w.c.a0 * wO ee c1 c3 Zc Zh t2 ((aa).τ (far e)) / gg w := by
      have := (B_pos H (far e)).ne'
      show w.c.a0 * (aa).B (far e) ^ 2 * wO ee c1 c3 Zc Zh t2 ((aa).τ (far e)) / gg w / (aa).B (far e) ^ 2 = _
      field_simp
    rw [v, q, div_lt_div_iff_of_pos_right g0, mul_lt_mul_iff_right₀ a0, acts_t n h t0]
    exact ⟨fun q => ⟨z, (lt_R H).2 q⟩, fun q => (lt_R H).1 q.2⟩
lemma GM : w.c.a0 * (w.c.G * (4 * Real.pi * Pa ee c1 Zc / (w.c.a0 * gg w))) = Pa ee c1 Zc := by
  have a0 := w.c.ha.ne'; have G0 := w.c.hG.ne'; have p := Real.pi_pos.ne'; unfold gg; field_simp
lemma middle_w : 4 * Real.pi * Pa ee c1 Zc / (w.c.a0 * gg w) = ∫ r in (0 : ℝ)..(aa).R c1, 4 * Real.pi * r ^ 2 * (((aa).ball w mu0).M r - ((aa).ball w mu0).m r) := by
  have a0 := w.c.ha; have g0 := gg_pos w
  have R0 : 0 < (aa).R c1 := R_pos H h.E.c0
  have z0 : (aa).τ 0 = 0 := by have := H.forth 0; rwa [show rho (aa).j (aa).C 0 = 0 by unfold rho; ring] at this
  obtain ⟨Q, hQ⟩ : ∃ Q : ℝ → ℝ, Q = fun t => qz dd ee 2 (kept 0 c1 t) (Zc t) := ⟨_, rfl⟩
  have cQ : Continuous Q := by rw [hQ]; exact qz_c n h.cZc h.Fc
  have cO : Continuous fun t => t ^ 2 * Op ee (Zc t) := (continuous_id.pow 2).mul (Oz_c h.cZc h.Fc)
  have cg : Continuous fun r => 4 * Real.pi * r * (w.c.a0 * (aa).B r) ^ 2 * ((aa).S ((aa).τ r) * Q ((aa).τ r)) / (w.c.a0 * gg w) :=
    (((continuous_const.mul continuous_id).mul ((continuous_const.mul (B_c H)).pow 2)).mul ((H.prof.cS.comp H.cτ).mul (cQ.comp H.cτ))).div_const _
  have e1 : ∀ r ∈ uIcc 0 ((aa).R c1), 4 * Real.pi * r ^ 2 * (((aa).ball w mu0).M r - ((aa).ball w mu0).m r) = 4 * Real.pi * r * (w.c.a0 * (aa).B r) ^ 2 * ((aa).S ((aa).τ r) * Q ((aa).τ r)) / (w.c.a0 * gg w) := fun r hr => by
    rw [uIcc_of_le R0.le] at hr
    rcases hr.1.eq_or_lt with q | q
    · rw [← q]; ring
    · have t1 := (le_R H).1 hr.2
      obtain ⟨q1, q2⟩ := q_core (d := dd) (e := ee) (c3 := c3) (Zc := Zc) (Zh := Zh) (t2 := t2) t1
      show 4 * Real.pi * r ^ 2 * ((w.c.a0 * (aa).B r) ^ 3 * ((aa).S ((aa).τ r) * wp dd ee c1 c3 Zc Zh t2 ((aa).τ r)) / (w.c.a0 * gg w * (aa).τ r) - (w.c.a0 * (aa).B r) ^ 3 * ((aa).S ((aa).τ r) * wq dd ee c1 c3 Zc Zh t2 ((aa).τ r)) / (w.c.a0 * gg w * (aa).τ r)) = _
      rw [q2, q1, hQ]; exact alg1 a0.ne' g0.ne' (t_pos H q).ne' (tB H r)
  have D : ∀ r ∈ Ioo 0 ((aa).R c1), HasDerivAt (fun r => 4 * Real.pi / (w.c.a0 * gg w) * ((aa).τ r ^ 2 * Op ee (Zc ((aa).τ r)))) (4 * Real.pi * r * (w.c.a0 * (aa).B r) ^ 2 * ((aa).S ((aa).τ r) * Q ((aa).τ r)) / (w.c.a0 * gg w)) r := fun r hr => by
    have tt : (aa).τ r ∈ Ioo 0 c1 := ⟨t_pos H hr.1, (lt_R H).1 hr.2⟩
    obtain ⟨-, -, O', -, -, D3, -, e2⟩ := slopes_m n h.Fc le_rfl tt (h.Dc _ tt)
    have d1 : HasDerivAt (fun t => t ^ 2 * Op ee (Zc t)) ((aa).τ r * Q ((aa).τ r)) ((aa).τ r) := by
      refine (((hasDerivAt_id ((aa).τ r)).fun_pow 2).fun_mul D3).congr_deriv ?_
      rw [hQ]; simp only [id_eq]; push_cast; linear_combination ((aa).τ r) * e2
    have d2 := (HasDerivAt.comp (h₂ := fun t => t ^ 2 * Op ee (Zc t)) r d1 (H.D r hr.1)).const_mul (4 * Real.pi / (w.c.a0 * gg w))
    exact d2.congr_deriv (alg2 hr.1.ne' (tB H r))
  have I := intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le R0.le ((continuous_const.mul (cO.comp H.cτ)).continuousOn) D (cg.intervalIntegrable _ _)
  rw [intervalIntegral.integral_congr e1, I]
  show _ = 4 * Real.pi / (w.c.a0 * gg w) * ((aa).τ ((aa).R c1) ^ 2 * Op ee (Zc ((aa).τ ((aa).R c1)))) - 4 * Real.pi / (w.c.a0 * gg w) * ((aa).τ 0 ^ 2 * Op ee (Zc ((aa).τ 0)))
  rw [at_R H, z0]; unfold Pa; ring
lemma alone_w : 0 < A4 dd ee c3 Zh / (2 * w.c.a0) ∧ ∀ r, (aa).R TT4 ≤ r → ((aa).ball w mu0).N r = (1 - A4 dd ee c3 Zh / (2 * w.c.a0) / (2 * r)) / (1 + A4 dd ee c3 Zh / (2 * w.c.a0) / (2 * r)) ∧
    ((aa).ball w mu0).B r = (1 + A4 dd ee c3 Zh / (2 * w.c.a0) / (2 * r)) ^ 2 ∧ ((aa).ball w mu0).y r = 0 := by
  have b := beyond n h w.c.ha
  refine ⟨mT_pos b, fun r hr => ?_⟩
  have e2 : (aa).R TT4 = rT (A4 dd ee c3 Zh) TT4 w.c.a0 := rho_T b
  rw [e2] at hr
  have r0 := (rT_pos b).trans_le hr
  have tt : (aa).τ r = tS w.c.a0 (A4 dd ee c3 Zh / (2 * w.c.a0)) r := by
    have := H.forth (tS w.c.a0 (A4 dd ee c3 Zh / (2 * w.c.a0)) r)
    rwa [show rho (aa).j (aa).C (tS w.c.a0 (A4 dd ee c3 Zh / (2 * w.c.a0)) r) = r from rho_out b hr] at this
  have g : TT4 ≤ (aa).τ r := by rw [tt]; exact tS_up b hr
  have T0 := T40 n h
  have g0 := T0.trans_le g
  have nS : (aa).n ((aa).τ r) = (aa).S ((aa).τ r) := by
    have D : ∀ x, TT4 ≤ x → HasDerivAt (fun x => (aa).n x / (aa).S x) 0 x := fun x hx => by
      have x0 := T0.trans_le hx
      have S0 := (H.prof.S0 x x0.le).ne'
      have q := (T4_gt n h).trans_le hx
      obtain ⟨S', X', O', D1, -, -, u1, -⟩ := w_slopes n h x0 (by simp only [mem_insert_iff, mem_singleton_iff, not_or]; exact ⟨((h.c12.trans h.t23).trans q).ne', (h.t23.trans q).ne', q.ne'⟩)
      have b1 : HasDerivAt (aa).S ((aa).X x) x := by
        refine HasDerivAt.congr_deriv (f := (aa).S) D1 ?_
        unfold wp at u1; rw [q_out h q, mul_zero] at u1; exact (sub_eq_zero.1 u1).symm
      refine ((n_D H x0).fun_div b1 S0).congr_deriv ?_
      field_simp; ring
    have k := constant_of_has_deriv_right_zero (a := TT4) (b := (aa).τ r) (f := fun x => (aa).n x / (aa).S x) (fun x hx => (D x hx.1).continuousAt.continuousWithinAt) (fun x hx => (D x hx.1).hasDerivWithinAt) _ ⟨g, le_refl _⟩
    have S2 := (H.prof.S0 _ T0.le).ne'
    have z : (aa).n TT4 = (aa).S TT4 := by
      show (aa).S TT4 * Real.exp (∫ v in TT4..(max TT4 0), _) = _
      rw [max_eq_left T0.le, intervalIntegral.integral_same, Real.exp_zero, mul_one]
    rw [z, div_self S2, div_eq_one_iff_eq (H.prof.S0 _ g0.le).ne'] at k; exact k
  refine ⟨?_, ?_, ?_⟩
  · show (aa).n ((aa).τ r) = _; rw [nS, tt]; exact S_out b hr
  · show (aa).B r = _
    have q := tB H r
    rw [tt] at q
    have := w.c.ha.ne'; have := r0.ne'
    have q : r * (w.c.a0 * (aa).B r) = w.c.a0 * r * (1 + A4 dd ee c3 Zh / (2 * w.c.a0) / (2 * r)) ^ 2 := q
    exact mul_left_cancel₀ (mul_ne_zero w.c.ha.ne' r0.ne') (by linear_combination q)
  · show (aa).Y ((aa).τ r) / (aa).N r = 0
    have : (aa).Y ((aa).τ r) = 0 := by
      show ∫ v in (max ((aa).τ r) 0)..TT4, (aa).n v * (aa).Z (max v 0) / (aa).S (max v 0) = 0
      rw [max_eq_left g0.le, intervalIntegral.integral_symm, neg_eq_zero]
      refine (intervalIntegral.integral_congr (g := fun _ => (0 : ℝ)) fun v hv => ?_).trans intervalIntegral.integral_zero
      rw [uIcc_of_le g] at hv
      have v0 := T0.trans_le hv.1
      show (aa).n v * (aa).Z (max v 0) / (aa).S (max v 0) = 0
      have zz : (aa).Z v = 0 := by
        show push dd ee (wO ee c1 c3 Zc Zh t2 v) = 0
        rw [(val4 n h ((T4_gt n h).le.trans hv.1)).2.2]; exact push_zero n (no_push n h hv.1)
      rw [max_eq_left v0.le, zz]; ring
    rw [this, zero_div]
/-- the two sides of the law of galaxies in the halo, written by size -/
lemma law_e {r : ℝ} (h2 : (aa).R t2 ≤ r) (h3 : r ≤ (aa).R c3) :
    ((aa).ball w mu0).pull r ^ 2 / (w.c.a0 + ((aa).ball w mu0).pull r) - w.c.eps * ((aa).ball w mu0).pull r - w.c.G * (4 * Real.pi * Pa ee c1 Zc / (w.c.a0 * gg w)) / area ((aa).ball w mu0) r ^ 2 =
      w.c.a0 * (sg ee 1 (Zh ((aa).τ r)) - Pa ee c1 Zc / (aa).τ r ^ 2) := by
  have a0 := w.c.ha; have GM' := GM n h H
  have r0 := (R_pos H (t20 h)).trans_le h2
  have ht : (aa).τ r ∈ Icc t2 c3 := ⟨(ge_R H).1 h2, (le_R H).1 h3⟩
  have t0 := t_pos H r0
  have X0 := (h.Fh ((aa).τ r)).Z0
  rw [(pull_t H r0).1, area_t H, show (aa).X ((aa).τ r) = Zh ((aa).τ r) / 1 from (val3 n h ht.1 ht.2).2.1, show (aa).lam = w.c.a0 from rfl, div_one]
  have g1 : w.c.G * (4 * Real.pi * Pa ee c1 Zc / (w.c.a0 * gg w)) = Pa ee c1 Zc / w.c.a0 := by rw [eq_div_iff a0.ne']; linear_combination GM'
  have x1 : 1 + Zh ((aa).τ r) ≠ 0 := by linarith
  have x2 : w.c.a0 + w.c.a0 * Zh ((aa).τ r) ≠ 0 := by positivity
  rw [g1]; unfold sg Op; generalize (aa).τ r = t at *; have := t0.ne'; have := a0.ne'; field_simp; ring
/-- THE WORLD IS A HALO AROUND A MASS -/
theorem galaxy : Galaxy w mu0 c1 c3 ((aa).ball w mu0) ((aa).R c1) ((aa).R t2) ((aa).R c3) ((aa).R TT4) (4 * Real.pi * Pa ee c1 Zc / (w.c.a0 * gg w)) (A4 dd ee c3 Zh / (2 * w.c.a0)) := by
  have E := eqs H
  have a0 := w.c.ha; have g0 := gg_pos w; have G0 := w.c.hG; have T0 := w.pos mu0
  have c10 := h.E.c0
  have t20' := t20 h; have c30' := c30 h
  have al : (aa).lam = w.c.a0 := rfl
  have L0 : ∀ r, 0 < r → 0 < (w.c.a0 * (aa).B r) ^ 3 * (aa).S ((aa).τ r) / (w.c.a0 * gg w * (aa).τ r) := fun r hr => by
    have := B_pos H r; have t0 := t_pos H hr; have := H.prof.S0 _ t0.le; positivity
  have eM : ∀ r, ((aa).ball w mu0).M r = (w.c.a0 * (aa).B r) ^ 3 * (aa).S ((aa).τ r) / (w.c.a0 * gg w * (aa).τ r) * wp dd ee c1 c3 Zc Zh t2 ((aa).τ r) := fun r => by
    show (w.c.a0 * (aa).B r) ^ 3 * ((aa).S ((aa).τ r) * wp dd ee c1 c3 Zc Zh t2 ((aa).τ r)) / (w.c.a0 * gg w * (aa).τ r) = _; ring
  have em : ∀ r, ((aa).ball w mu0).m r = (w.c.a0 * (aa).B r) ^ 3 * (aa).S ((aa).τ r) / (w.c.a0 * gg w * (aa).τ r) * wq dd ee c1 c3 Zc Zh t2 ((aa).τ r) := fun r => by
    show (w.c.a0 * (aa).B r) ^ 3 * ((aa).S ((aa).τ r) * wq dd ee c1 c3 Zc Zh t2 ((aa).τ r)) / (w.c.a0 * gg w * (aa).τ r) = _; ring
  have GM' := GM n h H
  obtain ⟨pa1, pa2⟩ := Pa_bd n h
  have c12' := pow_pos c10 2
  have co : ∀ {q : ℝ → ℝ} {I : Set ℝ}, Continuous q → (∀ r ∈ I, 0 < r ∧ wq dd ee c1 c3 Zc Zh t2 ((aa).τ r) = q ((aa).τ r)) → ContinuousOn ((aa).ball w mu0).m I := fun {q I} cq hI => by
    have c1' : Continuous fun r => (w.c.a0 * (aa).B r) ^ 3 * ((aa).S ((aa).τ r) * q ((aa).τ r)) := ((continuous_const.mul (B_c H)).pow 3).mul ((H.prof.cS.comp H.cτ).mul (cq.comp H.cτ))
    refine ContinuousOn.congr (f := fun r => (w.c.a0 * (aa).B r) ^ 3 * ((aa).S ((aa).τ r) * q ((aa).τ r)) / (w.c.a0 * gg w * (aa).τ r)) (c1'.continuousOn.div (continuous_const.mul H.cτ).continuousOn fun r hr => ?_) fun r hr => ?_
    · exact mul_ne_zero (mul_ne_zero a0.ne' g0.ne') (t_pos H (hI r hr).1).ne'
    · show (w.c.a0 * (aa).B r) ^ 3 * ((aa).S ((aa).τ r) * wq dd ee c1 c3 Zc Zh t2 ((aa).τ r)) / (w.c.a0 * gg w * (aa).τ r) = (w.c.a0 * (aa).B r) ^ 3 * ((aa).S ((aa).τ r) * q ((aa).τ r)) / (w.c.a0 * gg w * (aa).τ r); rw [(hI r hr).2]
  have R2p : ∀ r, (aa).R t2 ≤ r → 0 < r := fun r hr => (R_pos H t20').trans_le hr
  refine ⟨ball_steady H univ, rfl, ⟨N_c H, B_c H, y_c H, fun r => ⟨N_pos H r, B_pos H r⟩⟩, ⟨fun r z => ⟨N_cd E z, B_cd E z, y_cd E z⟩, fun A => ?_⟩, ⟨fun r _ => ⟨?_, E.cQ.continuousAt, E.cZ.continuousAt, E.cX.continuousAt⟩, fun A => ?_⟩,
    ⟨R_pos H c10, (lt_R H).2 (by rw [at_R H]; exact h.c12), (lt_R H).2 (by rw [at_R H]; exact h.t23), (lt_R H).2 (by rw [at_R H]; exact T4_gt n h)⟩, ⟨?_, ?_, ?_, ?_⟩, fun r hr h1 => ?_, fun r h1 h2 => ?_, fun r h2 h3 => ?_, fun r h3 => ?_, ⟨?_, ?_, ?_⟩, acts_w n h H, fun r hr => ?_, ⟨fun r hr h3 => ?_, fun r hr h1 => ?_⟩, ⟨?_, fun r h2 h3 => ?_⟩, middle_w n h H, ?_, fun r h2 h3 => ?_, fun r h2 h3 => ?_, alone_w n h H⟩
  · have cN := N_c H; have cB := B_c H; have cy := y_c H; have cx := x_c H; have cu := u_c H; have cz := z_c H
    obtain ⟨C1, C10, h1⟩ := flat (f := fun r => (aa).N r * (aa).x r) (cN.mul cx) A
    obtain ⟨C2, C20, h2⟩ := flat (f := fun r => -((aa).B r * (aa).u r)) (cB.mul cu).neg A
    obtain ⟨C3, C30, h3⟩ := flat (f := fun r => -((aa).z r) - (aa).y r * (aa).x r) (cz.neg.sub (cy.mul cx)) A
    refine ⟨C1 + C2 + C3, fun r z hr => ⟨?_, ?_, ?_⟩⟩
    · show |deriv (aa).N r| ≤ _; rw [(N_D H z).deriv]; linarith [h1 r z hr]
    · show |deriv (aa).B r| ≤ _; rw [(B_D H z).deriv]; linarith [h2 r z hr]
    · show |deriv (aa).y r| ≤ _; rw [(y_D H z).deriv]; linarith [h3 r z hr]
  · exact ((F_c H).div ((B_c H).pow 3) (B3 H)).neg.continuousAt
  · obtain ⟨C1, C10, h1⟩ := flat (f := ((aa).ball w mu0).P) ((F_c H).div ((B_c H).pow 3) (B3 H)).neg A
    obtain ⟨C2, C20, h2⟩ := flat E.cQ A
    obtain ⟨C3, C30, h3⟩ := flat E.cZ A
    obtain ⟨C4, C40, h4⟩ := flat E.cX A
    exact ⟨C1 + C2 + C3 + C4, fun r z hr => ⟨by linarith [h1 r z hr], by linarith [h2 r z hr], by linarith [h3 r z hr], by linarith [h4 r z hr]⟩⟩
  · rw [area_t H, at_R H, al]; field_simp
  · rw [area_t H, area_t H, at_R H, at_R H, al, ← mul_div_assoc]; exact div_le_div_of_nonneg_right h.t25 a0.le
  · rw [area_t H, at_R H, al]; field_simp
  · rw [area_t H, area_t H, at_R H, at_R H, al, div_pow, div_pow, ← mul_div_assoc]
    refine div_le_div_of_nonneg_right ?_ (pow_pos a0 2).le
    rw [T4_sq n h, mul_div_cancel₀ _ T0.ne']; unfold Pb
    have := Op_le n (Fh3 h).Z0.le (Fh3 h).Z3; nlinarith [pow_pos c30' 2]
  · have t1 := (le_R H).1 h1
    obtain ⟨q1, q2⟩ := q_core (d := dd) (e := ee) (c3 := c3) (Zc := Zc) (Zh := Zh) (t2 := t2) t1
    rw [eM, em, q2]; exact ⟨mul_pos (L0 r hr) (by rw [q1]; exact q_pos n (h.Fc _)), by ring⟩
  · rw [eM, em]; unfold wp; rw [q_gap (e := ee) (c3 := c3) (Zc := Zc) (Zh := Zh) h ((gt_R H).1 h1) ((lt_R H).1 h2)]; constructor <;> ring
  · obtain ⟨q1, q2⟩ := q_halo h ((ge_R H).1 h2) ((le_R H).1 h3)
    rw [eM, em, q2]; exact ⟨mul_pos (L0 r (R2p r h2)) (by rw [q1]; exact q_pos n (h.Fh _)), rfl⟩
  · rw [eM, em]; unfold wp; rw [q_out h ((gt_R H).1 h3)]; constructor <;> ring
  · exact co (qz_c n h.cZc h.Fc) fun r hr => ⟨hr.1, (q_core ((le_R H).1 hr.2)).1⟩
  · exact co (qz_c n h.cZh h.Fh) fun r hr => ⟨R2p r hr.1, (q_halo h ((ge_R H).1 hr.1) ((le_R H).1 hr.2)).1⟩
  · obtain ⟨C, hC⟩ := E.tame ((aa).R c1)
    exact ⟨C, fun r hr h1 => (mul_le_mul_of_nonneg_left (le_abs_self _) hr.le).trans (hC r hr h1).1⟩
  · obtain ⟨p1, p2⟩ := pull_push H hr
    rw [p1, p2, ← mul_div_assoc, ← mul_div_assoc, e_rest H hr]
  · rw [(pull_t H hr).2, mul_div_assoc]; exact mul_le_mul_of_nonneg_left (strong_t n h ((le_R H).1 h3)) a0.le
  · rw [(pull_t H hr).2, show (aa).Z ((aa).τ r) = Zc ((aa).τ r) from (val1 n h ((le_R H).1 h1)).2.2.2, al, mul_comm]
    exact mul_le_mul_of_nonneg_left (by linarith [h.Zc3 ((aa).τ r)]) a0.le
  · rw [(pull_t H (R_pos H t20')).1, at_R H, show (aa).X t2 = Zh t2 / 1 from (val3 n h le_rfl h.t23.le).2.1, al, div_one, mul_comm]
    exact mul_le_mul_of_nonneg_left (by linarith [h.low]) a0.le
  · rw [(pull_t H (R2p r h2)).1, show (aa).X ((aa).τ r) = Zh ((aa).τ r) / 1 from (val3 n h ((ge_R H).1 h2) ((le_R H).1 h3)).2.1, al, div_one, mul_comm _ w.c.a0]
    exact mul_le_mul_of_nonneg_left (h.Zh1 _) a0.le
  · rw [GM']; constructor <;> linarith
  · have l := law_t n h (t := (aa).τ r) ⟨(ge_R H).1 h2, (le_R H).1 h3⟩
    rw [law_e n h H h2 h3, abs_mul, abs_of_pos a0, area_t H, al]
    calc w.c.a0 * _ ≤ w.c.a0 * (2 * (aa).τ r) := mul_le_mul_of_nonneg_left l a0.le
      _ = _ := by field_simp
  · have ht : (aa).τ r ∈ Icc t2 c3 := ⟨(ge_R H).1 h2, (le_R H).1 h3⟩
    obtain ⟨u, v⟩ := flat_t n h ht
    have t0 := t_pos H (R2p r h2)
    have vX : (aa).X ((aa).τ r) = Zh ((aa).τ r) / 1 := (val3 n h ht.1 ht.2).2.1
    have vS : (aa).S ((aa).τ r) = Sz dd ee 1 (kept t2 c3 ((aa).τ r)) (Zh ((aa).τ r)) := (val3 n h ht.1 ht.2).1
    have y0 : 0 ≤ (aa).τ r * (Zh ((aa).τ r) / 1) / Sz dd ee 1 (kept t2 c3 ((aa).τ r)) (Zh ((aa).τ r)) := div_nonneg (mul_nonneg t0.le (X_sq (h.Fh _)).1) (by linarith [(S_bd n (h.Fh ((aa).τ r))).1])
    have c4 : circ ((aa).ball w mu0) r ^ 4 = ((aa).τ r * (Zh ((aa).τ r) / 1) / Sz dd ee 1 (kept t2 c3 ((aa).τ r)) (Zh ((aa).τ r))) ^ 2 := by
      rw [circ_t H (R2p r h2), vX, vS, show (4 : ℕ) = 2 * 2 from rfl, pow_mul, Real.sq_sqrt y0]
    rw [c4, (pull_t H (R2p r h2)).1, vX, al, div_one] at *
    have e1 : w.c.G * (4 * Real.pi * Pa ee c1 Zc / (w.c.a0 * gg w)) * w.c.a0 = Pa ee c1 Zc := by linear_combination GM'
    have e2 : w.c.G * (4 * Real.pi * Pa ee c1 Zc / (w.c.a0 * gg w)) * (w.c.a0 + w.c.a0 * Zh ((aa).τ r)) = Pa ee c1 Zc * (1 + Zh ((aa).τ r)) := by linear_combination (1 + Zh ((aa).τ r)) * GM'
    rw [e1, e2]; exact ⟨u, v⟩
end
end LCC23
