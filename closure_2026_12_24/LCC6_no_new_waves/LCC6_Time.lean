import LCC6_Fate
import LCC6_Line
/-! Matter alike at one time: then nothing is left at any time. -/
open Set Filter Topology TopologicalSpace
open scoped ContDiff
namespace LCC6
open LCC1 LCC2 LCC3 LCC4 LCC5

section
variable {k : ℕ} {T : Opens ℝ} {u : Sky k T} {q : Space} {r : Rip k T}

theorem fate (conn : IsPreconnected (T : Set ℝ)) {t0 : ℝ} (h0 : t0 ∈ T) (hK : 1 + 3 * u.lam / 2 ≠ 0) (hI : ∀ e (he : e 0 ∈ T), 0 < ev e he u.I) (hg : 0 ≤ ∑ j, u.g j)
    (o : u.Ok) (O : r.Eqs u) (h : Shape r) (B : Tone q r) (hq : q ≠ 0)
    (i1 : ∀ j e (he : e 0 ∈ T), e 0 = t0 → ev e he (r.dl j) = 0) (i2 : ∀ j i e (he : e 0 ∈ T), e 0 = t0 → ev e he (r.fl u j i) = 0)
    (i3 : u.lam = 0 → ∀ e (he : e 0 ∈ T), e 0 = t0 → ev e he (d 0 (dv r.cb) - (4 / 3 : ℝ) • (u.I ^ 2 * lp' (dv r.dr))) = 0) :
    u.lam • r.sg u q = 0 ∧ r.psi q + u.H * r.sg u q = 0 ∧ (∀ j i, r.fl u j i = d i.succ (r.sg u q)) ∧ ∀ j, r.dl j = (3 : ℝ) • (u.H * r.sg u q) := by
  have p := qq_pos hq
  have hq0 := p.ne'
  -- at the time t0
  have U0 : ∀ j e (he : e 0 ∈ T), e 0 = t0 → ev e he (r.U u q j) = 0 := fun j e he t => by
    unfold Rip.U; rw [map_neg, map_smul, slice_dv (i2 j) e he t, smul_zero, neg_zero]
  have SU0 : ∀ e (he : e 0 ∈ T), e 0 = t0 → ev e he (r.SU u q) = 0 := fun e he t => by
    unfold Rip.SU; rw [map_sum]; exact Finset.sum_eq_zero fun j _ => by rw [map_smul, U0 j e he t, smul_zero]
  have sg0 : ∀ e (he : e 0 ∈ T), e 0 = t0 → ev e he (r.sg u q) = 0 := fun e he t => by
    by_cases l : u.lam = 0
    · have z := i3 l e he t
      have q2 := AI2 o e he
      rw [(Bt.dv B.dr).lp] at z
      unfold Rip.sg
      simp only [map_sub, map_smul, map_mul, map_neg, map_pow, smul_eq_mul] at z ⊢
      linear_combination (norm := (field_simp; ring1)) -(3 / (4 * qq q ^ 2)) * ev e he u.A ^ 2 * z + 1 / qq q * ev e he (dv r.dr) * q2
    · have z := congrArg (ev e he) (lamG o O h B hq)
      simp only [map_add, map_smul, map_mul, map_zero, smul_eq_mul, SU0 e he t, mul_zero, add_zero] at z
      exact (mul_eq_zero.1 ((mul_eq_zero.1 z).resolve_left l)).resolve_left hq0
  have SY0 : ∀ e (he : e 0 ∈ T), e 0 = t0 → ev e he (r.SY u q) = 0 := fun e he t => by
    unfold Rip.SY; rw [map_sub, map_smul, SU0 e he t, sg0 e he t, smul_zero, sub_zero]
  have SD0 : ∀ e (he : e 0 ∈ T), e 0 = t0 → ev e he (r.SD u q) = 0 := fun e he t => by
    unfold Rip.SD; rw [map_sub, map_smul, map_mul, SU0 e he t, map_sum, mul_zero, smul_zero, sub_zero]
    exact Finset.sum_eq_zero fun j _ => by rw [map_smul, i1 j e he t, smul_zero]
  -- the closed law of the sums
  set G0 := ∑ j, u.g j with hG0
  let al : ℝ → ℝ := fun I => G0 / qq q * I
  let be : ℝ → ℝ := fun I => qq q * I ^ 2 * (1 - 9 / 2 * G0 * u.lam * I / ((1 + 3 * u.lam / 2) * (qq q + 3 * G0 * I)))
  have L : ∀ e (he : e 0 ∈ T), u.lam * ev e he (r.sg u q) * (qq q + 3 * G0 * ev e he u.I) = -(3 * u.lam * ev e he u.I * ev e he (r.SY u q)) := fun e he => by
    have z := congrArg (ev e he) (lamG o O h B hq)
    have sy : ev e he (r.SY u q) = ev e he (r.SU u q) - G0 * ev e he (r.sg u q) := by unfold Rip.SY; rw [map_sub, map_smul, smul_eq_mul]
    simp only [map_add, map_smul, map_mul, map_zero, smul_eq_mul] at z
    rw [sy]; linear_combination z
  have pos : ∀ e (he : e 0 ∈ T), 0 < qq q + 3 * G0 * ev e he u.I := fun e he => by have := hI e he; positivity
  have dY : ∀ e (he : e 0 ∈ T), ev e he (d 0 (r.SY u q)) = al (ev e he u.I) * ev e he (r.SD u q) := fun e he => by
    have z := congrArg (ev e he) (G1 o O B hq)
    rw [G2 o O h B hq]
    simp only [map_add, map_smul, map_mul, smul_eq_mul, al] at z ⊢
    field_simp; linear_combination G0 * z
  have dS : ∀ e (he : e 0 ∈ T), ev e he (d 0 (r.SD u q)) = be (ev e he u.I) * ev e he (r.SY u q) := fun e he => by
    have z := congrArg (ev e he) (G3 o O B hq)
    have l := L e he
    have P := (pos e he).ne'
    simp only [map_add, map_smul, map_mul, map_pow, smul_eq_mul, be] at z ⊢
    have c : (1 + 3 * u.lam / 2) * (qq q + 3 * G0 * ev e he u.I) ≠ 0 := mul_ne_zero hK P
    refine mul_left_cancel₀ c ?_
    have t : (1 + 3 * u.lam / 2) * (qq q + 3 * G0 * ev e he u.I) * (qq q * ev e he u.I ^ 2 * (1 - 9 / 2 * G0 * u.lam * ev e he u.I / ((1 + 3 * u.lam / 2) * (qq q + 3 * G0 * ev e he u.I))) * ev e he (r.SY u q))
        = qq q * ev e he u.I ^ 2 * ((1 + 3 * u.lam / 2) * (qq q + 3 * G0 * ev e he u.I) - 9 / 2 * G0 * u.lam * ev e he u.I) * ev e he (r.SY u q) := by
      rw [mul_sub, mul_one]; rw [show (1 + 3 * u.lam / 2) * (qq q + 3 * G0 * ev e he u.I) * ((qq q * ev e he u.I ^ 2 - qq q * ev e he u.I ^ 2 * (9 / 2 * G0 * u.lam * ev e he u.I / ((1 + 3 * u.lam / 2) * (qq q + 3 * G0 * ev e he u.I)))) * ev e he (r.SY u q))
        = qq q * ev e he u.I ^ 2 * ((1 + 3 * u.lam / 2) * (qq q + 3 * G0 * ev e he u.I) - (1 + 3 * u.lam / 2) * (qq q + 3 * G0 * ev e he u.I) * (9 / 2 * G0 * u.lam * ev e he u.I / ((1 + 3 * u.lam / 2) * (qq q + 3 * G0 * ev e he u.I)))) * ev e he (r.SY u q) by ring, mul_div_cancel₀ _ c]
    rw [t]
    linear_combination (qq q + 3 * G0 * ev e he u.I) * z + 3 / 2 * G0 * qq q * ev e he u.I ^ 2 * l
  have none : r.SY u q = 0 ∧ r.SD u q = 0 := by
    have key : ∀ e (he : e 0 ∈ T), ev e he (r.SY u q) = 0 ∧ ev e he (r.SD u q) = 0 := fun x hx => by
      have cI : ContinuousOn (fun s => fill u.I.1 (spotAt s x)) T := fun s hs => (line u.I x hs).continuousAt.continuousWithinAt
      have pI : ∀ s ∈ (T : Set ℝ), 0 < fill u.I.1 (spotAt s x) := fun s hs => by rw [← ev_fill u.I (e := spotAt s x) hs]; exact hI _ hs
      have cb : ContinuousOn (fun s => be (fill u.I.1 (spotAt s x))) T := by
        refine (continuousOn_const.mul (cI.pow 2)).mul (continuousOn_const.sub ((continuousOn_const.mul cI).div (continuousOn_const.mul (continuousOn_const.add (continuousOn_const.mul cI))) fun s hs => ?_))
        have := pI s hs; exact mul_ne_zero hK (by positivity)
      have ca : ContinuousOn (fun s => al (fill u.I.1 (spotAt s x))) T := continuousOn_const.mul cI
      have st := stay conn h0 (f := fun s => (fill (r.SY u q).1 (spotAt s x), fill (r.SD u q).1 (spotAt s x))) (f' := fun s => (fill (d 0 (r.SY u q)).1 (spotAt s x), fill (d 0 (r.SD u q)).1 (spotAt s x)))
        (C := fun s => |al (fill u.I.1 (spotAt s x))| + |be (fill u.I.1 (spotAt s x))|) (fun t ht => (line _ x ht).prodMk (line _ x ht)) (ca.abs.add cb.abs) (fun t ht => by
          have e1 : fill (d 0 (r.SY u q)).1 (spotAt t x) = al (fill u.I.1 (spotAt t x)) * fill (r.SD u q).1 (spotAt t x) := by
            rw [← ev_fill _ (e := spotAt t x) ht, ← ev_fill _ (e := spotAt t x) ht, ← ev_fill _ (e := spotAt t x) ht]; exact dY _ ht
          have e2 : fill (d 0 (r.SD u q)).1 (spotAt t x) = be (fill u.I.1 (spotAt t x)) * fill (r.SY u q).1 (spotAt t x) := by
            rw [← ev_fill _ (e := spotAt t x) ht, ← ev_fill _ (e := spotAt t x) ht, ← ev_fill _ (e := spotAt t x) ht]; exact dS _ ht
          have e3 : ((fill (d 0 (r.SY u q)).1 (spotAt t x), fill (d 0 (r.SD u q)).1 (spotAt t x)) : ℝ × ℝ) = (al (fill u.I.1 (spotAt t x)) * fill (r.SD u q).1 (spotAt t x), be (fill u.I.1 (spotAt t x)) * fill (r.SY u q).1 (spotAt t x)) := Prod.ext e1 e2
          refine (congrArg norm e3).le.trans ?_
          rw [Prod.norm_mk, Prod.norm_mk, norm_mul (al _), norm_mul (be _)]
          simp only [Real.norm_eq_abs]
          refine max_le ?_ ?_
          · exact mul_le_mul (le_add_of_nonneg_right (abs_nonneg _)) (le_max_right _ _) (abs_nonneg _) (by positivity)
          · exact mul_le_mul (le_add_of_nonneg_left (abs_nonneg _)) (le_max_left _ _) (abs_nonneg _) (by positivity))
        (by rw [← ev_fill _ (e := spotAt t0 x) h0, ← ev_fill _ (e := spotAt t0 x) h0, SY0 _ h0 rfl, SD0 _ h0 rfl]; rfl) (x 0) hx
      simp only [spotAt_self, Prod.mk_eq_zero] at st
      rw [ev_fill, ev_fill]; exact st
    exact ⟨S.ext' fun e he => by rw [map_zero]; exact (key e he).1, S.ext' fun e he => by rw [map_zero]; exact (key e he).2⟩
  -- the potentials
  have hp : r.psi q + u.H * r.sg u q = 0 := by
    have z := G1 o O B hq
    rw [none.2, mul_zero] at z; exact (smul_eq_zero.1 z).resolve_left hq0
  have hs : u.lam • r.sg u q = 0 := S.ext' fun e he => by
    have l := L e he
    rw [none.1, map_zero, mul_zero, neg_zero] at l
    rw [map_smul, map_zero, smul_eq_mul]; exact (mul_eq_zero.1 l).resolve_right (pos e he).ne'
  have s3 : d 0 (r.sg u q) = -r.tk := by
    have z := S3 o O h B hq
    have : r.tk + d 0 (r.sg u q) = 0 := by rw [← z]; refine S.ext' fun e he => ?_; have := congrArg (ev e he) hp; simp only [map_add, map_mul, map_zero] at this ⊢; linear_combination -this
    exact eq_neg_of_add_eq_zero_right this
  -- each stream
  have hU : ∀ j, r.U u q j - r.sg u q = 0 := fun j => still conn h0 (by rw [map_sub, S4 O B hq, s3, sub_self]) fun e he t => by rw [map_sub, U0 j e he t, sg0 e he t, sub_zero]
  refine ⟨hs, hp, fun j i => sub_eq_zero.1 (still conn h0 ?_ fun e he t => ?_), fun j => sub_eq_zero.1 (still conn h0 ?_ fun e he t => ?_)⟩
  · rw [map_sub, O.bits, d_comm, s3, map_neg, sub_self]
  · rw [map_sub, i2 j i e he t, slice sg0 i e he t, sub_zero]
  · have ps : r.psi q = -(u.H * r.sg u q) := eq_neg_of_add_eq_zero_left hp
    rw [map_sub, S5 o hq, hU, mul_zero, smul_zero, ps, map_neg, map_smul]
    refine S.ext' fun e he => ?_; simp only [map_sub, map_smul, map_neg, map_zero, smul_eq_mul]; ring
  · rw [map_sub, i1 j e he t, map_smul, map_mul, sg0 e he t]; simp
end
end LCC6
