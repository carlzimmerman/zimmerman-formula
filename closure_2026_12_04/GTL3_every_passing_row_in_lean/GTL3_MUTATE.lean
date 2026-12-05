/-
GTL3_MUTATE: one planted twin per theorem of GTL3.lean, each its own declaration with the theorem's own proof; every
twin must fail to compile (gtl3_lean_run.py maps each error to its twin). The definitions are copied from GTL3.lean
unchanged.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/
import Mathlib

open Filter Topology Set

namespace GTL3M

inductive Word | passes | fails | notDecided
  deriving DecidableEq, Repr

open Word

inductive Footing | canonical | alt
  deriving DecidableEq, Repr

def gateWord (subs : List Word) : Word :=
  if fails ∈ subs then fails else if notDecided ∈ subs then notDecided else passes

structure Causality where
  critA : Word
  critB : Word
  chosenAfterGrading : Bool
  deriving DecidableEq, Repr

def g8cDecided : Causality := ⟨fails, passes, true⟩

structure Table where
  g8c : Causality
  g8b : Word
  gates : Footing → List (List Word)

def mkTable (c : Causality) (w8b : Word) : Table where
  g8c := c
  g8b := w8b
  gates := fun f =>
    [ [passes, fails],
      [passes], [fails], [passes], [passes], [passes],
      [passes], [passes],
      [passes, w8b, c.critB],
      [passes],
      [passes, (match f with | .canonical => fails | .alt => passes), fails, fails],
      [fails, notDecided, passes],
      [passes],
      [fails, notDecided, notDecided, notDecided],
      [passes],
      [notDecided] ]

def revised : Table := mkTable g8cDecided passes

def frozen : Table := mkTable ⟨fails, fails, false⟩ notDecided

def words (t : Table) (f : Footing) : List Word := (t.gates f).map gateWord

def count (t : Table) (f : Footing) (w : Word) : ℕ := (words t f).count w

/-- TWIN of revised_words_canonical: G15 claimed PASSES. -/
theorem TWIN_revised_words_canonical :
    words revised .canonical =
      [fails, passes, fails, passes, passes, passes, passes, passes, passes, passes, fails, fails, passes, fails,
       passes, passes] := by decide

/-- TWIN of revised_words_alt: G10 on alt claimed PASSES (G10b alt PASSES does not move it). -/
theorem TWIN_revised_words_alt :
    words revised .alt =
      [fails, passes, fails, passes, passes, passes, passes, passes, passes, passes, passes, fails, passes, fails,
       passes, notDecided] := by decide

/-- TWIN of G8_word: the frozen table's G8 claimed PASSES. -/
theorem TWIN_G8_word : gateWord ((frozen.gates .canonical).getD 8 []) = passes ∧
    gateWord ((frozen.gates .alt).getD 8 []) = passes := by decide

/-- TWIN of count_revised_canonical: G8c set back to FAILS, 10 / 5 / 1 still claimed (it is 9 / 6 / 1). -/
theorem TWIN_count_revised_canonical :
    count (mkTable ⟨fails, fails, false⟩ passes) .canonical passes = /- fact cnt_pass -/ 10 ∧
    count (mkTable ⟨fails, fails, false⟩ passes) .canonical fails = /- fact cnt_fail -/ 5 ∧
    count (mkTable ⟨fails, fails, false⟩ passes) .canonical notDecided = /- fact cnt_nd -/ 1 := by decide

/-- TWIN of count_revised_alt: G8b set back to NOT DECIDED, 10 / 5 / 1 still claimed (it is 9 / 5 / 2). -/
theorem TWIN_count_revised_alt :
    count (mkTable g8cDecided notDecided) .alt passes = /- fact cnt_pass -/ 10 ∧
    count (mkTable g8cDecided notDecided) .alt fails = /- fact cnt_fail -/ 5 ∧
    count (mkTable g8cDecided notDecided) .alt notDecided = /- fact cnt_nd -/ 1 := by decide

/-- TWIN of revised_carries_both: criterion A recorded as PASSES. -/
theorem TWIN_revised_carries_both :
    revised.g8c.critA = passes ∧ revised.g8c.critB = passes ∧ revised.g8c.chosenAfterGrading = true := by decide

/-- TWIN of dropping_A_is_another_table: the hypothesis that A is not FAILS dropped (false for the decided record). -/
theorem TWIN_dropping_A_is_another_table (c : Causality) (w : Word) : mkTable c w ≠ revised := by
  intro h
  apply hA
  have h1 := congrArg (fun t : Table => t.g8c.critA) h
  simpa [mkTable, revised, g8cDecided] using h1

/-- TWIN of dropping_flag_is_another_table: the flag hypothesis dropped. -/
theorem TWIN_dropping_flag_is_another_table (c : Causality) (w : Word) : mkTable c w ≠ revised := by
  intro h
  have h1 := congrArg (fun t : Table => t.g8c.chosenAfterGrading) h
  simp [mkTable, revised, g8cDecided, hF] at h1

/-- TWIN of g8c_back_gives_9_6_1: the revised table (G8c by criterion B) claimed 9 / 6 / 1. -/
theorem TWIN_g8c_back_gives_9_6_1 :
    (count revised .canonical passes = /- fact cnt_pass_old -/ 9 ∧
     count revised .canonical fails = /- fact cnt_fail_old -/ 6 ∧
     count revised .canonical notDecided = /- fact cnt_nd -/ 1) := by decide

/-- TWIN of frozen_counts: the frozen table claimed 10 / 5 / 1. -/
theorem TWIN_frozen_counts :
    count frozen .canonical passes = /- fact cnt_pass -/ 10 ∧ count frozen .canonical fails = /- fact cnt_fail -/ 5 ∧
    count frozen .canonical notDecided = /- fact cnt_nd -/ 1 := by decide

/-- TWIN of G10_not_moved_by_G10b: G10 claimed PASSES when G10b passes. -/
theorem TWIN_G10_not_moved_by_G10b : gateWord [passes, passes, fails, fails] = passes ∧
    gateWord [passes, fails, fails, fails] = fails := by decide

noncomputable def L2s (K a0 r phid psid p : ℝ) : ℝ :=
  r^2*(psid^2 - 2*phid*psid)/(2*K) + r^2*(p*phid - (a0^2/K)*(-(K*p)/a0 - Real.log (1 - K*p/a0)))

/-- TWIN of G0a_phi_momentum: the sign of the Psi' term flipped. -/
theorem TWIN_G0a_phi_momentum (K a0 r phid psid p h : ℝ) (hK : K ≠ 0) :
    L2s K a0 r (phid + h) psid p - L2s K a0 r phid psid p = h * ((r^2*psid/K) + r^2*p) := by
  unfold L2s; field_simp; ring

/-- TWIN of G0a_psi_momentum: Psi' - Phi' replaced by Psi' + Phi'. -/
theorem TWIN_G0a_psi_momentum (K a0 r phid psid p h : ℝ) (hK : K ≠ 0) :
    L2s K a0 r phid (psid + h) p - L2s K a0 r phid psid p
      = h * (r^2*(psid + phid)/K) + h^2*(r^2/(2*K)) := by
  unfold L2s; field_simp; ring

/-- TWIN of G0a_P_equation: the sign of the W' term flipped. -/
theorem TWIN_G0a_P_equation (K a0 r phid psid p : ℝ) (hK : K ≠ 0) (ha : a0 ≠ 0) (hu : K*p/a0 < 1) :
    HasDerivAt (fun q => L2s K a0 r phid psid q) (r^2*(phid + K*p/(1 - K*p/a0))) p := by
  have hs : (1:ℝ) - K*p/a0 ≠ 0 := ne_of_gt (by linarith)
  have hin : HasDerivAt (fun q : ℝ => 1 - K*q/a0) (-(K/a0)) p := by
    have h := ((hasDerivAt_id p).mul_const (K/a0)).const_sub 1
    have e : (fun q : ℝ => 1 - K*q/a0) = (fun x => 1 - id x * (K/a0)) := by
      funext q; simp only [id]; ring
    rw [e]; exact h.congr_deriv (by ring)
  have hlog := hin.log hs
  have hq : HasDerivAt (fun q : ℝ => q*phid) phid p := by
    simpa using (hasDerivAt_id p).mul_const phid
  have hq2 : HasDerivAt (fun q : ℝ => -(K*q)/a0) (-(K/a0)) p := by
    have h := ((hasDerivAt_id p).const_mul K).div_const a0
    have h2 := h.neg
    have e : (fun q : ℝ => -(K*q)/a0) = (fun x => -((K * id x) / a0)) := by
      funext q; simp only [id]; ring
    rw [e]; exact h2.congr_deriv (by ring)
  have hall := (hasDerivAt_const p (r^2*(psid^2 - 2*phid*psid)/(2*K))).add
    ((hq.sub ((hq2.sub hlog).const_mul (a0^2/K))).const_mul (r^2))
  have e : (fun q => L2s K a0 r phid psid q) = (fun q => r^2*(psid^2 - 2*phid*psid)/(2*K) +
      r^2*(q*phid - (a0^2/K)*(-(K*q)/a0 - Real.log (1 - K*q/a0)))) := by
    funext q; rfl
  rw [e]
  have hs' : a0 - K*p ≠ 0 := by
    intro h0; apply hs; field_simp; linarith
  refine hall.congr_deriv ?_
  field_simp
  ring

/-- TWIN of G0a_gauss: the mass doubled. -/
theorem TWIN_G0a_gauss (K r m phid psid p : ℝ) (hK : K ≠ 0) (hr : r ≠ 0)
    (hflux : -(r^2*psid/K) + r^2*p = -(m/K)) (hslip : psid = phid) : phid - K*p = 2*m/r^2 := by
  subst hslip
  field_simp at hflux ⊢
  linarith

/-- TWIN of G0a_law: W without its logarithm, so the P equation is g - u = 0. -/
theorem TWIN_G0a_law (a0 g u gN : ℝ) (ha : 0 < a0) (hg : 0 ≤ g) (hu : u < a0)
    (hP : g - u = 0) (hG : g - u = gN) : g^2/(a0 + g) = gN := by
  have hs : a0 - u ≠ 0 := ne_of_gt (by linarith)
  have hs1 : (1:ℝ) - u/a0 ≠ 0 := by
    intro h0; apply hs; field_simp at h0; linarith
  have h1 : g*(a0 - u) = u*a0 := by
    field_simp at hP
    linarith
  have hag : a0 + g ≠ 0 := ne_of_gt (by linarith)
  rw [← hG, div_eq_iff hag]
  linear_combination (-1:ℝ)*h1

/-- TWIN of G0a_static_limit: the P equation without W's denominator. -/
theorem TWIN_G0a_static_limit (K a0 r m phid psid p : ℝ) (hK : K ≠ 0) (hr : r ≠ 0) (ha : 0 < a0)
    (hg : 0 ≤ phid) (hu : K*p < a0)
    (hP : r^2*(phid - K*p) = 0)
    (hflux : -(r^2*psid/K) + r^2*p = -(m/K)) (hslip : psid = phid) :
    phid^2/(a0 + phid) = m/r^2 := by
  have hr2 : r^2 ≠ 0 := pow_ne_zero 2 hr
  have hP' : phid - K*p/(1 - K*p/a0) = 0 := by
    rcases mul_eq_zero.mp hP with h | h
    · exact absurd h hr2
    · exact h
  exact absurd hP' (by simp)
-- (the twin keeps the original proof's structure; the step from hP to hP' fails, since hP lacks W's denominator)

/-- TWIN of G8a_KQ_second: K''/2 replaced by K''. -/
theorem TWIN_G8a_KQ_second (mu Q h : ℝ) :
    mu^2*((Q + h) - 1)^2 = mu^2*(Q - 1)^2 + h*(2*mu^2*(Q - 1)) + h^2*(2*mu^2) := by ring

/-- TWIN of G8a_kin_entries: the K(Q) term's sign flipped (the sympy twin's plant). -/
theorem TWIN_G8a_kin_entries (a K Nb H mu eta k : ℝ) (ha : 0 < a) (hK : 0 < K) (hN : 0 < Nb) (hH : H ≠ 0)
    (heta : eta = 0) :
    0 ≤ (-2*mu^2)*a^3/(4*H^2*K*Nb^3) ∧ a*eta*k^2/(2*Nb) = 0 := by
  refine ⟨?_, by subst heta; simp⟩
  have h3 : 0 < a^3 := pow_pos ha 3
  have hN3 : 0 < Nb^3 := pow_pos hN 3
  have hH2 : 0 < H^2 := by positivity
  apply div_nonneg
  · exact mul_nonneg (by positivity) h3.le
  · positivity

/-- TWIN of G8a_sigma_eliminated: gamma_L >= 0 dropped. -/
theorem TWIN_G8a_sigma_eliminated (a K Nb H k Kq2 gL : ℝ) (ha : 0 < a) (hK : 0 < K) (hN : 0 < Nb) (hH : H ≠ 0)
    (hk : k ≠ 0) (hKq : 0 ≤ Kq2) :
    0 < Nb*k^2*(K*a^2 + gL*k^2)/(2*a) ∧
    Kq2*a^3/(4*H^2*K*Nb^3) + 4*(a*k^2/(4*H))^2/(Nb*k^2*(K*a^2 + gL*k^2)/(2*a))
      = a^3*(K*Kq2*a^2 + 2*K*Nb^2*k^2 + Kq2*gL*k^2)/(4*H^2*K*Nb^3*(K*a^2 + gL*k^2)) ∧
    0 < a^3*(K*Kq2*a^2 + 2*K*Nb^2*k^2 + Kq2*gL*k^2)/(4*H^2*K*Nb^3*(K*a^2 + gL*k^2)) := by
  have hk2 : 0 < k^2 := by positivity
  have ha2 : 0 < a^2 := by positivity
  have hH2 : 0 < H^2 := by positivity
  have hS : 0 < K*a^2 + gL*k^2 := by nlinarith [mul_nonneg hgL hk2.le, mul_pos hK ha2]
  have hV : 0 < Nb*k^2*(K*a^2 + gL*k^2)/(2*a) := by
    apply div_pos _ (by linarith); exact mul_pos (mul_pos hN hk2) hS
  refine ⟨hV, ?_, ?_⟩
  · have hS' : K*a^2 + gL*k^2 ≠ 0 := ne_of_gt hS
    field_simp
    ring
  · have h3 : 0 < a^3 := pow_pos ha 3
    have hN3 : 0 < Nb^3 := pow_pos hN 3
    have hnum : 0 < K*Kq2*a^2 + 2*K*Nb^2*k^2 + Kq2*gL*k^2 := by
      have e1 : 0 ≤ K*Kq2*a^2 := by positivity
      have e2 : 0 < 2*K*Nb^2*k^2 := by positivity
      have e3 : 0 ≤ Kq2*gL*k^2 := by positivity
      linarith
    apply div_pos (mul_pos h3 hnum)
    positivity

/-- TWIN of G8a_tensor_minkowski: omega^2 claimed k^2 / 2. -/
theorem TWIN_G8a_tensor_minkowski (K k : ℝ) (hK : 0 < K) :
    0 < 1/(16*K) ∧ (k^2/(16*K))/(1/(16*K)) = k^2/2 := by
  refine ⟨by positivity, ?_⟩
  have : (16:ℝ)*K ≠ 0 := by positivity
  field_simp

/-- TWIN of G8c_critA_instantaneous_outside_cone: dx != 0 dropped. -/
theorem TWIN_G8c_critA_instantaneous_outside_cone (c dx : ℝ) : ¬ (|dx| ≤ c * |(0:ℝ)|) := by
  simpa using abs_pos.mpr hx

/-- TWIN of R21_canonical: the alt value 6.37 in place of 2.87. -/
theorem TWIN_R21_canonical :
    (/- fact R21_val_alt -/ (637 / 100 : ℚ)) ≤ (/- fact R21_gate -/ (4 : ℚ)) ∧
    (/- fact R21_val6 -/ (287 / 100 : ℚ)) = (/- fact R21_sc -/ (287 / 100 : ℚ)) ∧
    (/- fact R21_gate_JNT2 -/ (4 : ℚ)) = (/- fact R21_gate_XJ1 -/ (4 : ℚ)) := by norm_num

end GTL3M
