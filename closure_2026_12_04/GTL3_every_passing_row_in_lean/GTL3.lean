/-
GTL3 (closure_2026_12_04/GTL3_every_passing_row_in_lean): form B's PASSES rows after the owner's G8 decision of
2026-12-04, in Lean. Sources at origin/main 21f11e37cc (`git show <commit>:<path>`); every literal taken from a source
carries a fact tag and equals its fact in gtl3_facts.json (checked by gtl3_audit.py).
A theorem here is proved in Lean under its stated hypotheses. It certifies nothing about the inputs, the data, the
physics or the code that produced the numbers, and adopts nothing.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/
import Mathlib

open Filter Topology Set

namespace GTL3

/-! ## B. The revised table's logic -/

inductive Word | passes | fails | notDecided
  deriving DecidableEq, Repr

open Word

inductive Footing | canonical | alt
  deriving DecidableEq, Repr

/-- TABLE.md's reading rule /- src rule -/ /- src rule2 -/: a gate FAILS if any sub-row FAILS, else NOT DECIDED if
any sub-row is not decided, else PASSES. A gate without sub-rows has one entry. -/
def gateWord (subs : List Word) : Word :=
  if fails ∈ subs then fails else if notDecided ∈ subs then notDecided else passes

/-- G8c with BOTH readings: criterion A (light cone), criterion B (one global time), and whether the graded
criterion was chosen after the row had been graded. -/
structure Causality where
  critA : Word
  critB : Word
  chosenAfterGrading : Bool
  deriving DecidableEq, Repr

/-- The decision's D1 /- src G8c_B -/ /- src G8c_A -/ /- src G8c_after -/: A FAILS, B PASSES, chosen after grading. -/
def g8cDecided : Causality := ⟨fails, passes, true⟩

/-- A gate table: the G8c record (both readings), the G8b word, and per footing the sixteen gates G0-G15 as lists of
sub-row words, in TABLE.md's order. G8c enters G8 through its graded criterion (B); the record itself is part of
the table, so a table whose G8c record differs is a different object. -/
structure Table where
  g8c : Causality
  g8b : Word
  gates : Footing → List (List Word)

/-- Sub-row words as TABLE.md lines 37-69 give them, with G8a, G8b, G8c as the decision gives them. -/
def mkTable (c : Causality) (w8b : Word) : Table where
  g8c := c
  g8b := w8b
  gates := fun f =>
    [ [passes, fails],                                  -- G0: G0a PASSES, G0b FAILS
      [passes], [fails], [passes], [passes], [passes],  -- G1, G2, G3, G4, G5
      [passes], [passes],                               -- G6, G7
      [passes, w8b, c.critB],                           -- G8: G8a, G8b, G8c (graded by criterion B)
      [passes],                                         -- G9
      [passes, (match f with | .canonical => fails | .alt => passes), fails, fails],  -- G10: a, b, c, d
      [fails, notDecided, passes],                      -- G11: a, b, c
      [passes],                                         -- G12
      [fails, notDecided, notDecided, notDecided],      -- G13: a, b, c, d
      [passes],                                         -- G14
      [notDecided] ]                                    -- G15

/-- The revised table: G8c as decided, G8b PASSES (with limits) /- src G8b_word -/. -/
def revised : Table := mkTable g8cDecided passes

/-- The frozen table as committed (TABLE.md:47-50): G8b NOT DECIDED, G8c FAILS (criterion A graded). -/
def frozen : Table := mkTable ⟨fails, fails, false⟩ notDecided

def words (t : Table) (f : Footing) : List Word := (t.gates f).map gateWord

def count (t : Table) (f : Footing) (w : Word) : ℕ := (words t f).count w

theorem revised_words_canonical :
    words revised .canonical =
      [fails, passes, fails, passes, passes, passes, passes, passes, passes, passes, fails, fails, passes, fails,
       passes, notDecided] := by decide

theorem revised_words_alt :
    words revised .alt =
      [fails, passes, fails, passes, passes, passes, passes, passes, passes, passes, fails, fails, passes, fails,
       passes, notDecided] := by decide

/-- G8 reads PASSES /- src G8_word -/ on both footings. -/
theorem G8_word : gateWord ((revised.gates .canonical).getD 8 []) = passes ∧
    gateWord ((revised.gates .alt).getD 8 []) = passes := by decide

theorem count_revised_canonical :
    count revised .canonical passes = /- fact cnt_pass -/ 10 ∧ count revised .canonical fails = /- fact cnt_fail -/ 5 ∧
    count revised .canonical notDecided = /- fact cnt_nd -/ 1 := by decide

theorem count_revised_alt :
    count revised .alt passes = /- fact cnt_pass -/ 10 ∧ count revised .alt fails = /- fact cnt_fail -/ 5 ∧
    count revised .alt notDecided = /- fact cnt_nd -/ 1 := by decide

/-- The certified object carries both readings of G8c and the after-grading flag. -/
theorem revised_carries_both :
    revised.g8c.critA = fails ∧ revised.g8c.critB = passes ∧ revised.g8c.chosenAfterGrading = true := by decide

/-- A table that drops criterion A's FAILS (records A as anything else) is not the certified object. -/
theorem dropping_A_is_another_table (c : Causality) (w : Word) (hA : c.critA ≠ fails) : mkTable c w ≠ revised := by
  intro h
  apply hA
  have h1 := congrArg (fun t : Table => t.g8c.critA) h
  simpa [mkTable, revised, g8cDecided] using h1

/-- A table that does not record the choice as made after grading is not the certified object. -/
theorem dropping_flag_is_another_table (c : Causality) (w : Word) (hF : c.chosenAfterGrading = false) :
    mkTable c w ≠ revised := by
  intro h
  have h1 := congrArg (fun t : Table => t.g8c.chosenAfterGrading) h
  simp [mkTable, revised, g8cDecided, hF] at h1

/-- G8c set back to FAILS (criterion A graded), everything else as revised: 9 / 6 / 1 on both footings. -/
theorem g8c_back_gives_9_6_1 :
    (count (mkTable ⟨fails, fails, false⟩ passes) .canonical passes = /- fact cnt_pass_old -/ 9 ∧
     count (mkTable ⟨fails, fails, false⟩ passes) .canonical fails = /- fact cnt_fail_old -/ 6 ∧
     count (mkTable ⟨fails, fails, false⟩ passes) .canonical notDecided = /- fact cnt_nd -/ 1) ∧
    (count (mkTable ⟨fails, fails, false⟩ passes) .alt passes = /- fact cnt_pass_old -/ 9 ∧
     count (mkTable ⟨fails, fails, false⟩ passes) .alt fails = /- fact cnt_fail_old -/ 6 ∧
     count (mkTable ⟨fails, fails, false⟩ passes) .alt notDecided = /- fact cnt_nd -/ 1) := by decide

/-- The frozen table as committed reproduces TABLE.md's count line 9 / 6 / 1 /- src cnt_pass_old -/. -/
theorem frozen_counts :
    (count frozen .canonical passes = /- fact cnt_pass_old -/ 9 ∧ count frozen .canonical fails = /- fact cnt_fail_old -/ 6 ∧
     count frozen .canonical notDecided = /- fact cnt_nd -/ 1) ∧
    (count frozen .alt passes = /- fact cnt_pass_old -/ 9 ∧ count frozen .alt fails = /- fact cnt_fail_old -/ 6 ∧
     count frozen .alt notDecided = /- fact cnt_nd -/ 1) := by decide

/-- G10's word does not depend on G10b: it reads FAILS on both footings (G10c, G10d fail). -/
theorem G10_not_moved_by_G10b : gateWord [passes, passes, fails, fails] = fails ∧
    gateWord [passes, fails, fails, fails] = fails := by decide

/-! ## C. G0a: the static weak-field limit of the law's action (rules 1-4) -/

/-- The weak-field part (order epsilon^2, with Phi, Psi, P and a0 all of order epsilon) of the record's reduced static
spherical Lagrangian /- src G0a_LGR -/ /- src G0a_LP -/ /- src G0a_W -/, with Lambda = mu_K = 0 /- src G0a_vac -/ and the
screening term absent /- src G0a_screen -/; per 4 pi r^2 dr, c = 1, K = 4 pi G. Checked against the record's lines
in gtl3_sympy_g0a.py (difference 0). Arguments: phid = Phi', psid = Psi', p = P. -/
noncomputable def L2s (K a0 r phid psid p : ℝ) : ℝ :=
  r^2*(psid^2 - 2*phid*psid)/(2*K) + r^2*(p*phid - (a0^2/K)*(-(K*p)/a0 - Real.log (1 - K*p/a0)))

/-- G0a (a): the Phi'-momentum of L2s is -r^2 Psi'/K + r^2 P (exact). -/
theorem G0a_phi_momentum (K a0 r phid psid p h : ℝ) (hK : K ≠ 0) :
    L2s K a0 r (phid + h) psid p - L2s K a0 r phid psid p = h * (-(r^2*psid/K) + r^2*p) := by
  unfold L2s; field_simp; ring

/-- G0a (a'): the Psi'-momentum of L2s is r^2 (Psi' - Phi')/K (exact Taylor identity). -/
theorem G0a_psi_momentum (K a0 r phid psid p h : ℝ) (hK : K ≠ 0) :
    L2s K a0 r phid (psid + h) p - L2s K a0 r phid psid p
      = h * (r^2*(psid - phid)/K) + h^2*(r^2/(2*K)) := by
  unfold L2s; field_simp; ring

/-- G0a (b): the P equation. For K P < a0 (the domain of W's logarithm), dL2s/dP = r^2 (Phi' - K P / (1 - K P / a0)). -/
theorem G0a_P_equation (K a0 r phid psid p : ℝ) (hK : K ≠ 0) (ha : a0 ≠ 0) (hu : K*p/a0 < 1) :
    HasDerivAt (fun q => L2s K a0 r phid psid q) (r^2*(phid - K*p/(1 - K*p/a0))) p := by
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

/-- G0a (c): Gauss. With the Phi-momentum equal to the record's exterior constant -m/K /- src G0a_hedge -/ and zero
slip Psi' = Phi' /- src G0a_slip -/ (GTL2's G5_slip_zero): Phi' - K P = m / r^2, the Newtonian pull g_N. -/
theorem G0a_gauss (K r m phid psid p : ℝ) (hK : K ≠ 0) (hr : r ≠ 0)
    (hflux : -(r^2*psid/K) + r^2*p = -(m/K)) (hslip : psid = phid) : phid - K*p = m/r^2 := by
  subst hslip
  field_simp at hflux ⊢
  linarith

/-- G0a (d): the P equation and Gauss give the law /- src G0a_lawform -/: g^2/(a0 + g) = g_N, with g = Phi', u = K P. -/
theorem G0a_law (a0 g u gN : ℝ) (ha : 0 < a0) (hg : 0 ≤ g) (hu : u < a0)
    (hP : g - u/(1 - u/a0) = 0) (hG : g - u = gN) : g^2/(a0 + g) = gN := by
  have hs : a0 - u ≠ 0 := ne_of_gt (by linarith)
  have hs1 : (1:ℝ) - u/a0 ≠ 0 := by
    intro h0; apply hs; field_simp at h0; linarith
  have h1 : g*(a0 - u) = u*a0 := by
    field_simp at hP
    linarith
  have hag : a0 + g ≠ 0 := ne_of_gt (by linarith)
  rw [← hG, div_eq_iff hag]
  linear_combination (-1:ℝ)*h1

/-- G0a, the chain: the static weak-field equations of L2s (P equation set to zero, Phi-momentum the exterior
constant, zero slip) give the law with g_N = m / r^2. Hypotheses beyond the record's lines: H-weak, H-screen,
H-vac, the exterior vacuum with flux normalisation, Phi' >= 0, K P < a0. -/
theorem G0a_static_limit (K a0 r m phid psid p : ℝ) (hK : K ≠ 0) (hr : r ≠ 0) (ha : 0 < a0)
    (hg : 0 ≤ phid) (hu : K*p < a0)
    (hP : r^2*(phid - K*p/(1 - K*p/a0)) = 0)
    (hflux : -(r^2*psid/K) + r^2*p = -(m/K)) (hslip : psid = phid) :
    phid^2/(a0 + phid) = m/r^2 := by
  have hr2 : r^2 ≠ 0 := pow_ne_zero 2 hr
  have hP' : phid - K*p/(1 - K*p/a0) = 0 := by
    rcases mul_eq_zero.mp hP with h | h
    · exact absurd h hr2
    · exact h
  exact G0a_law a0 phid (K*p) (m/r^2) ha hg hu hP' (G0a_gauss K r m phid psid p hK hr hflux hslip)

/-! ## C. G8a: H1, no ghost -/

/-- The record's K(Q) = mu_K^2 (Q - 1)^2 /- src G8a_KQ -/: exact Taylor expansion, so K'' = 2 mu_K^2 >= 0. -/
theorem G8a_KQ_second (mu Q h : ℝ) :
    mu^2*((Q + h) - 1)^2 = mu^2*(Q - 1)^2 + h*(2*mu^2*(Q - 1)) + h^2*((2*mu^2)/2) := by ring

/-- G8a, FRW scalar sector on the record's beta = 0 route: the kinetic matrix the record prints /- src G8a_KinB -/
(re-derived from its lines in gtl3_sympy_g8a.py, string-equal) has no negative entry, with K'' = 2 mu_K^2 and
eta = 0 /- src G8a_eta0 -/: diag(K'' a^3/(4 H^2 K N^3), a eta k^2/(2N)). -/
theorem G8a_kin_entries (a K Nb H mu eta k : ℝ) (ha : 0 < a) (hK : 0 < K) (hN : 0 < Nb) (hH : H ≠ 0)
    (heta : eta = 0) :
    0 ≤ (2*mu^2)*a^3/(4*H^2*K*Nb^3) ∧ a*eta*k^2/(2*Nb) = 0 := by
  refine ⟨?_, by subst heta; simp⟩
  have h3 : 0 < a^3 := pow_pos ha 3
  have hN3 : 0 < Nb^3 := pow_pos hN 3
  have hH2 : 0 < H^2 := by positivity
  apply div_nonneg
  · exact mul_nonneg (by positivity) h3.le
  · positivity

/-- G8a, sigma (P's longitudinal part, no kinetic term at eta = 0) eliminated through its own equation: its
coefficient V_ss is positive, and the zeta'^2 coefficient becomes Kin_zz + 4 Gy^2 / V_ss, which is positive for
K'' >= 0 and gamma_L >= 0 (the expressions are gtl3_sympy_g8a.py's strings). -/
theorem G8a_sigma_eliminated (a K Nb H k Kq2 gL : ℝ) (ha : 0 < a) (hK : 0 < K) (hN : 0 < Nb) (hH : H ≠ 0)
    (hk : k ≠ 0) (hKq : 0 ≤ Kq2) (hgL : 0 ≤ gL) :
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

/-- G8a, Minkowski tensor sector (the lane's transverse-traceless ansatz in C5's Lagrangian lines): the kinetic
coefficient 1/(16K) is positive and omega^2 = k^2 (gtl3_sympy_g8a.py: hd^2/(16K) - k^2 hv^2/(16K)). -/
theorem G8a_tensor_minkowski (K k : ℝ) (hK : 0 < K) :
    0 < 1/(16*K) ∧ (k^2/(16*K))/(1/(16*K)) = k^2 := by
  refine ⟨by positivity, ?_⟩
  have : (16:ℝ)*K ≠ 0 := by positivity
  field_simp

/-! ## C. G8c: criterion A stated beside criterion B -/

/-- Criterion A (light cone): a leg with dt = 0 and dx != 0 (an instantaneous constraint signal) is outside the cone
|dx| <= c |dt| for every c. Criterion B's content is CITED (SV2_causality.lean, SV2C.no_closed_loop and companions). -/
theorem G8c_critA_instantaneous_outside_cone (c dx : ℝ) (hx : dx ≠ 0) : ¬ (|dx| ≤ c * |(0:ℝ)|) := by
  simpa using abs_pos.mpr hx

/-! ## C. R21 on canonical (outside the gate list) -/

/-- R21 canonical: the matter-level forest number at the third caustic /- src R21_val -/ is at or under FRZ1's gate
Delta chi^2 <= 4 /- src R21_gate -/, the gate JNT2's G1 route and XJ1 apply; the adopted form's file and the scorecard
quote the same number. -/
theorem R21_canonical :
    (/- fact R21_val -/ (287 / 100 : ℚ)) ≤ (/- fact R21_gate -/ (4 : ℚ)) ∧
    (/- fact R21_val6 -/ (287 / 100 : ℚ)) = (/- fact R21_sc -/ (287 / 100 : ℚ)) ∧
    (/- fact R21_gate_JNT2 -/ (4 : ℚ)) = (/- fact R21_gate_XJ1 -/ (4 : ℚ)) := by norm_num

end GTL3

#print axioms GTL3.revised_words_canonical
#print axioms GTL3.revised_words_alt
#print axioms GTL3.G8_word
#print axioms GTL3.count_revised_canonical
#print axioms GTL3.count_revised_alt
#print axioms GTL3.revised_carries_both
#print axioms GTL3.dropping_A_is_another_table
#print axioms GTL3.dropping_flag_is_another_table
#print axioms GTL3.g8c_back_gives_9_6_1
#print axioms GTL3.frozen_counts
#print axioms GTL3.G10_not_moved_by_G10b
#print axioms GTL3.G0a_phi_momentum
#print axioms GTL3.G0a_psi_momentum
#print axioms GTL3.G0a_P_equation
#print axioms GTL3.G0a_gauss
#print axioms GTL3.G0a_law
#print axioms GTL3.G0a_static_limit
#print axioms GTL3.G8a_KQ_second
#print axioms GTL3.G8a_kin_entries
#print axioms GTL3.G8a_sigma_eliminated
#print axioms GTL3.G8a_tensor_minkowski
#print axioms GTL3.G8c_critA_instantaneous_outside_cone
#print axioms GTL3.R21_canonical
