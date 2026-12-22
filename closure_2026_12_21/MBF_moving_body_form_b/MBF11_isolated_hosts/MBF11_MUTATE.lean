/-
MBF11_MUTATE: the mutant twin of MBF11.lean. The mutation drops grad Xi_ext from the charge's force law (the charge
accelerates at grad Xi_int - grad phi), so the push vanishes (and the distant field then pulls the charge with the
baryons). Every statement below is the original claim under that mutation; every one must FAIL, and the file must
exit 1 (compile_MUTATE.txt). Statements that do not involve the push (the held-state law, the exposure and in-time
lemmas, the DR4 margin) are not repeated here.
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/
import Mathlib

namespace MBF11_MUTATE

section Push
variable {V : Type*} [AddCommGroup V]

theorem point_identity (gXiI gXiE gPhi : V) : (gXiI - gPhi) - (-gPhi) = gXiI + gXiE := by abel

theorem push_is_grad_xi_ext (gXiI gXiE gPhiI gPhiE : V) (held : gXiI = gPhiI) :
    (gXiI - (gPhiI + gPhiE)) - (-gPhiE) = gXiE := by
  subst held; abel

theorem held_source (gXiI gXiE gPhiI gPhiE : V) (held : gXiI = gPhiI) (hE : gXiE = gPhiE) :
    (gXiI - (gPhiI + gPhiE)) - (-gPhiE) = gPhiE ∧ gXiE - gPhiE = 0 := by
  subst held; subst hE; constructor <;> abel

theorem unheld_source (gXiI gXiE gPhiI gPhiE s : V) (held : gXiI = gPhiI) (hE : gXiE = gPhiE + s) :
    (gXiI - (gPhiI + gPhiE)) - (-gPhiE) = gPhiE + s := by
  subst held; subst hE; abel

theorem push_zero_iff (gXiI gXiE gPhiI gPhiE : V) (held : gXiI = gPhiI) :
    (gXiI - (gPhiI + gPhiE)) - (-gPhiE) = 0 ↔ gXiE = 0 := by
  subst held; constructor <;> intro h <;> abel_nf at h ⊢

end Push

theorem push_norm {V : Type*} [NormedAddCommGroup V] (gXiI gXiE gPhiI gPhiE : V) (held : gXiI = gPhiI) :
    ‖(gXiI - (gPhiI + gPhiE)) - (-gPhiE)‖ = ‖gXiE‖ := by
  subst held; simp

/-- with the charge also pulled by the distant field (h2 carries Mt g), the unit is not slowed -/
theorem unit_slow {Mb Mt g a F : ℝ} (hMb : 0 < Mb) (hg : 0 < g) (hMt : 55 * Mb ≤ Mt)
    (h1 : Mb * a = Mb * g - F) (h2 : Mt * a = F + Mt * g) : a < g / 50 := by
  have hMt0 : 0 ≤ Mt := by nlinarith
  have hs : 0 < Mb + Mt := by linarith
  have hsum : (Mb + Mt) * a = (Mb + Mt) * g := by linarith
  have key : (Mb + Mt) * a < (Mb + Mt) * (g / 50) := by nlinarith
  exact lt_of_mul_lt_mul_left key hs.le

section Chain
noncomputable def Gn : ℝ := 6674 / 10 ^ 14
noncomputable def Msun : ℝ := 1989 * 10 ^ 27
noncomputable def Mcensus : ℝ := 66814 * 10 ^ 6 * Msun
noncomputable def kpc : ℝ := 30857 * 10 ^ 15
noncomputable def Gyr : ℝ := 315576 * 10 ^ 11
/-- the push with grad Xi_ext dropped -/
noncomputable def push : ℝ := 0
noncomputable def cf : ℝ := 23 / 10

theorem mw_edge : (88 * kpc) ^ 2 < Gn * Mcensus / push ∧ Gn * Mcensus / push < (89 * kpc) ^ 2 := by
  unfold Gn Mcensus Msun push kpc; constructor <;> norm_num

theorem mw_reach : 363 * kpc < push * (10 * Gyr) ^ 2 / (2 * cf ^ 2) ∧ push * (10 * Gyr) ^ 2 / (2 * cf ^ 2) < 364 * kpc ∧
    32 * kpc < push * (3 * Gyr) ^ 2 / (2 * cf ^ 2) ∧ push * (3 * Gyr) ^ 2 / (2 * cf ^ 2) < 33 * kpc := by
  unfold push Gyr cf kpc; refine ⟨?_, ?_, ?_, ?_⟩ <;> norm_num

theorem mw_rows_exposed (R : ℝ) (hR : R = 100 ∨ R = 200 ∨ R = 273) :
    Gn * Mcensus < push * (R * kpc) ^ 2 ∧ cf ^ 2 * (2 * (R * kpc) / push) ≤ (10 * Gyr) ^ 2 := by
  unfold Gn Mcensus Msun push kpc cf Gyr
  rcases hR with h | h | h <;> subst h <;> constructor <;> norm_num

theorem mw_not_in_three : (3 * Gyr) ^ 2 < cf ^ 2 * (2 * (100 * kpc) / push) := by
  unfold push Gyr cf kpc; norm_num

end Chain

end MBF11_MUTATE
