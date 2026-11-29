/-
DLM1 algebra certificate (2026-11-23): the delivery mechanism of form B (closure_2026_11_22/FORMAL_MECHANISM_2026_11_23.md).
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Certifies only the algebra the propositions use; no number or word.
  T1 law on baryons alone: ds_h/ds_d = -(e_hd - 1)/(e_hh - 1) = -1 forces e_hd = e_hh
  T2 then the gravity-silent stiffness e_hh - 2 e_hd + e_dd equals e_dd - e_hh
  T3 at the held edge (e_dd = 0, e_hh > 0) that stiffness is negative
  T4 at the edge the Hessian determinant e_hh e_dd - e_hd^2 is negative whenever e_hd != 0
  T5 R1 = w(s_h + s_d) - w(s_d): its Hessian [[a, a], [a, a - b]] has determinant -a b < 0 (a, b > 0)
  T6 R1's relative stiffness a - 2a + (a - b) = -b < 0
  T7 energy match: KE - psi_A = G M_b / R_e - G (M_b + S) / R_ta
  T8 energy-set edge: KE = psi_A iff R_ta / R_e = 1 + S / M_b (positive G, M_b, R_e, R_ta)
  T9 static held balance w'(s) = s/(1 - s) = y + s iff s^2 + s y - y = 0 (s != 1)
-/
import Mathlib

namespace DLM1_MUTATE

theorem T1_law_forces_ehd (ehh ehd : ℝ) (h1 : ehh - 1 ≠ 0) (h : -(ehd - 1) / (ehh - 1) = -1) : ehd = ehh := by
  field_simp at h; linarith

theorem T2_relative_stiffness (ehh ehd edd : ℝ) (h : ehd = ehh) : ehh - 2 * ehd + edd = edd - ehh := by
  subst h; ring

theorem T3_edge_unstable (ehh ehd edd : ℝ) (h : ehd = ehh) (he : edd = 0) (hp : 0 < ehh) :
    ehh - 2 * ehd + edd < 0 := by
  subst h; subst he; linarith

theorem T4_edge_det (ehh ehd : ℝ) (hn : ehd ≠ 0) : ehh * 0 - ehd ^ 2 < 0 := by
  have := pow_pos (abs_pos.mpr hn) 2
  rw [sq_abs] at this; linarith

theorem T5_R1_det (a b : ℝ) (ha : 0 < a) (hb : 0 < b) : a * (a - b) - a * a > 0 := by
  nlinarith [mul_pos ha hb]

theorem T6_R1_relative (a b : ℝ) (hb : 0 < b) : a - 2 * a + (a - b) < 0 := by linarith

theorem T7_energy_match (G Mb S Re Rta Pe Pr : ℝ) (hRe : Re ≠ 0) (hRt : Rta ≠ 0) :
    ((Pe - Pr) + G * (Mb + S) * (1 / Re - 1 / Rta)) - ((Pe - Pr) + G * S / Re)
      = G * Mb / Re - G * (Mb + S) / Rta := by
  field_simp; ring

theorem T8_edge (G Mb S Re Rta : ℝ) (hG : 0 < G) (hM : 0 < Mb) (hRe : 0 < Re) (hRt : 0 < Rta) :
    G * Mb / Re - G * (Mb + S) / Rta = 0 ↔ Rta / Re = 1 + S / Mb := by
  constructor
  · intro h
    have h' : G * (Mb * Rta - (Mb + S) * Re) / (Re * Rta) = 0 := by
      rw [← h]; field_simp
    have hnum : Mb * Rta - (Mb + S) * Re = 0 := by
      rcases div_eq_zero_iff.mp h' with h1 | h1
      · rcases mul_eq_zero.mp h1 with h2 | h2
        · linarith
        · exact h2
      · exact absurd h1 (by positivity)
    field_simp; linarith
  · intro h
    field_simp at h
    field_simp; nlinarith [h]

theorem T9_static_law (s y : ℝ) (hs : s ≠ 1) : s / (1 - s) = y + s ↔ s ^ 2 + s * y - y = 0 := by
  have h1 : (1 - s) ≠ 0 := sub_ne_zero.mpr (Ne.symm hs)
  rw [div_eq_iff h1]; constructor <;> intro h <;> nlinarith [h]

end DLM1_MUTATE

#print axioms DLM1_MUTATE.T1_law_forces_ehd
#print axioms DLM1_MUTATE.T2_relative_stiffness
#print axioms DLM1_MUTATE.T3_edge_unstable
#print axioms DLM1_MUTATE.T4_edge_det
#print axioms DLM1_MUTATE.T5_R1_det
#print axioms DLM1_MUTATE.T6_R1_relative
#print axioms DLM1_MUTATE.T7_energy_match
#print axioms DLM1_MUTATE.T8_edge
#print axioms DLM1_MUTATE.T9_static_law
