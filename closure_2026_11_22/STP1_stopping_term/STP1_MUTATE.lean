/-
STP1 MUTATE twin (must FAIL) (2026-11-22). Lane closure_2026_11_22/STP1_stopping_term.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Certifies only algebraic identities the lane uses; no number or word.
  S1 costless switch: a step costs Delta E = N^2 c + d at every charge N; it is zero for all N iff c = 0 and d = 0
     (c = K/(2 m_in F_in) - K/(2 m_out F_out), d = g U_in(psi_sw); stp1_derive T4(a))
  S2 the held sector's scalar source: w - wstar = 2 w - s^2/(1 - s), wstar = s^2/(1 - s) - w
  S3 the Rayleigh sink: with dE/dt = -Gamma Sdot^2 and Gamma >= 0 the held energy never rises
-/
import Mathlib

namespace STP1

theorem S1_costless (c d : ℝ) : (∀ N : ℝ, N ^ 2 * c + d = 0) ↔ (c = 0 ∧ d = 0) := by
  constructor
  · intro h
    have h0 := h 0
    have h1 := h 1
    simp at h0
    constructor <;> nlinarith [h0, h1]
  · rintro ⟨rfl, rfl⟩ N; ring

theorem S2_source (w s : ℝ) : w - (s ^ 2 / (1 - s) - w) = 2 * w - s ^ 2 / (1 - s) := by ring

theorem S3_sink_ghost (Sdot : ℝ) (Gam : ℝ) (hG : Gam = -1) : -Gam * Sdot ^ 2 ≤ 0 := by
  have := sq_nonneg Sdot; nlinarith

end STP1
