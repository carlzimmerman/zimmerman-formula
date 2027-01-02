/-
JWP1_MUTATE: false twins of JWP1.lean; every theorem must fail to compile. Information only.
-/
import Mathlib

theorem jwp1m_bracket (M Mb ν : ℝ) (hb : 0 < Mb) (hν : 1 ≤ ν) (hM : M = ν * Mb) :
    M ≤ Mb := by
  rw [hM]; nlinarith

theorem jwp1m_share (M Mb Qm : ℝ) (hb : 0 < Mb) (hM : 0 < M) (hq : 0 < Qm) (hQ : M / Mb ≤ Qm) :
    Mb / M ≤ 1 / Qm := by
  rw [div_le_iff₀ hb] at hQ
  rw [div_le_div_iff₀ hM hq]
  linarith

theorem jwp1m_share_095 (s Qm : ℝ) (hq : 0 < Qm) (hQ : Qm ≤ 1.092) (hs : 1 / Qm ≤ s) : 0.95 < s := by
  have : (0.95:ℝ) < 1 / Qm := by
    rw [lt_div_iff₀ hq]; nlinarith
  linarith

theorem jwp1m_external_raises (ν : ℝ → ℝ) (hν : Antitone ν) (yint ytot : ℝ) (h : yint ≤ ytot) :
    ν yint ≤ ν ytot := hν h

theorem jwp1m_exclude_line : (3:ℝ) * 1.092 < 3.27 := by norm_num
