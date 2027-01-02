/-
JWP1: the algebra behind the sealed J0946+1006 prediction (CFG667, cited as CFG672). It certifies algebra,
not physics, and no number read from data or from the sealed grid. Information only; adopts nothing.
kappa = 1/2 FITTED; footings never pooled.

1. If lensing mass M = nu * Mb with nu >= 1 and Mb > 0, then M / nu = Mb <= M, and Q = M / Mb equals nu.
2. If Q = M / Mb <= Qmax, the share of normal matter Mb / M is at least 1 / Qmax.
3. With Qmax <= 1.092 (the larger of the two footings at 0.3 kpc), the share is above 0.9.
4. If nu is antitone (falls as the pull grows) and a second pull only raises the total, nu at the total is at most
   nu at the body's own pull: counting the lens galaxy's pull can only lower the cap.
5. The frozen thresholds at 0.3 kpc: 1.25 * 1.076 < 1.35 and 3 * 1.092 < 3.28.
-/
import Mathlib

theorem jwp1_bracket (M Mb ν : ℝ) (hb : 0 < Mb) (hν : 1 ≤ ν) (hM : M = ν * Mb) :
    M / ν = Mb ∧ Mb ≤ M := by
  have hν0 : ν ≠ 0 := by linarith
  constructor
  · rw [hM]; field_simp
  · rw [hM]; nlinarith

theorem jwp1_Q_is_nu (M Mb ν : ℝ) (hb : 0 < Mb) (hM : M = ν * Mb) : M / Mb = ν := by
  have h : Mb ≠ 0 := ne_of_gt hb
  rw [hM]; field_simp

theorem jwp1_share (M Mb Qm : ℝ) (hb : 0 < Mb) (hM : 0 < M) (hq : 0 < Qm) (hQ : M / Mb ≤ Qm) :
    1 / Qm ≤ Mb / M := by
  rw [div_le_iff₀ hb] at hQ
  rw [div_le_div_iff₀ hq hM]
  linarith

theorem jwp1_share_090 (s Qm : ℝ) (hq : 0 < Qm) (hQ : Qm ≤ 1.092) (hs : 1 / Qm ≤ s) : 0.9 < s := by
  have : (0.9:ℝ) < 1 / Qm := by
    rw [lt_div_iff₀ hq]; nlinarith
  linarith

theorem jwp1_external_lowers (ν : ℝ → ℝ) (hν : Antitone ν) (yint ytot : ℝ) (h : yint ≤ ytot) :
    ν ytot ≤ ν yint := hν h

theorem jwp1_survive_line : (1.25:ℝ) * 1.076 < 1.35 := by norm_num

theorem jwp1_exclude_line : (3:ℝ) * 1.092 < 3.28 := by norm_num
