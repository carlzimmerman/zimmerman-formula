/-
CIRN_False: statements like those of the other CIRN files with one factor, sign, power or condition changed are FALSE. So the true ones are not empty words.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* are FITTED.
-/
import CIRN_Disc
import CIRN_Motion
import CIRN_Normal
import CIRN_Paper
open Real MeasureTheory Set ProbabilityTheory Matrix
namespace CIRN
noncomputable section

/-- opposite satellites go against each other also when they turn in opposite senses -/
theorem false_whatever_sense : ¬ ∀ (n z r s : Fin 3 → ℝ) (om om' c : ℝ), 0 < om → om' ≠ 0 → 0 < c → onSky n s = -c • onSky n r → los n z r om ≠ 0 → los n z r om * los n z s om' < 0 := by
  intro h
  have e1 : los ![0, 0, 1] ![1, 0, 0] ![0, 1, 0] 1 = 1 := by simp [los, crossProduct, dotProduct, Fin.sum_univ_three]
  have e2 : los ![0, 0, 1] ![1, 0, 0] ![0, -1, 0] (-1) = 1 := by simp [los, crossProduct, dotProduct, Fin.sum_univ_three]
  have k := h ![0, 0, 1] ![1, 0, 0] ![0, 1, 0] ![0, -1, 0] 1 (-1) 1 one_pos (by norm_num) one_pos (by ext i; fin_cases i <;> simp [onSky, dotProduct, Fin.sum_univ_three]) (by rw [e1]; exact one_ne_zero)
  rw [e1, e2] at k; norm_num at k

/-- 90 in place of 180 -/
theorem false_ninety : ¬ ∀ x y : ℂ, x ≠ 0 → y ≠ 0 → chance (fun psi => side x psi * side y psi < 0) = 1 - off x y / 90 := by
  intro h
  have k := h 1 1 one_ne_zero one_ne_zero
  rw [turned_pair_degrees one_ne_zero one_ne_zero, off, InnerProductGeometry.angle_self one_ne_zero] at k
  norm_num at k

/-- a satellite of the disc and one that does not belong to it always go against each other -/
theorem false_mixed_always : ¬ ∀ (x : ℂ) (v : ℝ), x ≠ 0 → v ≠ 0 → chance (fun psi => side x psi * v < 0) = 1 := by
  intro h
  have k := h 1 1 one_ne_zero one_ne_zero
  rw [mixed_pair one_ne_zero one_ne_zero] at k; norm_num at k

/-- a motion up to twice the lowest speed counted cannot turn a direction round -/
theorem false_twice_the_lowest : ¬ ∀ v1 v2 w lo : ℝ, |w| ≤ 2 * lo → lo < |v1 - w| → lo < |v2 - w| → ((v1 - w) * (v2 - w) < 0 ↔ v1 * v2 < 0) := by
  intro h
  have k := (h (1 / 2) (-1) 2 1 (by norm_num) (by rw [abs_of_neg] <;> norm_num) (by rw [abs_of_neg] <;> norm_num)).2 (by norm_num)
  norm_num at k

/-- the big galaxy's own motion raises the share that move against each other -/
theorem false_own_motion_raises : ¬ ∀ (nu mu : Measure ℝ) (_ : IsProbabilityMeasure nu) (_ : IsProbabilityMeasure mu) (lo hi : ℝ), 0 ≤ lo → (nu.prod (mu.prod mu)).real (Counted lo hi) ≠ 0 →
    1 / 2 ≤ shareOf (nu.prod (mu.prod mu)) (Counted lo hi) Against := by
  intro h
  have e : (Measure.dirac (0 : ℝ)).prod ((Measure.dirac (1 : ℝ)).prod (Measure.dirac (1 : ℝ))) = Measure.dirac (0, 1, 1) := by rw [Measure.dirac_prod_dirac, Measure.dirac_prod_dirac]
  have c1 : (Measure.dirac ((0 : ℝ), (1 : ℝ), (1 : ℝ))).real (Counted 0 2) = 1 := by
    rw [measureReal_def, Measure.dirac_apply' _ (measurable_counted 0 2), indicator_of_mem (by norm_num [Counted])]; simp
  have c2 : (Measure.dirac ((0 : ℝ), (1 : ℝ), (1 : ℝ))).real (Counted 0 2 ∩ Against) = 0 := by
    rw [measureReal_def, Measure.dirac_apply' _ ((measurable_counted 0 2).inter measurable_against), indicator_of_notMem (by norm_num [Against])]; simp
  have k := h (Measure.dirac 0) (Measure.dirac 1) inferInstance inferInstance 0 2 le_rfl (by rw [e, c1]; exact one_ne_zero)
  rw [e, shareOf, c1, c2] at k; norm_num at k

/-- arcsin f in place of arcsin (f^2/(1 + f^2)) -/
theorem false_arcsin_f : ¬ ∀ f : ℝ, (Measure.pi fun _ : Fin 3 => gaussianReal 0 1).real {g | 0 < (1 * g 0 - f * 1 * g 2) * (1 * g 1 - f * 1 * g 2)} = 1 / 2 + arcsin f / π := by
  intro h
  have k := h 1
  have hpi := pi_pos
  have e : arcsin (1 / 2) = π / 6 := by rw [← sin_pi_div_six]; exact arcsin_sin (by linarith) (by linarith)
  rw [moving_galaxy one_pos, arcsin_one, show (1 : ℝ) ^ 2 / (1 + 1 ^ 2) = 1 / 2 by norm_num, e] at k
  field_simp at k; norm_num at k

/-- half of the satellites on the disc make half of the pairs -/
theorem false_half_is_half : ¬ ∀ (m : Measure ℝ) (_ : IsProbabilityMeasure m) (onDisc : Set ℝ), m.real onDisc = 1 / 2 → (m.prod m).real (onDisc ×ˢ onDisc) = 1 / 2 := by
  intro h
  have p : IsProbabilityMeasure (volume.restrict (Ioc (0 : ℝ) 1)) := ⟨by simp⟩
  have a : (volume.restrict (Ioc (0 : ℝ) 1)).real (Ioc 0 (1 / 2)) = 1 / 2 := by
    rw [measureReal_def, Measure.restrict_apply measurableSet_Ioc, inter_eq_left.2 (Ioc_subset_Ioc_right (by norm_num)), Real.volume_Ioc, ENNReal.toReal_ofReal (by norm_num)]; norm_num
  have k := h _ p _ a
  rw [half_gives_a_quarter _ _ a] at k; norm_num at k

/-- D is one half when all satellites turn -/
theorem false_D_half : ¬ ∀ h : ℝ, D (someGalaxies 1 h) = 1 / 2 := by
  intro h
  have k := h 0
  rw [D_some_galaxies] at k; norm_num at k

/-- the part of the satellites equals the share of the galaxies, without the root -/
theorem false_no_root : ¬ ∀ p F h h' : ℝ, 0 ≤ p → 0 ≤ F → (D (partOfSatellites p h) = D (someGalaxies F h') ↔ p = F) := by
  intro h
  have k := (h (1 / 2) (1 / 4) 0 0 (by norm_num) (by norm_num)).1 (by rw [D_part_of_satellites, D_some_galaxies]; norm_num)
  norm_num at k

/-- discs that hold the part p of the satellites are to the pairs what full discs around the share p of the galaxies are, not p^2 -/
theorem false_part_like_share : ¬ ∀ (m : Measure ℝ) (_ : IsProbabilityMeasure m) (onDisc : Set ℝ) (full rest : Measure ℝ), MeasurableSet onDisc → partLaw m onDisc full rest = someLaw (m.real onDisc) full rest := by
  intro h
  have p : IsProbabilityMeasure (volume.restrict (Ioc (0 : ℝ) 1)) := ⟨by simp⟩
  have a : (volume.restrict (Ioc (0 : ℝ) 1)).real (Ioc 0 (1 / 2)) = 1 / 2 := by
    rw [measureReal_def, Measure.restrict_apply measurableSet_Ioc, inter_eq_left.2 (Ioc_subset_Ioc_right (by norm_num)), Real.volume_Ioc, ENNReal.toReal_ofReal (by norm_num)]; norm_num
  have k := congrFun (h _ p (Ioc 0 (1 / 2)) (Measure.dirac 0) 0 measurableSet_Ioc) univ
  rw [part_like_some _ measurableSet_Ioc _ _ a, a] at k
  simp [someLaw] at k
  norm_num at k

/-- a limit read off without taking away what is seen without discs -/
theorem false_no_ground : ¬ ∀ s s0 s1 F : ℝ, s1 ≠ s0 → (s = F * s1 + (1 - F) * s0 ↔ F = s / s1) := by
  intro h
  have k := (h (1 / 2) (1 / 2) 1 0 (by norm_num)).1 (by norm_num)
  norm_num at k

/-- 3 times in 1,000 in place of 3 times in 10,000 -/
theorem false_in_a_thousand : ¬ 0.0025 < ∑ k ∈ Finset.range 6, (Nat.choose 12 k : ℝ) * 0.87 ^ k * 0.13 ^ (12 - k) := by
  have := five_of_twelve.2
  intro h; linarith

/-- the core's motion taken off plainly, not by squares -/
theorem false_plain_difference : ¬ ∀ a b : ℝ, 0 < b → b < a → √(a ^ 2 - b ^ 2) = a - b := by
  intro h
  have k := h 0.27 0.16 (by norm_num) (by norm_num)
  have := core_taken_out.1.1
  rw [k] at this; norm_num at this

/-- the speed limit as printed falls with distance -/
theorem false_printed_falls : ¬ StrictAntiOn limitPrinted (Ioi 0) := by
  intro h
  have a := h (show (1 : ℝ) ∈ Ioi 0 by norm_num) (show (2 : ℝ) ∈ Ioi 0 by norm_num) (by norm_num)
  have b := printed_rises (show (1 : ℝ) ∈ Ioi 0 by norm_num) (show (2 : ℝ) ∈ Ioi 0 by norm_num) (by norm_num)
  exact lt_asymm a b

end
end CIRN
