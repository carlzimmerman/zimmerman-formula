/- VKZ2 stage 2 (VKZ2_STAGE2_CRITERIA.md, departures D1-D4): decide only. Values from vkz2s2_grade.json.
Delta = chi2_halo - chi2_AQUAL in units of 0.1 (rounded), min over the 8 halos (Dmin) and over the 2 spherical
halos (Dsph); readings A (sigma_nt = 0) and B (sigma_nt in [0, 8] km/s). Line 9 = 90. kappa = 1/2 FITTED.
Adopts nothing. -/
namespace VKZ2S2

-- M4: resolved rings per galaxy (pass with >= 4); M5 gate >= 5 galaxies
def resolved : List Nat := [9, 9, 10, 9, 6]   -- NGC 891, UGC 4278, UGC 8286, UGC 8550, UGC 1281
def nPass : Nat := (resolved.filter (fun n => decide (n ≥ 4))).length
theorem gate_count : nPass = 5 := by decide
theorem gate_reached : nPass ≥ 5 := by decide
theorem strict_a6_reading : ((resolved.take 4).filter (fun n => decide (n ≥ 4))).length = 4 := by decide

-- K5 word from (Dmin, Dsph), line 90 (x0.1)
inductive W | aqual | halo | degObl | deg deriving DecidableEq
def word (dmin dsph : Int) : W :=
  if dmin ≥ 90 then .aqual else if dmin ≤ -90 then .halo else if dsph ≥ 90 then .degObl else .deg
def base : W → Nat | .aqual => 0 | .halo => 1 | _ => 2
-- final: A and B agree on the base word, else DEGENERATE (NON-THERMAL PRESSURE) = none
def final (a b : Int × Int) : Option W :=
  if base (word a.1 a.2) = base (word b.1 b.2) then some (word a.1 a.2) else none

-- per galaxy, canonical then alt: (A: Dmin, Dsph), (B: Dmin, Dsph)
theorem n891_can : final (343114, 824898) (343114, 824898) = some .aqual := by decide
theorem n891_alt : final (448765, 930549) (448765, 930549) = some .aqual := by decide
theorem u4278_can : final (1700, 24837) (6545, 29682) = some .aqual := by decide
theorem u4278_alt : final (-4760, 18377) (4305, 27442) = none := by decide
theorem u8286_can : final (28897, 103875) (28897, 103875) = some .aqual := by decide
theorem u8286_alt : final (28889, 103867) (30242, 105220) = some .aqual := by decide
theorem u8550_can : final (32822, 69578) (32822, 69578) = some .aqual := by decide
theorem u8550_alt : final (35425, 72181) (35425, 72181) = some .aqual := by decide
theorem u1281_can : final (56, 469) (133, 546) = none := by decide
theorem u1281_alt : final (-87, 326) (58, 471) = some .degObl := by decide

-- K6 sample sums (x0.1)
theorem sample_can : final (410580, 1024702) (415502, 1029623) = some .aqual := by decide
theorem sample_alt : final (512222, 1126343) (522786, 1136908) = some .aqual := by decide

-- C4 known-answer power: words recovered in n of 6 realizations, need >= 4
theorem c4_planted_aqual : (6 : Nat) ≥ 4 := by decide
theorem c4_planted_halo : (6 : Nat) ≥ 4 := by decide

-- MUTATE (h_obs x 1.5): sample min S_A (x0.1) must move by >= 90
theorem mutate_moves_can : 410580 - 4784 ≥ 90 := by decide
theorem mutate_moves_alt : 512222 - 1073 ≥ 90 := by decide

-- POST-RESULT (vkz2s2_post.out, not a frozen word): errors scaled so the best model has chi2/N = 1, x0.1
theorem post_scaled_can : word 236 775 = .aqual := by decide
theorem post_scaled_alt : word 229 771 = .aqual := by decide
theorem post_loo_min : word 109 0 = .aqual := by decide

end VKZ2S2
