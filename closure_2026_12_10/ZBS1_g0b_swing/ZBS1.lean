-- ZBS1: G0b-R on MUT2's action with the clock flow's own charge layout. Numbers from zbs1.json (4 decimals,
-- in units of 1e-4 dex). kappa = 1/2 and 5.41 FITTED. Information only; adopts nothing; changes no gate word.
-- Headroom h = sqrt(0.0660^2 - rms_G10a^2): canonical rms 0.0563, alt 0.0558 (units 1e-4: 660, 563, 558).
theorem h_can_between : 344 * 344 ≤ 660 * 660 - 563 * 563 ∧ 660 * 660 - 563 * 563 < 345 * 345 := by decide
theorem h_alt_between : 352 * 352 ≤ 660 * 660 - 558 * 558 ∧ 660 * 660 - 558 * 558 < 353 * 353 := by decide
-- R1(a) conservative (all swept dust inside R_last), S-seed: rms 0.0488 / 0.0454 (rounded; +1 for rounding) exceeds h.
theorem R1a_can_fails : 345 < 488 - 1 := by decide
theorem R1a_alt_fails : 353 < 454 - 1 := by decide
-- R1(b) profile (M_dust ~ r inside R_3), S-seed: rms 0.0124 / 0.0114 (+1 for rounding) is under h.
theorem R1b_can_passes : 124 + 1 ≤ 344 := by decide
theorem R1b_alt_passes : 114 + 1 ≤ 352 := by decide
-- the word: (a) fails and (b) passes on each footing -> DEPENDS ON THE DUST PROFILE
theorem word_depends : (345 < 488 - 1 ∧ 124 + 1 ≤ 344) ∧ (353 < 454 - 1 ∧ 114 + 1 ≤ 352) := by decide
-- MUTATE (Q_flow := C_law(R_3), full double count) bites: R1(b) rms 0.2490 / 0.2519 exceeds h.
theorem mutate_bites : 345 < 2490 - 1 ∧ 353 < 2519 - 1 := by decide
