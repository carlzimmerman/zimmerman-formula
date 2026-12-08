# DLC1 departures from FROZEN_CRITERIA.md (e518689725)

All of these were written after the data dictionary and the build counts were seen, and before any fit number existed.

- **D1, v_perp fallback.** His catalogue has no per-star proper motions, so v_perp_kms is his `v_2d_kms` (section 3's fallback path).
  - K3 checks it on the 3,257 pairs in both catalogues (any tier). Median absolute fractional difference from our v_perp is 0.89 %, against the 5 % warning line: "mapping consistent".
  - On the same pairs, sep differs by 0.11 % and M_tot by 0.004 %.
  - d_pc, sep_kAU and the masses all follow the primary path. His own `mass_tot_msun` differs from ours by a median 2.9 %, which is information only; we use our pipeline's mass relation, as frozen.
- **D2, catalogue-level ṽ cap.** His dictionary says the file holds only pairs with ṽ < 3.5, and his Tier 1 likelihood uses ṽ < 3.0. Our frozen pipeline applies no catalogue cap (estimator VTCAP 6.0 only).
  - Control row **U30** was added after the freeze: our 7,416 pairs cut at ṽ < 3.0. It is information only and carries no word.
  - The build found only 1 of our 7,416 pairs at ṽ >= 3, so the cap cannot move our number. D1 keeps his file's ṽ < 3.5 rows as they are.
- **D3, tier flags.** `tier0` and `tier1` are both true on all 17,241 file rows. The file holds Tier 1 to 4 only (17,241 rows; the dictionary's 17,229 is the ṽ < 3.0 subset). So D0 and D1 are the same 4,132 pairs inside our domain, and D0 is not fitted separately in the result.
- **D4, Galactic latitude.** |b| is computed from star 1's position only; at under 30 kAU and over 20 pc the two stars sit within a degree of each other.
- **D5, fit gate.** The fits call VET1's `--_child-fit` directly, 4 at a time, rather than through `run_fit_on`'s heavy-job wait loop. It is the same computation: the pipeline is sha-checked in the child, and the seed is fixed at 20261216 for every catalogue.
- **D6, domain cut flow, information.** 17,241 file rows; 6,600 after 2 < s < 30 kAU; 4,805 after |b| > 15; 4,132 after G < 17. The d, mass and parallax S/N cuts remove none. Most of his pairs lie below 2 kAU or at |b| < 15 deg, outside our registered domain.
- **D7, K2 failed by design, shaped plant added (post hoc, after the fits).** Frozen K2 multiplies every v_perp by 1.10. The pipeline pins its velocity scale kappa on the high-acceleration bins (ANCHOR, `fit_gamma`), so a uniform scale is absorbed: kappa went from 0.9686 to 1.0655 (canonical) and gamma-hat did not move (1.1700 both times). **K2 reads FAIL, as frozen.** It was a badly designed control: it tests the scale nuisance, not the estimator's response to a low-acceleration boost.
  - Added control `dlc1_k2b.py`: D1 with v_perp x 1.10 on the 989 pairs with g_N < a0 (canonical) only. gamma-hat rises to 1.3450 / 1.3475, so it **BITES** on both footings.
  - Its mutant (x 1.00) does **NOT BITE**.
