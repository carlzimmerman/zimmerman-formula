# MWD1 AMENDMENT A1: gate G2 repaired before any DR4 velocity is read (owner, 2026-12-04: "Amend G2 first")

Committed alone on 2026-12-04, about 02:00 UTC, on the owner's words typed in the MWD1 session
(`prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-04_MWD1_AMEND_G2.md`).
- **Status at commit:** no DR4 velocity of design B's sample has been read. The DR4 chunks are still being fetched,
  and `--curve` has never run.
- **Scope:** this amends FROZEN_CRITERIA.md (sha256 44fc61c4...afaf) section 6 (G2) and the random part of section
  7's sigma_stat. Nothing else changes.
- **Not hidden:** the as-frozen G2 is still run on the real positions and printed first, beside every word.

kappa = 1/2 and 5.41 FITTED; footings never pooled; not theory closed. Self-built only; not blind to SB1's curve; the
expected word stays LEVEL (preference chance about 0.14-0.18). Adopts nothing.

## Why (all from the stand-in rehearsal of the frozen G2, `run/g2_rehearsal.out`, SB1's Ou+24 positions)

1. **The mock had no tilt, while repair 2 subtracts the spherical-alignment cross term.** The result is a -0.82 %
   bias at 6-10 kpc for the form B truth; it is 0.00 % with the term off. The mock must obey the estimator's own
   assumption: DR4's sample follows spherical alignment (k = 0.93 +- 0.09, `map/BUDGET.md`), and the bracket 0 /
   measured carries the doubt.
2. **The pull test used the wrong error.**
   - Against the claimed sigma_stat the pull sd is 0.43-0.54. That sigma carries bracket half-ranges (cross term,
     wedge, HNU), which the mock never varies.
   - Against the bootstrap alone it is 1.33-1.60. The bootstrap, with its edges held, misses the scatter from
     distance errors (stars migrating between bins).
   - The measurement file's random error has the same defect as the second point. It is fixed here too, and it can
     only grow.
3. **The third truth was the jagged DR4 curve, interpolated linearly.** Averaging a jagged truth over each bin's stars
   gives apparent "biases" of up to +2.6 % (20.7 kpc) and -1.2 % (17.2 kpc) even with T = 0. The two smooth truths
   stay within +-0.25 % at T = 0 apart from three sparse bins, which is consistent with the noise of 20 realisations.
   A truth's bin-to-bin noise is not an estimator bias.
4. **Twenty realisations are too few for a 0.5 % bias rule in sparse bins** (per-realisation scatter 1-3 % at
   15-22 kpc).

## The amended gate G2' (replaces criteria section 6's G2 for the word; the frozen G2 is still printed)

- **A1.1 Tilt.** In each mock star's meridional plane, (v_r, v_theta) are drawn with sigma_r = sigma_R(R) and
  sigma_theta = sigma_z(R) (C8's functions), then rotated into (v_R, v_z) by alpha = atan2(z, R).
  - The mean azimuthal speed follows section 4 with the estimator's own cross term:
    vbar_phi^2 = V_true^2 + sigma_R^2 (1 - R / 3 kpc - R / h_true) - sigma_phi^2 + (sigma_R^2 - sigma_z^2).
  - All other C8 parameters are unchanged.
- **A1.2 Truths.** Form B canonical at s = 1 and the 1.17e12 predicted halo at s = 0.895, both as frozen.
  - The third truth is now the **smooth** shape of SB1's DR4 diagnostic curve: a cubic polynomial in R, fitted by
    weighted least squares (weights 1 / random-only sigma^2 from that file's random-only twin) over its bins with
    R <= 27.5 kpc.
  - Each truth is held flat at its 27.5 kpc value beyond 27.5 kpc (beyond the scored range).
- **A1.3 Two mock sets per truth, on the real positions:**
  - **A**, for calibration: 50 realisations, seeds SEED + 1000 (k + 1) + r;
  - **B**, for testing: 50 realisations, seeds SEED + 1000 (k + 1) + 500 + r.
- **A1.4 Mock random error.** sigma_mock(bin) is the standard deviation of (V - V_true) / V_true over set A, pooled
  over the three truths.
  - Bins are matched by their edges.
  - A bin present in fewer than 30 pooled set-A realisations takes the value interpolated in R from its neighbours.
- **A1.5 The random error used everywhere:** sigma_rand = max(bootstrap half-width, sigma_mock x V), per bin.
  - It replaces the bootstrap half-width in G2's pull test.
  - It also replaces it in section 7's sigma_stat = hypot(sigma_rand, bin-to-bin systematic), for the scored file and
    every FRAGILE file. The random-only variant carries sigma_rand alone.
  - For the data, each bin takes the set-A sigma_mock of the same edges, else the value interpolated in R.
  - This can only enlarge errors.
- **A1.6 PASS rule, all three truths:**
  - **Bias:** the mean of (V - V_true) / V_true over sets A and B (100 realisations) must be within 0.5 % in every bin
    with R < 22 kpc. Beyond 22 kpc, |mean bias| <= sigma_stat / 3 (the frozen rule).
  - **Pulls:** on set B only, (V - V_true) / sigma_rand. The pull sd in each zone of `map/BUDGET.md` must lie in
    [0.8, 1.25] (the frozen window). A zone with no bins is not counted.
  - **FAIL:** NO VERDICT (KNOWN ANSWER), with the as-computed word printed after it.
- **A1.7 The as-frozen G2** (untilted mock, jagged third truth, 20 realisations, claimed sigma) runs on the real
  positions as well, and is printed first. Every word line reads: "G2 as frozen: <word>; G2' (Amendment A1):
  <word>".

## Order and disclosure

- This file is committed alone. Only then is G2' coded, rehearsed on the stand-in, and run on the real positions.
- If the stand-in rehearsal of G2' fails, nothing is changed again before the owner sees it. The real G2' still runs,
  and its result decides.
- Written after seeing the frozen G2's stand-in rehearsal. Every change above answers a defect visible there, and
  none uses a DR4 velocity of design B's sample.
