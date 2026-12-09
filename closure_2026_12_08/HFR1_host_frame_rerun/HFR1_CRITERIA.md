# HFR1 frozen criteria: MSP1 and MSB1 re-run at the speeds the record's frame rule gives, on the narrowed window

Written 2026-12-09, before any HFR1 script or number. Committed alone. Opened on Carl's words "Yes, freeze it", in
reply to the offer of a host-frame re-run lane.

Information only: adopts nothing and changes no gate word or tally. Carl's decision 2026-12-09c (the 92-cell window)
stands unless Carl changes it. kappa = 1/2, 5.41 and ell FITTED. Footings never pooled. No particle. No fetch.

## Not blind

Read before writing:
- MSP1 and MSB1 (their RESULTs). Both used CMB-frame speeds: 370 km/s for the Sun and the binaries, 600 km/s for the
  galaxies.
- Carl's decision 2026-12-09c, which narrowed the window to 92 cells per footing.
- KFR1 RESULT (2026-12-04), F-gal: the Sun moves through the Galaxy's standing clock at its Galactic speed,
  229.8 km/s. Whether the host clock stands (configuration d1) is supplied by the record's rules 4 and 6
  ("where the clock stands still around baryons"), not by a solution.
- XFI1 RESULT (2026-11-30), Stage A: the action's wind is not v_pec. Around an isolated galaxy the clock falls with
  it. The residual relative speed decays as 1/a and lies below the keep speed V_keep = 0.27 to 0.81 km/s. A hosted
  satellite moves through its host's standing clock at its orbital speed.

## 1. Question and premise

**Premise PF (stated, not derived here).** In SEF2's member, the khronon frame each system moves through is the one
KFR1 and XFI1 found for the record's earlier action under rules 4 and 6:
- the Sun and local wide binaries move through the Galaxy's standing clock at their Galactic speed;
- an isolated galaxy is at rest in its own falling clock, to within V_keep;
- a satellite moves through its host's standing clock at its orbital speed.

Carrying the frame rule over to this member's frozen-Fourier system is an assumption. HFR1 grades what follows if it
holds. It does not prove that it holds.

**Question.** Under PF:
1. Do the 92 window cells still pass the planet, binary and galaxy rows?
2. What crisp velocity signature does the member then predict?

## 2. Machinery (frozen)

- **Planets:** MSP1's tidal multiplier M, with the code and grid unchanged.
- **Boost:** MSB1's orientation-averaged boost ratio B(r), with the final code (Filon on a 400,001-point log grid), and
  B_par and B_perp from the l = 2 term.
- **The rest, as before:** SEF2's window regenerated with SEF2's code; c = w (the band tangent); rho~ the band's
  rho~_min; ell = 6.978 kAU. Only the speeds and radii change.

## 3. Rows per cell (speeds from PF)

| row | system | speed | radii | condition |
|---|---|---|---|---|
| **HP1** | planets | 229.8 km/s | — | FSY1 K1 static ratio x max(\|M_zz\|, \|M_perp\|) <= 1 for Earth, Mars and Saturn |
| **HP2** | F = 0 khronon | 229.8 km/s | — | not outrun: c sqrt(lambda_s / K0) >= 229.8 km/s |
| **HB** | wide binaries | 229.8 km/s | 5, 10, 20, 30 kAU | \|B - 1\| <= 0.10 |
| **HG-iso** | isolated galaxies | 0.81 km/s (the largest V_keep, a generous upper bound) | 1, 3, 10, 30 kpc | \|B - 1\| <= 0.10 |
| **HG-sat** | satellite galaxies | 150 and 300 km/s (XFI1's / XF1's cells) | 0.3, 1, 3 kpc | \|B - 1\| <= 0.10 |

A cell passes if every row passes. The ±0.10 lines and their reasons are MSB1's.

## 4. Words, per footing (graded on the 92 cells of Carl's decision 2026-12-09c)

| word | condition |
|---|---|
| **HOST-FRAME WINDOW HOLDS** | all 92 pass |
| **HOST-FRAME WINDOW HOLDS IN PART** | some pass; count and lambda_s rows printed |
| **HOST-FRAME WINDOW FAILS** | none pass |
| **NOT EVALUABLE** | a control fails |

## 5. Information, pre-registered (not graded)

**(i) The re-opened window.** The same rows on all 660 of SEF2's cells:
- the count and the lambda_s rows;
- the lowest lambda_s that passes;
- which row sets the cut.

This is the window Carl's decision would have had under PF.

**(ii) The velocity signature.** On the cells that pass HFR1's graded rows:
- **The satellite effect at 1 kpc and 300 km/s:**
  - delta_sat = B - 1;
  - its sign;
  - the anisotropy a_sat = B_par - B_perp;
  - their ranges over the cells.
- **The scaling check.** C_sat = delta_sat x lambda_s x (300 km/s / v)^2 at both 150 and 300 km/s.

  If C_sat is constant to within 20 % over the passing cells and both speeds, the signature is stated as one formula,
  delta = C_sat (v / 300 km/s)^2 / lambda_s, together with its sign. Otherwise the range is reported and the signature
  is called **"NOT ONE FORMULA"**.
- **The same for isolated galaxies (0.81 km/s) and wide binaries (229.8 km/s), at their largest radius.**

**(iii) Sensitivity of the speeds.**
- Binaries at 180 and 280 km/s.
- Planets at 280 km/s.
- Satellites at 450 km/s.

Counts on the 92 cells.

## 6. Controls (a failed control makes the word NOT EVALUABLE)

- **KH1:** at v = 370 km/s (planets, binaries) and 600 km/s (galaxies at 1 to 30 kpc), the machinery reproduces MSP1's
  M_zz and MSB1's B on the first, middle and last cells per footing, to 1e-6. This ties HFR1 to the record.
- **KH2:** v = 0 gives B = 1 and M = 1 exactly, in every cell, at every radius.
- **KH3:** lambda_s = 1e3 gives |B - 1| and |M - 1| <= 1e-6 at every speed and radius.
- **KH4:** the j1 quadrature on exp(-(k ell)^2) matches the analytic value to 1e-6 relative at every graded radius,
  0.3 kpc included.
- **KH5:** the 92 cells regenerated from SEF2's window with lambda_s >= 3.16e-5 equal the decision file's set
  (92 per footing, kappa 1e-12 to 3.16e-7).

## 7. MUTATE and Lean

- **MUTATE:** the moving spectra S_v (and S_v in M) are multiplied by 10. Both footings must read HOST-FRAME WINDOW
  FAILS. If not, that is stated, not repaired. Own output files.
- **Lean:** `HFR1.lean` re-derives each footing's word from (cells passing, 92). It must exit 0. `HFR1_MUTATE.lean`
  claims another word and must exit 1.

## 8. By hand, before any number

**Graded.** v^2 drops by 0.39 (229.8 vs 370), and by 0.25 for satellites at 300 against MSB1's 600.
- On the 92 cells (lambda_s >= 3.16e-5), MSB1 already had |B - 1| <= 0.05 at 600 km/s and M within 0.004 of 1 at
  370 km/s.
- So every row should pass with room. An isolated galaxy at 0.81 km/s gives B - 1 ~ 1e-6.
- Guess: **HOST-FRAME WINDOW HOLDS** on both footings.

**Information (i).** The binaries' cut scales as lambda_s ∝ v^2. MSB1's 1.78e-6 at 370 km/s becomes about 7e-7 at
229.8 km/s. The galaxy cut no longer comes from isolated galaxies; satellites at 300 km/s decide it.
- MSB1's galaxy cut scaled by (300/600)^2 lands near 8e-6, possibly lower, because rho~ protects more at low speed.
- Guess: the re-opened window is lambda_s >= about 5.6e-6 to 1e-5, about 140 to 190 cells, with satellites setting
  the cut.

**Information (ii).** In the subsonic regime, B - 1 ≈ kappa_F (2/3)/s with s = lambda_s c^2 / (K v^2), so
delta ∝ v^2 / lambda_s. C_sat should then be close to constant.
- From MSB1's 600 km/s galaxy column (B - 1 ≈ 0.0139 at 1 kpc at lambda_s = 3.16e-5), the guess is
  C_sat ≈ 0.0139 x 3.16e-5 / 4 ≈ 1.1e-7.
- Sign positive: a stronger boost for faster satellites.
- The anisotropy is likely of the same order.
- Isolated galaxies: no signature (~1e-7 or less).

**The crisp claim the guess would give.** Under PF the member predicts no velocity effect for isolated galaxies, and
for satellites a boost raised by about 1.1e-7 (v / 300 km/s)^2 / lambda_s. That is at most about 0.4 % on the window
(lambda_s >= 3.16e-5), and largest for fast satellites. It is testable in principle, and small.

## 9. What HFR1 does not do

- It does not derive PF for this member. The frame rule is KFR1 and XFI1's, from the earlier action under rules 4 and
  6.
- No nonlinear field solve; frozen-Fourier as in MSP1 and MSB1.
- No orbital or velocity distributions beyond the listed speeds.
- It changes no G row, and does not by itself re-open or re-narrow Carl's window. Information (i) is for Carl's
  decision.
