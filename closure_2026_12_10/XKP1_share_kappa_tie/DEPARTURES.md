# XKP1 DEPARTURES

Each item is a place where the frozen criteria (b51ce37cc8) and the run parted. None changes a frozen word. Post hoc
readings are labelled as such everywhere and printed beside the frozen ones, never in their place.

## D1: SPARC table layout

The criteria name `real_research/data/SPARC_Lelli2016c.mrt`. Its rows are whitespace-aligned, not at the byte positions its
header states (the first read by byte position returned 0 galaxies). Read by whitespace split; 175 galaxies, check S2a.

## D2: the frozen deep-limit check could not bite; post hoc diagnostics added

Frozen: the deep-limit bias is checked by "restricting to the lowest-acceleration half, g_bar at the last point < a0". As coded
(g_bar at R_HI < a0), the cut kept 121 of 123 galaxies (the median y = g_N(R_HI)/a0 is 0.03), so it tested nothing. Form B's
approach to the deep limit is slow: V_f^4/(G M_b) = a0 (nu sqrt y)^2 with nu sqrt y = sqrt(y)/2 + sqrt(y/4 + 1), about 1 + sqrt(y)/2,
so even at y = 0.03 the estimator reads a0 about 0.07 dex high. Post hoc, beside the frozen word (they change no word):
- median split on y at R_HI: the lower-y half reads log a0 = -9.8625, the higher-y half -9.7405 (a 0.12 dex trend);
- the nu-corrected BTFR (form B, point mass at R_HI, solved per galaxy): a0 = 1.207e-10;
- form B's own nu fitted to SPARC's radial acceleration relation (`xkp1_rar.py`; the brief's other named option, not frozen):
  a0 = 1.075e-10.
The frozen estimator's 1.607e-10 is therefore the high end of a 0.17 dex spread across estimators.

## D3: K1 failed its frozen line

K1 (100 planted worlds, line >= 95) read 91/100. Post hoc (`xkp1_k1_posthoc.py`, 1000 worlds, new seed): coverage 91.5 %, bias
+0.008 dex in log a0, spread 0.0214 dex against the quoted 0.0209. The estimator is close to calibrated but slightly biased
(its per-galaxy weights depend on V). K1 FAILS as frozen; it is reported, not rescued. K1 planted pure deep-limit velocities, so
it could not see D2's bias.

## D4: G13a carried statistic, clean version

`xkp1_g13a_carry.py` runs RTG13's carry text on the tie cells. Its miscentring bracket differences EFF runs made at the grader's
native share against the BASE cell, so on the tie cells it books part of the share shift as a carrier (miscentring 0.0032 ->
0.0153 in A, boost 0.0785 -> 0.0975). `xkp1_g13a_clean.py` keeps RTG13's committed carrier sizes and uses the tie's own A,
pred, s. Both are reported. The primary word (SHIFT generous) is FAILS / FAILS in both.

## D5: two errors in the frozen text

- Section 3 writes "a0 ~ V^4/M ~ 1/D". M scales as D^2, so a0 scales as D^-2. The code scales M by D^2 (correct); the +-5 %
  distance line is +-0.043 dex.
- Section 3 writes that under H-own the canonical X_pred "is divided by Omega_L". The correct map is multiplication: on canonical,
  (c H_L/a0)^2/(2 pi) = Omega_L (c H0/a0)^2/(2 pi) (Lean `crit_reading`: X_crit = X_own/Omega_L). `xkp1_core.py` prints the
  frozen line (labelled "/Omega_L"); the report also gives the correct product (Planck H0: 2.644 x 0.685 = 1.81; form B's RAR
  a0: 4.05). Neither changes a word: both sit further from Planck than the H-crit value.

## D6: H's complexity in G1

With p, q <= 12, 16/3 is not available as p/q; H's cheapest form in G1 is (8/3) kappa^-1 at complexity 3. H is counted at
c <= 4 as frozen.

## D7: Lean build

- The brief's `-j 2`: lake has no such flag; the build ran with LEAN_NUM_THREADS=2, as ELV2 did.
- `import Mathlib` peaked at 5.77 GB RSS, over the 4 GB cap. The module imports three Mathlib files instead (peak 3.08 GB).
- The lakefile held other sessions' uncommitted blocks (FINAL9to12, LEAN2, PNX1). The XKP1 block was committed alone on top of
  HEAD's copy through a temporary index (07efbdfd3b); the working-tree blocks of the others were left untouched.

## D8: Planck's error

The brief's +-0.05 is used for X = 5.364 (the omega_b-omega_c correlation is not in the record). It is an input, not recomputed.

## D9: G11a is bounded, not re-run

FBR1's G11a grader reads the RGK1 layout, whose cold mass at r_ta is X_s = 59.486 / 59.503 (PD1's cap, set by a radius, not by
5.41; AMT1 `AMOUNT_BUDGET.md`). The share does not enter as a factor. Even if X_s scaled with the share, the change would be
log10(16/3 / 5.41) = -0.006 dex against a +0.139 / +0.142 dex shortfall at 6 sigma.

## D10: the cluster grader's share is not 5.41

RTG13's chain (ZN4 / X73 / X74) carries NAT_RRAT = (Omega_m - Omega_b)/Omega_b = 5.2715 from its native background, not 5.41.
Under the tie it moves up to 5.3333 (+1.2 %), not down. Recorded as a finding; the override is a share-only change (Omega_m and h
of the native background unchanged).
