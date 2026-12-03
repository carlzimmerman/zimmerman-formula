# DR4CS1 result: the 250-500 pc Gaia DR4 wide-binary shell

**Registered primary word (R sample, 13,111 new pairs): UNDECIDED on both footings.** The shell's gamma-hat is 1.0525
canonical and 1.0450 alt. That is about 2 sigma above the shell's own Newton reference and about 1.7 to 2.3 sigma below
what the 250 pc value (1.1375 / 1.1575) would give in the shell. Neither "replicated" nor "not replicated" is reached.

kappa = 1/2 FITTED; the two footings are never pooled; nothing is adopted. Nothing here says the data confirm, support or
rule out a theory. Criteria: `FROZEN_CRITERIA.md` (dd880d06b6), owner decisions 2026-12-02r, 12-02s, 12-03, 12-03b,
12-03d, and departures in `DEPARTURES.md`. Predictions were committed and pushed before the unsealing (local e0b9fe7309,
origin 7e82451208). The velocities were unsealed once, at 2026-12-03 12:33:52 UTC (sealed file sha256 276373ba...), in
one scoring run (`post_build/out/S8/cs1_score.out`).

## The primary word (gamma-hat on R; criteria section 2)

| footing | gamma-hat | sigma_fit | sigma_sys (b) / (b') | sigma_tot | Newton ref gamma_N | 250 pc-size ref T'_f | (x - gamma_N)/sigma | (x - T'_f)/sigma | word |
|---|---|---|---|---|---|---|---|---|---|
| canonical | 1.0525 | 0.0300 | 0.0200 / 0.0200 | 0.0365 | 0.9793 | 1.1131 | +2.00 | -1.66 | **UNDECIDED** |
| alt | 1.0450 | 0.0287 | 0.0279 / 0.0231 | 0.0405 / 0.0374 | 0.9788 | 1.1307 | +1.63 / +1.77 | -2.11 / -2.29 | **UNDECIDED** |

REPLICATED needed at least 3 sigma above Newton and within 2 sigma of T'_f; NOT REPLICATED needed at least 3 sigma from
T'_f. Both recipes give the same word on each footing. The references come from mocks of the shell's own pairs,
conditioned on the builder's cuts (decision 2026-12-03b). Information only: unconditioned references gamma_N 1.0048 /
1.0073, T'_f 1.1414 / 1.1624.

## Registered secondaries (they never change the primary word)

- **r_b on R:** +0.0887 +- 0.0105 against Newton -0.0020 and the 250 pc-size prediction +0.0448 / +0.0509: **NOT
  REPLICATED** (it lies 4.2 / 3.6 sigma ABOVE the 250 pc-size prediction, 8.7 sigma above Newton). Read beside lane
  DR4SX1, this is the binned excess's separation-independent offset: the shell's near and far halves read the same r_b
  (+0.090 / +0.087), and DR4SX1 found the same level in 0.3-2 kAU pairs where no law of gravity predicts any. A
  +-0.044 mas parallax zero-point shift moves r_b by about 0.025 on the mock shell (OCR1; information).
- **C1** (RUWE field quantile + not over-luminous; 3,591 pairs): gamma-hat 1.140 +- 0.066 canonical / 1.150 +- 0.063
  alt; r_b +0.051 +- 0.013. **UNDECIDED** on both footings (about 1.2 sigma above Newton + companions, 0.2-0.3 sigma from
  the 250 pc size).
- **C2** (C1 + quiet DR3-to-DR4 motion + VET1 R1 vetoes; 898 pairs): canonical gamma-hat 1.2575 +- 0.249: **NO VERDICT
  (guard zone)**; alt 1.1625 +- 0.169: **UNDECIDED**; r_b +0.019 +- 0.025 UNDECIDED.

## Gates (criteria section 5)

G-hash every pinned file ok; footing identity ok; G-twin-N and G-twin-B PASS both footings; G-count PASS (13,111 pairs,
0.794 of the plan; C1 fraction 0.274, C2 0.068, each within 3 % of plan); G-veto twin PASS; G-pos PASS (the 655 pairs
removed by the multiple-star cut read r_b +0.200 +- 0.034, 6.5 sigma above Newton; the top RUWE third +0.138 +- 0.014).
Cut 13: no pair dropped for a missing cone. Leak audit NO LEAK FOUND. Ladder: 300 frozen-pipeline fits, none failed.

## Printed beside the result, never in a word

- **Near and far halves** (information): 250-375 pc (7,115 pairs) gamma-hat 1.1525 +- 0.046 / 1.1475 +- 0.044; 375-500 pc
  (5,996 pairs) 0.9750 +- 0.034 / 1.0025 +- 0.040, against mock references gamma_N 0.977 / 0.984 for both. The near half
  reads like the 250 pc sample, the far half like Newton; the R value combines them. The difference is about 3 sigma.
  Neither a gravity boost (distance-independent) nor companion contamination (harder to see farther out, so larger far
  out) predicts that pattern. It is not explained here.
- **Contamination difference** R minus C1: gamma -0.0875 +- 0.059 / -0.105 +- 0.056 (the clean set reads HIGHER; the
  companion template predicted +0.036 / +0.027); r_b +0.038 +- 0.011.
- **The frozen fit's normalisation kappa** on R is 1.067 / 1.069, outside the 0.95-1.05 band the frozen pipeline calls a
  declared risk. It is in the same direction as RPC1's high-acceleration scale (1.06-1.07) and DR4SX1's offset. It enters
  no word here.
- **The 250 pc cleanest-RUWE third (POST HOC, never pooled):** gamma 1.065 +- 0.065 / 1.0775 +- 0.059; r_b +0.010 +- 0.015.
- Mass-matched subsample: only 144 pairs; not fitted.

## Plain reading

The new pairs neither repeat the 250 pc number nor rule it out. The registered sample's gamma-hat sits between Newton
and the 250 pc size, a little nearer Newton. The clean set C1 sits near the 250 pc size with twice the error. The binned
excess r_b is high everywhere in the shell, as it was below 2 kAU at 250 pc, so its level is not a measure of a law of
gravity. The near/far split is the one new pattern, and it is information only.

## Departures and fixes before unsealing

D-CS1-25 (conditioned mocks, adopted by the owner), D-CS1-L01 to L04, FB-01 to FB-08, PB01 to PB09. Plumbing fixes, none
changing a rule: the w2_filter path (815f88cc37); the NaN-aware correlation-cache check (e3ea5b5d7c); the cones_cut13
import (57168abebb); the DP10 source explained (decision 2026-12-03d); gamma NaN for the 655-pair G-pos set (95d7f02553);
the commit point forced past the root `.gitignore` rule `out/` (the same 16 explicit paths).
