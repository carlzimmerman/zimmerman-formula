# A0ZB1: the three a0(z) branches against the four digitised MUSE-DARK bins (criteria, frozen before the outcome)

2026-12-06. Owner: "can you swing something?" after a pasted proposal that a0 follows the total density
rho_crit(z) instead of rho_Lambda. This lane scores that proposal against the data it cites. Adopts nothing.

## Data (input, fixed here)
Alcock 2026, MNRAS 551, stag1485 (arXiv:2609.38796), Table 1: four redshift-quantile bins digitised from
Ciocan et al. 2026b fig. 3 (MUSE-DARK, 79 galaxies, 0.33 < z < 1.44); units 1e-10 m s^-2.

| z | a0 | lower | upper |
|---|---|---|---|
| 0.503 | 1.990 | 0.085 | 0.086 |
| 0.825 | 2.200 | 0.105 | 0.105 |
| 1.047 | 2.571 | 0.114 | 0.110 |
| 1.276 | 2.710 | 0.134 | 0.138 |

Sigma per bin = mean of the two bars. The bar confidence is not stated in the source, so both readings
are run: c68 (bar = 1 sigma) and c95 (sigma = bar / 1.96). Bins treated as independent (optimistic).

## Branches (kappa = 1/2, constants as EQN1: c, CODATA G, H0 = 67.4, Omega_L = 0.6847)
- F  flat:       a0 = (1/2) c sqrt(G rho_Lambda)            = 0.936 (canonical footing); 1.131 on the alt footing.
- D  rho_DE(z):  F x sqrt(rho_DE(z)/rho_DE(0)), CPL w0 = -0.752, wa = -0.86 (record's DESI DR2 values).
- C  rho_crit(z): a0 = (1/2) c sqrt(G rho_crit(z)) = 1.131 E(z) (the pasted proposal).

## Tests
- T1 absolute: no free parameter; chi2 over 4 bins, 4 dof. F and D on both footings; C has one footing.
- T2 shape: one free amplitude per branch, 3 dof (constant-in-z mass systematics drop out).
- T3 offset: for each branch, the mean log10 offset (data / branch) in dex, printed beside the
  +0.20 to +0.45 dex stellar-mass shift Ciocan et al. quote.

## Words (per branch, per test, per reading), from the chi2 p-value
p >= 0.05 CONSISTENT; 0.0027 <= p < 0.05 DISFAVOURED; p < 0.0027 EXCLUDED AT FACE VALUE.
Ranking word for T2: the branch with the lowest chi2; PREFERRED only if its Delta chi2 to the next is >= 4,
otherwise NOT SEPARATED.

## Control (run before reading the real bins)
Planted bins = branch C exactly, real sigmas: C must read CONSISTENT on T1 and T2 under c68; F must read
EXCLUDED AT FACE VALUE on T2 under c68. If either fails, the lane prints GRADER FAILED and no word is read.

## Always printed beside the words
The record's standing grade of MUSE-DARK III (real_research/A0Z_MUSE_DARK_III_CONFRONTATION.md, 2026-06-05):
NON-DIAGNOSTIC: the rise is method-localised and LCDM simulations (Magneticum) show the same apparent
rise. This lane reads the digitised bins at face value and does not overturn that grade.

---

## RESULT (appended after the run; sections above unchanged)

Control PASSED (planted C: chi2 0 on T1 and T2; F on planted C: chi2 36.0, EXCLUDED AT FACE VALUE).
Independent cross-check: F shape chi2 28.83 / 3 reproduces Alcock's 28.8 (p 2.4e-6); C shape chi2 5.49 / 3
sits beside his E(z) fit 5.2 / 3 (his Omega_m 0.307, H0 67.7); C's fitted amplitude 1.228 x 1.131 = 1.39
beside his A = 1.40.

| branch | T1 absolute c68 | T2 shape c68 | T2 shape c95 | T3 mean offset (dex) |
|---|---|---|---|---|
| F flat, canonical 0.936 | 680 / 4, EXCLUDED | 28.8 / 3, EXCLUDED | 111 / 3, EXCLUDED | +0.400 |
| F flat, alt 1.131 | 505 / 4, EXCLUDED | (as F) | (as F) | +0.318 |
| D rho_DE(z), canonical | 663 / 4, EXCLUDED | 45.1 / 3, EXCLUDED | 173 / 3, EXCLUDED | +0.393 |
| D rho_DE(z), alt | 488 / 4, EXCLUDED | (as D) | (as D) | +0.311 |
| C rho_crit(z) | 71.0 / 4, EXCLUDED | 5.49 / 3, p 0.14, CONSISTENT | 21.1 / 3, p 1e-4, EXCLUDED | +0.088 |

T2 rank: C PREFERRED over F (Delta chi2 23.3 c68, 89.7 c95).

Reading, at face value of four digitised bins: no branch at kappa = 1/2 meets the bins' level (all T1
EXCLUDED). In shape alone, only rho_crit(z) is consistent, and only if the bars are 1 sigma; it needs a
22.8 % higher amplitude (kappa 0.614 on rho_crit, i.e. 0.743 on rho_Lambda footing), against the fitted
kappa of the record. The adopted reading (F / D) needs +0.31 to +0.40 dex: inside the +0.20 to +0.45 dex
stellar-mass shift Ciocan et al. quote, but a constant mass shift does not remove the rise (T2 fails), so
F / D need a redshift-dependent systematic. The record's grade stands beside this: MUSE-DARK III is
NON-DIAGNOSTIC (LCDM simulations show the same apparent rise). Adopting rho_crit(z) would also contradict
EQN1 (published 12-06) and is the owner's call, not this lane's. Adopts nothing.
