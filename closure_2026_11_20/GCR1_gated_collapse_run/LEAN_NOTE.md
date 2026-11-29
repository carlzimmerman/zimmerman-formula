# GCR1 Lean note (2026-11-20)

kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.

`GCR1.lean` certifies ALGEBRA (closed forms, identities, inequalities the lane's numbers rest on), not physics, and no
number or label. It does not certify the collapse runs, CP02's health-test coefficients, the frozen xi windows, any
R x xi value, any delivered Y, or the frozen or A2 labels. G4's exp(2/3) < 2 is the bound 1/S < 2 on the dust branch.

| theorem | what it certifies |
|---|---|
| `gcr1_G1` | the F3C gate S(u) = exp(-max(u,0)^3): S = 1 for u <= 0, S = exp(-u^3) for u >= 0, 0 < S <= 1 |
| `gcr1_G2` | S' = -3 u^2 exp(-u^3) and S'' = (9 u^4 - 6 u) exp(-u^3) (the forms `gate()` codes), and S'(0) = 0 |
| `gcr1_G3` | band edge: for u > 0, S'' > 0 iff u^3 > 2/3 (`U_BAND_LO` = (2/3)^(1/3)) |
| `gcr1_G4` | dust branch: u^3 <= 2/3 gives 1 / S <= exp(2/3), and exp(2/3) < 2 |
| `gcr1_G5` | charge split on scale L (k = 1/L): dust N mu^2 S / (mu^2 S + k^2) plus polarization N k^2 / (mu^2 S + k^2) equals N; the polarization equals N / (1 + mu^2 S L^2) |
| `gcr1_G6` | Pi ~ N / (mu L)^2: N / (1 + mu^2 S L^2) <= N / (mu^2 S L^2) (the L^-2 scaling), and it strictly decreases as L grows |
| `gcr1_G7` | coercive line: R^2 s <= m^2 iff R <= m / sqrt s; R <= m / sqrt(max S'') gives R^2 S'' <= m^2 at every u with S'' <= max S'' |
| `gcr1_G8` | the log form `healthy()` uses: 2 log m < 2 log R + log S'' iff m^2 < R^2 S'' (non-coercive) |
| `gcr1_G9` | R x xi comparison: R xi = P >= P0 > 0 and 0 < xi <= xi_max give R >= P0 / xi_max; if also m / sqrt s < P0 / xi_max, then m^2 < R^2 s (non-coercive at every xi up to xi_max) |
| `gcr1_G10` | Yukawa fold charge: (mu/2) C int_0^inf s^(-1/2) exp(-mu s) ds = (sqrt pi / 2) C sqrt mu (the code's `YUK`; via Mathlib's Gamma integral and Gamma(1/2) = sqrt pi; C, a constant, taken out of the integral) |
| `gcr1_G11` | fold density: d = a delta^2 / 2 gives a delta = sqrt(2 a d) and 2 rho X^2 / (r^2 a delta) = [2 rho X^2 / (r^2 sqrt(2a))] / sqrt d, i.e. n = C d^(-1/2) with `find_folds`' C |
| `gcr1_G12` | fold vertex: A X^2 + B X + C = A (X - (-B / (2A)))^2 + (C - B^2 / (4A)) (`find_folds`' Xc, rc) |
| `gcr1_G13` | the code's log difference: max(a,b) + log(1 - exp(-abs(a - b))) = log abs(exp a - exp b), a != b |
| `gcr1_G14` | S1-2 / S1-3: R_J = (1 + delta)/xi gives R_J xi eps_bg = (1 + delta) eps_bg; R_J <= Lc iff delta <= Lc xi - 1; n / (xi rho) <= Lc iff n <= Lc xi rho |
| `gcr1_G15` | delivery bookkeeping: M_b,obs = (1 - f) M_b gives Y = (M_c / M_b) / (1 - f), strictly increasing in the removed fraction f; r_M,obs = sqrt(1 - f) r_M |
| `gcr1_G16` | the coarse Laplacian in ln r: with n(r) = g(ln r), r^2 n' = r g1(ln r) and d/dr [r g1(ln r)] = g1(ln r) + g2, so lap n = (n_s + n_ss) / r^2 as `coarse()` codes |

No statement turned out false; all 16 compile with no error, no warning and no `sorry`.

**Mutation twin** `GCR1_MUTATE.lean`: theorems `gcr1_M1` to `gcr1_M16`, each the matching certificate theorem with one
factor, sign or inequality changed and the same proof. Every twin fails: `compile_MUTATE.txt` ends `exit 1` and holds an
error inside each twin's own line range (M1 17, M2 36, M3 51, M4 58, M5 89, M6 104, M7 116, M8 147, M9 160, M10 181,
M11 192, M12 201, M13 213 and 220, M14 230, M15 242, M16 255).

**Compile.** From `fable_independent_2026/lean_2026`: `lake env lean ../../closure_2026_11_20/GCR1_gated_collapse_run/GCR1.lean`
(and the same for `GCR1_MUTATE.lean`), full output plus a final line `exit N`. `compile.txt` ends `exit 0` with no
other output. Lake printed relative paths only, so no path prefix was replaced in either output file. Lean toolchain
`leanprover/lean4:v4.34.0-rc2`, the Mathlib already built in `lean_2026` (nothing rebuilt). FROZEN_CRITERIA section 6
said "No Lean (not a deposit)"; these files are added for the deposit at the owner's 2026-11-14 rule and change nothing
in the lane.
