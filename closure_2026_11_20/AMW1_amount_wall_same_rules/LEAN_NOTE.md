# AMW1 Lean note (2026-11-20)

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

`AMW1.lean` certifies ALGEBRA (closed forms, identities, inequalities the lane's numbers rest on), not physics, and no
number or label. It does not certify any census input, any fitted Y, F_out or Q value, or the frozen label. The decimals
in A10 certify only that 1.727 < 5.41 and 5.41 / 1.727 > 3, not that either value is right.

| theorem | what it certifies |
|---|---|
| `amw1_A1` | the shared identity: B = Fb Bi, C = Fc R Bi gives C / B = R Fc / Fb (Mc / Mb = R Fc / Fb) |
| `amw1_A2` | with Fc = 1 and Y Fb = R Fc: F_out = 1 - Fb = 1 - R / Y |
| `amw1_A3` | F_out = 1 - R / Y strictly increases with Y (a larger Y needs a larger F_out) and strictly decreases with R (Planck's smaller R gives a larger F_out) |
| `amw1_A4` | d/dY (1 - R / Y) = R / Y^2 (the propagation sigma(F_out) = R sigma(Y) / Y^2) |
| `amw1_A5` | Q = f Y / R = f / (1 - F_out); Q <= L iff Y <= L R / f iff f / L <= R / Y (= Fb, so F_b,min = f_gal / line) |
| `amw1_A6` | Q increases with Y: Y_B <= Y_L and Q_L <= L give Q_B <= L |
| `amw1_A7` | no pairing with Y_B <= Y_L has Q_L <= L < Q_B (the census cannot allow LCDM's need and refuse form B's smaller one) |
| `amw1_A8` | the ALLOWED line L = 1 - (f_icm + f_groups): Q <= L iff Q + f_icm + f_groups <= 1; lost baryons Q - f = f (Y - R) / R |
| `amw1_A9` | delivery: Y_del,max = q / (f / L) < Y iff L < Q_A = f Y / q (SHORT) |
| `amw1_A10` | q < R gives q / Fb < R / Fb for every Fb > 0 (delivery at q per baryon falls short of the F_c = 1 need R / Fb); 1.727 < 5.41; 3 < 5.41 / 1.727 |
| `amw1_A11` | inverse of X(x) = (sqrt(1 + 4 x^2) - 1) / 2: X(x) = R iff x^2 = R (1 + R), R >= 0 (GAS1's x_b^2, and AMT1's x_t^2 = X_s (X_s + 1)) |
| `amw1_A12` | GAS1's column: with r^2 a0 = x^2 G Mb and the L1 need Mb (x^2 / xb^2 - 1), (Mb + need) / (pi r^2) = a0 / (pi G xb^2) |
| `amw1_A13` | the L3 need per baryon: (1 + Y) / (1 + R) - 1 = (Y - R) / (1 + R) |

No statement turned out false; all 13 compile with no error, no warning and no `sorry`.

**Mutation twin** `AMW1_MUTATE.lean`: theorems `amw1_M1` to `amw1_M13`, each the matching certificate theorem with one
factor, sign or inequality changed and the same proof. Every twin fails: `compile_MUTATE.txt` ends `exit 1` and holds an
error inside each twin's own line range (M1 12, M2 18, M3 31, M4 45, M5 53, M6 64, M7 73, M8 83, M9 88, M10 94,
M11 104 and 106, M12 115, M13 126).

**Compile.** From `fable_independent_2026/lean_2026`: `lake env lean ../../closure_2026_11_20/AMW1_amount_wall_same_rules/AMW1.lean`
(and the same for `AMW1_MUTATE.lean`), full output plus a final line `exit N`. `compile.txt` ends `exit 0` with no
other output. Lake printed relative paths only, so no path prefix was replaced in either output file. Lean toolchain
`leanprover/lean4:v4.34.0-rc2`, the Mathlib already built in `lean_2026` (nothing rebuilt).
