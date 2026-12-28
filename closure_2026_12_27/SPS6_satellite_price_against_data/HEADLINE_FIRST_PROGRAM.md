# SPS6 first program, headline (written before the second program's report is read)

Per FROZEN_CRITERIA.md, from sps6_b1.out, sps6_b2.out and the mutation outputs.

| version | footing | A1: satellites that can be stirred in a calm host (MW / M31, nominal M_b) | B1 MW (M_b high) | B1 M31 (M_b high) | B2 | word |
|---|---|---|---|---|---|---|
| a1 | canonical | 8 / 11 | EXCLUDED (N 8, U 5.25, 5 at p >= 0.95) | ALLOWED (N 11, U 0) | STRAINED (2 of 8 broken) | EXCLUDED if the Milky Way is calm; FRAGILE |
| a1 | alt | 8 / 11 | EXCLUDED (N 8, U 4.43, 4) | ALLOWED (N 11, U 0) | STRAINED (2 of 8) | EXCLUDED if the Milky Way is calm; FRAGILE |
| a3 eps 0.01 | both | 0 / 0 | - | - | - | DOES NOT BITE |
| a3 eps 0.1 | canonical | 0 / 1 (NGC 185) | - | CANNOT TELL (N 1) | - | CANNOT TELL |
| a3 eps 0.1 | alt | 0 / 0 | - | - | - | DOES NOT BITE |
| a3 eps 1 | canonical | 1 (Leo I) / 3 | CANNOT TELL (N 1, U 1.00) | ALLOWED (N 3, U 0) | nothing (0 of 1) | ALLOWED; FRAGILE |
| a3 eps 1 | alt | 1 (Leo I) / 3 | CANNOT TELL (N 1, U 0.47) | ALLOWED (N 3, U 0) | nothing (0 of 1) | ALLOWED; FRAGILE |

FRAGILE for a1: hangs on Q_* (any satellite here is stirred only if Q_* > its Q_own, 2.8e-6 to 2.5e-2), on L <= 8.7 kpc, on the Milky Way being calm, and on the A1 row at M_b high (MW: STRAINED canonical, ALLOWED alt). M31 row at M_b nominal: STRAINED.
Mutation (price off): B1 U_off 0.18 / 0.15 of N = 8 on the MW (control met); B2 0 broken, offsets within 0.011 r_1/2 of the alone runs. Known answers pass.
