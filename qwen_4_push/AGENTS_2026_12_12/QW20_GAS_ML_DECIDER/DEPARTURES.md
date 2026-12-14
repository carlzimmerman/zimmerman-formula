# QW20_GAS_ML_DECIDER — DEPARTURES

- **D1 MGAS500 sentinel (found by a crash, fixed before any word was graded).**
  - In the eRASS1 catalogue, MGAS500 = -1 marks "not measured" (1,799 of 12,247 rows). The first real run
    added -1e11 Msun for matched groups carrying that value.
  - That run printed one contaminated Part 1 line on the canonical footing (s_* +0.0542 +- 0.0133, z +4.06;
    s_g +0.0574 +- 0.0154, z +3.74; GAS-DOES-NOT-ABSORB). Its K1 then crashed, because a permuted negative
    gas mass made a total mass negative. No word was recorded.
  - Fix: MGAS500 <= 0 is read as missing (NaN). Matched groups without a gas mass drop out of Part 1
    (237 of 254 have one). The K2 twin and the real run were both re-run after the fix.
  - The contaminated line pointed the same way as the clean result.
- **D2 one-to-one matching.** Each group takes its nearest eligible eRASS1 system. When two groups claim one
  system, the nearer group keeps it. This leaves 254 matched groups (the scout's 264 counted any match).
- **D3 K1 standard errors.** Shuffled-gas runs re-use the real run's bootstrap SE(s_g) and SE(s_* - s_g),
  with the shuffled point estimates. Re-bootstrapping 200 x 2,000 times was not run.
- **D4 Part 2 mock bias.** The mock bias is held at its QW19 value for every f, as frozen. The bias depends
  on the measured sigma and N, not on mass.
- **D5 footings.** Footing samples differ only through Part 1's regime cut with gas: 235 canonical, 236 alt.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
