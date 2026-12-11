# MMR1 departures from FROZEN_CRITERIA.md (222076ffe0)

- **D1 (post hoc, added after the primary word was read): K-plant.** The frozen MUTATE permutes R and asks whether a
  curve survives. Here the primary already fails, so that check is nearly empty. A power check was added: each
  variable's own primary fit is planted as the truth at the real x, with the real errors and 0.10 dex / sqrt(N_obj)
  scatter, over 50 draws. The rest of `mmr1_main.out` is byte-identical to the run before the addition, apart from the
  timing line. It does not change the word.
- **D2: spurious matmul warnings.** numpy on this machine's Accelerate BLAS prints divide-by-zero / overflow warnings
  in `@` even for random finite matrices (checked in isolation). Every fitted number is finite. `run_main_err.txt` holds
  the warnings, with library paths made relative.
- **D3: Sigma_b and g_N/a0 are the same variable.** As frozen, Sigma_b = M_b(<r)/(pi r^2) and y_N = G M_b(<r)/(r^2
  a0) differ by a constant within a footing, so their tests are identical. The criteria did not notice this; no
  variable was swapped in after the fact.
- **D4: G13a's reference C\* is the law on the baryons.** The law-only prediction equals the grader's reference to
  <= 1.1% in every key. So R for G13a is, to that precision, the record's measured amplitude A_meas, and the
  substitution doubles as a check of this lane's law code.
- **D5: MUTATE variable.** No variable passes, so the "best variable" in criteria section 6 was taken as the one with
  the smallest sigma_int: V_b (canonical), Sigma_b (alt).
- **D6: per-cluster bookkeeping.** For G13a, M_b,tot is each cluster's chain M_b(<R500) (gas x (1 + f*)), and the
  measurement radius is the OUTER-band log-centre weighted by each cluster's reference C\* in bins 7-8 of F1's
  0.15-3 Mpc grid. Stack values are log-means weighted by the cluster's OUTER C\* sum, as frozen. The chain's own r_ta
  is logged but not used: r_ta comes from RGK1's table for every set, as frozen. The logged rows include duplicates
  from X73's internal K0 call; the last call per cluster is used, and its baryons are identical.
