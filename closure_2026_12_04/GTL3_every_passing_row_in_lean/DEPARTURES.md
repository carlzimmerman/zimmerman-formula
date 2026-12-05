# GTL3 DEPARTURES (append-only; each line dated, with what had been seen when it was made)

- **D1 (2026-12-05 UTC, before any Lean compile; seen: H2N4 RESULT.md and commit subjects 80fe66ab10, 26eca5021f).**
  H2N4's result was committed after the pin, on the local branch only (not on origin when read). It is read at its
  local commit 26eca5021f, for information only, to say what H2N4 delivered and what remains for G8b. No GTL3 word
  rests on it, and no H2N4 file is compiled here (its operator lemmas are H2N4's to certify; compiling them again would
  add a heavy Lean process for no new statement).
- **D2 (2026-12-05 UTC, before any Lean compile; seen: `sysctl vm.swapusage` at 3,541-3,549 M used on every reading
  for over 40 minutes, `vm_stat` about 1.2 million free 16 KiB pages (about 19 GB free memory), no Lean process
  running).** The criteria's swap line (wait while used swap is above 3,000 M) did not clear because the swap in use is
  stale, not because memory is short. After waiting as the rule says, the lane compiles with one Lean process under
  `nice -n 15` while no other Lean process runs and free memory stays above about 10 GB; `gtl3_lean_run.py`'s swap
  wait is given a free-memory clause to match, and `lean_run.txt` records swap and free memory at each compile.
- **D3 (2026-12-05 UTC, after the sympy runs; seen: gtl3_sympy_g8a.out).** G8a's statement is widened beyond the
  frozen plan by one step the plan did not name: P's longitudinal part (sigma) has no kinetic term at eta = 0, so the
  lane also states the zeta'^2 coefficient after sigma is eliminated through its own equation (`G8a_sigma_eliminated`).
  It is positive for K'' >= 0 and gamma_L >= 0. This adds a theorem; it changes no word.
- **D4 (2026-12-05 UTC, after all Lean runs; seen: lean_run.txt, the ledger draft).** Two ledger words outside
  section 3's list, both narrower than any listed word: "OUT OF SCOPE (H2N4)" for G8b, which the criteria (section 2)
  leave to H2N4 and do not certify here; and "CERTIFIED (aggregation only)" for the gate word G8, as GTL1 wrote for
  aggregated gates, so that the step from sub-row words to G8's word is not counted as a certificate of G8's sub-rows.
  Neither counts toward a fully certified gate.
