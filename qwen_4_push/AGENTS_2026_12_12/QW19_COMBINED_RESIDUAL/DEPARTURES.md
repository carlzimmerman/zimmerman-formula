# QW19_COMBINED_RESIDUAL — DEPARTURES

- **D1 inputs.** QW18's `qw18.py` (commit 71dbdeb102) is executed read-only up to `# ---- per footing`,
  with its own `--inject` switch held off. The K2 injection is QW19's own.
- **D2 mocks.** N0 is the group's count of velocity members before clipping (QW18's `nspec_all`). The mock
  pipeline repeats QW18's clipping exactly. No group lost more than 10 of 50 mocks, so none was dropped.
- **D3 footings.** As in QW18 (its D8), every group is in the deep regime on both footings. The samples are
  identical, and the residuals differ by a constant that the nuisance fit absorbs. The two words are
  identical by construction; both are still computed and printed.
- **D4 diagnostic added after the word was read (PRINTED, NOT GRADED).** `qw19_diag.py` re-runs the grade
  on the canonical footing in four ways: without F12 (its denominator is sigma_obs itself, so it can
  correlate with the residual mechanically), with F4 alone, with F7 alone, and with F12 alone. It changes
  no word. An import-name slip in the first run of the diagnostic was fixed before any number printed.
- **D5 output names.** `qw19_results.*`, with twin `qw19_k2_injection.*`, so nothing collides on a
  case-insensitive disk.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
