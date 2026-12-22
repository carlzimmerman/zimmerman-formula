# NWT12 DEPARTURES

- **D1 (before any result).** The first build stopped in LCDM's host table: a host three times the lens passed the end of the
  stellar-to-halo relation. The lens mass there is now capped at log M 12.4, above every lens in use. No number was affected.
- **D2 (before any comparison was printed).** The first start printed the controls and stopped at C4 on a name clash. C1's chi2 passed, but the
  table-built model for sample K differed from the harness by up to 1 % where the profile crosses zero (bin 1, beyond 1.4 Mpc).
  Sample K's model now is the harness's own, and the tables carry only the changes. An extra line (table against harness) is
  printed; it is not in CANDIDATES.
- **D3 (after the graded run).** `nwt12_posthoc.py` is a red team written after the numbers: is the mass offset a selection
  effect; how much of LEAK is its shift and how much its error bar; can the samples be reconciled without LEAK and without the
  changed covariance; all measured corrections at once; LCDM with the two veto mocks. It sets no word.
- **D4.** Build tracebacks with local paths were committed by mistake in `run_build.txt` (24ce36a3a6, local). The file now
  holds the progress lines only. History was not rewritten.
- **D5.** LCDM's two-halo term uses z 0.19 (LIP2's value) on both samples; K's bins sit near 0.3. It moves no word.
