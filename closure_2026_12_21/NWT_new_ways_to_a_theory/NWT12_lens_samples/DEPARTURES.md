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

## Added after the blind review (`../NWT12R_blind_review/REVIEW.md`, c065eb29a3)

All ten corrections are accepted and folded into `RESULT.md`. No script changed, nothing was rerun, the frozen word stands, and
`CANDIDATES.md` is left as frozen although its MASS row is wrong for these lenses.

- **D6, left out.** This lane's own run with the mass offset taken by bin gave 1.21 +- 0.11 / 1.20 +- 0.11, chi2 47.9 / 37.5
  (`nwt12_posthoc.out`). `RESULT.md` gave only the milder constant-offset 1.12 / 1.11. It should have given both.
- **D7, undisclosed.** The 0.067 dex is GPC1's median for KiDS's isolated lenses, applied to LIP1's lenses without checking it there.
  It is 0.157 on them; straight to GAMA the total shift is -0.010, not +0.028. "Isolation does not make it" was true of the sign only.
- **D8, undisclosed.** MASS was offered as an optional switch though it repairs an error, so the headline set left the error in. "Unique" and the
  plain-words sentence built on CUT + LEAK are withdrawn.
- **D9, undisclosed.** How easily the rule gives SEVERAL NEEDED was not tested; the p of CUT + LEAK was not marked as the best of 77 pairs.
- **D10, undisclosed.** The ratio's dependence on the assumed early-type +0.15 dex, the QUIESCENT against u - r > 2 difference, the gas treatment
  and the nominal h = 1 unit of the DESI masses were not stated.
- **D11, wording.** That LEAK comes from the same team, shear and sky as sample S is now stated in full. The four-switch sets without LEAK are
  now marked as holding only at 0.067 dex.
- **D12, one addition to the review's text, not a disagreement.** LIP1's SPLIT holds at the corrected scale, but the review's own `blind_ratio.out` reads
  FAILS on both footings at the top of the mass range. `check_sets.out` has alt still SPLIT at the same shift, with the other gas treatment.
- **D13, a refutation line changed after the fact.** CUT's line read "data / form B should be 1.15 or more; near 1.0 refutes". With the masses
  repaired the 1-Mpc sample already reads 1.20, so that line would pass without any effect of the cut. It now asks for a rise over the
  1-Mpc sample on the same masses.
