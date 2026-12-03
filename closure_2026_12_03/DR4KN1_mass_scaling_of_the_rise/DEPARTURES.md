# DR4KN1 departures and notes (append-only; criteria a8fa3e3cb7)

- **D-KN1-01 (spurious floating-point flags; no effect on numbers).** The first analysis run printed "divide by zero /
  overflow / invalid value encountered in matmul" RuntimeWarnings from matrix products of bounded, finite arrays (logistic
  values in [0, 1], weights about 1e2-1e4); the second path printed the same from inside numpy's pinv. These are flags
  raised by this machine's BLAS, not real overflows: every chi2 was finite. The products are now written as explicit sums (path 1)
  or wrapped in `np.errstate` (path 2), each followed by an assertion that the results are finite. The reruns reproduce
  `kn1_result.out` and `kn1_second_path.out` line for line (apart from the elapsed-time line), and their logs hold no warning.
  No committed output contains a warning or a path.
- **D-KN1-02 (data loader).** Criteria section 1 says loading is "exactly as DR4ML1". The mock skies are built through
  `ml1_common.load` / `setup_mocks` (sha256 asserted). The analysis reads the data's own columns directly (sep_kAU,
  v_perp_kms, M1 + M2, ruwe_max) and forms vtilde = v_perp / sqrt(G M / s) with the pipeline's constants (G 6.674e-11,
  Msun 1.989e30, AU 1.496e11), which is `wide_binary_pipeline.ingest_csv`'s formula. It asserts the same sha256 values first.
  Same numbers; recorded because the criteria name the other route.
- **D-KN1-03 (twins failed; recorded after the run, nothing changed).** TW-N: Newton skies were assigned to a description
  in 15 % (canonical) and 35 % (alt) of sky pairs, against a limit of 10 %. TW-X: the mutated cell was caught in 70 % of U
  skies (limit 80 %; V 100 %). TW-L and TW-C (power twins) failed except TW-C alt (0.70). Per criteria section 7 the word reads
  **NO WORD (twin failed)** on both footings, and the frozen rule's reading, **NO POWER**, is printed beside it. Diagnosis,
  information only: the per-sky error from the chi2 <= min + 1 interval is too small when the amplitude is small. For the
  slight-boost skies the median per-sky sigma is 0.55, but the sky-to-sky SD of p is 1.1 to 1.2; for Newton skies it is
  0.51 against 1.31. The profile in p is flat and has several minima, so the Delta chi2 = 1 rule understates the scatter,
  and Newton skies land "far" from one reference by chance. This is not repaired here. A repair would change the frozen rule.
