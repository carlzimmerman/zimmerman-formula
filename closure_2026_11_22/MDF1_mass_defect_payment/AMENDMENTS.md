# MDF1 amendments

FROZEN_CRITERIA.md is unchanged (sha256 e9157e32fbb61f9ffa8a9193be7d7a4a5667e00b2d31bde54f4e394a36c88b96).

## A0 (code fix, no criterion changed; 2026-11-23 ~02:55 UTC)

The first as-frozen run of `mdf1_numbers.py` crashed on a key-name typo (`dN_N_recoil` read where the cell stores
`dN_over_N_recoil`), after printing the known-answer lines and the cosmic / cluster brackets and before any per-footing
word. The key was corrected and the script re-run unchanged otherwise. The printed lines before the crash are identical
in the re-run.

## A1 POST HOC (written after the as-frozen numbers): KA-W was a design error; M2 re-graded, reported only

- **What failed.** The frozen KA-W compared this lane's E_W (the law layout inside R_k, held charge C_law(R_k), C*'s S3)
  with ACT2's L2 U_P. ACT2's L2 is not that layout: it holds C_R(<R_k) on the law profile, X2(x) = min(X_law(x), C_R_k)
  (act2_numbers.py:87). Where C_R_k < C_law(R_k) (log M_b 9.4 in every cell, 10.45 alt z 0 k 2) the two differ, by up
  to 9.8 %. The frozen M2 word is therefore **NO VERDICT** (rule in section 4), and it stays the frozen word. M2 does not
  enter the lane word.
- **Check (mdf1_posthoc_A1.py).** With ACT2's own L2 definition this lane's integrator reproduces ACT2's U_P to
  2.0e-12 in all 16 shared cells (KA-W' PASS). The frozen mismatch sits only in cells where C_R_k < C_law(R_k). So the
  integrator is right and the M2 values (which use C_law, as frozen) stand.
- **M2 re-graded with the frozen thresholds (POST HOC, reported):** MARGINAL on both footings. The only reading above
  the frozen 1.1e-5 line is the cluster bracket (<= 3.8e-5, if a cluster's charge switched at sigma = 1500 km/s). Each
  reading against its own line: galaxies <= 1.1e-4 of the 1 % late-charge line and <= 4.1e-6 of the 0.10 dex budget
  line; cosmic <= 5.3e-4 of the xi line; clusters <= 3.8e-4 of RB1's 10 % line. The frozen rule compared every reading
  with 1e-2 of the tightest line (0.0011), which is why the cluster bracket makes it MARGINAL.
