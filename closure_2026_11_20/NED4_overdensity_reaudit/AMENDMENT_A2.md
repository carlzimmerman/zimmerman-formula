# NED4 AMENDMENT A2 (POST HOC: written after the runs; changes no label)

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

1. **The N2 convergence line failed and is reported as failed.** M_tot(< r) at 30-1000 kpc (log M_b 10.5, canonical,
   z 0) differs by 5.4 % at worst between L0 and L1 and by 4.0 % between L1 and L2 (medians 0.55 % and 0.36 %). N2 is
   NOT CONVERGED AT 1 % at these levels. As frozen, L2 is used and N2's noise is L1 against L2.
2. **GCR1, part (b), failed and is reported as failed.** L2 differs from GCR1's stored profile by 4.9 % at worst (median
   1.5 %). Part (a) passed: with GCR1's own stop list the copy is bit-identical (134,462 steps, difference 0). GCR1's
   stored run is level L0, which is itself not converged at 1 % (item 1).
3. **K4 under the audit standard.** K4 (rb^-1, STEP) reads FAILS AT W1g here, not FAILS AT H6 as in NED2 and NED3.
   The cause is the standard, not the layout: under NED3's K-CAL standard (frozen gates, one field) it reads FAILS AT
   H6 again in N1 on both footings; adding T0.2 (SV5's late stiffening, folded into W1g by NED2's A2) kills it there;
   adding only the SPARC probe kills it at H4 (`k4_standard_diagnostic.txt`). K4 stays killed.
4. **N1's noise is modelling, not numerics.** The half-step run gives the same margins as the base run to four
   decimals and the same smoothed density to better than 0.05 %. Every N1 noise figure therefore comes from the
   kernel width (0.05, 0.2) and the start redshift (z 30). That is the frozen definition; it is stated so the figures
   are read correctly.
5. **Grid-limited margin.** The settled-surface grid ends at 3.0 R_fold. Where a key is soft out to that edge in M1 or
   M2, its TA margin is log10(R_ta / 3.0 R_fold) and the true margin is more negative. This touches FAILs only.
