# GPB1 departures

- **D1 (implementation, after the first run stopped at K0, before any forward-model number):** the committed code
  (bb633bfc2f) added a per-row check (every recomputed RAW10 residual within 1e-3 of the table) that is not in the
  frozen K0 line. The table is rounded (W50 to 0.1 km/s, q to 0.001, Mb to 4 figures), so rows differ by up to
  0.010 dex while the medians agree to 0.0003. The frozen K0 (medians to 0.002) is applied; the per-row maximum is
  printed as information. No frozen line, word rule, corner or footing changed.
- **D2 (implementation, MUTATE only, before any grid number was read):** the first MUTATE run (`gpb1_MUTATE_v1.out`,
  kept) mutated the generator everywhere, so the recovery model was mutated too and the mutant was self-consistent
  (K-plant PASS, exit 0; K-ident did fail at +0.30, but K-ident is not wired to the exit). The frozen text says the
  generator plants Newton *while the recovery keeps the law*; the code now mutates only the K-plant pseudo-samples.
  The main (non-MUTATE) run never touches this path, so its numbers are unchanged.
