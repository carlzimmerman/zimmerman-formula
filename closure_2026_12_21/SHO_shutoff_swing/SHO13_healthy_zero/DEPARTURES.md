# SHO13 departures

1. **Not fully blind.** Rough signs and sizes were worked by hand while the entries were chosen, before CANDIDATES.md was written. One of
   them was a kappa: about 4.9 for the log scale set by the de Sitter acceleration (later M3a). It did not decide which entries were kept.
   CANDIDATES.md says this in general terms but does not name that value.
2. After the first full run two things in `sho13.py` were changed: Z10 for law E now includes the centre of the sphere (V 2.9997 became
   3.0000), and Z9 is also scanned at four other masses. No verdict changed.
3. Each law used for one entry is counted as its own trial. This makes the count larger, not smaller.
4. Lean helpers `Healthy.int`, `Healthy.le_level`, `G_le`, `no_kappa`, `adopted_G` have no wrong twin. The other 20 statements do.
