# SYN21 departures

- **D1, a fault, found after the one run on real speeds.** SHO41's fit lets the central light be partly a ball and partly heavier. For that it adds the change of the law's table T between three mass models. The first version of `syn21.py` replaced the table of the main model only,
  so the fit mixed this law with the *action's* change (by half of it at the starting value). The rules say that T is this law's, so the first run does not count. It is kept in `first_run_with_fault/`
  (words there: V1 REPEATS, V2 REPEATS, canonical CANNOT TELL). Repaired: this law's own table for all three mass models. The simulated samples and the real run were done again; nothing else was changed, and the rules and lines are the committed ones.
  The real speeds have therefore been looked at twice with this law.
- **D2.** The simulated samples do not compute the gain over the action (H); the rules ask for it on real speeds only.
- **D3, decides nothing.** `syn21_after.py` (SHO41's other versions and splits, stars free separately in weak-pull and strong-pull galaxies, simulated samples with stars that differ between those halves) `syn21_second.py` (SHO41's second, separately written fit with this law's tables), and `syn21_own.py` (the law's pull split into its average shape and each galaxy's own part).
