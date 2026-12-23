# SWI1 departures and faults

1. **First program, joined errors.** `join` treats all errors of the two samples as independent. Shifts shared by both must move both. Kept as run; put right in `swi1_after3.py`: 0.019, not 0.015.
2. **First program, SPARC sizes.** The entry "star sizes wrong by 0.10 dex" left SPARC unchanged, because its star profiles come from its own images. The page does not exempt SPARC. Put right in the same file; the blind program finds a larger entry (0.02).
3. **Rules, second word.** Its error holds near the measured f, not at f = 1, so it can contradict the first word. Found by the blind program. The word is not to be quoted.
4. **Rules, power.** The chance of getting anything but CANNOT TELL was not worked out before freezing. It was 11 to 21 per cent.
5. **Rules, wording.** "Wrong star masses of any size" is too wide: one factor per disc, within 0.8 dex.
6. f is not corrected for a false trend; with the law true it comes back as 0.7 to 0.9, not 1 (seen in `plan` before the freeze, not acted on).
