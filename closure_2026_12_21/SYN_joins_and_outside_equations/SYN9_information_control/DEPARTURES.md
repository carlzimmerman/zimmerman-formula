# SYN9 departures

1. After the first searches and before the first number, two candidates were added, because they are other media whose density vanishes linearly at the
   operating point: I19 (marginal stability, Sherrington-Kirkpatrick local fields) and I20 (linear density of states, graphene quantum capacitance).
2. Three papers could not be read by the page reader (it saw only the compressed file). The reader's own saved copies were turned into text and read
   (arXiv 1412.0141, 1811.05230, 1702.05434). No file was fetched for this lane beyond that automatic copy.
3. `syn9.py`, part C. The check C1 ("an old static source is additive") failed twice on real runs and was then CHANGED, after seeing numbers. Run 1: whole grid
   cells were removed, so the swept amount was up to ten per cent off (exponent 0.914). Run 2: exactly Q removed and "g equals g_N within 5 per cent" added
   (exponent 0.928, g/g_N 0.89 at Q = 0.08): failed again. A test of grid and time step showed that the time step 0.004 was too coarse and that the
   remaining shortfall is real: g/g_N runs from 1 at a vanishing source down to about 0.80 near Q = 1 and back up. My first reading, "exactly Newton", was wrong at finite source.
   C1 now asks for the weak exponent within 0.05 of 1 (three weakest sources) and g/g_N between 0.75 and 1.05 over Q = 0.005 to 3. The question it settles
   (root or no root) is not close: the root would give g/g_N near 20 at the weakest source.
4. Record check widened after a note from the coordinating session: Kleiber's law is mentioned many times in older automated notes under `ai_slop`,
   which are labelled unreliable. They are not used as support, and I13 is not claimed as new here. The record check in CANDIDATES.md covered text files by keyword and missed them.
