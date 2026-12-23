# OPC1 departures
1. Second program not blind (commit message with numbers before its start). Counted as separate code.
2. "Cut at 3 spreads" was not said clearly: the first program pulls in, the second drops. Both kept; see RESULT.md.
3. Frozen variant 7 (each telescope alone) counts only if it reads the opposite word; it did not.
4. The first program's shuffle errors are kept as a floor under the cube errors, as frozen; the after-the-fact rows print cube errors only (optical 0.0035 where the floor is 0.0047).
5. `opc1_discs.py lone()` writes an earlier flag file that no reading uses.
6. Neighbour tables of the second program (`b_neighbours*.npz`) stay out of version control; `b_1_neighbours.py` and `b_1b_own_entry.py` make them.
7. 499 of 8,523 FASHI discs had no line shape or size matched; they got the middle value.
