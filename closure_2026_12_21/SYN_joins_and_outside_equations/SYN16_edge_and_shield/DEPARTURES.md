# DEPARTURES, SYN16

**D1 (written before the real fit was opened).** The frozen control "with R_3 set to 6 Mpc the pulls agree with SYN15's reach-free pulls to 25 per cent at the median" FAILED on both footings: the ratio is 0.73. It stays failed on the page. Cause, by an added check (`syn16_radius.py`): SYN15's reach-free run looks for neighbours out to 22 Mpc, this one to 6. SYN14's own loop, cut at the same 6 Mpc with the same draws, gives this program's pulls exactly (663 draws, difference 0) and is itself 0.73 of the 22 Mpc run. The line had been set without knowing how much the neighbours between 6 and 22 Mpc add. The readings of part A only use neighbours closer than about 0.5 Mpc, so nothing in them changes.

**D2.** The control ran on every 24th disc with 4 draws, not on all of them, to keep it short.

**D3.** The programs were not committed before the real fit was opened, only the criteria. The mocks did pass first, on both footings.

**D4 (after the words were seen).** `syn16_attack.py`: the frozen cut on strong pulls takes the median over all depth draws, so a disc covered in fewer than half of them always stays in, however strong its pull. The blind program found this. The frozen words stay as they are and carry the label FRAGILE.

**D5 (after the size scan was seen).** `syn16_lawsize.py` and `syn16_halosize.py`: part B at three sizes with a meaning (MBF's r_t and r_t,law, and rule 6's R_3).
