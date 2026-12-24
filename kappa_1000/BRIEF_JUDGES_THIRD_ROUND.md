# Third round: brief for its judges

Everything in `BRIEF_FOR_JUDGES.md` holds as it stands: same marks, same worth, same tie words, same rule for repeats across fields (a row of a later field gives way to an earlier one; every third-round row, numbers 077 and up, gives way to any row of the first two rounds that is not marked X or R). The rows of this round are to be judged no harder and no softer than those before.

Two differences:
1. Your rows stand in full in `tried/third_<name>.txt`, each with its seven nearest rows of the new list (their mark in brackets) and its four nearest on record. A help, not a verdict: many repeats are worded differently, and a near neighbour is often no repeat. `TITLES.txt` has all titles of the first two rounds.
2. You also do the comparison with the record, as in `BRIEF_ALREADY_TRIED.md`: SAME, NEAR or NEW with the record row. A row that is SAME gets the mark R.

Write `marks/<name>.json` ({"OWN-077": ["F", 1, "", "SAME"], ...}) and `tried/part<name>.json` ({"OWN-077": ["NEW", ""], ...}), every row of your part once in each.
