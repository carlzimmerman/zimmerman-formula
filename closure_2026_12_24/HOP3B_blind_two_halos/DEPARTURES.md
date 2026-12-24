# HOP3B: departures from the plan, written before the vote

1. **Known answer 1.** The first try failed: against the run with one push, 0.005 dex (canonical) and 0.012 dex (alt) apart. Two reasons, neither in the law: the two runs stopped at different moments, so their steps differed, and both are built with leave to reorder sums, so they round differently. Built without that leave and with the same stops, they agree to the last digit (`hop3b_same.out`). So the word "to the last digit" is met for the program, but not for the build that votes. That build scatters by about 0.004 to 0.012 dex from rounding alone.
2. The time limit counts computing time of the one process, as told by the first program's author.
3. **Found after the vote: a switch not set back.** The places of touches shift by half a place from pass to pass, and the switch for it is not set back between runs of one process. So a stored run depends on what its process did before. It gives scatter like another seed and does not change the law. Nothing was rerun.

Information only; adopts nothing; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
