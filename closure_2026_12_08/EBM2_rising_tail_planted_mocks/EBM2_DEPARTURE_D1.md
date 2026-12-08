# EBM2 departure D1 (written 2026-12-08 18:30 UTC, before any graded mock, fit or number; committed alone)

Found on the throwaway seed (31337, construction numbers only, no fit): with independent draws of v~ from the shape,
the number of added pairs that land at v~ >= 1.5 scatters binomially, and the mock's tail fraction at A = 1 missed
his published value by up to 0.0018 in one bin (0.0143 against 0.0125 at 5-8 kAU), against K0's line of 0.002. The
bound base's own tail is 0.0000 in all ten bins, so the miss is draw noise only. Criteria section 2 says "at A = 1
the mock's tail equals his in every bin"; independent draws do not deliver that.

**Change.** The added pairs' v~ are drawn stratified in list order. Under S1 three members in every four are drawn
from the shape restricted to [1.5, 3) and the fourth from the shape restricted to [0, 1.5) (q = 0.75 exactly); under
S3 members alternate between the two ranges (q = 0.5 exactly); S2 and MUTATE are unchanged. Within each range the
draw follows the same shape as before. The lists stay nested in A.

Nothing else changes: cells, seeds, statistics, words, lines, controls (K0's line stays 0.002) and information rows
are as frozen. No graded seed has been built and no fit has been run. Information only; adopts nothing; changes no
gate word. kappa = 1/2, 5.41 FITTED.
