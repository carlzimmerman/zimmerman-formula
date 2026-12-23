# WBJ1 departures and readings of the rules

1. **Two readings fixed before any sky of the main case** (in `wbj1_grade.py`, committed 9aca1afd8e). The page says "their joint error" for the difference of the two samples; it is taken with independent scatters and fully shared systematic errors, so these enter as their difference. For K4 and K5 every U sky is read with every R sky of another number, since skies of the same number share their seeds.
2. **The pipeline was run in place, not from a copy.** Its checksum is the frozen one (7c884e0e).
3. **The share of hidden stars is held through the cuts.** A pair marked as hiding a star keeps one when it is drawn again, because the published 0.179 is a share after cuts.
4. **A few pairs never pass the cuts in 25 draws** (at most 16 of 13,111, 4 of 7,416) and stay in with their last draw, as in DR4CS1.
5. **After the fact, no vote:** the noise from 64 skies, the shares at which the word turns, the inner pairs beside the skies, and the distance between R's halves in errors (`wbj1_second_route.py`).
6. The rows "no parallax correction" on both footings rest on U alone: without the correction R's kappa_fit is outside the window, and the rule takes its vote away.
