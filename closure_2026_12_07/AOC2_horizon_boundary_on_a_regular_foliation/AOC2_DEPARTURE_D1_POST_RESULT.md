# AOC2 departure D1 (POST RESULT; grader bug in U1(b) only)

The first run printed sympy's limit of H^2 r / sqrt(1 - H^2 r^2) as r -> 1/H from below as -oo. The function is positive
on 0 < r < 1/H and its value at r = (1 - e)/H is 22.4 / 707 / 22361 for e = 1e-3 / 1e-6 / 1e-9 (H = 1): it diverges to
+infinity. The frozen criterion is that the acceleration DIVERGES on the horizon; the grader compared the signed limit with
+oo and so printed NOT GRADED for U1(b) and U1. Change: the check is on |limit| == oo, plus the three numeric values
printed. Nothing else changes; every other number in aoc2.out is unchanged (checked by diff).
