# WBC18 addendum E: bound companion, or another member of the same star group?

Written 2026-12-22 and committed alone before any star around the hosts was counted. Information only: it moves no verdict and no count.

**Why.** SIMBAD calls 5 of the 21 passing stars it knows young stars or candidates for one: 6050024218869443072, 5970999977423427840,
5976883670298930048, 6736271134195442304, 6735217875085023872. Members of a young group or a cluster share distance and motion without
being bound to each other. The decoy test (step 7, the published method) shifts the motion by 10 and 20 km/s. It sees chance
neighbours of the general field, but not other members of the same group.

**Count.** For each host pair of the 79, all Gaia DR4 stars (GAVO's copy) between 0.2 and 2 pc from the pair in the plane of the sky

- whose parallax is above 5 sigma and agrees with the pair's within 3 sigma (0.05 mas floor), as in the published rule;
- whose motion differs from the pair's by less than 3 km/s. The pair's motion is that of its centre of mass (as in S1), turned to the
  direction of each star with the radial velocity of A, B or C if one of them has it, otherwise with 0.

N is their number. The density used is the larger of the two from 0.2 to 2 pc and from 0.2 to 0.5 pc.

**Expected chance members.** E = density x pi x s^2, with s the companion's projected separation: how many unrelated members are to be
expected as near as the companion. It is an upper estimate as far as speed goes, because a companion had to be slower than its escape
speed, mostly well below 3 km/s. It is a lower one if the group is more crowded close to the pair than farther out.

**Reading.**
- `IN_GROUP`: N is at least 4 and has a Poisson probability below 0.001 for the background, which is the mean of the same count with the
  motion shifted by 10 km/s in four directions (at least 0.25).
- Share at risk: P = E / (E + 0.05). 0.05 is the share of searched host pairs for which these lanes found a slow enough reliable
  neighbour (4 to 6 per cent in WBC9, WBC11 and WBC12). `AT_RISK` if P is above 0.10.
- Everything else: `NO_SIGN_OF_A_GROUP`.

**Controls.**
- The Pleiades (centre 56.75 +24.12, parallax 7.36 mas, motion +20.0 -45.5 mas/yr, radial velocity 5.5 km/s) must give N of 100 or more.
- Each reply must contain the companion itself.
- The shifted motions must give no `IN_GROUP` when each is tested against the other three.
