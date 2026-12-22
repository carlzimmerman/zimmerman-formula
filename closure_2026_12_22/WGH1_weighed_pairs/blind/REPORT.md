# WGH1 blind second program: report

Written only from the two FROZEN_CRITERIA files. No other file of the lane, no RESULT, no git history was opened, and no measured number of this lane was seen (only what the criteria file itself says, such as its pair counts and forecast errors).

## Result
alpha = 0.852 +- 0.105 (statistical: bootstrap 0.105, jackknife 0.077), +- 0.112 total by section 5. 1,870 pairs. Not in that error: the star mass scale of the simulated pairs (below), which could move alpha by 0.1 or more, mostly downward.

## Counts
By MGP1's rules with both members on the coarse sky mask: 260 / 521 / 1,203 (near / mid / far; the criteria file says 255 / 513 / 1,205; difference not traced). In 114 pairs a member sits in a hole of the fine mask. Boost there was as low as 0.04, and check (c) failed with them (0.873 and 0.893 in the innermost ring of near and mid). They were dropped BEFORE any tangential number of the pairs was read: 248 / 484 / 1,138. With them back in: alpha 0.822 (0.850 without boost). Simulated pairs: 4,363 in three lines of sight, 64 per cent with both members in one halo.

## Checks
- Control (4,554 single galaxies above 11.3): tangential positive in all rings (78 to 20 Msun/pc2), cross consistent with zero.
- (a) planted model: simple 1.005; whole simulated halos planted source by source 1.0035 +- 0.006. Pass. (Run with the hole pairs still in.)
- (b) alpha_x 0.062 +- 0.113; chi-square 31.7 for 33, p 0.53. Pass.
- (c) boost: failed at first in two rings, see above; passes without hole pairs (0.90 to 1.09).
- (d) random points as pairs, 5 sets: 0.039 +- 0.055. Pass.

## Simplified or chosen by me
- Rings: 11 equal log steps 60 to 630 kpc. NFW not cut at the virial radius (cut: alpha 0.854).
- Simulated galaxies kept above 10^9.3, so halos of smaller galaxies are missing from the surroundings; all neighbours together change alpha by 0.002.
- Lens redshift = mean of the pair; sources at their z_B, then the given factors.
- Unmeasured simulated targets compared by star mass, not brightness.
- "own" (each galaxy its own present halo) only approximates the replay's recipe.
- z + 0.3 row uses no boost.
- Jackknife over 20 strips of right ascension of equal area.

## All output: rings (Msun/pc2), rows, alternatives
```
sample [ 248  484 1138] 1870 dropped for a member in a hole 114
alpha_x [0.062 0.098 0.1   0.113]
cross chi2 33 31.7 0.533
MUTATE [ 0.19  -0.015  0.143 -0.026 -0.098] 0.039 +- 0.055
rings [ 60.  74.  92. 114. 141. 175. 216. 268. 332. 411. 509. 630.]
group 0 
  y     [42.1 25.9 15.4 -6.1 22.8 16.2 14.  13.2 21.   8.6  4.8] 
  err   [35.9 30.9 25.6 21.2 17.1 13.8 11.2  9.   7.3  6.   4.8] 
  model [48.7 41.1 34.7 29.4 24.9 21.  17.7 14.8 12.2 10.2  8.6]
group 1 
  y     [39.3 34.  51.  -9.9 -4.9 25.  10.4 23.1 -2.4  9.  13.1] 
  err   [34.  28.6 22.2 18.1 14.5 12.   9.8  7.8  6.4  5.1  4.1] 
  model [49.5 41.6 34.7 29.1 24.4 20.3 16.9 14.2 11.8 10.1  8.7]
group 2 
  y     [10.2 64.1 24.8 17.9 27.7 19.1 -0.2 20.  10.8 13.2 10. ] 
  err   [28.1 24.3 19.5 15.5 12.6 10.   8.1  6.6  5.3  4.3  3.5] 
  model [48.8 41.1 34.5 29.  24.4 20.3 16.9 14.1 11.6  9.8  8.4]
ALL y [27.4 44.7 31.1  3.2 15.8 20.3  6.5 19.4  9.1 10.8  9.8] 
err [18.5 15.9 12.7 10.3  8.3  6.7  5.5  4.4  3.5  2.9  2.3] 
model [49.  41.3 34.7 29.1 24.5 20.5 17.1 14.3 11.8  9.9  8.5] 
ratio [0.56 1.08 0.9  0.11 0.65 0.99 0.38 1.36 0.77 1.09 1.14]
all                        n=1870 alpha 0.852 shape 0.098 boot 0.105 jack 0.077 TOTAL 0.112 | c9 0.793 hosts 0.850 trunc 0.854 own 0.796
chi2 11 rings y vs alpha*T 12.7 vs T 15.0
near                       n= 248 alpha 0.783 shape 0.197 boot 0.207 jack 0.138 TOTAL 0.210 | c9 0.729 hosts 0.782 trunc 0.788 own 0.731
mid                        n= 484 alpha 0.779 shape 0.174 boot 0.188 jack 0.150 TOTAL 0.192 | c9 0.724 hosts 0.778 trunc 0.779 own 0.728
far                        n=1138 alpha 0.943 shape 0.149 boot 0.154 jack 0.121 TOTAL 0.160 | c9 0.880 hosts 0.942 trunc 0.946 own 0.882
near+mid                   n= 732 alpha 0.781 shape 0.131 boot 0.143 jack 0.093 TOTAL 0.147 | c9 0.726 hosts 0.780 trunc 0.783 own 0.730
[216.35333563 174.71420022]
rings < 250                n=1870 alpha 0.712 shape 0.146 boot 0.148 jack 0.116 TOTAL 0.153 | c9 0.647 hosts 0.712 trunc 0.712 own 0.671
rings > 160                n=1870 alpha 0.970 shape 0.123 boot 0.144 jack 0.110 TOTAL 0.149 | c9 0.928 hosts 0.967 trunc 0.977 own 0.900
distance < 200             n= 724 alpha 0.715 shape 0.128 boot 0.152 jack 0.126 TOTAL 0.155 | c9 0.666 hosts 0.714 trunc 0.713 own 0.657
distance > 200             n=1146 alpha 0.949 shape 0.144 boot 0.142 jack 0.107 TOTAL 0.149 | c9 0.880 hosts 0.947 trunc 0.956 own 0.900
both red                   n= 986 alpha 0.995 shape 0.123 boot 0.137 jack 0.121 TOTAL 0.145 | c9 0.923 hosts 0.993 trunc 0.996 own 0.928
not both red               n= 884 alpha 0.646 shape 0.160 boot 0.170 jack 0.172 TOTAL 0.174 | c9 0.603 hosts 0.644 trunc 0.649 own 0.605
sources z+0.3 (rand z+0.2) n=1870 alpha 0.849 shape 0.102 boot 0.109 jack 0.085 TOTAL 0.115 | c9 0.792 hosts 0.847 trunc 0.851 own 0.793
light half                 n= 935 alpha 0.706 shape 0.186 boot 0.208 jack 0.150 TOTAL 0.210 | c9 0.676 hosts 0.705 trunc 0.709 own 0.661
heavy half                 n= 935 alpha 0.939 shape 0.110 boot 0.119 jack 0.117 TOTAL 0.128 | c9 0.861 hosts 0.937 trunc 0.939 own 0.876
fresh sky                  n= 545 alpha 1.288 shape 0.189 boot 0.191 jack 0.161 TOTAL 0.199 | c9 1.207 hosts 1.285 trunc 1.296 own 1.203
old sky                    n=1325 alpha 0.672 shape 0.114 boot 0.125 jack 0.104 TOTAL 0.129 | c9 0.623 hosts 0.671 trunc 0.672 own 0.628
ALL incl. holes            n=1984 alpha 0.822 shape 0.093 boot 0.100 jack 0.071 TOTAL 0.106 | c9 0.765 hosts 0.820 trunc 0.824 own 0.768
ALL incl. holes, no boost  n=1984 alpha 0.850 shape 0.097 boot 0.103 jack 0.074 TOTAL 0.110 | c9 0.792 hosts 0.849 trunc 0.853 own 0.794
no boost                   n=1870 alpha 0.848 shape 0.098 boot 0.105 jack 0.074 TOTAL 0.111 | c9 0.789 hosts 0.846 trunc 0.850 own 0.792
```

## Attack
Candidates for more than 5 per cent: star mass scale of the simulated pairs and its drift with redshift; the third-galaxy rule; missing faint galaxies in the far group; pairs in holes; difference between old and fresh sky; mix of slow and fast pairs. Tested:
1. **Star mass scale.** Simulated star masses 0.1 dex lower / higher: alpha 0.683 / 1.019. DESI's own number per volume above 10.6 falls to about 0.8 (mid) and 0.6 to 0.7 (far) of the near one, also at 11.0 where the sample should be nearly full. Ranking the simulation to each group's own numbers gives near 0.777, mid 0.713, far 0.758, together about 0.75 (weighted by hand). This overcorrects in the far group, where missing faint galaxies are part of the drop.
2. **Selection.** Third-galaxy line 0.2 / 0.6 dex in the simulation only: 0.796 / 0.897. Flux limit of the mid group or z 0.20 to 0.25 imposed on the simulation: 0.813 / 0.790 (far alone 0.875). No unmeasured-target rule: 0.836. 0.1 dex more scatter: 0.846. Other random draws: 0.843, 0.848.
3. **Old against fresh sky.** 0.672 +- 0.129 against 1.288 +- 0.199. Source density differs between them; with random points from the same kind of sky 0.677 +- 0.121 against 1.225 +- 0.189 (shape noise): 2.4 errors apart. Not explained. The 20 strips scatter less than noise (chi-square 10.8 for 19).
4. Speeds: shares of slow and fast pairs agree with the simulation within a few per cent; |dv| below / above 200 km/s: 0.781 +- 0.123 / 0.967 +- 0.160 (shape noise).

No row reaches 5 errors from 1. Low inner rings (below 250 kpc: 0.71 +- 0.15) are 1.9 errors below 1.
