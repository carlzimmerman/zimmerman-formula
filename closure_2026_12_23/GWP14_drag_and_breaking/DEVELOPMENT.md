# GWP14, development record

Written 24 December 2026, before the vote. 368 runs with a kick (sets of the first and second part) and 155 without one (third part). Kept out of the repo until the blind second program has reported; the frozen page carries its sha256. C = (measured minus run) in errors, plus = the run is too light. k in cm^2/g at 200 km/s, speeds in km/s.

## Ordinary halos, GWP1's runs

- **no push**, canonical. Clusters, C at 50 100 200 300 500 kpc: 0.25: -1.8 +1.0 +2.8 +2.8 +2.1; 0.4: -3.1 -0.5 +1.3 +1.4 +1.4; 0.6: -5.4 -2.9 -0.9 -0.3 +0.4. 
- **no push**, alt. Clusters, C at 50 100 200 300 500 kpc: 0.25: -1.8 +1.0 +2.8 +2.8 +2.0; 0.4: -3.2 -0.5 +1.3 +1.4 +1.4; 0.6: -5.4 -2.9 -0.9 -0.3 +0.4. 

## With a kick: the energy of the push goes into motion when charge breaks (GWP13's rule, mended program)

base: GWP13's law. kb: breaking so many times as likely as a slow meeting. geo: a breaking of fixed size, 200 cm^2/g times the number. cost: a breaking also costs w_b^2/8 per charge. nc: free charge breaks nothing. n1 to n3: the drag's strength falls with speed to that power. z: a slow meeting takes a fifth of the motion (z100: k 100, size 200; z100h, z100d: size 100, 400).

- **base**, canonical. Clusters, C at 50 100 200 300 500 kpc: 0.25: +10.9 +10.2 +7.8 +5.6 +2.9; 0.4: +4.8 +3.3 +1.8 +1.3 +0.8; 0.6: -0.2 -1.2 -0.7 -0.4 -0.1. Galaxies, worst miss in dex (! = off the law): 3e11: #0 +0.03 #6 +0.06 #9 +0.07.
- **cost**, canonical (cost 1). Clusters, C at 50 100 200 300 500 kpc: 0.25: +8.5 +7.2 +4.7 +2.8 +1.1; 0.4: +2.7 +1.4 +0.6 +0.4 +0.3; 0.6: -2.0 -2.5 -1.5 -1.1 -0.6. Galaxies, worst miss in dex (! = off the law): 3e11: #0 +0.03 #6 +0.07 #9 +0.07.
- **geo05cost**, canonical (geo 0.5, cost 1). Clusters, C at 50 100 200 300 500 kpc: 0.25: +2.3 +1.5 +0.9 +0.8 +0.5; 0.4: -1.5 -1.8 -0.4 +0.1 +0.3; 0.6: -3.8 -3.9 -1.9 -1.1 -0.4. Galaxies, worst miss in dex (! = off the law): 3e11: #0 +0.04 #6 +0.07 #9 +0.10.
- **geo1**, canonical (geo 1). Clusters, C at 50 100 200 300 500 kpc: 0.25: +2.9 +2.7 +2.3 +2.0 +1.6; 0.4: +0.9 -0.0 +0.6 +1.0 +1.1; 0.6: -2.1 -3.0 -1.2 -0.4 +0.2. Galaxies, worst miss in dex (! = off the law): 3e11: #0 +0.03 #6 +0.07 #9 +0.08.
- **geo1cost**, canonical (geo 1, cost 1). Clusters, C at 50 100 200 300 500 kpc: 0.25: +0.5 +0.2 +0.6 +0.8 +0.8; 0.4: -2.0 -2.1 -0.3 +0.2 +0.5; 0.6: -4.4 -4.0 -1.8 -1.0 -0.3. Galaxies, worst miss in dex (! = off the law): 3e11: #0 +0.03 #6 +0.75! #9 +0.08.
- **geo1costnc**, canonical (geo 1, cost 1, chain 0). Clusters, C at 50 100 200 300 500 kpc: 0.25: +2.3 +0.2 -1.6 -1.3 -0.4; 0.4: -3.8 -5.0 -3.0 -1.8 -0.6; 0.6: -7.1 -6.9 -4.2 -2.8 -1.3. Galaxies, worst miss in dex (! = off the law): 3e11: #0 +0.03 #6 +0.09 #9 +0.08.
- **geo1nc**, canonical (geo 1, chain 0). Clusters, C at 50 100 200 300 500 kpc: 0.25: +4.1 +2.3 -0.2 -0.4 +0.0. Galaxies, worst miss in dex (! = off the law): 3e11: #0 +0.03 #6 +0.08.
- **k100**, canonical (k 100, geo 2). Clusters, C at 50 100 200 300 500 kpc: 0.25: +2.7 +2.9 +2.3 +2.0 +1.5; 0.4: +1.1 +0.0 +0.6 +1.0 +1.1; 0.6: -2.5 -2.9 -1.2 -0.4 +0.2. Galaxies, worst miss in dex (! = off the law): 3e11: #0 -0.02 #6 +0.48! #9 +0.10!.
- **k100c**, canonical (k 100, geo 2, cost 1). Clusters, C at 50 100 200 300 500 kpc: 0.25: +0.2 +0.2 +0.6 +0.8 +0.8; 0.4: -1.6 -1.9 -0.2 +0.2 +0.5; 0.6: -4.3 -3.9 -1.7 -0.9 -0.3. Galaxies, worst miss in dex (! = off the law): 1e9: #3 +0.03 #4 +0.02 #5 +0.03; 1e10: #3 -0.02 #8 +0.06; 1e11: #2 -0.02 #10 +0.09 #11 -0.05; 3e11: #0 -0.02 #6 +0.76! #9 +0.10!.
- **k100cw9**, canonical (k 100, geo 2, cost 1, wb 900). Clusters, C at 50 100 200 300 500 kpc: 0.25: +0.7 +0.5 +0.4 +0.6 +0.6; 0.4: -2.2 -2.5 -0.6 -0.0 +0.3. Galaxies, worst miss in dex (! = off the law): 3e11: #0 -0.04 #6 -0.06 #9 +0.10!.
- **k25c**, canonical (k 25, geo 8, cost 1). Galaxies, worst miss in dex (! = off the law): 1e9: #3 -0.19! #4 -0.18! #5 -0.18!; 1e10: #3 -0.18! #8 +0.07; 1e11: #2 -0.08 #10 -0.08 #11 -0.06.
- **k50c**, canonical (k 50, geo 4, cost 1). Clusters, C at 50 100 200 300 500 kpc: 0.25: +0.9 +0.4 +0.7 +0.9 +0.8; 0.4: -1.4 -1.9 -0.3 +0.2 +0.4; 0.6: -4.3 -3.9 -1.7 -1.0 -0.3. Galaxies, worst miss in dex (! = off the law): 1e9: #3 -0.09 #4 -0.06 #5 -0.07; 1e10: #3 -0.10 #8 +0.05; 1e11: #2 -0.02 #10 +0.07 #11 +0.08; 3e11: #0 -0.02 #6 +0.77! #9 +0.10!.
- **kb10**, canonical (kbx 10). Clusters, C at 50 100 200 300 500 kpc: 0.25: +3.6 +2.7 +2.3 +2.2 +1.7; 0.4: +1.1 +0.3 +0.9 +1.3 +1.2; 0.6: -2.2 -2.8 -0.9 -0.1 +0.4. Galaxies, worst miss in dex (! = off the law): 3e11: #0 +0.04 #6 +0.53! #9 +0.08.
- **kb100**, canonical (kbx 100). Clusters, C at 50 100 200 300 500 kpc: 0.25: +3.3 +2.4 +1.9 +2.1 +2.0; 0.4: +0.6 -0.5 +0.7 +1.3 +1.5; 0.6: -3.3 -3.4 -1.2 -0.2 +0.6. 
- **kb10w1000**, canonical (kbx 10, wb 1000). Clusters, C at 50 100 200 300 500 kpc: 0.25: +3.9 +3.3 +2.5 +2.1 +1.6; 0.4: +0.8 -0.2 +0.9 +1.3 +1.2. Galaxies, worst miss in dex (! = off the law): 3e11: #0 -0.04 #6 +0.06 #9 +0.08.
- **kb3**, canonical (kbx 3). Clusters, C at 50 100 200 300 500 kpc: 0.25: +4.4 +4.2 +3.2 +2.4 +1.3; 0.4: +1.8 +1.2 +1.3 +1.2 +0.9; 0.6: -1.3 -2.0 -0.7 -0.2 +0.1. Galaxies, worst miss in dex (! = off the law): 3e11: #0 +0.04 #6 +0.06 #9 +0.09.
- **kb30**, canonical (kbx 30). Clusters, C at 50 100 200 300 500 kpc: 0.25: +4.0 +2.7 +2.2 +2.4 +2.0; 0.4: +1.2 -0.0 +0.7 +1.3 +1.5; 0.6: -2.8 -3.0 -1.0 -0.1 +0.5. Galaxies, worst miss in dex (! = off the law): 3e11: #0 +0.03 #6 +0.56! #9 +0.25!.
- **n1k25**, canonical (k 25, n 1, geo 8). Galaxies, worst miss in dex (! = off the law): 1e9: #5 -0.04; 1e10: #3 -0.16! #8 +0.07; 1e11: #2 -0.09 #10 -0.11! #11 -0.06; 3e11: #0 -0.06 #6 +0.49! #9 -0.12!.
- **n2k15**, canonical (k 15, n 2, geo 13.3333). Galaxies, worst miss in dex (! = off the law): 1e9: #3 +0.03 #4 +0.02 #5 -0.03; 1e10: #3 -0.17! #8 +0.07; 1e11: #2 -0.15! #10 -0.12! #11 -0.14!; 3e11: #0 -0.10 #6 +0.48! #9 +0.19!.
- **z100**, canonical (k 100, sb 200, graze 0.2). Clusters, C at 50 100 200 300 500 kpc: 0.25: +3.1 +3.1 +2.3 +2.0 +1.5; 0.4: +1.0 -0.1 +0.7 +1.0 +1.1; 0.6: -2.3 -3.0 -1.2 -0.4 +0.2. Groups: 0.25: -0.05 to +0.15; 0.33: -0.08 to +0.10; 0.4: -0.09 to +0.10; 0.5: -0.11 to +0.08; 0.6: -0.13 to +0.08. Galaxies, worst miss in dex (! = off the law): 1e9: #3 +0.04 #4 +0.04 #5 -0.04; 1e10: #3 +0.03 #8 +0.04; 1e11: #2 +0.04 #10 +0.06 #11 +0.06; 3e11: #0 +0.03 #6 +0.08 #9 +0.08.
- **z100**, alt (k 100, sb 200, graze 0.2). Groups: 0.25: -0.07 to +0.11; 0.33: -0.08 to +0.10; 0.4: -0.09 to +0.09; 0.5: -0.11 to +0.09; 0.6: -0.13 to +0.08. 
- **z100d**, canonical (k 100, sb 400, graze 0.2). Clusters, C at 50 100 200 300 500 kpc: 0.25: +3.3 +2.9 +2.1 +2.1 +1.8; 0.4: +1.4 +0.1 +0.7 +1.1 +1.3; 0.6: -2.5 -3.0 -1.1 -0.3 +0.4. Galaxies, worst miss in dex (! = off the law): 3e11: #0 +0.04 #6 +0.08 #9 +0.09.
- **z100dw7**, canonical (k 100, sb 400, graze 0.2, wb 700). Clusters, C at 50 100 200 300 500 kpc: 0.25: +3.7 +2.5 +2.0 +2.1 +1.8. 
- **z100h**, canonical (k 100, sb 100, graze 0.2). Clusters, C at 50 100 200 300 500 kpc: 0.25: +4.3 +3.9 +2.7 +2.0 +1.3; 0.4: +1.1 +0.2 +0.7 +0.9 +0.8; 0.6: -1.8 -2.8 -1.2 -0.5 +0.1. Galaxies, worst miss in dex (! = off the law): 3e11: #0 +0.03 #6 +0.08 #9 +0.09.
- **z100w10**, canonical (k 100, sb 200, graze 0.2, wb 1000). Groups: 0.25: +0.24 to +0.45; 0.33: -0.02 to +0.40; 0.4: -0.09 to +0.38; 0.5: -0.11 to +0.36; 0.6: -0.16 to +0.32. 
- **z100w10**, alt (k 100, sb 200, graze 0.2, wb 1000). Groups: 0.25: -0.08 to +0.33; 0.33: -0.09 to +0.29; 0.4: -0.11 to +0.27; 0.5: -0.14 to +0.21; 0.6: -0.15 to +0.02. 
- **z100w7**, canonical (k 100, sb 200, graze 0.2, wb 700). Clusters, C at 50 100 200 300 500 kpc: 0.25: +3.3 +3.2 +2.2 +1.9 +1.5; 0.4: +1.0 +0.1 +0.6 +1.0 +1.1; 0.6: -2.1 -2.9 -1.2 -0.4 +0.2. Galaxies, worst miss in dex (! = off the law): 3e11: #0 +0.03 #6 +0.57! #9 +0.45!.
- **z100w9**, canonical (k 100, sb 200, graze 0.2, wb 900). Groups: 0.25: -0.05 to +0.38; 0.33: -0.06 to +0.28; 0.4: -0.09 to +0.22; 0.5: -0.13 to +0.09; 0.6: -0.14 to +0.04. 
- **z100w9**, alt (k 100, sb 200, graze 0.2, wb 900). Groups: 0.25: -0.07 to +0.16; 0.33: -0.09 to +0.10; 0.4: -0.11 to +0.06; 0.5: -0.12 to +0.06; 0.6: -0.14 to +0.07. 
- **z200**, canonical (k 200, sb 200, graze 0.2). Clusters, C at 50 100 200 300 500 kpc: 0.25: +3.2 +2.7 +2.1 +1.8 +1.5; 0.4: +0.4 -0.5 +0.6 +1.0 +1.1; 0.6: -2.2 -3.0 -1.3 -0.4 +0.2. Galaxies, worst miss in dex (! = off the law): 1e9: #3 -0.03 #4 +0.03 #5 -0.07; 1e10: #3 +0.04 #8 -0.21!; 1e11: #2 -0.04 #10 -0.04 #11 -0.04; 3e11: #0 +0.03 #6 -0.08 #9 +0.13!.
- **z200w7**, canonical (k 200, sb 200, graze 0.2, wb 700). Clusters, C at 50 100 200 300 500 kpc: 0.25: +2.6 +2.7 +2.2 +2.0 +1.5; 0.4: +1.2 -0.0 +0.7 +1.0 +1.1. Galaxies, worst miss in dex (! = off the law): 3e11: #0 +0.03 #6 +0.58! #9 +0.13!.

The same law with sizes of 100, 150 and 200 cm^2/g at five histories, k 100, a fifth of the motion:

- **size 100**, canonical. Clusters, C at 50 100 200 300 500 kpc: 0.25: +4.3 +4.1 +2.8 +2.1 +1.3; 0.33: +3.0 +2.0 +1.5 +1.4 +1.0; 0.4: +1.1 +0.1 +0.6 +0.9 +0.8; 0.5: -0.4 -1.6 -0.4 +0.1 +0.4; 0.6: -2.0 -2.9 -1.3 -0.5 +0.1. 
- **size 100**, alt. Clusters, C at 50 100 200 300 500 kpc: 0.25: +3.0 +2.8 +2.1 +1.8 +1.2; 0.33: +2.1 +1.3 +1.4 +1.4 +1.1; 0.4: +1.4 +0.2 +0.6 +0.9 +0.9; 0.5: -0.6 -1.6 -0.4 +0.2 +0.4; 0.6: -2.1 -2.9 -1.3 -0.5 +0.1. 
- **size 150**, canonical. Clusters, C at 50 100 200 300 500 kpc: 0.25: +4.2 +3.5 +2.4 +2.0 +1.4; 0.33: +2.3 +1.7 +1.5 +1.5 +1.2; 0.4: +1.0 -0.1 +0.7 +1.0 +1.0; 0.5: -0.4 -1.4 -0.4 +0.2 +0.6; 0.6: -2.1 -2.9 -1.2 -0.4 +0.2. 
- **size 150**, alt. Clusters, C at 50 100 200 300 500 kpc: 0.25: +3.0 +2.8 +2.2 +1.9 +1.4; 0.33: +2.2 +1.3 +1.2 +1.3 +1.2; 0.4: +1.4 +0.2 +0.6 +0.9 +1.0; 0.5: -0.4 -1.5 -0.3 +0.3 +0.6; 0.6: -2.2 -3.0 -1.3 -0.5 +0.2. 
- **size 200**, canonical. Clusters, C at 50 100 200 300 500 kpc: 0.25: +3.6 +3.3 +2.3 +2.0 +1.5; 0.33: +1.8 +1.2 +1.3 +1.4 +1.3; 0.4: +1.0 -0.1 +0.8 +1.1 +1.0. 
- **size 200**, alt. Clusters, C at 50 100 200 300 500 kpc: 0.25: +3.3 +2.7 +2.1 +1.9 +1.5; 0.33: +2.1 +1.3 +1.2 +1.4 +1.3. 

**Read:** the kick is what makes clusters hang on their growth. Late growers break their charge deep inside the push and are blown empty.

## Without a kick: the energy of the push stays inside the charge as warmth

A breaking comes with the odds of any meeting, k / q; q is the share of the motion that a slow meeting takes. B had a breaking size of its own, 150 cm^2/g. F: the two fly on after a breaking.

- **A**, canonical (k 100, q 0.2, w_b 800). Clusters, C at 50 100 200 300 500 kpc: 0.25: +0.4 +1.1 +1.4 +1.6 +1.1; 0.4: +0.9 +0.5 +1.1 +1.2 +0.8; 0.6: -1.1 -2.0 -0.7 -0.3 +0.0. Groups: 0.25: -0.18 to +0.18; 0.4: -0.16 to -0.05; 0.6: -0.13 to -0.01. Galaxies, worst miss in dex (! = off the law): 3e11: #0 +0.03 #3 -0.02 #6 +0.08 #7 +0.09 #9 +0.08 #11 -0.07; 6e11: #0 +0.03 #3 -0.03 #9 +0.52!.
- **A**, alt (k 100, q 0.2, w_b 800). Clusters, C at 50 100 200 300 500 kpc: 0.25: +1.7 +2.0 +2.1 +1.9 +1.2; 0.4: +1.5 +0.5 +1.0 +1.1 +0.8; 0.6: -1.2 -1.9 -0.7 -0.3 +0.0. Groups: 0.25: -0.14 to -0.01; 0.4: -0.13 to -0.00; 0.6: -0.13 to +0.04. Galaxies, worst miss in dex (! = off the law): 3e11: #0 -0.04 #3 -0.02 #6 +0.10! #7 +0.19! #9 +0.09 #11 +0.07.
- **B**, canonical (k 100, q 0.2, sb 150, w_b 800). Clusters, C at 50 100 200 300 500 kpc: 0.25: +0.5 +0.7 +1.0 +1.3 +1.3; 0.4: +0.6 -0.6 +0.5 +0.9 +1.0; 0.6: -2.1 -2.9 -1.2 -0.4 +0.2. Galaxies, worst miss in dex (! = off the law): 3e11: #6 +0.07 #9 +0.09.
- **C**, canonical (k 200, q 0, w_b 800). Clusters, C at 50 100 200 300 500 kpc: 0.25: -0.7 -0.6 -0.4 -0.2 +0.1; 0.4: +0.1 -0.2 +0.4 +0.6 +0.6; 0.6: -0.8 -1.4 -0.8 -0.5 -0.1. Groups: 0.25: -0.02 to +0.38; 0.4: -0.26 to +0.27; 0.6: -0.15 to +0.10. Galaxies, worst miss in dex (! = off the law): 3e11: #6 +0.07 #9 +0.07.
- **C**, alt (k 200, q 0, w_b 800). Groups: 0.25: -0.19 to +0.26; 0.4: -0.21 to +0.14; 0.6: -0.15 to -0.06. 
- **Aw9**, canonical (k 100, q 0.2, w_b 900). Clusters, C at 50 100 200 300 500 kpc: 0.25: +0.4 +0.9 +0.9 +1.0 +0.8. Groups: 0.25: -0.03 to +0.41. 
- **Aw9**, alt (k 100, q 0.2, w_b 900). Clusters, C at 50 100 200 300 500 kpc: 0.25: +1.0 +1.6 +1.6 +1.5 +1.0. Groups: 0.25: -0.22 to +0.22. 
- **N**, canonical (k 50, q 0.1, w_b 900). Clusters, C at 50 100 200 300 500 kpc: 0.25: +1.8 +2.1 +1.6 +1.5 +0.9; 0.6: -1.1 -1.8 -0.7 -0.2 +0.0. Groups: 0.25: -0.19 to +0.32; 0.6: -0.14 to -0.08. 
- **N**, alt (k 50, q 0.1, w_b 900). Clusters, C at 50 100 200 300 500 kpc: 0.25: +1.9 +2.5 +2.3 +2.0 +1.2; 0.6: -1.3 -2.0 -0.7 -0.2 +0.0. Groups: 0.25: -0.17 to +0.19; 0.6: -0.14 to +0.02. 
- **Z**, canonical (k 75, q 0.15, w_b 900, bounce 0). Clusters, C at 50 100 200 300 500 kpc: 0.25: +0.8 +1.9 +0.1 +0.9 +1.7; 0.33: +0.4 +0.0 +0.7 +1.4 +1.8; 0.4: -0.5 -0.9 +0.6 +0.9 +1.4; 0.5: -1.6 -1.7 -0.3 +0.5 +1.0; 0.6: -3.2 -2.9 -0.9 -0.2 +0.5. Groups: 0.25: -0.07 to +0.38; 0.4: -0.20 to +0.26; 0.6: -0.13 to -0.03. Galaxies, worst miss in dex (! = off the law): 1e9: #3 +0.04 #4 +0.04 #5 +0.04; 1e10: #3 +0.03 #8 +0.03; 1e11: #2 +0.03 #10 +0.09 #11 +0.07; 3e11: #6 +0.09 #7 +0.09 #8 +0.08 #9 +0.09 #10 +0.10 #11 -0.06.
- **Z**, alt (k 75, q 0.15, w_b 900, bounce 0). Clusters, C at 50 100 200 300 500 kpc: 0.25: +0.9 +2.4 +1.1 +1.8 +1.9; 0.33: +0.7 +0.1 +1.1 +1.5 +1.6; 0.4: -0.1 -0.4 +0.6 +1.1 +1.3; 0.5: -1.9 -1.7 -0.4 +0.4 +0.8; 0.6: -3.5 -3.2 -1.4 -0.6 +0.3. Groups: 0.25: -0.18 to +0.21; 0.4: -0.15 to -0.00; 0.6: -0.14 to -0.03. Galaxies, worst miss in dex (! = off the law): 1e9: #3 +0.03 #4 +0.04 #5 +0.04; 1e10: #3 +0.03 #8 +0.04; 1e11: #2 +0.04 #10 +0.04 #11 +0.04; 3e11: #6 +0.07 #7 +0.07 #8 +0.08 #9 +0.10 #10 +0.11! #11 +0.08.

GWP14; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled
