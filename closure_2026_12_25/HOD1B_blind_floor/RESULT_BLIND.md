# HOD1B: a second, blind program for meetings that cost nothing below a floor

2026-12-25. Written from BRIEF.md and the earlier blind program FDS1B only. The first program (HOD1), HOD2, their data (except the four halo shell files the brief names), the git log and the memory notes were not opened. One leak to declare: the session that wrote this was handed a short automatic list of recent commit titles and one-line notes; they gave outcomes of HOD2 (a different test) and the names of its follow-ups, and no number or word of HOD1. The index of the memory notes was handed over in the same automatic way; it says nothing of HOD1 or HOD2, and no note was opened. Nothing here was chosen from them.

Numbers and checks only; the Milky Way fit is for whoever holds both programs. Alt only (a0 1.1312e-10 m/s^2). kappa = 1/2 and 5.41 FITTED; C, K, q, w_b by hand.

## The program

[hod1b.c](hod1b.c) is fds1b.c with one rule added: two calm bits that touch with a relative speed below w_c = C y / w_b pass without loss. [fit.py](fit.py) is the earlier reading, unchanged; [table.py](table.py) prints the tables here. Grid 120 x 93, step 0.0005 billion years, 60,000 bits at supply 20 and 90,000 at supply 60, from 3 to 13.79 billion years.

Two readings of the brief were needed:

1. **Sign.** The push drives calm charge outward, so its potential is higher inside than at the edge. The brief's formula (edge minus place) would then be negative inside, against its own words "positive inside". I took the size: y = potential at the place minus potential at the edge.
2. **Outer edge.** Taken as the outermost radius where the round field of the calm charge still reaches the push's threshold; y = 0 beyond it. Putting the edge at the far end of the table (6,000 kpc) instead moves the share by 0.009 (below).

## The four runs, last 1 billion years (12.79 to 13.79)

| supply | growth | share s | strength a | chi-square of the fit | spread of s over 0.05-billion-year bins | V 8.122 | V 20 | V 50 km/s |
|---|---|---|---|---|---|---|---|---|
| 20 | 1 | **0.852** | **1.000** | 2.5 | 0.022 | 207.3 | 191.8 | 175.1 |
| 60 | 1 | **0.722** | **1.005** | 7.3 | 0.027 | 207.9 | 190.5 | 169.4 |
| 20 | 0.5 | **0.767** | **1.003** | 4.8 | 0.016 | 207.6 | 191.0 | 175.3 |
| 60 | 0.5 | **0.629** | **0.992** | 7.8 | 0.031 | 207.5 | 188.6 | 172.4 |

Chi-square is over 14 places with 2 free numbers. The flat reference speeds are 207.1 / 192.8 / 181.6.

**The 14 cold pulls, 1e-11 m/s^2.** First 11: up-and-down pull at 1.1 kpc height, R = 4.4 to 9.4 kpc in steps of 0.5. Last three: inward pull in the plane at 8.122, 20, 50 kpc.

| run | 4.4 | 4.9 | 5.4 | 5.9 | 6.4 | 6.9 | 7.4 | 7.9 | 8.4 | 8.9 | 9.4 | 8.122 | 20 | 50 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 20, 1 | 4.803 | 4.411 | 4.055 | 3.721 | 3.417 | 3.147 | 2.882 | 2.618 | 2.403 | 2.189 | 1.980 | 6.619 | 3.888 | 1.659 |
| 60, 1 | 4.670 | 4.255 | 3.881 | 3.517 | 3.166 | 2.869 | 2.607 | 2.356 | 2.123 | 1.898 | 1.701 | 6.715 | 3.808 | 1.530 |
| 20, 0.5 | 4.711 | 4.313 | 3.939 | 3.574 | 3.256 | 2.974 | 2.697 | 2.437 | 2.206 | 1.992 | 1.819 | 6.666 | 3.838 | 1.661 |
| 60, 0.5 | 4.444 | 4.009 | 3.592 | 3.229 | 2.909 | 2.616 | 2.354 | 2.120 | 1.901 | 1.713 | 1.536 | 6.650 | 3.688 | 1.596 |

The same over the flat reference:

| run | 4.4 | 4.9 | 5.4 | 5.9 | 6.4 | 6.9 | 7.4 | 7.9 | 8.4 | 8.9 | 9.4 | 8.122 | 20 | 50 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 20, 1 | 0.976 | 0.966 | 0.955 | 0.943 | 0.931 | 0.922 | 0.909 | 0.889 | 0.878 | 0.861 | 0.838 | 1.005 | 0.985 | 0.918 |
| 60, 1 | 0.949 | 0.932 | 0.914 | 0.891 | 0.863 | 0.841 | 0.822 | 0.800 | 0.776 | 0.746 | 0.719 | 1.019 | 0.965 | 0.847 |
| 20, 0.5 | 0.958 | 0.945 | 0.928 | 0.905 | 0.887 | 0.871 | 0.851 | 0.827 | 0.806 | 0.783 | 0.770 | 1.012 | 0.972 | 0.919 |
| 60, 0.5 | 0.903 | 0.878 | 0.846 | 0.818 | 0.792 | 0.767 | 0.742 | 0.720 | 0.695 | 0.674 | 0.650 | 1.009 | 0.934 | 0.883 |

**Share through time** (mean over the 0.1 billion years before 5, 7, 9; then over one billion years):

| run | 5 | 7 | 9 | 10.79 to 11.79 | 11.79 to 12.79 | 12.79 to 13.79 |
|---|---|---|---|---|---|---|
| 20, 1 | 0.782 | 0.829 | 0.820 | 0.839 | 0.845 | 0.852 |
| 60, 1 | 0.612 | 0.694 | 0.754 | 0.725 | 0.694 | 0.722 |
| 20, 0.5 | 0.637 | 0.698 | 0.757 | 0.752 | 0.757 | 0.767 |
| 60, 0.5 | 0.495 | 0.560 | 0.611 | 0.618 | 0.611 | 0.629 |

**State today:**

| run | push's edge, kpc | floor in the plane at 8.122 / 20 / 50 kpc, km/s | random speed up and down / in and out near 8 kpc, km/s | touches that cost / that passed |
|---|---|---|---|---|
| 20, 1 | 108 | 199 / 119 / 51 | 16.4 / 15.7 | 3.6e5 / 6.4e6 |
| 60, 1 | 185 | 233 / 155 / 92 | 23.8 / 22.1 | 4.6e5 / 2.9e6 |
| 20, 0.5 | 119 | 204 / 125 / 59 | 20.4 / 20.0 | 4.7e5 / 6.3e6 |
| 60, 0.5 | 202 | 243 / 167 / 104 | 30.1 / 27.7 | 5.4e5 / 3.0e6 |

No pair met faster than 900 km/s; every bit stayed calm.

## Known answers

| check | result | word |
|---|---|---|
| 1. C = 0 against the earlier program, same build, 3.0 to 3.3 billion years | final state of every bit identical, byte for byte | PASS |
| 1. C = 0, whole run, against the earlier program's stored alt run | s 1.001, a 0.999 against 1.001, 0.999; speeds 207.2 / 192.8 / 179.4 against 207.1 / 192.8 / 179.2 | PASS |
| 2. uniform gas, floor by hand at 0 to 4 times the one-way spread, line 3 per cent | loss per time over the textbook's: 0.990 to 0.993 in a grid cell, 0.991 to 1.000 in a round shell | PASS |
| 3. floor above every speed against no meetings, 3.0 to 3.3 billion years, meetings given their own random numbers | final state identical, byte for byte | PASS |
| 3. same, whole run, against the earlier program's stored alt run without meetings | s 0.621, a 0.959 against 0.624, 0.964 | PASS |
| 4. half the step, on all four runs (lines 0.05 and 0.02) | s moves by at most 0.018, a by at most 0.009 | PASS |

In check 2 about 0.7 per cent of the shortfall is expected: the gas cools a little within each test step. The shares were:

| floor over spread | 0.5 | 1 | 1.5 | 2 | 3 | 4 |
|---|---|---|---|---|---|---|
| asked | 0.9997 | 0.992 | 0.952 | 0.849 | 0.480 | 0.156 |
| grid cell | 0.993 | 0.985 | 0.944 | 0.842 | 0.476 | 0.155 |
| round shell | 0.992 | 0.984 | 0.944 | 0.842 | 0.477 | 0.156 |

Two more, not asked for. The depth y agrees with the push summed along the way out to the edge to within 180 (km/s)^2 in the four runs' last states, about 0.2 per cent at 8 kpc. The flat state laid down at rest with the floor on stays put for 1 billion years (s 1.000, a 1.000; half the step 0.999, 1.000); its energy books close to 5e9 (half the step 2.5e9) against 7.9e11 lost in meetings.

## How far the answer moves (s / a)

| change | 20, 1 | 60, 1 | 20, 0.5 | 60, 0.5 |
|---|---|---|---|---|
| as run | 0.852 / 1.000 | 0.722 / 1.005 | 0.767 / 1.003 | 0.629 / 0.992 |
| half the step | 0.834 / 1.002 | 0.728 / 0.996 | 0.773 / 1.005 | 0.645 / 0.994 |
| other random numbers | 0.850 / 1.003 | 0.717 / 0.998 | 0.768 / 1.001 | 0.647 / 0.990 |
| twice the bits | 0.834 / 1.005 | not run | not run | not run |
| cells two thirds as wide | 0.860 / 1.001 | not run | not run | not run |
| push's edge at the far end of the table | 0.861 / 1.003 | not run | not run | not run |
| no floor (C = 0), same shells | 1.001 / 1.000 | not run | not run | not run |

The largest move in s from any change of step, bits, random numbers, cells or edge is 0.018.

## What is uncertain or was hard

1. The two readings above (sign and edge). The sign could not be settled from the brief's formula alone, only from its words.
2. With the floor the 14 pulls are not described exactly by the two shapes (chi-square 2.5 to 7.8, against 0.0 without a floor). The pull at 9.4 kpc is further below the flat one than at 4.4 kpc. The pulls carry more than s and a do.
3. Finer cells, more bits and the other edge were tried on one run only (supply 20, growth 1). The supply 60 runs, with about 235 bits in the ring near 8 kpc, have no such check.
4. Supply 60 is still wandering: its share over successive billion years moves by about 0.03 (growth 1).
5. As in FDS1B: only the shells inside 1.15 x supply x the ordinary mass are followed, and all have turned round by about 11 billion years; everything is even round the axis and mirrored in the plane; a bit is a heavy ring.
6. The byte-for-byte checks cover the first 0.3 billion years; over the whole time the comparison is with stored runs from a different build, so only the averages can agree.

Data (not committed): _external_data/hod1b/. Build: clang -O3 -ffast-math -mcpu=native -o hod1b hod1b.c -framework Accelerate.

Termination line: HOD1B; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
