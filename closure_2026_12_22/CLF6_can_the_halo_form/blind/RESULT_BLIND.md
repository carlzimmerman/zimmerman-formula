# CLF6 blind second program: M_b = 2e10, mu_0 = 6.3 and 10, both footings

Written from sections 3 to 5 and control 7 of the frozen criteria, and CLF3's definition of the term. The history mu = mu_0 (1+z)^1.5 is not in section 4; it was taken from the title of the lane's freezing commit. Information only.

## Answer
All four graded cells **MISS**, at every one of the eight radii. The pull is about half the law's (mean D -0.26 to -0.29). It is steady (swing 0.05 to 0.07), so the halo settles, but not on the law. Without a clock the same infall lands above the law (mean D +0.20 to +0.24). By mean |D|: **THE TERM DOES NOT HELP.**

The miss depends on two things put in by hand: the turning motion, and what is done after streams cross.

## Method
- Field: fixed grid of 360 points in ln r, 0.1 to 4000 kpc. The energy of the field is lowered directly (safeguarded Newton steps), started from the last step. No integration of the equation, no shooting.
- Shells: 800 x 5, put on the grid by linear sharing. Kick, straight-line drift in the orbit's plane, kick: the turning term is exact. Step 0.3 Myr or less.
- Edge of the law's halo: separate program (`edge.py`), decaying branch integrated inward and matched.
- Flux: u/(1+u) + 0.003 u, so the push stays finite near the limit (the cap).
- Starting profile: set with the run without a clock, so that the charge inside the second turnaround follows exp(-0.75 z). It does within about 10 per cent from z 7 to 0.2.

## The equation
Section 4's equation is right. Varying u^2/2 - J + eta - (charge) Xi gives (r^2 F)' = 4 pi G N r^2/a0 - r^2 mu eta_S, F = u/(1+u) - s, so S W = eta_S. With c = J'(u1) = u1^2/(1+u1): W = 1 for u < c, W = (u1 - u)(1 + u1)/u1 between c and u1, 0 above. At rest with W = 0: a0 u = g and r^2 F a0 = G q give g_N = g^2/(a0 + g). Checked by hand and by the static run.

Unclear in section 4, with my choice:
1. mu(z) is not stated.
2. The shell equation leaves out the push of the background's constant term. I put it in; leaving it out moves D by 0.014 at most.
3. "M_0" and "charge 59.5 M_b in all": taken as the same.
4. "Exponential body": taken as a disc's mass inside r, treated as a round body. A true round exponential body makes D lower by up to 0.12 at the inner radius.
5. j is given at each shell's own first turnaround, with the charge and ordinary matter then inside it.
6. The eight radii: even in log r.

## Checks
| check | result |
|---|---|
| law's halo as shells at rest, 3 Gyr, mu 6.3 / 10 | stays: worst D 0.015 / 0.007, swing 0.009 |
| energy, constant stiffness, fixed body, shells started at 4 times their radius with turning motion, 6 Gyr | drift 1.2e-3 with clock, 8e-5 without |
| energy, shells with no turning motion through the centre | 4e-3 with clock. Without a clock it **FAILS** (shells pass through r = 0). No graded run has such shells |
| point seed, flat universe, no clock | density slope -2.32 (10 to 60 kpc), -2.37 (5 to 60), -2.47 (3 to 30): near -2.25, steeper inside. A first try with too small a seed gave -2.6 (130 shells had fallen in) and was replaced |
| twice the shells, half the step | D moves by at most 0.006 (mu 6.3), 0.008 (mu 10) |
| 600 grid points, twice the shells | at most 0.006 |
| cap 0.001 / 0.01 in place of 0.003 | at most 0.027 / 0.019; mean D -0.283 / -0.253. No word changes, but this is the largest numerical error |
| field solves that failed | none |

## Graded runs
Edges: canonical 60.2 (mu 6.3) and 44.8 kpc (mu 10); alt 58.2 and 43.3 kpc.

| run | D at the eight radii (8.2 kpc to 0.9 edge) | mean abs D | largest swing | word |
|---|---|---|---|---|
| canonical 6.3 | -0.169 -0.208 -0.251 -0.289 -0.308 -0.310 -0.313 -0.286 | 0.267 | 0.053 | MISSES |
| canonical 6.3, no clock | +0.278 +0.259 +0.243 +0.230 +0.228 +0.225 +0.222 +0.212 | 0.237 | 0.105 | MISSES |
| canonical 10 | -0.233 -0.250 -0.278 -0.292 -0.300 -0.276 -0.273 -0.256 | 0.270 | 0.059 | MISSES |
| canonical 10, no clock | +0.278 +0.262 +0.247 +0.235 +0.229 +0.228 +0.225 +0.222 | 0.241 | 0.105 | MISSES |
| alt 6.3 | -0.163 -0.185 -0.220 -0.264 -0.297 -0.314 -0.318 -0.295 | 0.257 | 0.071 | MISSES |
| alt 6.3, no clock | +0.247 +0.227 +0.209 +0.195 +0.192 +0.188 +0.183 +0.175 | 0.202 | 0.105 | MISSES |
| alt 10 | -0.260 -0.276 -0.295 -0.302 -0.315 -0.298 -0.292 -0.271 | 0.289 | 0.061 | MISSES |
| alt 10, no clock | +0.247 +0.230 +0.214 +0.201 +0.193 +0.191 +0.188 +0.183 | 0.206 | 0.105 | MISSES |

## Rows (mean abs D / largest abs D / largest swing); every one MISSES
| row | canonical 6.3 | canonical 10 | alt 6.3 | alt 10 |
|---|---|---|---|---|
| j 0.02 for all | 0.080 / 0.148 / 0.086 | 0.045 / **0.069** / 0.176 | 0.124 / 0.193 / 0.054 | 0.078 / 0.105 / 0.209 |
| ordinary matter in place at z 2 | 0.165 / 0.268 / 0.031 | 0.205 / 0.240 / 0.073 | 0.176 / 0.298 / 0.045 | 0.208 / 0.269 / 0.056 |
| theta 0.5 (own edge) | 0.229 / 0.283 / 0.063 | 0.173 / 0.199 / 0.103 | 0.242 / 0.302 / 0.055 | 0.218 / 0.251 / 0.068 |

With j 0.02 the clock does help: mean 0.080 against 0.269 without it (canonical 6.3). At mu 10, canonical, the averaged pull is within 0.07 of the law everywhere and the cell misses only because it still swings. So "misses at every row" is true but narrow there.

Canonical 6.3, all shells with one j: 0.05 gives mean 0.135, 0.1 gives 0.160, 0.2 gives 0.297.

Other tries (canonical 6.3): charge 30 M_b mean 0.206; charge 10.54 M_b (exactly what the law's halo holds) 0.274; another starting profile 0.302; mu constant in time 0.684, all below the law.

## Hand argument
**1. Only ordinary matter holds the charge.** Where the stiffness is off, put X = G q/(r^2 a0). The clock's push minus the charge's own gravity is a0 X^2/(1 - X), always outward. So the force on a shell is a0 X^2/(1 - X) - G M_b/r^2: the charge as a whole pushes itself apart, and only M_b binds it. Any motion that needs holding takes from M_b's small pull.

**2. How much turning motion is allowed.** With streams of density near r^-2 the radial motion needs almost no holding, but turning motion needs v_t^2/r. Balance: a0 X^2/(1 - X) = (G M_b - r v_t^2)/r^2. Far out the pull goes as X, so D is about 0.5 log10(1 - r v_t^2/(G M_b)). D above -0.10 needs v_t^2 < 0.37 G M_b/r: 40 km/s at 20 kpc, 28 at 40 kpc, against a flat speed of 126. With j = f sqrt(G M r_ta), M about 8 M_b and r_ta about 3 r, this is f below about 0.12. The frozen mix has two of its five parts at or below 0.1.
Test on the end states: v_t^2 is 0.8 of G M_b/r in the main run, which predicts D near -0.34 (found -0.27); with j 0.02 it is 0.17, which predicts -0.04 (found -0.08). Right size and right order. At mu 10 the ratio is 1.0 and the simple form breaks down: radial streams from outside then help to hold the charge.

**3. Energy.** A shell of fixed charge inside has one resting radius r_e. Far out its depth there is (2/3) G M_b/r_e. Nothing in the equations removes energy, so a shell from rest at 150 kpc swings back to it. To rest at 20, 30, 40, 60 kpc it must lose 2470, 1420, 910, 430 (km/s)^2. For the whole body with charge 10.54 M_b: the run ends at -2350 (km/s)^2 per unit charge, the law's halo at rest has -4600, so about **2250 (km/s)^2** must go, about half its depth. The falling stiffness works the wrong way: with 59.5 M_b the run ends at -4300 against about -9900 to -10300 without a clock (from the j 0.02 and alt runs), so the clock puts energy in.

**4. Count.** The law's halo at rest holds 10.5 M_b of charge at mu 6.3 and 7.7 at mu 10 (alt 11.2 and 8.2). 59.5 M_b falls in. Not all of it can be at rest in the law's halo; the rest must stay in motion or outside.

Points 1 to 3 say it does not settle on the law with ordinary turning motion and no loss of energy. They do not forbid a time-averaged pull near the law for almost purely radial infall, and the j 0.02 row shows that.

## Is summing the streams fair?
It is **not the kindest continuation**, so section 4's sentence should be changed. Summing keeps all the infall energy. The opposite choice, merging crossing streams so that they share their radial speed, removes it. Tried once here, outside the frozen plan:
- charge 10.54 M_b, j 0.02, merging: **SETTLES** on the law, mean D 0.011, worst 0.041, swing 0.044, after losing 1400 (km/s)^2 per unit charge. That shows the law's halo attracts once energy can leave.
- charge 59.5 M_b, merging: misses badly (mean 0.45 with j 0.02, 0.43 with the mix). The charge piles up in a heavy layer near 100 to 170 kpc and leaves about 1 M_b inside. Point 4 at work, though the layer may depend on the grid.
- Merging without a clock collapses to a point and the run is meaningless; no comparison can be drawn.
Merging does not keep energy and nothing in the action supplies it. DOES NOT FORM therefore holds for summed streams only.

## Trusted least
1. The rule after crossing (above): it decides the answer when the charge is not in excess.
2. The turning motion: the frozen mix, not the clock, sets most of the miss.
3. The sharp outer edge of the infalling patch: no background charge outside, so the clock pushes its rim outward.
4. The choice of body and starting profile: D moves by up to 0.12 and 0.09. The other program may differ from this one by more than control 7's 0.05 for that reason alone.
5. The cap: up to 0.03 in D.
6. The swing in the j 0.02 rows at mu 10; the shell and step test was made at mu 6.3 only (D moved by 0.010 at most there).

An ordinary halo also gets within a similar distance of the law, from above. Nothing here is evidence for form B.

Files: `blind.c`, `edge.py`, `look.py`, `run.sh`, `jobs1.txt` to `jobs3.txt`, `edge.out`, `runs.out`. The seed check in `jobs1.txt` is the one replaced by `jobs3.txt`. Compile outside the repository with -O3 -ffast-math -fno-finite-math-only.
