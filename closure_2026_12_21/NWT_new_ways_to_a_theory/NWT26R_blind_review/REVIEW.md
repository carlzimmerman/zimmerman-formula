CONFIRMED WITH CORRECTIONS

# NWT26R: independent review of NWT26 (a law on baryons only whose reach shrinks into the past)

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical / alt, never pooled.
Blind step first (`BLIND_NOTES.md`, 477d3437bd, committed alone; the assignment had already told me the word and the 1.4). `nwt26.py` rerun on a copy: output and
pass table identical byte for byte, exit 0. Own code: `blind_check.py`, `pass_check.py`, `well_check.py`, `well_attack.py`, `mode_control.py`.

## The word

| question | canonical | alt |
|---|---|---|
| Word of the frozen criteria (stored 1.4 per cent, "as in NWT9R") | **FAILS AT discs** | **FAILS AT discs** |
| Word the evidence supports | **ESCAPES THE CLASH**, provisional: n = 6 (barely), 8, 10 | **ESCAPES THE CLASH**, provisional: n = 8, 10 |

**Report both, in this order:** "By its frozen criteria NWT26 FAILS AT discs. That word rests on a stored number for lambda's own growth, 1.4 per cent, which is about
twice too large. With the corrected 0.6 to 0.7 per cent, found after the result was known, the member meets all six lines for n = 8 and 10 on both footings (n = 6 on canonical
only)." The frozen word stays on the record; a corrected word needs a new frozen file, not an edit of this one.

**What has and has not been shown:** one action with two chosen numbers can reach 1 Mpc around isolated galaxies at z = 0.2 while linear growth, early gas and early
discs stay inside the lane's lines and no fast growing wave was found in still, round wells; it has not been shown to fit any lensing, group, cluster, stream or CMB
data, and with ordinary cold halos DCS1 already fails this reading (G11a and G13a on both footings, G10a on alt).

## Lambda's own growth (lambda 9.2e-4, per cent, z = 2 / today; no a0 enters)

| | k = 0.05 | k = 0.2 |
|---|---|---|
| **own: radiation, cold and baryons, horizon entry** | **0.64 / 0.71** | **0.56 / 0.63** |
| the same at fixed CMB wave amplitude | 0.62 / 0.69 | 0.53 / 0.60 |
| NWT26's simple version | 0.66 / 0.74 | same |
| stored | 1.4 | 1.4 |
| SHO30's set-up rerun, with its law floor W = 2e-3 | 1.65 / 1.79 | 1.99 / 2.07 |
| the same with the floor 100 times smaller | 0.77 / 0.81 | 0.78 / 0.75 |

The stored number has two faults. The larger one is not in NWT26: SHO30's run called "law off" keeps an extra pull of 0.2 per cent on **all** matter at all
times. The missing radiation is the smaller one.

## Pass table with the own value (window in xi; width = top over bottom, minus 1)

| n | canonical | width | alt | width |
|---|---|---|---|---|
| 4 | shut | | shut | |
| 6 | 1.45e4 to 1.58e4 | **10 per cent** | shut, by 5 per cent | |
| 8 | 6.8e3 to 1.29e4 | 90 | 7.1e3 to 1.17e4 | 66 |
| 10 | 3.6e3 to 1.05e4 | 190 | 3.8e3 to 9.5e3 | 150 |
| 12 | shut at discs, by 16 | | shut at discs, by 32 | |

With the stored 1.4 every n is shut; n = 10 misses by 8 / 18 per cent in xi. Two effects the lane left out do not change this: the cosmic eta mixing with K costs
0.03 to 0.07 points of growth for n = 6 to 10, and with K free the static tests keep their values (0.90 of full pull at the lens edge; discs at least 0.957).

## Deep wells: the danger does not materialise in this calculation

**Not a ghost.** With the shift eliminated the waves obey L = (6 + 4/Lam) etadot^2 - 2|grad eta|^2/W - m2 eta^2, Lam = lambda + n(n-1)/2 e eta0^2 > 0. The kinetic
term is always positive. What changes sign when lambda < n(n+1)/2 e eta0^2 is the mass term m2: a long-wave runaway, if the wave fits.

**It does not fit.** I solved the static profile with K free (the clock's own equation) and then the lowest wave for l = 0, 1, 2:

| well (xi at the lens edge) | flat test with K = 3H, over 1 | with its own K | K/3H at least | wrong-sign zone | lowest wave |
|---|---|---|---|---|---|
| cluster 1e14 baryons, z = 0, n = 10 | 0.43 / 0.48 | 0.35 / 0.38 | 0.97 / 0.97 | none | stable |
| the same, z = 1, n = 10 | 22 / 25 | 3.1 / 3.2 | 0.78 / 0.77 | 1.1 Mpc | **stable** |
| Milky Way 6e10, z = 0, smallest n (6 / 8) | 0.01 / 0.03 | same | 1.00 | none | stable |
| galaxy 6e10, z = 2.5, n = 10 | 7 / 8 | 1.9 / 2.1 | 0.85 / 0.84 | 0.011 / 0.012 Mpc | **stable** |
| group 1e13, z = 2.5, n = 10 | 67 / 83 | 4.4 / 4.7 | 0.71 / 0.70 | 0.13 Mpc | **stable** |
| smallest passing n (6 / 8): cluster, z = 1 | 1.7 / 7.3 | 0.99 / 2.1 | 0.88 / 0.81 | none / 0.8 Mpc | **stable** |
| smallest passing n (6 / 8): galaxy, z = 2.5 | 0.05 / 0.8 | 0.05 / 0.6 | 0.99 / 0.94 | none | stable |

- One static solution each time. The well pulls K down, which switches its own range term off; that keeps the wrong sign mild.
- It stays stable for 3e14 Msun of baryons at z = 1, lambda 1.3e-3, a well deepening at 5 H, no clock flow, and (canonical) xi up to 1000 times larger.
- The code can find growth: in an artificial uniform ball of 20 Mpc it returns the closed form to 1e-3, including modes growing at 14 to 20 H.
- **Limits:** round wells, matter held still, waves fast against H, no filter or key, linear. Non-linear collapse and moving members were not run.

**"K = 3H inside galaxies" no longer holds as quoted.** NWT9's 1.2 / 1.4 per cent is for lambda 8.1e-3. At the 9.2e-4 used here the same galaxy (300 km/s, law pull a0,
today) gives 10 / 13 per cent, and (K/K0)^10 then runs from 0.3 to 3. Deep wells lower K by 15 to 30 per cent. Where it matters for tests 1 to 4 it is small: 0.1 per cent at 1 Mpc from a
lens galaxy, 3 per cent in a disc at z = 2.5 (range term times 1.3 to 1.4, against a margin of 2.3 / 2.2). For fast cluster members (1000 km/s and more) the shift is 30 to 40 per cent and this
linear estimate stops being valid: open.

## Attacks, both ways

- **Fine-tuning.** Two new chosen numbers, xi and n, beside carried ones. n must lie between about 6 and 11.5, xi within a factor 1.7 to 2.9 at n = 8 and 10. That is narrow but
  not a coincidence at the per cent level, as the stored 1.4 made it look. No reason for the power is given.
- **The 10 per cent definition matters.** At 5 per cent only n = 10 stays, by 17 / 1 per cent. At 20 per cent n = 6 to 12 all open.
- **The lens redshift matters.** z = 0.1 widens; z = 0.3 leaves n = 8 (21 / 5 per cent) and 10 (65 / 42); **z = 0.4 shuts everything**. The effective redshift of the KiDS
  sample was not checked by the lane or by me.
- **The reach.** 0.75 Mpc opens n = 6 to 10 widely. A growth line of 1.5 per cent instead of 2 leaves n = 8 by 4 per cent (canonical only) and 10 by 49 / 31; a line of 1 per cent shuts everything.
- **Lambda.** 9.2e-4 is itself the least that lets 600 km/s galaxies at 0.01 a0 keep the law. By proportion, growth leaves room up to about 1.8e-3 at n = 10. Cluster members at 3000
  km/s want 8.1e-3, some 6 per cent of growth: they still lose the law.
- **Planets, preferred frame.** The new term's tide near the Sun is about 1e-35 s^-2 or less against 5.2e-27, and it shifts lambda by about 5 per cent at most. Harmless at this
  level; estimate only. Alt's carried planet row keeps its 1 per cent margin.
- **The bigger caveat stands.** The escape removes NWT9's clash with growth. It does nothing for DCS1's fails.

## Corrections

1. **RESULT.md:1** ("by a very small margin"). The small miss is n = 10 at growth (2.04 / 2.11 against 2). At discs n = 12 misses widely (0.69 / 0.68 against 0.90; a factor
   4 to 5 in xi). Say so in the title line.
2. **RESULT.md:47-49.** The match with "SHO30's figures" is a coincidence. SHO30's own equations at lambda 9.2e-4 give 1.65 / 1.79, not 1.37 / 1.44; about 0.9 of that is its law
   floor W = 2e-3 (`sho30.py`, `growth`, `law=False`). Without the floor they give 0.77 / 0.81, because the wave enters the horizon long after a = 1.6e-8. Name both causes.
3. **RESULT.md:45, 49.** Replace 0.66 / 0.74 by 0.64 / 0.71 (k = 0.05) and 0.56 / 0.63 (k = 0.2). The open powers do not change.
4. **RESULT.md:5.** "n = 6, 8, 10 (alt 8, 10)" is right, but give the widths: n = 6 rests on 10 per cent in xi.
5. **RESULT.md:55-56.** "The form is positive exactly when" holds for the form in dK and deta. The kinetic form of the waves is positive in every case. Call the loss a negative mass term, not a ghost.
6. **RESULT.md:58-61.** The numbers use K = 3H. With K free the flat test falls by a factor 4 to 8 in these two wells, and no growing wave fits. Replace "could end the member" by "computed in
   NWT26R for still, round wells: no growing wave; collapse and moving members open".
7. **CANDIDATES.md:13** ("The clock makes K = 3H(z) inside galaxies too (NWT9 section 6, rescue c)"). Carried from lambda 8.1e-3 to 9.2e-4 without rescaling: about nine times worse. The tests survive it.
8. **RESULT.md:71.** Add to "Not done": the redshift of the lens sample, which can close the window.
9. **Upstream, for whoever owns them:** SHO30 RESULT.md section 6 ("2 per cent at z = 2 allows 1.3e-3") and the 1.4 in NWT9 and NWT9R. By proportion the limit is about 2.9e-3 (z = 2, k = 0.05).

## Not checked

Lean read by its statements only, not recompiled; the MUTATE run not repeated. DCS1, SHO25 and SHO30's planet and preferred-frame rows not recomputed. No CMB peaks, no neutrino
streaming (treated as a fluid), no expanding-background wave run in wells, no matter response, non-linear collapse, moving members, filter or key in curved wells, streams, strong coupling or lensing data. No web-scale simulation. The KiDS lens redshift not looked up.
