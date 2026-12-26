# NCZ1, blind second program: rules, written before any slope with neighbours taken out was worked out

2026-12-25. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled. Cold dark energy, never a particle.

## 1. What was read, what is known
- Of the lane only FROZEN_CRITERIA.md. No other file of the first program, none of its stores, no history.
- Earlier lanes: CGS1B (code, catalogues, report), the result pages of CGS1, LPG1, CAR1.
- **Known, so not blind:** CGS1B's slope before anything is taken out (-0.050 +- 0.016 by redraws, law -2.5 with its own reading line) and its drift with loneliness.
- Used for the tests below: places of companions and neighbours, speeds of neighbours, Simba, made-up speeds. No real companion speed went into any fit with neighbours in it.

## 2. Sample
CGS1B's: 10,299 companions, 30 to 300 kpc and within 1,000 km/s, round 6,811 of 27,920 hosts lone to 500 kpc. Neighbours: every galaxy with listed star mass above the host's ordinary mass less 0.5 dex, out to 3.2 Mpc and 3,000 km/s.

## 3. Main way: the neighbours get a part of their own
All companions stay. The chance of a companion's speed v at its place is

p(v) = [ (1 - F) own(v) + F flat + A M(v) ] / (1 + A Q)

- own and flat as in CGS1B: a cut Gaussian of width s0 x 10^(a_m + b x), and a flat floor with its own share F in each of 36 cells.
- M(v) = sum over neighbours of n(place) x Gaussian(v - neighbour's speed). Q is the same without v, inside the window. n is the number of the neighbour's companions per area there, over the number expected round the host at that place from the counts alone (fitted with distance out, ordinary mass, distance to us, gas share).
- Neighbour's halo: Moster's recipe from its star mass. Spread 1,083 (0.7 M / 10^15)^0.336 km/s, with 40 and 25 km/s added in quadrature. Companions follow an ordinary halo profile of concentration 4 out to 4 halo radii, their number as M^0.5. The last three numbers were set on Simba, where owners are known.
- **A is free, one for each third of gas share** (cuts -0.15 and +0.15), with a weak pull (1.5 in ln A) to 0.055, Simba's value by known owners. So the speeds themselves say how many neighbours' companions there are round gas-poor and round gas-rich hosts.

## 4. Check: twice as near
Distance in halo units = root of (place / R200)^2 + (speed / 3 spreads)^2. A companion stays only if the host is at least twice as near as any neighbour; then the old fit. The host's halo here is the one usual at its ordinary mass, whatever its gas.

## 5. From these to the page's numbers
- Reading lines from planted slopes in Simba (three sets of cuts): before, read = 0.812 x true - 0.0025; main way 0.823 x true - 0.0013; check 0.783 x true + 0.0031. The law (true +0.0057, CGS1B's forecast) should read **+0.0021 / +0.0034 / +0.0076**.
- **Step** = (slope after less the law's reading after) less (slope before less the law's reading before).
- **z** = (slope after less the law's reading) / root of (its error^2 + 0.013^2).
- Errors: 150 redraws of hosts, 150 of 40 Mpc cubes, all slopes from the same draw; the larger. The step's error also carries 0.002 (main) or 0.005 (check) for the lines.
- **Words as on the page, with the page's own 0.075:** MAKE IT if step > 2.5 errors and |z| <= 2. DO NOT if step < 0.0375 less 2 errors and |z| > 2. Else CANNOT TELL. The main way gives the word.

## 6. Rows, all counted for FRAGILE
Twenty readings: neighbours' radii x 0.75, x 1.25; their speeds x 0.7, x 1.5; smaller neighbours too (1 dex below); only heavier than the host; no listed mass counted as 10^10.2; step against turned neighbours (place and speed flipped, amplitudes free); hosts that lie in a zone (2 radii; 500 km/s or 3 spreads) out; lone to 300, 700 kpc; beyond 1.5, 4 arcmin; window 700 km/s; one floor share per ring; one weight per host; FASHI alone; amplitude held at Simba's 0.055; one amplitude for all hosts; the check of section 4.
Three ways of judging the main numbers: half of this program's own gap instead of half of 0.075; the page's reading lines; slope's error 12 per cent larger (what shuffled gas shares gave in CGS1B).
Rows use 60 redraws of each kind, and the law's reading from Simba with the same settings where that can be done. A galaxy inside 300 kpc and the window counts as a companion, never as a neighbour.

## 7. Tests passed or failed before the seal
**Simba** (neighbours own only 1.9 per cent of the companions there, other small halos 33 per cent): planted slopes move by less than 0.003 with the main way. It gives 0.47 of a neighbours' companion to the neighbours, 0.06 of a host's own, 0.14 of the others'. The check drops 89 / 12 / 48 per cent of the three.
**The amplitude read from speeds in Simba is 0.3 to 0.5, not 0.055.** The third part also takes galaxies that only stand near a neighbour and move with it. So the share it gives is an upper mark for true companions.

**Made-up speeds on the real places,** 24 skies each; words with each sky set to the slope on record:

| made-up world | before | main way | words, main way | check | words, check |
|---|---|---|---|---|---|
| halos by star mass, no neighbours' companions | -0.075 | -0.075 | DO NOT 24 | -0.074 | DO NOT 21, CANNOT 3 |
| the law, 4 per cent neighbours', alike for all | +0.006 | +0.008 | DO NOT 24 | +0.006 | DO NOT 22, CANNOT 2 |
| the law, slope -0.055 of another cause, 4 per cent | -0.053 | -0.050 | DO NOT 24 | -0.049 | DO NOT 16, CANNOT 8 |
| the law, 7.5 per cent, somewhat more round gas-poor | -0.010 | +0.000 | CANNOT 16, MAKE 4, DO NOT 4 | -0.003 | DO NOT 14, CANNOT 10 |
| the law, 9.4 per cent, much more round gas-poor | -0.042 | -0.011 | MAKE 24 | -0.021 | CANNOT 22, DO NOT 2 |
| the law, all near a neighbour round gas-poor, none round gas-rich (15.6 per cent) | -0.022 | +0.015 | MAKE 24 | -0.002 | CANNOT 20, DO NOT 3, MAKE 1 |

- The main way gets back about two thirds of what neighbours do in the 7.5 and 9.4 per cent worlds, and too much in the last one.
- **The check is weak.** It almost never says MAKE IT. Only its size and sign help.
- A world where neighbours make all of the slope needs about 9 per cent, nearly all round gas-poor hosts.

## 8. Changed while testing, all before the seal
1. Profile: first guess (number as M, out to 2.5 radii) fitted Simba's owners badly.
2. One amplitude for all hosts got back only a third of the effect when neighbours' companions are commoner round gas-poor hosts; one per gas third is now the main way, the single one is a row.
3. The check began as "nearest". It kept half of the neighbours' companions and had no power; now "twice as near".
4. The turned control first held the amplitudes. Turned neighbours then gave the same step as real ones, so it tested nothing. They are now free.

NCZ1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
