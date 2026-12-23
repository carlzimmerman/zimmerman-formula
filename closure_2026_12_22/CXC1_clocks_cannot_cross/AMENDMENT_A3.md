# CXC1 amendment A3: after a hostile review. A second measure, heavy galaxies, wider passages, and one assumption said aloud

2026-12-22, about 20:55 EST. Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled.

**Not blind.** All voting runs of n = 1, 1.5 and 0.5 had ended and read f = 0.95 to 1.05, 0.97 to 1.00 and 0.82 to 1.07. The review (in `review/`) had added its own runs with the lane's solver, all n = 1:
- a mass on each galaxy, R = 1.0, b = 300: 3e12 Msun gives f = 0.72, 1.3e13 Msun gives **f = 0.06**;
- wide passages: R = 1.0, b = 600: 0.65; R = 0.5, b = 1000: 0.53;
- one mass comparison: with 3e12 on the galaxies, at 819 kpc, 2.2e14 inside 150 kpc of the middle against 1.2e14 and 0.5e14 at the galaxies.
No other mass at a place was known for any run when this page was committed.

## 1. What the review found

A heavy central galaxy makes a small lens peak of its own. Then f reads "it went through", though nearly all the invisible mass sits in the middle. f alone looks only at where peaks are, not at how much mass is there. So f alone cannot carry the word.

## 2. The second measure: how much mass is at the galaxies, how much at the gas

For the Bullet the mean surface mass inside 100 kpc is published (Clowe et al. 2006, Table 2, as recorded in X32): at the main galaxy 0.36 +- 0.06, at the main gas 0.05 +- 0.06, at the small one's galaxy 0.20 +- 0.05, at its gas 0.02 +- 0.06. The differences are **+0.31 +- 0.085** and **+0.18 +- 0.078**.

For every run and every moment that f may use (galaxies 500 to 1,000 kpc apart, both gas offsets 100 kpc or more) the same two differences are taken from the total mass map (clock, gas, galaxy), smoothed by 50 kpc as for f. Only a shortfall counts: chi2 = sum over both halves of (max(0, measured - model) / error)^2.
The unit of the published numbers depends on the distance of the background galaxies. The record holds 1.83e9 Msun per square kpc; about 3.1e9 is the other end. Both are used and **the kinder one counts**.
Lines, two degrees of freedom: chi2 of 28.7 or more is SHUT (5 errors), below 11.8 is WINDOW (3 errors), else CANNOT TELL. For orientation: a clock with exactly as much mass at the galaxies as at the gas has 18.6.

## 3. The word

A clock has to meet both measures **at the same moment of the same run**. At each moment the harsher of the two words holds; over moments and runs the kindest counts.

Voting runs, n = 1: R = 0.5, 1.0, 1.5 Mpc; b = 300 and 0 kpc; each galaxy with 0, 3e12 and 1.3e13 Msun. Further b = 150 and b = 400 for R = 0.5 and 1.0 with 0 and 1.3e13. The Bullet's stars near each central galaxy are about 5e11 Msun, so 1.3e13 is generous.
The same for n = 0.5 and 1.5 with R = 0.5 and 1.0, b = 300 and 0, 0 and 1.3e13.

The page prints three words: the frozen one (f alone, galaxies without mass), f alone with heavy galaxies, and both measures together. **The third goes to the closing page.** It can never be harsher than the frozen word. The blind program is asked for the same; the milder of the two counts; if it is not in, the page says so.

**Control:** halos of bodies that pass through, n = 1, R = 0.5, b = 300 and 0, must read WINDOW in both measures at the same moment. If they do not, the word is NOT EVALUABLE.

## 4. Wide passages

"b = 300, the kindest offset" in the frozen page is wrong and is withdrawn. Wider passages are kinder. The published models of the Bullet have starting offsets of 0, 150 and 256 +- 35 kpc. b = 400 is four errors beyond the largest and votes. b = 600 and 1,000 are run with both measures and printed **without a vote**: glancing passages, in which this page claims nothing about the Bullet.

## 5. The assumption

The program keeps mass and momentum when the clock runs into itself, and drops heat. The clock's own equation asks for something else at a jump: that the field stays continuous. Both together allow no jump at all (to be proved in Lean for n = 1). So **after the first shock the clock's equation does not say what happens**; a rule has to be added. Gravity itself needs momentum to be kept, so that is the rule used here. The claim of this page is therefore about "a clock that keeps its mass and its momentum".
The other rule is tried in one dimension only (`review/slab1d.py`), and its mass at the galaxies is compared with that in the middle. No vote.

## 6. Smaller corrections

- "Seven halves with published errors": the Bullet's error 0.195 includes 0.15 that an earlier page of this repository put in for its own model. With the published part alone the mean is 0.089 +- 0.066; without the Bullet 0.200 +- 0.099. All lines are printed for both.
- Beside every smallest f the page prints the median and the share of time below the WINDOW line.
- The control of amendment A1 is printed by its letter and after departure D7.
- One slower start (0.8 times) is added as a check.

Termination line: CXC1 amendment A3; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
