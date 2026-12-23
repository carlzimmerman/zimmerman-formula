# VAC1 review A: REL, SBV, HOT

2026-12-22. **REL, SBV, HOT: each UPHELD WITH CORRECTIONS.**
No repair gives a kappa inside the window without a free number and passes section 4. Information only; kappa = 1/2, 5.41 and L* stay FITTED; footings never pooled.

Numbers: `revA.py`, `revA.out`; the control exits 1. Brake, balance and critical fermion values were redone by hand and agree, but after reading the RESULT pages: not blind, and not in the order the brief asked. Lean was read, not compiled again.

## REL

**Is c H = q a0 the only way to stop?** No real limit: if only vacuum is left, V = 3 q^2 just renames V, whatever sets the stop. With matter left, kappa is higher. Other triggers:

| trigger | outcome |
|---|---|
| the law's own field energy at g = a0 | V = 0.39, kappa 8.1 / 6.7: MISS |
| average pull of structure | about 0.013 a0 today: a trigger at a0 is not reached; a lower one is a free number |
| the sector's own temperature | q scales with that temperature: TRADE |
| time average, or a set age | swing starts at q = 2/3 (T5b): MISS; age brings in 1 + w: TRADE |

**The brake.** q = 2/n is right for power n. The first power has a reason: volume goes with the clock rate. 1/2 needs n = 0.345.

Corrections:
1. "Every sharp stop comes far too late" should read "every sharp stop **tried**".
2. "Smooth brake: w > -0.83, excluded" holds for n = 1 only. In general 1 + w is at least n^2/6: n = 1/3 gives w = -0.98, but has no support.

## SBV

**Must the vacuum carry the medium's heat pressure one for one?** Only if the medium is the sole thing with pressure and shares the balance.
- Several sectors: kappa^2 = 4 pi f, f = the medium's share. 1/2 needs f = 1/(16 pi) = 0.020: **TRADE**, not MISS.
- A medium outside the balance: nothing fixes kappa.
- For every f the total pressure is zero, so the expansion does not speed up. **Balance therefore fails on wall 8 whatever kappa is.** Put this reason first.

Corrections, by weight:
1. **The last sentence is too strong.** "What cancels it drives the medium to balance" is true of Volovik's vacuum, not of everything. Sequestering (https://arxiv.org/abs/1309.6562) removes a constant and leaves a quarter of the historic average of the trace (abstract and search summaries only). My repair with it: the leftover is -(energy - 3 x pressure)/4, never positive for an ordinary medium. It fails too.
2. **The closed static space is TRADE, not MISS.** The source's Eq. 7.5 is rho_vac = rho_m (1 + 3w)/2. Then kappa^2 = 8 pi w/(1 + 3w), from 0 to 2.51. SBV's 1.90 to 2.51 assumes pieces without a conserved number. w = 0.0103 gives 1/2. Our space is not static.
3. **"A substance with a rest frame: no" was shown for fluids with power-law forces.** The general bound gives only w >= -0.90 at a stretch of 1.63. A rigid medium can be stable and causal at w = -0.95 (shear modulus 0.036 to 0.073 of its energy). That modulus is free: TRADE.
4. Say that Eq. 38 to 40 switch gravity off, and that Lean's `balance` assumes its claim.

## HOT

**Can star masses rescue the law?** (Same misses found: +0.026, +0.015 dex.)
- "25 to 38 per cent" is the best fit. To **meet the frozen line**, both laws at the same stars, 23 per cent (canonical) and **10 per cent (alt)** are enough. SHO15 allows 20 per cent as a common error. So the alt FAIL is very fragile in the plain miss. The likelihood still prefers form B by 73 and 21 with stars free.
- WMS1, RGS1 and RDS1 do not help: they are about double stars and disc shapes. In SHO15's gas-ruled galaxies HOT is as good as B, or better (0.148 against 0.148; 0.146 against 0.156).
- **The Milky Way is the test the page left out.** OMW1's counted star mass is good to 10.5 per cent. Inside 11 kpc HOT needs 1.30 / 1.21 times that mass (2.9 / 2.0 errors), from all rings 1.45 / 1.32 (4.3 / 3.1). Form B needs 0.95 / 0.88 and 1.05 / 0.96. Heavier stars do not look like a rescue. Post hoc, no errors on the speeds: a lean, not a verdict.

**"Absorbing cancels making" for a held source.** Right. With a steady source and a linear field the state drops out.

**A natural quantum with rate g/c: yes, there is one.** Lifting any mass by its own Compton length costs hbar g/c. My repair: hopping on that ladder with a capped downhill rate drifts exactly as 1 - exp(-2 pi g/(c H)), the law of HOT. It fails:
- spacing and cap are put in by hand;
- L1 stays failed;
- at g = a0 the step is 0.17 of the horizon's width, so it is blurred wherever the law matters.

**Second repair:** a free weight r of the reverse process. None of eight values from 0 to 1 meets the line at the table's stars; best +0.0055 (r = 0.75, kappa 0.81) and +0.0068 (r = 0.5, kappa 0.69).

Corrections:
1. Give 23 / 10 per cent as the need for the line.
2. "Nothing found makes g/c the rate" becomes "the Compton step has that rate, but is blurred and needs a lattice".
3. MISS does not fit section 3: kappa is inside the window. Better: "fails L1; no word fits; not CONDITIONAL".
4. Part 2: "full curvature acts earlier" is the wrong way round for a falling H. The change comes **later**.

REL and HOT part 2 are lists, not proofs.

About 20 kappa values tried; those in the window needed a free number, or are HOT's old 0.461.
