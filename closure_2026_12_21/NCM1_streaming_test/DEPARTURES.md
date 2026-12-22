# NCM1 departures from the frozen criteria (adecf58924), and mistakes

**Before any real star was read**
1. The first simulation run returned no numbers (empty rings in the drift estimate). Fixed.
2. The kick code had an extra "hides it" clause and used the larger of two errors. Both removed, so the code follows the frozen text; the larger error is printed for information and changes no word.

**After the first real run**
3. KA1: the frozen text quotes +15.24 for the giants (canonical). SUN1's file says +15.18; the text was wrong. The check now reads SUN1's files.
4. M2 failed for the Cepheids. Cause: the corrected speed took its forward part from a fit without slopes, and with two sky motions per star an azimuth trend in the outward speed leaks into it. Now both come from the same fit.
   T1 moved from +3.1 +- 4.7 to +2.9 +- 4.3 (2.6 to 2.9 sigma canonical, 1.2 to 1.4 alt). No word changed. T3 and T4 do not use it.
5. M2's plant was first scaled to raise the zone mean by 15 km/s, which needs an absurd 43 km/s for Cepheids spread over 180 degrees. It is now 15 km/s at the anticentre, with one and two arms.

**Weak points of the frozen design**
6. T4 uses giants out to 60 degrees, while the excess is measured within 30. The outer ones read twice as far above form B (+29 against +15 canonical), the Cepheids there do not, and those cells pull the knobs.
7. T4's rule asks each age whether an offset is needed, not whether that age describes the motions well. It is generous to hiding.
8. KA3 proved the kick fit with three knobs, the real fit has seven. The after-the-fact test E covers all seven.
9. sigma_H leaves out the excess's own error (3.4 km/s). With it T1 reads 2.3 / 1.1 sigma, same words.
10. Free waves use kappa / Omega = 1.41, as for a flat curve; form B's falling curve gives about 1.3. Slightly generous to hiding. The quarter period is 86 Myr on that curve, not the 73 quoted.
11. Near a pattern's resonance single bins of the simulated disc stay wrong by up to 17 km/s (10-13 kpc at 35 km/s/kpc), so T2 is less safe for fast patterns than the 12-18 kpc mean.

**After the fact**
12. My first reading blamed the 6 % limit on the giants' distances for the loophole. With 20 % the fit chooses the same 7 % and nothing changes, so that reading was wrong and is not claimed.

**Certificate**
13. The first version failed: rounded to hundredths, the oldest hiding ages (520 and 630 Myr) fall off the 2 sigma line they sit on. T4 is now in thousandths.
