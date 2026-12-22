# RLH2: does the measured profile of J1351+0039 fit the law's wide cloud or a halo's compact one? (rules written before the figure is opened)

**Why.** RLH1 used one point of the VLA map of the starless cloud J1351+0039, the innermost ring. The law with the cloud's own gas predicts a wide, faint patch (true width about 2 kpc), a halo of the usual concentration a compact one (about 0.5 to 0.9 kpc). The rings further out test that directly. The paper (arXiv:2612.06403) is said to show ring averages for both telescopes in a figure. I have read the paper's text and tables, not that figure. RLH1's numbers are known to me: this lane is not blind to them.

**Data.** Every ring average with its error bar that the paper plots for the VLA and for FAST, read off the published figure twice at different zoom. If the paper prints them in a table, the table is used. If only the innermost VLA ring is shown, the lane is NOT EVALUABLE. Upper limits enter as value 0 with the plotted limit as so many sigma as the caption says. Line width 30.7 +- 2.7 km/s and distance 3.6 +- 0.7 Mpc as in RLH1. The FAST flux is left out if two or more FAST rings are used (same gas), otherwise it stays.

**Set-up.** That of `rlh1_repair.py`, which returns the authors' printed numbers: gas 1.16 times hotter than the printed table, halo mass ends at r200, background HM01, shielding fit A. The beam is round, 52.65 arcsec for the VLA and 2.9 arcmin for FAST.

**Known answer (K).** The authors' halo (7.49e9 Msun, 5.72) through this program must match the model curve they draw through their VLA points within 35 per cent at every plotted ring where the curve is above 1e18 per cm^2. If they draw none, the printed values (VLA ring 1.48e19, column 1e19 at 0.66 kpc, 1e18 at 1.5 kpc) serve. If K fails: no word.

**Models.** Law, canonical and alt, one number (central density). Halo A: mass free, concentration drawn to the cosmic relation (median 13, scatter 0.16 dex), so also one number net. Halo B: mass and concentration free. All with the distance fitted under its prior.

**Words, one per footing.**

| word | rule |
|---|---|
| FAVOURS THE LAW / CANNOT TELL / FAVOURS THE HALO | chi^2(law) minus chi^2(halo A), pull included: -4 or less / between / +4 or more |
| HOLDS / STRAINED / FAILS (law alone) | p at least 0.05 / between / below 0.003 |

FRAGILE is added if the first word changes with gas at the printed temperature, with background HM12 or FG09 (at the same factor 1.16), or with the second reading of the figure. Rings closer together than a beam share noise; the errors are taken as plotted and a run with every second ring is reported beside it. The comparison with halo B is reported, not judged.

**Guess before opening the figure.** CANNOT TELL 0.5, FAVOURS THE HALO 0.4, FAVOURS THE LAW 0.1. Reason: the area of the VLA patch above 3.5 sigma was on the small side for the law.

**MUTATE.** The same data with the VLA ring radii halved must move the first word or chi^2 difference towards the halo by at least 2.

What may be said: which picture this one map prefers. Never: halos ruled out, law confirmed or refuted by one cloud. The M51 test and P20 stay as in RLH1. Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
