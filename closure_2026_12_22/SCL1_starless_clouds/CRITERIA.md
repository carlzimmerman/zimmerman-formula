# SCL1: hydrogen clouds without stars against the law (rules written before the published values are looked up)

**Why.** A cloud with no stars has nothing to guess: its ordinary matter is its hydrogen plus helium. The law then predicts its speed with no star mass and no free number. Our record has never tested one. It also bears on an open problem of ours: faint, gas-rich galaxies turn about half as fast as the law says (about -0.3 dex in speed, lanes HIW1, HRC1, ZUD1). If that came from faintness, clouds without any stars should show it at least as strongly.

**What is known beforehand (not blind).** The idea came from starless-cloud lists on Skydex. While reading those lists the ratio "line width / largest width the law allows" was worked out by hand for their 23 clouds, and rough values for the two best-known published clouds (FAST J0139+4328 and Cloud-9 near M94) were estimated from memory; both looked close to the law. The other published clouds had not been looked at. The Skydex clouds are therefore reported as a look, never as a test.

**Which clouds count (all five needed).**
1. Published in a paper; hydrogen mapped by an interferometer with at least two beams across, or confirmed by two telescopes with a measured line width.
2. No star counterpart, or gas (1.33 x hydrogen) is at least 90 per cent of the ordinary matter, taking the authors' upper limit on the stars.
3. The distance does not come from the speed-mass relation itself.
4. The authors give a rotation speed with a tilt, or a line width for a cloud that does not turn.
5. The authors do not favour a tidal stream, bridge or debris, and do not say the cloud is out of balance.
Every cloud looked at is listed, with the rule that removed it if it was removed.

**What the law says** (form B on one body: g = g_N (1/2 + sqrt(1/4 + a0/g_N)); canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2, never pooled; no external field effect).
- Turning cloud: speed at the last measured radius R from g_N = G M / R^2 with M = 1.33 M_HI (or the authors' gas mass), V = sqrt(g R). The authors' own correction for gas pressure is used where they give one; otherwise V^2 = V_rot^2 + 2 x (dispersion)^2 is the reported bracket.
- Cloud held up by random motion: one-dimensional dispersion = (4 G M a0 / 81)^(1/4), the exact result for a self-gravitating body deep below a0 (the correction to the simple law is computed and reported when g_N > 0.01 a0). Observed: line width at half height / 2.355.

**Score.** D = log10(measured / predicted) for each cloud, with errors from speed or width, tilt, hydrogen flux and distance (speed prediction goes as mass to the power 1/4). A mean is taken with the usual fitted extra scatter. Words, one per footing:

| word | rule |
|---|---|
| ON THE LAW | at least 4 clouds, mean D within 2 standard errors of zero and smaller than 0.10 dex |
| BELOW THE LAW | mean D below -0.10 dex by more than 3 standard errors from zero |
| ABOVE THE LAW | mean D above +0.10 dex by more than 3 standard errors from zero |
| TOO FEW | fewer than 4 clouds pass the five rules |
| NOT DECIDED | everything else |

FRAGILE is added if leaving out any one cloud changes the word. Newton with the gas alone is computed for the same clouds as the comparison. A cold halo of free mass can fit any speed, so this cannot separate the law from ordinary halos; it can only fail the law, or show whether gas alone feeds it in full.

**Checks.** A known answer (a made-up cloud put through the same code returns D = 0), one deliberate error (gas mass times 10) that must change the result by +-0.25 dex, and a second calculation of every prediction by separate code.

Information only: adopts nothing, moves no gate word; kappa = 1/2, 5.41 and L* FITTED.
