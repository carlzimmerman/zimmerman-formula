# WCP2: does the mended curve program hold on 30 pilot galaxies it has never seen?

Frozen on 27 December 2026, before any of the 30 cubes was fetched. It follows [WCP1](../WCP1_wallaby_curve_program/RESULT.md), whose last ring ran away in one galaxy. Carl asked for the download and the mending. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L\* are FITTED.

**The cause found.** The gas of neighbouring rings, which share a beam, swung between much and none. A ring without gas has no measured speed, and the outermost ring took up what was left over.

**What changed** (`wcp2_fit.py`): the gas profile is held smooth (1 Msun/pc2 in second steps); the speed is held smoother past the third ring; a guard stops the curve, past half its reach, before a ring that falls 0.08 dex below what a pull with all its mass inside would leave, or that leaps by 0.06 dex. The guard looks at no mass, no gas share and no law, but it does cut curves that truly fall that fast.

**Built on:** 72 made-up galaxies (`wcp2_fake.out`; "torn" ones have badly bent outer discs) and ten galaxies WCP1 had used (`wcp2_old.out`). There the runaway galaxy went from +0.314 to -0.089 dex. Tilts under 45 degrees still read fast against the published curves.

**The 30** (`wcp2_list.csv`): drawn at random, seed 2712, from the 103 pilot galaxies that WCP1 did not use, with a published tilt of 30 to 85 degrees, five rings or more, a flag of 0 or 1, normal resolution and a cube below 5 MB. The size limit leaves out the very largest.

**A curve may be used** as in WCP1: four rings or more, last good ring the fourth or later, our tilt 30 to 85.

**The word is for our tilt of 45 or more:** HOLDS if the middle miss is within 0.02 dex, the plain root mean square is at most 0.07, the middle before the tilt is within 0.015, and at most one galaxy is off by more than 0.15. Else DOES NOT HOLD. Fewer than 12 galaxies: TOO FEW. The root mean square is used because WCP1's scatter was blind to outliers.

**Tilts of 30 to 45 degrees** are shown apart and get no word. Whatever they show, the lag test's main reading will use tilts from 45 up, and the rest only as a counted way.

**If it DOES NOT HOLD:** no further mending on these galaxies, and no call for the full survey's download with this program.

Guess: HOLDS 0.65, DOES NOT HOLD 0.30, TOO FEW 0.05.
