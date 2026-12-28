# WCP1: can our own program turn raw WALLABY cubes into rotation curves that can be trusted?

Frozen on 27 December 2026, before any curve of ours from a real cube is set beside a published one. First step of a fresh test of the gas-share lag on the full WALLABY survey, on Carl's request. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L\* are FITTED.

**Why.** WLR1 found the full survey's maps public but not its curves. So the curves must be ours, and the program must first give back the pilot survey's published ones.

**Program** (`wcp1_fit.py`): one flat disc of rings 15 arcsec wide, fitted straight to the cube. It finds the galaxy itself; it uses no mask, tilt or curve of the survey's team.

**Tried on made-up galaxies only** (30 plain; 30 rough, with a bent outer disc, thick and lopsided gas and a slow beard the fit knows nothing of). Galaxies only three rings across failed badly (five of the 60 read far too slow or stopped at the centre). The rule below was set after seeing that.

**A curve may be used** if four rings or more are found, the last good ring is the fourth or later, and our tilt is 30 to 85 degrees. `wcp1_fake_four_rings.out` has what that leaves.

**The check:** every pilot galaxy whose raw cube is already on disk (from SWI3) and that has a published curve; of two releases, the later. Speeds are compared at the smaller of the two last radii.

**GIVES THE CURVES BACK** if, over the usable galaxies (15 or more):
- speed: middle miss within 0.02 dex, scatter (from the median miss) at most 0.05;
- speed before the tilt is taken out: middle within 0.015, scatter at most 0.04;
- at most 10 per cent off by more than 0.15 dex.

Else **DOES NOT**. Fewer than 15 usable: **TOO FEW**.

**Limits, known now.** The published curves are not the truth; their tilts carry errors of a few degrees. These galaxies were chosen by SWI3 for its own use and are not a fair draw. Agreement shows two programs agree on the same cubes, not that both are right. The published rotation speeds may be in the observed frame, ours are in the galaxy's own: up to 2 per cent, not corrected.

**What follows.** Only if the word is GIVES THE CURVES BACK are the full survey's cut-outs worth reading with this program as it is. The rules of the lag test itself get a page of their own, frozen before any new speed is seen. If it DOES NOT, the program may be mended, but then the check needs pilot cubes not used here.

Guess, written first: GIVES THE CURVES BACK 0.55, DOES NOT 0.35, TOO FEW 0.10.
