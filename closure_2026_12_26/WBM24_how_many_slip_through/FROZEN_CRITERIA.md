# WBM24: how many tight companions slip through into the wide-pair lists? Counted on known ones. Rules, before any membership was looked at

2026-12-26. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* FITTED; footings never pooled. "The law" is the form without form B's screening; form B predicts Newton for wide pairs, so Newton is no win for it.

## Why

The wide-pair reading (WBM20, WBM21) needs one number called KEEP: of the companions at 3 to 100 au that Gaia's quality marks do not show, which share is still in our lists. The rest is lost before any mark is looked at, because Gaia gives many blended stars no usable parallax. It was set to 0.25 from signs that disagree (0 to 0.5) and moved between 0.10 and 0.40 as an error. On A1's record: 0.10 gives a share of the law's boost of 0.12 / 0.10, 0.25 gives 0.26 / 0.21, 0.40 gives 0.31 / 0.26. It can be counted instead, on companions that others have found.

**No real speed of a wide pair is read, and the pairs are not fitted again.**

## Stars

The Multiple Star Catalog (Tokovinin, VizieR J/ApJS/235/6 and updates, on disk since this morning). Taken: systems within 500 pc and more than 10 degrees from the plane, in which a star or an inner pair has a wide partner 2 to 30 thousand au away.

- **Tight:** the inner orbit (from the catalogue's period and masses) is 3 to 100 au, and the companion was seen as its own point of light, by speeds, or has an orbit.
- **Control:** the inner orbit is under 0.5 au. Its light centre moves by less than Gaia can notice at these distances, so such a pair should enter the list as if it were one star.
- **Test:** the inner orbit is 300 to 2,000 au. There KEEP should be 1.

**Left out,** in all three: companions known only from Gaia's own signs or looked for because of them, since those have a sign by choice. That is every inner system whose remark holds Gaia, RUWE, NSS, dbl, SOAR, KPP or RAO, or whose kind is only an acceleration.

## The count

1. **In the census list?** Both stars of the wide pair are matched by place (3 arcsec, epoch 2000) with WBM20's 57,249 wide pairs, which were made without any mark of a companion. S = share of the tight ones that are in it, over the same share for the controls, at equal brightness and distance (logistic fit in G and log d to the controls).
2. **Left after the marks?** Of the tight ones in the census list, the share f with RUWE under 1.4, at most 2 per cent of double images, not seen as two stars and not solved by Gaia.
3. **What the model says.** For each tight companion in the catalogue, WBM20's own model (`wbm20_hide.py`) gives the chance P to pass the same marks, for its orbit size, mass ratio, distance and brightness.
4. **KEEP = S f / mean P.** Errors by drawing systems again 1,000 times.

**Rows (shown):** 3 to 10, 10 to 30, 30 to 100 au; brighter and fainter than G = 10; nearer and farther than 75 pc; companions without "a" in their kind; RUWE under 1.10; step 1 alone.

**Checks.** K1: at least 60 tight ones and 60 controls can be used, and at least 40 per cent of the controls are in the census list. K2: the test class gives KEEP = 1 within 2.5 errors. K3: moving all places by 1 to 5 arcmin gives under 1 per cent matches. If one fails, KEEP is NOT MEASURED.

## What follows from it

The share of the law's boost is read between A1's own rows, in the logarithm of KEEP, and the error piece for it is replaced by the error of this count. Beyond 0.10 to 0.40 nothing is drawn out: the nearest row is given and said to be a limit. It goes on one line together with [WBM23](../WBM23_how_heavy_are_the_hidden_stars/FROZEN_CRITERIA.md)'s step for the weights (both steps added, errors in quadrature, WBM20's words). That is an added line under A1, not a new vote.

**What it cannot say.** The catalogue's stars are nearer and brighter (mostly under 100 pc) than ours (middle near 250 pc). There a companion of 30 au is wider on the sky. The rows by distance show how much that matters.

**My guess:** KEEP 0.4 +- 0.15 for all, higher for near stars.
