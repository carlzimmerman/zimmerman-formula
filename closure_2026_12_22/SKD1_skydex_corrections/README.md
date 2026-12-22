# SKD1: our six Skydex pages, corrected and sent

2026-12-22. **Live since 16:59 UTC.** Sent on Carl's yes at 13:56 UTC as [change request 2965](https://github.com/macrogrants/skydex/pull/2965),
merged by Skydex after it had repaired its own checker ([their issue 2946](https://github.com/macrogrants/skydex/issues/2946)). Read back at 19:12 UTC:
14 of 14 files equal the prepared ones, and all six pages show the corrected text to a visitor. Information only; no gate word moves; kappa = 1/2 is
FITTED.

The old pages said that no catalogue lists our companion stars. That was wrong for 134 of the 262 and for 56 of the 98, and for all four
nicknamed stars. The Zenodo records were corrected on 22 December ([WIN2](../../closure_2026_12_21/WIN2_corrected_records/README.md)); these pages
say the same.

| page | what changes |
|---|---|
| [262 stars](pages/gaia-dr4-304-uncatalogued-companions-resolved-binaries.md) | Headline 128 instead of 262. The other 134 stay on the page, marked as listed before, in the text, the plot, the figure and the [table](pages/gaia-dr4-304-uncatalogued-companions-resolved-binaries.catalog.csv), which also says where |
| [98 stars](pages/gaia-dr4-98-uncatalogued-companions-acceleration-solution-stars.md) | Headline 42 instead of 98, the other 56 marked the same way ([table](pages/gaia-dr4-98-uncatalogued-companions-acceleration-solution-stars.catalog.csv)) |
| [Bandit](pages/bandit-gaia-dr4-1533758183184133120.md), [Smokey](pages/smokey-gaia-dr4-1582967856877986048.md) | Withdrawn as discoveries, because a vetted catalogue had them. That is Skydex's own rule for known objects; the pages stay readable. Bandit's mass is corrected with thanks to the reader who found it: speed over the Newtonian limit 0.77, not 0.55 |
| [Fried Okra](pages/fried-okra-gaia-dr4-1837130449376223232.md), [Crispy Chicken](pages/crispy-chicken-gaia-dr4-3966667043935767168.md) | Not discoveries either, but only an unvetted list had them. The pages now call our work a test of a published candidate. "Most tightly bound" is withdrawn for Crispy Chicken: against the centre of mass of its host pair the ratio is 0.79, not 0.06 |

All six get a dated entry under "Corrections"; the old entries stay. The star pictures are redrawn, because the old ones say "uncatalogued" and
"new". The page addresses do not change. The seventh page, the first Crispy Chicken, was withdrawn on 18 December and needs nothing.

**Checks.** The local copies are identical to the live pages (22 December, 07:35). 42 of 42 own tests pass, and 36 of them fail on the live pages, as
they should; the other six test things that were right before (`skd1_check.out`). A second count from the finished files agrees in all 23 places
(`skd1_recount.out`). Skydex's own checker, run offline, finds no fault on any page; its one remark is that the 262 page is long.

**How it was sent** (`skd1_send.py`, account given as an argument). The 14 live files were compared with the copies the correction was built from:
all identical, so nothing of anyone else's was overwritten. The branch was compared with the live site: one commit, exactly the 14 prepared files.
Skydex's checker was run again on the six final texts (no fault), and its ownership check too: it passes for our account and refuses the same change
from a stranger. Text of the request: [PR_TEXT.md](PR_TEXT.md).

**After the merge.** `skd1_readback.py` compares the 14 files on Skydex with the prepared ones: 14 of 14 equal. Seen on the site: 128 new and 134 listed before
([262 stars](https://skydex.org/gaia-dr4-304-uncatalogued-companions-resolved-binaries)), 42 and 56
([98 stars](https://skydex.org/gaia-dr4-98-uncatalogued-companions-acceleration-solution-stars)),
[Bandit](https://skydex.org/bandit-gaia-dr4-1533758183184133120) and Smokey marked withdrawn, Fried Okra and Crispy Chicken as checks of a listed candidate. One small
thing left as it is: the banner on Bandit's page shows only the newest correction, the mass; the reason for the withdrawal stands in the headline.
