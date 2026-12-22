# WBC16: verification of the WBC15 companions of Gaia DR4 acceleration-solution stars

> **CORRECTION, version 1.1 (2026-12-22): 42 of the 98 are uncatalogued, not all of them.** 56 had been listed before. Published as
> **10.5281/zenodo.25525251**; lists, checks and reasons in [WIN2](../../closure_2026_12_21/WIN2_corrected_records/README.md). The text below describes version 1.0.


The WBC15 sweep (DeepSeek) listed 118 bound third stars, absent from the catalogues it checked, around the 60,261
Gaia DR4 stars at parallax 5–10 mas with an astrometric acceleration or jerk solution. WBC16 tested each one under
`FROZEN_CRITERIA.md`: parallax, WDS by host/separation/position angle, SIMBAD, literature by Gaia id, Pan-STARRS DR2,
and own-field proper-motion decoys.

Result: **98 pass every check** (88 Newtonian-bound in projection, 10 bound only on the a0 line). Removed: parallax 5,
WDS 7, SIMBAD double-star designation 1, already published 1, Pan-STARRS 6. Decoys: 0 chance co-movers per decoy
against 124 real bound rows; every target recovered in its own field.

The tier label `clean_pending_simbad` is inherited from the WBC15 input and means Newtonian-bound; the SIMBAD check
has since been run for all 118 (`WBC16_simbad.csv`). No names are proposed.

Order: `WBC16_parallax.py`, `WBC16_wds.py`, `WBC16_simbad.py`, `WBC16_literature.py`, `WBC16_fields.py`,
`WBC16_final.py`, `WBC16_figures.py`, `WBC16_note.py`, then `note/WBC16_publish.py --check`.

**Skydex.** One batch finding, skydex.org/gaia-dr4-98-uncatalogued-companions-acceleration-solution-stars
(macrogrants/skydex #2300, merged 2026-12-18), written by `WBC16_skydex.py` from the lane tables. Before submitting, none
of the 98, their hosts or their DR3 ids appeared anywhere in Skydex; its own checker gave dedup CLEAR.
