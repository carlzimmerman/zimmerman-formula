# Skydex submissions (2026-12-17)

Wide-binary companion results published on Skydex (github.com/macrogrants/skydex; timestamps are
GitHub merge times, UTC).

| entry | Skydex URL | PR | merged | content |
|---|---|---|---|---|
| BD+17 3346 C (WBC1) | https://skydex.org/bd17-3346-c-gaia-dr4-comoving-companion | #2024-#2026 | earlier (2026-12-16) | Gaia DR4 4550945633151517952, 757 AU companion of BD+17 3346; Zenodo 10.5281/zenodo.25311993 |
| WBC2-WBC5 batch | https://skydex.org/gaia-dr4-uncatalogued-wide-companions | #2115 | 2026-12-17T14:49:14Z | batch_count 13: 8 candidates (4 wave7A + 4 Chae) + 5 flagged; catalog CSV and summary script attached |
| correction follow-up | https://skydex.org/gaia-dr4-uncatalogued-wide-companions/followups/lead-star-simbad-name-clarification | #2117 | 2026-12-17T14:54:26Z | lead star Gaia DR4 1683531286297878528 is in SIMBAD as GPM 182.275286+69.239826 (otype *, no companion designation) and is a VSX/ZTF rotator; other seven have no SIMBAD object at their positions |
| tier/decoy addendum | https://skydex.org/gaia-dr4-uncatalogued-wide-companions/followups/tier-and-decoy-addendum | #2118 | 2026-12-17T14:56:19Z | conservative clean count 6 (987835129391636992 AEN 0.93 and 5996666259636826880 AEN 1.32 are new candidates, not clean); weakest clean 6175059719104616064 at 0.70 arcsec; no decoy cones in WBC2-4, WBC5 decoy rate implies ~2.4 chance hits in 27,217 cones |
| WBC7 follow-up | https://skydex.org/gaia-dr4-uncatalogued-wide-companions/followups/wb7-framework-transition-candidate | #2123 | 2026-12-17T16:14:09Z | new clean companion Gaia DR4 6233808717027514624 (6,109 AU, v_rel/v_esc 0.552, y_fw 7.18, boost 1.033, RUWE 0.98, AEN 0, ipd 0) + 7 candidate-tier co-movers; gravity-curve figure, cutout montage and 8-row CSV attached |

Notes:
- The finding `.md` and `.json` endpoints return 200; the HTML finding pages for new entries
  return HTTP 500 since ~01:56 UTC 2026-12-17 (Skydex issue #2027, open; affects BD+17 3346 C and
  this batch alike, other older pages render).
- Not submitted: candidates with Gaia DR4 NSS entries (DR4 NSS already resolves them as
  multiples) and the lower-grade uncatalogued rows not listed in the batch catalog.
- Information only; no gate word changes.
