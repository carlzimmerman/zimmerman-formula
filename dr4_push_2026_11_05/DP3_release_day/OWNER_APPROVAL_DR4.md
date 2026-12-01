# Owner approvals for Gaia DR4 release-day steps

Written by the session on the owner's words in chat. One line per approved step, beginning `GO <step>`; the wrapper
(`dr4_release_day.sh --run`) and `spm1_fetch_pm.py --release dr4` read only those lines. kappa = 1/2 FITTED; footings
never pooled; not theory closed.

Owner's words in chat, 2026-12-01 10:47 EST: "GO G1 and GO SPM1". Scope as stated to the owner in the same session
before the words were given:

GO G1 2026-12-01 owner "GO G1": save ESA's published Gaia DR4 data model (URL, UTC, sha256) into release_2026_12_02/datamodel/; one page / PDF, a few MB; anonymous; on or after the archive opening 2026-12-02 06:00 EST
GO SPM1 2026-12-01 owner "GO SPM1": spm1_fetch_pm.py --release dr4; tables gaiadr4.dr3_neighbourhood, gaiadr4.gaia_source, gaiadr4.all_source_astrometry (fallback only); 120,309 identifiers; ~241 + ~241 sync queries of 500 ids; ~120,000 rows, < 20 MB; anonymous; on or after 2026-12-02 06:00 EST

Decided earlier (2026-11-15b T3), not a new approval:

SKIP G2 access stays anonymous, as rehearsed; no login hook
