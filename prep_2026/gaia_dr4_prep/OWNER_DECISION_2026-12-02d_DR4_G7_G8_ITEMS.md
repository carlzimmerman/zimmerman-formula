# OWNER DECISION, 2026-12-02d (before any DR4 extract, cone or catalogue row is read): three items before G7 and G8

**Status: filed.** Committed alone on 2026-12-02, while step G3 is still fetching its first chunk (no extract row, no
cone and no pair exists yet). The owner chose the recommended option in each of three questions put in chat, from the
wide-binary chain audit (`closure_2026_12_02/DR4WBA_wide_binary_chain_audit/AUDIT.md`, findings B1, B2, R1). It edits no
frozen file, cut, threshold or scorer. kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the
data favour the framework.

## 1. G7: the cone fetch's "do not use" flag (audit B1)

Question: `dr4_archive_fetch.run_fetch` sets `usable = false` and prints "do not use it" if any local-extract source in a
cone is missing from the fetched cones. On DR4 this fires by design: ESA added source-environment and crowded-field
sources to `gaia_source` that `all_source_astrometry` does not hold. Owner's answer: **"Use it if explained"**.

- The fetch is used if **every** missing source is one of those ESA-added sources, identified from its `source_id` layout
  as the audit reads ESA's documentation (`(source_id & 127) != 0` or `((source_id >> 32) & 7) == 6`; to be confirmed on
  the first DR4 rows before it is applied). The count of such sources is stated in the result.
- **Any other missing source: the fetch is not used**, and the chain stops at G7 for the owner.
- The check runs after G7 and before G8 reads the cones; it is written and tested on DR3 before then.
- Stated with the result: the third-star search cannot see companions that exist only as source-environment or
  crowded-field sources (decision 2026-11-15b Q10).

## 2. G8: duplicate entries of a pair's own star in the cones (audit B2)

Owner's answer: **"Keep cut, measure it"**. Cut 13 stays exactly as frozen. A report-only id query is approved on the
neighbours that caused cut-13 rejections, reading `astrometric_duplicate_source_id` and `spurious_class` from
`gaiadr4.all_source_astrometry`, to count rejections caused by a duplicate of a pair's own star. Information only, no
verdict weight, never substituted. Approval line `GO DUP1` in `OWNER_APPROVAL_DR4.md`.

## 3. G8: NULL RUWE at cut 7 (audit R1)

Owner's answer: **"Keep as coded"**. The primary keeps the frozen code (`ruwe < 1.4`; NULL rejects). The stars rejected
only because `gaia_source.ruwe` is NULL while `all_source_astrometry` holds a RUWE are counted, and a variant reading
"otherwise" star by star (Amendment 15(a)) is printed as information, never substituted. Most such stars carry NSS
astrometry and fall to cut 12 anyway; the rest (source-environment / crowded-field astrometry) are the live set. Cut-flow
note: these rejections are booked under "RUWE<1.4 both", before the NSS screen.
