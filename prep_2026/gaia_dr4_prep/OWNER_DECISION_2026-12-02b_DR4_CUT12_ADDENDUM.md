# OWNER DECISION, 2026-12-02b (pre-data for cut 12): addendum to the placement of the DR4 release tables

**Status: filed.** Committed alone, still before any cut-12 id file is fetched or opened. Adds to
`OWNER_DECISION_2026-12-02_DR4_CUT12_RELEASE_TABLES.md` (3acb8e590d), which is not edited. kappa = 1/2 FITTED; footings
never pooled; not theory closed.

## 1. The owner's words in the second session

The owner answered the same question in a second session ("Gaia DR4 launch with Opus 5.5"), which forwarded the words
verbatim: **"A, every table"**, to: "A (my recommendation): count every table of solutions, as 17(a) is written: the
six, the four supplementary tables, `rvs_two_body_orbit` and the small orbit tables. Keep the six-only set as a
reported variant." This is the same counted set as "Option 2" in this session's chat. It adds one instruction, now
recorded: **the six-table set is kept as a reported variant** (reading `A17_six_tables` in the manifest, with A17 (b)'s
exemption; printed beside A17_primary, V17a and V17b; never substituted).

## 2. `rvs_two_body_orbit` was in the draft: counting it is the owner's amendment, not a placement

The draft data model that A17 read (`data_assembly/dr4_draft_datamodel/dr4_draft_tables.csv`) lists
`rvs_two_body_orbit` (section 17.6), `vari_compact_companion` (18.5) and `vari_eclipsing_binary` (18.6). A17 (a)'s
placement rule covers tables "that ESA adds or renames at release"; a draft-era table that A17 did not count is governed
by A17's frozen list. So:

- **`rvs_two_body_orbit` is counted because the owner said so in both sessions, pre-data.** That is an owner amendment
  of A17's counted list, not an application of the placement rule, and it is reported as such. The A17_six_tables and
  the earlier variants show the result without it.
- **`vari_compact_companion` and `vari_eclipsing_binary`: not counted** (frozen list). The owner was asked about them
  in this session and has not answered; counting them would be an amendment like the one above, open to the owner until
  any cut-12 id file is opened.
- **`nearest_stars_dynamics`** (added at release): not counted by the rule. It fits an enhanced astrometric model to
  every star within 10 pc, multiple or not; it is not a table of non-single-star solutions.

The other release-added tables keep the placement of the first file.

## 3. Not asked of the owner, stated

Extending A17 (b)'s own-pair exemption (`ResolvedPairFixed`, `ResolvedPairLinear`) to `nss_resolved_pair_supp` is the
session's reading. It is probably moot: the sample's pairs are 2-30 kAU within 250 pc, so at least 8 arcsec apart, and
ESA's resolved pairs lie within 4 arcsec. If A17 (c)'s report shows any own-pair entry in `nss_resolved_pair_supp`,
that goes to the owner before any label is read.
