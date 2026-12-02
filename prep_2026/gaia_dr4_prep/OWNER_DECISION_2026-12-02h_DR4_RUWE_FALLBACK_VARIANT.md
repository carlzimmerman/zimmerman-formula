# OWNER DECISION, 2026-12-02h (before any gamma-hat): the per-star RUWE fallback is built in full as a reported variant

Committed alone. Owner's words in chat, right after "Keep as coded": **"or do both bro.. i want to see if we can spot
anything but we need the rawest one you are doing now too and i want to see what it shows"**. No catalogue build has
finished; no pair velocity has been scored; no gamma-hat exists. kappa = 1/2 FITTED; footings never pooled; not theory
closed. Nothing here says the data favour the framework.

- **Primary unchanged** (decisions 12-02d section 3 and 12-02g): cut 7 as coded, `gaia_source.ruwe`, NULL rejects. Its
  word is the verdict.
- **Variant V-RUWE, information only, never substituted:** for stars whose `gaia_source.ruwe` is NULL, cut 7 reads
  `gaiadr4.all_source_astrometry.ruwe` (Amendment 15(a)'s "otherwise" read star by star); a star NULL in both still
  fails. Built with the frozen driver through its manifest join (`columns.ruwe.join_file`, a file of source_id + the
  combined ruwe), the same frozen fit, both footings. No code edit.
- Cut 13 in the variant: `--cut13 extract-builder` (the extract-based third-star search, as G10 uses), because the
  cones cover only the primary's candidate set. It is compared with the primary's own extract-builder build (G10's k = 0
  build), like for like, and the primary's cone-based (headline) number is printed beside both.
- Data: one inlist query set (logged in) of `source_id, ruwe` from `gaiadr4.all_source_astrometry` for the NULL-ruwe
  stars among the stage-F pair components; small. Approval line `GO VRUWE` in `OWNER_APPROVAL_DR4.md`.
- Reported as: "V-RUWE (information, no verdict weight): N pairs, gamma-hat +- sigma_fit per footing", beside the
  primary's words, with the like-for-like extract-builder primary.
