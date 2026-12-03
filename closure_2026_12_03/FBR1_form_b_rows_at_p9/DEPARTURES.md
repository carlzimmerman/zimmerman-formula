# FBR1 departures (dated)

## D1, 2026-12-03 about 12:55 UTC, before any graded number

- **What happened.** Criteria section 1 said KRR1's harness is executed "up to its 'graded runs' line". That line comes
  just before the definitions of `corner_set`, `run` and `show`, which the harness needs to build its corners. The
  first run stopped at KA-R0 with `KeyError: 'corner_set'`.
- **The change.** The cut now comes just before KRR1's first graded call (`for f in FOOTS: ... run("B", f, k)`). All of
  KRR1's definitions are executed, and none of its graded runs.
- **What had been seen.** The layout's known answers KA-R1 to KA-R4 had printed and passed. No chi^2 or graded number
  had been computed.
