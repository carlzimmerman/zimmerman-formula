# FXG13 A3 departures (append-only)

## D1. The MUTATE branch edited after the main run (code only; no number of the main run is affected)

The main run used a first version of `fxg13a3.py`. In that version's MUTATE branch the G11a cells used plain U, not a
halved cap: FXG11's `capX` is a switch and cannot express 0.5 X.

Before the MUTATE run, two edits were made:
- the MUTATE branch skips the G11a U-shape cells (G11a base only in MUTATE);
- the words line falls back to nan when a G11a cell is absent.

The main path is unchanged and the main run was not repeated. The committed `fxg13a3.py` is the edited version; with
MUTATE off it runs the same statements as the main run.
