# AFS1: a symbolic search for one layout law across the record's systems, benchmarked on the gates

> A hit is a description of data, not a theory; a null applies to this grammar, these leaves and this run length only.
> G0, G1, G4, G5, G8, G9, G14 are NOT COMPUTABLE FROM A FORMULA; the owner's name for the theory needs every gate to
> pass with a certificate, which no regression delivers by itself. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
> Rule 6 and P9 stay ADOPTED. The registered DR4 wide-binary label is UNDECIDED on both footings. Adopts nothing.

Status: run complete. Result: NO HIT IN THIS GRAMMAR on both footings (see `RESULT.md`). Criteria `FROZEN_CRITERIA.md` (6d1aa1590c); inventory `INVENTORY.md`; departures
`DEPARTURES.md` (D1-D6).

## Files
- `afs1_common.py`: constants, the law, the six leaves, operators, frozen filter points, targets, controls' targets.
- `build_data.py`: the seven classes through the record's own loaders (executed read-only up to stated markers; shas in
  `data_manifest.json`), the incumbent's g per row, the split by system. Held-out rows go to `work/heldout/` only.
- `enum_engine.py` (b), `pysr_engine.py` (c), `structure.py` (a): the engines, each preemptible.
- `driver.py`: the pool (at most 6 single-threaded workers) and the watchdog (memory, swap, disk; pauses logged in
  `runs/pauses.jsonl`). Run: `caffeinate -i nice -n 17 python3 -B driver.py`.
- `gatecard.py`: the gate card; `--known` runs the incumbent's known answers and the G3 twin (`gatecard_known.json`).
- `afs1_read.py`: reader library. `controls_read.py`, `real_read.py`, `heldout_read.py`: the reads, in that order.

`work/` and `runs/` are git-ignored. PySR exits through Julia's own handler on SIGTERM (no exit code 75 is printed);
its state file is replaced atomically after each slice, so a resume loses at most one slice (tested, `SMOKE.md`).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
