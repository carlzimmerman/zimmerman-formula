#!/usr/bin/env python3
"""DR4VAR1 launcher (criteria FROZEN_CRITERIA.md): runs the frozen dry_run_driver.main() unchanged, after in-memory
switches chosen by the environment variable DR4VAR1_PATCH (comma-separated). No file is edited.

  orbit_off   cut13.ORB_COEFF = 0 and cut13.SDMU_MULT = 5.0: the orbit-aware bound becomes the literal 5 sigma bound (twin T1)
  mutate      cut13._MUTATE = True: the module's own inversion switch (twin T2)
  union_cache the driver's offline correlation cache path -> DR4VAR1_UNION (a union of the on-disk DR4 stage-G caches)

It is passed to dp6_with_a17.py as the target script, in place of dry_run_driver.py, with the driver's own arguments.
"""
import os, sys
sys.dont_write_bytecode = True
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
PREP = REPO / "prep_2026" / "gaia_dr4_prep"
for p in (PREP / "catalog_builder", PREP, PREP / "catalog_builder_dr4", PREP / "dr4_ready_1"):
    sys.path.insert(0, str(p))
import cut13                                    # the same module object the driver's init() and cones_cut13 import
import dry_run_driver as D

patches = [x for x in os.environ.get("DR4VAR1_PATCH", "").split(",") if x]
for x in patches:
    if x == "orbit_off":
        cut13.ORB_COEFF = 0.0
        cut13.SDMU_MULT = 5.0
    elif x == "mutate":
        cut13._MUTATE = True
    elif x == "union_cache":
        union = Path(os.environ["DR4VAR1_UNION"])
        assert union.exists(), union
        D.corr_cache_path = lambda ext, variant: union
    else:
        raise SystemExit(f"unknown DR4VAR1_PATCH item {x!r}")
print(f"DR4VAR1 launcher patches: {patches or 'none'}", file=sys.stderr)
sys.exit(D.main())
