#!/usr/bin/env python3
"""click v5: the ALL-target-only island.

Wrapper around the pinned click_engine_v3 (verbatim, unmodified): sets TARGET_DEFS to the frozen
ALL target only -- {'ALL': ['SPARC','SLACS','X-COP','KiDS-ISO','KiDS-G11a','G13a','HUD-G10c','G2']}
-- before main() runs. Same formulas, same split/shuffle carried in state, same scoring, same
click rule (sealed<law, sealed<family_means, sealed<0.8*null_sealed, all |z|<=2, both footings).
State is a pruned copy of v3's at gen 605,893 (only the ALL|alt and ALL|canonical populations,
nulls, halls; rng re-seeded). Usage: python3 click_v5_all_runner.py --run v5 --no-qwen
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import click_engine_v3 as E  # noqa: E402

E.TARGET_DEFS = {'ALL': ['SPARC', 'SLACS', 'X-COP', 'KiDS-ISO', 'KiDS-G11a', 'G13a', 'HUD-G10c', 'G2']}

if __name__ == '__main__':
    E.main()
