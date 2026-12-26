#!/usr/bin/env python3
"""Generic target-island runner around the pinned click_engine_v3 (verbatim, unmodified).

Env CLICK_TARGETS = comma-separated target names from the engine's own TARGET_DEFS
(ALL, G11a, G13a, CENTRES, G10c, G2). The engine then cycles only that subset's keys
(<target>|canonical, <target>|alt) with everything else (formulas, split/shuffle in state,
scoring, click rule) unchanged. Usage:
  CLICK_TARGETS=G11a python3 click_target_runner.py --run v7 --no-qwen
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import click_engine_v3 as E  # noqa: E402

names = [s.strip() for s in os.environ.get('CLICK_TARGETS', 'ALL').split(',') if s.strip()]
E.TARGET_DEFS = {k: E.TARGET_DEFS[k] for k in names}

if __name__ == '__main__':
    E.main()
