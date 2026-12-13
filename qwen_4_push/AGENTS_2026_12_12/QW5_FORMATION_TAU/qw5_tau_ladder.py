#!/usr/bin/env python3
"""QW5_FORMATION_TAU ladder: the fold time under the three relabeling families.

Runs the frozen engine (read-only import) at N_lambda in {120, 240, 480, 960, 1920, 3840}
for the three families of FROZEN_CRITERIA.md D2 (node, cell, edge) on both footings, plus
the frozen extras: the edge family at N = 7680 (canonical, one-point consistency check)
and the N_x field-resolution control (edge, N = 960, N_x = 961).

Every run writes _scratch/runs/<key>.json + .npz (untracked). This script prints the
ladder table and the anchor check; qw5_tau_analyze.py does the fits and the verdict.

Run from this folder:
  python3 -B qw5_tau_ladder.py --plan base --workers 8 | tee qw5_tau_ladder.out
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import time

import numpy as np

import qw5_tau_core as tc


def worker(task):
    conv, N, foot, nx = task
    bench = tc.qc.load_benchmark()
    smy, A = tc.run_one(conv, N, foot, bench, n_x=nx, wall_cap=600.0)
    key = tc.save_run(smy, A)
    return smy, key


def plan(kind: str):
    out = []
    if kind in ("base", "all", "final"):
        for foot in tc.FOOTINGS:
            for conv in tc.FAMILIES:
                for N in tc.LADDER:
                    out.append((conv, N, foot, 481))
    if kind == "node":                       # re-run after the bit-exact label fix (D2)
        for foot in tc.FOOTINGS:
            for N in tc.LADDER:
                out.append(("node", N, foot, 481))
    if kind in ("7680", "all"):
        out.append(("edge", 7680, "canonical", 481))
    if kind in ("all", "final"):
        for foot in tc.FOOTINGS:
            out.append(("edge", 960, foot, 961))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plan", default="base",
                    choices=["base", "7680", "nx", "node", "final", "all"])
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()

    print("QW5_FORMATION_TAU ladder: fold time vs relabeling family and N_lambda")
    print("frozen engine read-only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
    before = tc.anchor_pair()
    tasks = plan(args.plan)
    print(f"plan {args.plan}: {len(tasks)} runs, {args.workers} workers")
    print(f"python {tc.sys.version.split()[0]}, numpy {np.__version__}")

    t0 = time.time()
    results = []
    ctx = mp.get_context("fork")
    with ctx.Pool(args.workers) as pool:
        for smy, key in pool.imap_unordered(worker, tasks):
            results.append(smy)
            print(f"  [{key}] {smy['condition']:15s} tau_stop={smy['tau_stop']:.4f} "
                  f"tau_zero={smy['tau_zero'] if smy['tau_zero'] is None else round(smy['tau_zero'], 4)} "
                  f"steps={smy['steps']} pair={smy['pair_end']} "
                  f"dlam={smy['dlam']:.5f} ({smy['wall_s']:.1f}s)", flush=True)
    wall = time.time() - t0

    # ---- ladder table
    print("\nladder table: tau_zero (interpolated first downward zero of min_lambda J)")
    print(f"{'foot':10s} {'family':6s} " + " ".join(f"N={n:<6d}" for n in tc.LADDER))
    for foot in tc.FOOTINGS:
        for conv in tc.FAMILIES:
            row = []
            for N in tc.LADDER:
                hit = [r for r in results if r["conv"] == conv and r["N"] == N and r["foot"] == foot]
                row.append(f"{hit[0]['tau_zero']:.4f}" if hit and hit[0]["tau_zero"] else "  none")
            print(f"{foot:10s} {conv:6s} " + " ".join(f"{v:>9s}" for v in row))
    print(f"\n{len(results)} runs, wall {wall:.1f}s, peak RSS {tc.peak_rss_mb():.1f} MB")
    after = tc.anchor_pair()
    ok = tc.print_anchors("ladder", before, after)
    print(f"anchors ok: {ok}")
    print(tc.TERMINATION)


if __name__ == "__main__":
    main()
