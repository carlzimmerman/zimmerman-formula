#!/usr/bin/env python3
"""PRX1 addendum A2, section 7: compare a clean re-run of RAW2 (git archive cc65903a71) with the committed outputs.
Usage: python3 -I -B prx1_a2_repro_compare.py <rerun RAW2 folder> <committed RAW2 folder>
Prints every compared number; exact equality is required (same code, same inputs, same seeds). No fetch."""
import json
import os
import sys

import numpy as np

new, old = sys.argv[1], sys.argv[2]
ok_all = True


def say(tag, ok, detail=""):
    global ok_all
    ok_all &= bool(ok)
    print(f"{'IDENTICAL' if ok else 'DIFFERS  '} {tag} {detail}")


a = json.load(open(os.path.join(new, "raw2_build.json")))
b = json.load(open(os.path.join(old, "raw2_build.json")))
a.pop("seconds", None)
b.pop("seconds", None)
say("raw2_build.json (pair counts, every configuration and shifted sky; run time dropped)", a == b,
    f"primary G2 {a['configs']['primary']['G2_pairs']} P1 {a['configs']['primary']['P1_pairs']}")
A, B = np.load(os.path.join(new, "work", "build.npz")), np.load(os.path.join(old, "work", "build.npz"))
say("work/build.npz (every pair index array)", sorted(A.files) == sorted(B.files) and
    all(np.array_equal(A[k], B[k]) for k in A.files), f"{len(A.files)} arrays")


def strip(d):
    if isinstance(d, dict):
        return {k: strip(v) for k, v in d.items() if k != "seconds"}
    if isinstance(d, list):
        return [strip(v) for v in d]
    return d


for fo in ("canonical", "alt"):
    for run in ("primary", "F14", "K1", "K5", "MUTATE"):
        pn = os.path.join(new, "runs", f"{fo}_{run}.json")
        po = os.path.join(old, "runs", f"{fo}_{run}.json")
        if not os.path.exists(pn):
            say(f"{fo} {run}", False, "re-run missing")
            continue
        x, y = strip(json.load(open(pn))), strip(json.load(open(po)))
        g = x.get("G2", {}).get("gamma_hat")
        s = x.get("G2", {}).get("sigma_stat")
        k = x.get("P1", {}).get("kappa_P1")
        det = (f"gamma-hat {g:.10f} sigma_stat {s:.10f}" if g is not None else "") + \
              (f" kappa_P1 {k:.10f}" if k is not None else "")
        say(f"{fo} {run} (whole json, run time dropped)", x == y, det)
print("REPRO WORD:", "REPRODUCES EXACTLY" if ok_all else "DOES NOT REPRODUCE")
