#!/usr/bin/env python3
"""DR4SF1 check E2: the side stage-F file against the builder's own, once the builder has written it.

R must be equal bit for bit on every needed pair (those with a finite R in the side file); a, b, th and the features
must be equal for every candidate. Reads both files, writes one JSON. The builder's file governs.
"""
import sys
sys.dont_write_bytecode = True
import argparse, hashlib, json
from pathlib import Path
import numpy as np

REPO = Path(__file__).resolve().parents[2]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--side", required=True); ap.add_argument("--release", default="dr4"); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rel = Path("real_research") / "data" / "widebinaries" / f"{a.release}_extract" / "stage_F.npz"
    pl, ps = REPO / rel, Path(a.side) / rel
    L, S = np.load(pl), np.load(ps)
    need = np.isfinite(S["R"])
    same_pairs = bool(np.array_equal(L["a"], S["a"]) and np.array_equal(L["b"], S["b"]) and np.array_equal(L["th"], S["th"]))
    rec = dict(lane="DR4SF1", check="E2", release=a.release, builder_file_sha256=hashlib.sha256(pl.read_bytes()).hexdigest(),
               side_file_sha256=hashlib.sha256(ps.read_bytes()).hexdigest(), n_candidates_builder=int(len(L["a"])),
               n_candidates_side=int(len(S["a"])), pairs_equal=same_pairs)
    if same_pairs:
        bit = L["R"].view(np.uint64)[need] == S["R"].view(np.uint64)[need]
        rec.update(features_equal=bool(np.array_equal(L["Xc"], S["Xc"], equal_nan=True)), n_needed=int(need.sum()),
                   R_bit_equal=int(bit.sum()), R_not_bit_equal=int((~bit).sum()),
                   max_abs_rel_diff=float(np.max(np.abs(L["R"][need] - S["R"][need]) / np.maximum(np.abs(L["R"][need]), 1e-300))),
                   below_0p01_builder_on_needed=int((L["R"][need] < 0.01).sum()), below_0p01_side_on_needed=int((S["R"][need] < 0.01).sum()),
                   below_0p01_builder_all=int((L["R"] < 0.01).sum()), nonfinite_builder_on_needed=int((~np.isfinite(L["R"][need])).sum()))
        ok = rec["features_equal"] and rec["R_not_bit_equal"] == 0
    else:
        ok = False
    rec["word"] = "BUILDER FILE IDENTICAL" if ok else "BUILDER FILE DIFFERS"
    Path(a.out).write_text(json.dumps(rec, indent=1) + "\n")
    print(json.dumps(rec, indent=1))


if __name__ == "__main__":
    main()
