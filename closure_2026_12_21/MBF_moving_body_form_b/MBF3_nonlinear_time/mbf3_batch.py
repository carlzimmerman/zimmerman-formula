#!/usr/bin/env python3
"""MBF3 batch: the job list, run as shard k of n (sequential inside a shard; existing outputs are skipped).
    python mbf3_batch.py <k> <n> [group ...]
"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
WALL = [0, 10, 46, 100, 150, 230, 300, 370, 450, 600, 1000]
WG = [0, 46, 230, 370, 600, 1000]
MS = [1e10, 1e11]
FOOT = ["canonical", "alt"]


def J(**kw):
    d = dict(M=1e11, body="point", footing="canonical", muK=0, start="held1", w=230, res="lo", rout=20000)
    d.update(kw)
    return d


def jobs():
    """the final job list (third cut, on the lead's order; see DEPARTURES item 18)."""
    L = {}
    W3 = [46, 230, 370]
    L["P1_held1"] = [J(M=1e11, footing="alt", w=230), J(M=1e10, w=370)]
    L["P1_held1m"] = ([J(M=M, w=w, start="held1m") for M in MS for w in W3]
                      + [J(M=M, footing="alt", w=230, start="held1m") for M in MS])
    L["P1_held2"] = ([J(M=M, w=w, start="held2") for M in MS for w in W3]
                     + [J(M=M, footing="alt", w=230, start="held2") for M in MS])
    L["P1_req300"] = [J(M=M, w=w, start="held1", req_override=300.0, tagx="req300") for M in MS for w in [46, 230]]
    L["P2_unheld"] = [J(M=1e11, w=0, start="unheld"), J(M=1e11, w=230, start="unheld"),
                      J(M=1e10, w=230, start="unheld"), J(M=1e11, footing="alt", w=230, start="unheld")]
    L["P3_conv"] = [J(M=1e11, w=230, start="held1", res="hi"), J(M=1e11, w=230, start="held1", rout=40000)]
    return L


def tag(d):
    t = (f"{d['body']}_M{d['M']:.0e}_{d['footing']}_muK{d['muK']:g}_{d['start']}_w{d['w']:g}_{d['res']}"
         f"_rout{d['rout']:g}")
    if d.get("gext_a0"):
        t += f"_gext{d['gext_a0']:g}"
    if d.get("tagx"):
        t += "_" + d["tagx"]
    return t.replace("+", "")


def main():
    k, n = int(sys.argv[1]), int(sys.argv[2])
    groups = sys.argv[3:] or ["A_held1", "B_held2", "C_unheld", "H_held1m", "I_long", "A_held1_muK", "D_plummer",
                              "E_hires", "F_box", "G_efe", "B_held2_muK", "C_unheld_muK"]
    L = jobs()
    flat = [j for g in groups for j in L[g]]
    mine = flat[k::n]
    for d in mine:
        if os.path.exists(os.path.join(HERE, "runs", tag(d) + ".json")):
            continue
        cmd = [sys.executable, os.path.join(HERE, "mbf3_run.py")]
        for key, val in d.items():
            cmd += [f"--{key}", str(val)]
        print("RUN", " ".join(cmd[2:]), flush=True)
        r = subprocess.run(cmd, capture_output=True, text=True)
        print(r.stdout[-2000:], r.stderr[-2000:], flush=True)


if __name__ == "__main__":
    main()
