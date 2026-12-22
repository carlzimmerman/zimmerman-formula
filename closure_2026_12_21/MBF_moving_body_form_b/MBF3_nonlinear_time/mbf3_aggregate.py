#!/usr/bin/env python3
"""MBF3 aggregate: runs/*.json -> F_TABLE.tsv, THRESHOLDS.tsv, mbf3_aggregate.out (MUTATE runs are kept apart)."""
import glob
import json
import os
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
DIRS = ("up", "down", "across", "avg")
START_NAME = {"held1": ("boosted_held", "single_stream_clock_HJ"), "held2": ("boosted_held", "multi_stream"),
              "held1m": ("boosted_held", "single_stream_sticky_momentum"),
              "unheld": ("unheld", "single_stream"), "heldnoamb": ("boosted_held_no_ambient", "control_C4")}


def load():
    runs = []
    for p in sorted(glob.glob(os.path.join(HERE, "runs", "*.json"))):
        if p.endswith("_MUTATE.json"):
            continue
        with open(p) as fh:
            runs.append(json.load(fh))
    return runs


def graded(run, r):
    s = run["static"]
    gN = s["gN"][r]
    return (s["g_static"][r]["avg"] - gN) / gN > 0.10


def main():
    runs = load()
    lines = []
    hdr = ["M_msun", "r_kpc", "w_kms", "dir", "footing", "muK_perMpc", "start", "t_Gyr", "f",
           "reading", "body", "res", "rout_kpc", "gext_a0", "steady", "graded", "first_crossing_Gyr", "variant",
           "breakdown_Gyr"]
    rows = [hdr]
    for d in runs:
        a = d["args"]
        st, rd = START_NAME[a["start"]]
        fin = d["final"]
        cross = d["first_crossing"]["t"] if d["first_crossing"] else "none"
        for r in ["1.0", "3.0", "10.0", "30.0", "100.0"]:
            for k in DIRS:
                if r in fin["f"]:
                    f = "%.4f" % fin["f"][r][k]
                    gr = "yes" if graded(d, r) else "no"
                else:
                    f = "NA_inside_rigid_held_core"
                    gr = "no"
                rows.append(["%.0e" % a["M"], r, "%g" % a["w"], k, a["footing"], "%g" % a["muK"], st,
                             "%.2f" % fin["t"], f, rd, a["body"], a["res"], "%g" % a["rout"], "%g" % a["gext_a0"],
                             "yes" if d["steady"] else "no", gr, cross,
                             ((a.get("tagx") or "") + ("stiff" if a.get("stiff") else "")) or "main",
                             "%.2f" % d["breakdown"]["t"] if d.get("breakdown") else "none"])
    with open(os.path.join(HERE, "F_TABLE.tsv"), "w") as fh:
        fh.write("\n".join("\t".join(map(str, r)) for r in rows) + "\n")

    # thresholds on the primary set: lo resolution, 20 Mpc box, no external field
    groups = defaultdict(dict)
    for d in runs:
        a = d["args"]
        if (a["res"] != "lo" or a["rout"] != 20000 or a["gext_a0"] != 0 or a["start"] == "heldnoamb"
                or a.get("tagx") or a.get("stiff")):
            continue
        key = (a["M"], a["footing"], a["muK"], a["start"], a["body"])
        groups[key][a["w"]] = d
    th = [["M_msun", "r_kpc", "footing", "muK_perMpc", "start", "reading", "body", "dir", "speeds_run",
           "v_t_0.9_kms", "v_t_0.5_kms", "f_at_600", "f_at_1000", "graded"]]
    out = []
    for key in sorted(groups):
        M, fo, muK, start, body = key
        ws = sorted(groups[key])
        st, rd = START_NAME[start]
        for r in ["1.0", "3.0", "10.0", "30.0", "100.0"]:
            if r not in groups[key][ws[0]]["final"]["f"]:
                continue
            for k in ("avg", "min_dir"):
                fs = []
                for w in ws:
                    ff = groups[key][w]["final"]["f"][r]
                    fs.append(min(ff[x] for x in ("up", "down", "across")) if k == "min_dir" else ff["avg"])

                def cross(level):
                    if fs[0] < level:
                        return "below_at_w0"
                    for i in range(1, len(ws)):
                        if fs[i] < level <= fs[i - 1]:
                            w0, w1, f0, f1 = ws[i - 1], ws[i], fs[i - 1], fs[i]
                            return "%.0f" % (w0 + (level - f0) * (w1 - w0) / (f1 - f0))
                    return ">%g" % ws[-1]
                f600 = fs[ws.index(600)] if 600 in ws else float("nan")
                f1000 = fs[ws.index(1000)] if 1000 in ws else float("nan")
                gr = "yes" if graded(groups[key][ws[0]], r) else "no"
                th.append(["%.0e" % M, r, fo, "%g" % muK, st, rd, body, k, ",".join("%g" % w for w in ws),
                           cross(0.9), cross(0.5), "%.4f" % f600, "%.4f" % f1000, gr])
                if k == "min_dir":
                    out.append(f"{body} M={M:.0e} {fo} muK={muK:g} {start}: r={r} kpc graded={gr} "
                               f"f_min_dir by w: " + " ".join("%g:%.3f" % (w, f) for w, f in zip(ws, fs)))
    with open(os.path.join(HERE, "THRESHOLDS.tsv"), "w") as fh:
        fh.write("\n".join("\t".join(map(str, r)) for r in th) + "\n")
    # run inventory
    out.append("")
    out.append("runs: %d (MUTATE runs kept apart)" % len(runs))
    worst_res = max(d["max_hold_residual"] for d in runs)
    out.append("max hold residual (relative L1) over all runs and field solves: %.2e" % worst_res)
    out.append("max RSS: %.2f GB; longest run %.0f s" % (max(d["maxrss_gb"] for d in runs),
                                                          max(d["runtime_s"] for d in runs)))
    nst = sum(d["steady"] for d in runs)
    out.append(f"steady by the frozen rule (|df| < 0.01 per Gyr over the last 2 Gyr): {nst} of {len(runs)}")
    for d in runs:
        if not d["steady"] or d["first_crossing"] or d.get("breakdown"):
            a = d["args"]
            bd = d.get("breakdown")
            out.append(f"  {d['tag']}: steady={d['steady']} df_last={d['df_last']:.3g} crossing={d['first_crossing']}"
                       + (f" BREAKDOWN at {bd['t']:.2f} Gyr ({bd['error'][:60]})" if bd else ""))
    with open(os.path.join(HERE, "mbf3_aggregate.out"), "w") as fh:
        fh.write("\n".join(out) + "\n")
    print("\n".join(out[-40:]))


if __name__ == "__main__":
    main()
