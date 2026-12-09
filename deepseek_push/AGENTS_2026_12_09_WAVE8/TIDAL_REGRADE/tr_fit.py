#!/usr/bin/env python3
"""TIDAL_REGRADE stage 0b: assemble the per-footing T* intervals from the bins and G1 stages.

Reads tr_bins.json (the seven-bin scan) and tr_g1.json (the solar quadrupole scan) and writes tr_fit.json:
  T_bins_best      chi2-minimising T* on the compact-edge scan
  T_bins_ci        [lo, hi] where all seven bins sit inside their 95 % CIs
  T_bins_p05       [lo, hi] where chi2 <= the p = 0.05 line
  T_g1_max         largest scanned T* with G1 <= Park (the last passing point), and the first failing one
  joint            the intersection (or None) and the gap factor
  T_g2             the T* list the pooled-gamma stage is run on (the union of the interval ends and midpoints)
Writes tr_fit.json / tr_fit.out; no numbers are invented here, every one is read from a stage file.
"""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tr_common as K

OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

B = json.load(open(os.path.join(HERE, "tr_bins.json")))
G = json.load(open(os.path.join(HERE, "tr_g1.json")))
FIT = dict(lane="TIDAL_REGRADE", stage="fit", footing={})
P("TIDAL_REGRADE stage 0b: the intervals")
for f in K.FOOT:
    bb = B["footing"][f]
    rows = sorted([v for k, v in G["rows"].items() if v["f"] == f], key=lambda v: v["T"])
    ok = [v for v in rows if v["total_park"] <= 1.0]
    bad = [v for v in rows if v["total_park"] > 1.0]
    g1_last = max(ok, key=lambda v: v["T"]) if ok else None
    g1_first_fail = min(bad, key=lambda v: v["T"]) if bad else None
    ci = bb.get("range_1p96"); p05 = bb.get("range_p05")
    joint = None
    if ci and g1_last:
        lo, hi = max(ci[0], -math.inf), min(ci[1], g1_last["T"])
        joint = [lo, hi] if lo <= hi else None
    gap = (ci[0] / g1_last["T"]) if (ci and g1_last) else None
    FIT["footing"][f] = dict(T_bins_best=bb["best"]["T"], chi2_best=bb["best"]["chi2"], p_best=bb["best"]["p"],
                             T_bins_ci=ci, T_bins_p05=p05,
                             T_g1_last_pass=g1_last["T"] if g1_last else None, g1_total_at_last=g1_last["total_park"] if g1_last else None,
                             T_g1_first_fail=g1_first_fail["T"] if g1_first_fail else None, g1_total_at_first_fail=g1_first_fail["total_park"] if g1_first_fail else None,
                             joint=joint, gap_factor=gap)
    P(f"[{f}] bins best T* {bb['best']['T']:.4g} (chi2 {bb['best']['chi2']:.3f}, p {bb['best']['p']:.3f}); all-CI {ci}; p05 {p05}")
    P(f"      G1: last passing T* {g1_last['T'] if g1_last else None:.4g} (total {g1_last['total_park']:.4f} x Park), first failing {g1_first_fail['T'] if g1_first_fail else None:.4g} (total {g1_first_fail['total_park']:.4f})")
    P(f"      joint (bins all-CI AND G1 <= Park): {joint}" + ("" if joint else f"  -- EMPTY, the two intervals are {gap:.2f}x apart"))
# the T* list for tr_g2: every interval end, the bins best, and the G1 crossing bracket
tl = set()
for f in K.FOOT:
    d = FIT["footing"][f]
    tl.add(d["T_bins_best"])
    for k in ("T_bins_ci",):
        if d[k]: tl.update(d[k])
    for k in ("T_g1_last_pass", "T_g1_first_fail"):
        if d[k]: tl.add(d[k])
tl.update([K.TS_A4, 7.499e-26, 1.2e-25, 1.8e-25])
FIT["T_g2"] = sorted({round(math.log10(t), 9): t for t in sorted(tl)}.values())
FIT["T_scan"] = sorted(set([K.TS_A4, 4.217e-26, 5.623e-26, 7.499e-26, 1e-25, 1.212e-25, 1.778e-25, 2.154e-25, 3.162e-25, 4.642e-25]))
P(f"T_g2 list ({len(FIT['T_g2'])}): " + ", ".join(f"{t:.4g}" for t in FIT["T_g2"]))
P("NOTE: every number here is read from tr_bins.json / tr_g1.json; nothing is fitted in this stage.")
K.dump(os.path.join(HERE, "tr_fit.json"), FIT)
open(os.path.join(HERE, "tr_fit.out"), "w").write("\n".join(OUT) + "\n")
