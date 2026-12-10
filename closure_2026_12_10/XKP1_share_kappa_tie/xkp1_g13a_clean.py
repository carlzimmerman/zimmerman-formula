#!/usr/bin/env python3
"""XKP1 step 5, G13a clean carry (DEPARTURES.md D4): RTG13's carried statistic with the TIE's own A, pred, s (cache_g13a,
X = 16/3) and RTG13's committed carrier sizes D_gen / D_strict (rtg13_carry.json, computed at the grader's native share).
Reason: rtg13_carry's miscentring bracket differences EFF runs made at the native share against the BASE cell, so run on the
tie cells it books the share shift itself as a carrier (carry_tie/ shows miscentring 0.0032 -> 0.0153 in A). The clean
estimate keeps the carriers as RTG13 stated them. SHIFT: (A - pred - D)/s; WIDEN: (A - pred)/sqrt(s^2 + D^2). Line: Z <= 2
in both h cells at a graded f* (ZN4's frozen line). Adopts nothing."""
import os, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "../.."))
N = json.load(open(os.path.join(REPO, "closure_2026_12_03/RTG13_red_team_cluster_shear/rtg13_carry.json")))["cells"]
L = ["XKP1 G13a clean carry: tie cells (X = 16/3) with RTG13's committed carriers"]; OUT = {}
for ft in ("canonical", "alt"):
    W = {}
    for fs in ("0.034", "0.0615"):
        T = json.load(open(os.path.join(HERE, "cache_g13a", f"TIE_{fs}.json")))["cells"][ft]
        for h in ("h0672", "h0686"):
            n = N[f"{ft}|{fs}|{h}"]; t = T[h]["G-OUT-M3"]; m = t["meas"] - t["pred"]; s = t["s"]
            r = dict(Z0=(m / s), shift_gen=(m - n["D_gen"]) / s, shift_strict=(m - n["D_strict"]) / s,
                     wide_gen=m / math.hypot(s, n["D_gen"]), wide_strict=m / math.hypot(s, n["D_strict"]),
                     native=dict(shift_gen=n["shift_gen"], wide_gen=n["wide_gen"], Z0=n["Z0"]))
            W[(fs, h)] = r; OUT[f"{ft}|{fs}|{h}"] = r
            L.append(f"  {ft:9s} f* {fs:6s} {h}: Z0 {r['Z0']:+.3f} (native {n['Z0']:+.3f}); SHIFT gen {r['shift_gen']:+.3f} (native {n['shift_gen']:+.3f});"
                     f" WIDEN gen {r['wide_gen']:+.3f} (native {n['wide_gen']:+.3f}); SHIFT strict {r['shift_strict']:+.3f}")
    for stat in ("shift_gen", "wide_gen", "shift_strict", "wide_strict"):
        under = {fs: all(W[(fs, h)][stat] <= 2 for h in ("h0672", "h0686")) for fs in ("0.034", "0.0615")}
        word = "FAILS" if not any(under.values()) else ("NOT DECIDED (RED TEAM)" if not all(under.values()) else "PASSES")
        OUT[f"{ft}|word|{stat}"] = word
        L.append(f"  {ft} {stat}{' (primary)' if stat == 'shift_gen' else ''}: {word}; under the line at f* 0.034 {under['0.034']}, 0.0615 {under['0.0615']}")
print("\n".join(L)); json.dump(OUT, open(os.path.join(HERE, "xkp1_g13a_clean.json"), "w"), indent=1)
open(os.path.join(HERE, "xkp1_g13a_clean.out"), "w").write("\n".join(L) + "\nexit 0\n")
