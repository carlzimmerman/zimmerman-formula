#!/usr/bin/env python3
"""Print a one-screen summary of finished MBF2 runs (final f_avg per radius, up/down at 30 kpc, fail/stop)."""
import json, glob, sys
for fn in sorted(glob.glob(sys.argv[1] + "/*.json")):
    d = json.load(open(fn)); h = d["hist"][-1]
    s = " ".join(f"{float(k):g}:{v['avg']:.3f}" for k, v in h["f"].items() if v)
    v30 = h["f"].get("30.0")
    ud = f"30up/dn {v30['up']:.2f}/{v30['down']:.2f}" if v30 else ""
    print(f"{fn.split('/')[-1][:-5]:55s} t={h['t_gyr']:.1f} {s} {ud} fail={bool(d['fail'])} stop={bool(d.get('stop'))}")
