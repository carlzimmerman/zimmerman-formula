#!/usr/bin/env python3
"""LDR1 KA2 joined over seeds. -> tmp/ka2.json"""
import glob, json, os; import numpy as np; T = os.path.join(os.path.dirname(os.path.abspath(__file__)), "tmp"); o = []
for b in range(6):
    D = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(T, f"mock_{b}_*.json")))]; r = np.array([x for d in D for x in d["raw"]]); m, s = np.exp(r[:, 0].mean()), r[:, 0].std() / len(r) ** .5; c = np.mean(np.abs(r[:, 0]) < r[:, 1]); o.append(dict(back=m, err=s, cover=float(c), n=len(r), scatter=float(r[:, 0].std()), quoted=float(r[:, 1].mean()), ok=bool(abs(m - 1) < .05 and .55 <= c <= .80))); print(f"KA2 bin {b}: {len(r)} mocks, planted {D[0]['N']}, back {m:.3f} +- {s:.3f}, quoted error {r[:, 1].mean():.3f}, scatter {r[:, 0].std():.3f}, covers {c:.2f}: {'PASS' if o[-1]['ok'] else 'FAIL'}")
json.dump(o, open(os.path.join(T, "ka2.json"), "w"))
