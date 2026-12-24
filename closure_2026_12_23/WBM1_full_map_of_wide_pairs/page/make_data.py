#!/usr/bin/env python3
"""Everything the map page draws, from the committed tables and outputs.   python3 -B make_data.py  -> rows.json, charts.json"""
import csv, json, os, subprocess
H = os.path.dirname(os.path.abspath(__file__)); L = os.path.join(H, "..", ".."); R = os.path.join(L, "..")
on = set(subprocess.run(["git", "ls-tree", "-r", "-d", "--name-only", "origin/main"], cwd=os.path.abspath(R), capture_output=True, text=True).stdout.split("\n")); rows = []
for b in range(1, 8):
    for r in csv.DictReader(open(os.path.join(H, "..", "audit", "B%d.csv" % b))):
        p = r["path"].strip("/"); rows.append(dict(lane=r["lane"], date=r["date"], angle=r["angle"], sample=r["sample"], question=r["question"], numbers=r["numbers"], page=r["word_on_page"], word=r["audit_word"], why=r["why"], path=p, on=int(p in on)))
rows.sort(key=lambda r: r["date"], reverse=True); json.dump(rows, open(os.path.join(H, "rows.json"), "w"), separators=(",", ":"))
P = json.load(open(os.path.join(L, "WBM3_orbit_sizes_from_positions", "wbm3_profile.json"))); W2 = json.load(open(os.path.join(L, "WBM2_every_repair_at_once", "wbm2.json"))); W3 = json.load(open(os.path.join(L, "WBM3_orbit_sizes_from_positions", "wbm3_sky.json")))
share = lambda z: [round(z["rN"] / (z["rN"] - z["rB"]), 3), round(z["eN"] / (z["rN"] - z["rB"]), 3)]
C = {"profile": P, "choices": []}
for n, v in [(k, v) for k, v in W3.items() if k != "law"] + [("WBM2 main", W2["main"])] + list(W2["vote"].items()) + list(W2["shown"].items()):
    C["choices"].append(dict(name=n, word=v["word"], canonical=share(v["canonical"]), alt=share(v["alt"])))
json.dump(C, open(os.path.join(H, "charts.json"), "w"), indent=1); print(len(rows), "rows,", sum(r["on"] for r in rows), "on origin;", len(C["choices"]), "choices"); print({c["name"]: c["canonical"] + c["alt"] for c in C["choices"]})
