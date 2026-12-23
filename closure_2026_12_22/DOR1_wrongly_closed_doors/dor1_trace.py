#!/usr/bin/env python3
"""DOR1 step 1: for every road, which faulty inputs do its programs read? A text search of each lane's programs (.py .c .sh) and pages (.md) for the marks each fault leaves.
A hit is a flag, not a verdict: roads.py must answer every program flag. The folders RDS1 and RGS1 are never opened.     python3 -B dor1_trace.py -> dor1_trace.tsv     Information only."""
import os, re, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); from dor1_roads import ANS, ROADS
MARK = {"F1": r"syn14|syn15_|edge.?on|blw3_|brc3_", "F2": r"clf1_|clf2_|held in place", "F3": r"3[,]?833(?!\d)", "F4": r"desi_dr1_bgs_groups|BGS.*group", "F5": r"limber_ratio|limber|lens_kernel", "F6": r"raw13b|A4_gas|raw13_|prx1_g13a", "F7": r"act_dr6|ilc_actplanck|ymap", "F8": r"1\.1375|1\.1575|raw2_|dr4first|gamma_v", "F9": r"sho30\.py|law.?off.*growth|lambda K\^2.*growth",
        "F10": r"lr_lenses|iso1_g11a|mc_g11a|krr1|fc_model|nwt14_response|nwt4_g11a|G11a", "F11": r"zn4_shapes|zn4_|zn1_|g13a|lfx1", "F12": r"66\.4", "F13": r"DELOG|0\.067.*DESI|lip1\.py"}
rows = []
for r in ROADS:
    for lane in r["folders"]:
        p = os.path.join(REPO, lane); assert os.path.isdir(p), lane; assert "RDS1" not in lane and "RGS1" not in lane; hit = {}
        for d, sub, fs in os.walk(p):
            sub[:] = [s for s in sub if s not in ("cache", "data", "raw") and "RDS1" not in s and "RGS1" not in s]
            for f in fs:
                k = "program" if f.endswith((".py", ".c", ".sh")) else "page" if f.endswith(".md") else None; q = os.path.join(d, f)
                if k is None or os.path.getsize(q) > 2e6: continue
                t = open(q, errors="ignore").read()
                for m, x in MARK.items():
                    if re.search(x, t, re.I): hit.setdefault(m, set()).add(k)
        rows.append((r["id"], lane, " ".join(sorted((m for m in hit if "program" in hit[m]), key=lambda m: int(m[1:]))) or "-", " ".join(sorted((m for m in hit if "program" not in hit[m]), key=lambda m: int(m[1:]))) or "-"))
open(os.path.join(HERE, "dor1_trace.tsv"), "w").write("road\tlane folder\tfaults named in its programs\tnamed in its pages only\n" + "\n".join("\t".join(x) for x in rows) + "\n"); print(len(rows), "lane folders searched")
D = {r["id"]: {f for q in r["deciders"] for f in q["fault"].split()} for r in ROADS}; bad = [(i, l, f) for i, l, p, g in rows for f in p.split() if f != "-" and f not in D[i] and (i, f) not in ANS]; n = sum(len(p.split()) for _, _, p, _ in rows if p != "-"); print(f"{n} program flags; without an answer in dor1_roads.py: {len(bad)}", bad or ""); sys.exit(1 if bad else 0)
