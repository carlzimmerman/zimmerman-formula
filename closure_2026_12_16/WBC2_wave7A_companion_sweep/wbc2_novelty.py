#!/usr/bin/env python3
"""WBC2 novelty cross-match for the 30 reliable+bound candidates."""
import os
import io, json, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd

W = Path(os.environ.get("WBC_WORK", "wbc_work"))  # scratch dir holding the chunk outputs
A = pd.read_csv(W / "wbc2_all_reliable_bound.csv", dtype={"third_sid": "int64", "sid_A": "int64", "sid_B": "int64"})
CATS = {
    "WDS": "B/wds/wds",
    "SUPERWIDE": "J/ApJS/247/66",
    "Tian2020": "J/ApJS/246/4",
    "ER18": "J/MNRAS/480/4884",
    "ER21": "J/MNRAS/506/2269",
    "NESSI": "J/AJ/170/91",
    "Moschella2022": "J/MNRAS/514/1071",
    "GonzalezPayo2023": "J/A+A/670/A102",
}
VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def curl(args, timeout=45):
    return subprocess.run(["curl", "-s", "-m", str(timeout), "-G"] + args, capture_output=True, text=True).stdout


def simbad(ra, dec, r=0.0011):
    q = (f"SELECT main_id,otype,ra,dec FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec),"
         f"CIRCLE('ICRS',{ra},{dec},{r}))=1")
    for a in range(3):
        out = curl(["https://simbad.cfa.harvard.edu/simbad/sim-tap/sync", "--data-urlencode", "REQUEST=doQuery",
                    "--data-urlencode", "LANG=ADQL", "--data-urlencode", "FORMAT=csv", "--data-urlencode", "QUERY=" + q])
        if out.startswith("main_id"):
            names = []
            for line in out.strip().split("\n")[1:]:
                if line.strip():
                    names.append(line.split(",")[0].strip('"'))
            return ";".join(names)
        time.sleep(2)
    return "ERR"


def viz_cat(cat, ra, dec, rs=0.08):
    args = [VIZ, "--data-urlencode", f"-source={cat}", "--data-urlencode", f"-c={ra} {dec}",
            "--data-urlencode", f"-c.rs={int(rs * 3600)}", "--data-urlencode", "-out.max=50"]
    out = curl(args)
    rows = [l for l in out.split("\n") if l and not l.startswith("#") and not l.startswith("-")]
    # first non-comment line is header
    if len(rows) <= 1:
        return 0, ""
    return len(rows) - 1, "\n".join(rows[:4])


def one(i):
    r = A.iloc[i]
    ra, dec = float(r.ra), float(r.dec)
    rec = dict(idx=i, chunk=r.chunk, pair_id=int(r.pair_id), third_sid=int(r.third_sid), G=float(r.G),
               th_min=float(r.th_min), sep_AU=float(r.sep_AU), d_pc=float(r.d_pc), bound_ratio=float(r.bound_ratio),
               sid_A=int(r.sid_A), sid_B=int(r.sid_B))
    rec["simbad_C"] = simbad(ra, dec)
    hits = {}
    for name, cat in CATS.items():
        n, txt = viz_cat(cat, ra, dec)
        hits[name] = n
        if n:
            rec["hit_" + name] = txt[:1200].replace("\n", " || ")
    rec.update({"n_" + k: v for k, v in hits.items()})
    return rec


if __name__ == "__main__":
    res = []
    with ThreadPoolExecutor(max_workers=5) as ex:
        for i, rec in enumerate(ex.map(one, range(len(A)))):
            res.append(rec)
            print(i, rec["chunk"], rec["pair_id"], rec["simbad_C"][:80], {k: rec["n_" + k] for k in CATS}, flush=True)
    R = pd.DataFrame(res)
    R.to_csv(W / "wbc2_novelty_matrix.csv", index=False)
    print("wrote", W / "wbc2_novelty_matrix.csv")
