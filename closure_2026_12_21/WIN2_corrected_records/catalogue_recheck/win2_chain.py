#!/usr/bin/env python3
"""WIN2: writes the id chains (Gaia DR4 -> DR3 -> DR2) of the 360 published companions and their hosts, every id as text.

Input: a folder with the saved answers of the ESA archive (queries of 2026-12-21; ids sent and received as text):
  x43.json  gaiadr4.dr3_neighbourhood    x32.json  gaiadr3.dr2_neighbourhood    g3.json  gaiadr3.gaia_source
Every listed neighbour is kept, not only the nearest.   python3 -B win2_chain.py FOLDER
"""
import csv, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.join(HERE, "..", "..", "..", "closure_2026_12_18")
x43, x32, g3 = (json.load(open(os.path.join(sys.argv[1], f))) for f in ("x43.json", "x32.json", "g3.json"))
want = []
for p in (os.path.join(W, "WBC14_wbc13_verification", "WBC14_new_v1_1.csv"), os.path.join(W, "WBC16_wbc15_verification", "WBC16_new.csv")):
    for r in csv.DictReader(open(p, newline="")):
        for k in ("third_sid", "sid_A", "sid_B"):
            if r[k] not in want: want.append(r[k])
no = [w for w in want if w not in set(x43["done"])]
n43, n32 = {}, {}
for r in x43["rows"]: n43.setdefault(r["source_id"], []).append(r)
for r in x32["rows"]: n32.setdefault(r["dr3_source_id"], []).append(r)
no += [r["dr3_source_id"] for w in want for r in n43.get(w, []) if r["dr3_source_id"] not in set(x32["done"])]
if no: sys.exit(f"these ids were never asked: {no}")
rows, seen, H, d3 = [], set(), [], {r["source_id"]: r for r in g3["rows"]}
for w in want:
    for r in n43.get(w, [dict(dr3_source_id="", angular_distance="", magnitude_difference="", probable_match="")]):
        for q in n32.get(r["dr3_source_id"], [dict(dr2_source_id="", angular_distance="", magnitude_difference="")]):
            rows.append(dict(dr4_source_id=w, dr3_source_id=r["dr3_source_id"], d43_mas=r["angular_distance"], dmag43=r["magnitude_difference"], probable_match=r["probable_match"],
                             dr2_source_id=q["dr2_source_id"], d32_mas=q["angular_distance"], dmag32=q["magnitude_difference"]))
        i = r["dr3_source_id"]
        if i in d3 and i not in seen: seen.add(i); H.append(dict(dr3_source_id=i, **{k: d3[i][k] for k in ("ra", "dec", "pmra", "pmdec", "parallax", "parallax_error", "phot_g_mean_mag", "astrometric_params_solved")}))
for name, R in (("win2_id_chain.csv", rows), ("win2_gaia_dr3_values.csv", H)):
    with open(os.path.join(HERE, name), "w", newline="") as f: o = csv.DictWriter(f, list(R[0])); o.writeheader(); o.writerows(R)
print(f"{len(want)} stars, {len(rows)} chain rows, {len(H)} DR3 rows; stars with no DR3 neighbour: {sum(w not in n43 for w in want)}")
