#!/usr/bin/env python3
"""ESH1 inputs: parse Okabe et al. 2025 (arXiv 2503.09952, eRASS1 x HSC-SSP S19A) Table (cluster names, z, richness,
M500^WL, M200^WL, c200^WL, misassociation / poor-fit flags) from the arXiv TeX source, and match every cluster to the
eRASS1 primary catalogue v3.2 (MGAS500, R500, M500, FGAS500) by name. Also records the record's M3 tercile threshold
(top MGAS500 tercile of X7's 326 KiDS clusters) and which HSC clusters would fall in it. Data only: no model here.
    python3 -I esh1_inputs.py <path to aa53708-25corr.tex>
Writes esh1_clusters.json in this folder."""
import os, re, sys, json
import numpy as np
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
T = open(sys.argv[1]).read()
i0 = T.index(r"\label{table:cog1}"); i1 = T.index(r"\end{longtable}", i0); B = T[i0:i1]
rows = re.split(r"\n\s*(?=J\d{6}\.\d[+-]\d{6})", B)[1:]
def num(s):
    s = s.strip().strip("$")
    if s in ("-", ""): return None
    m = re.match(r"([0-9.]+)(?:_\{-([0-9.]+)\}\^\{\+([0-9.]+)\}|\\pm([0-9.]+))?", s)
    return float(m.group(1))
out = []
for r in rows:
    name = re.match(r"(J\d{6}\.\d[+-]\d{6})", r).group(1)
    flag = "misassoc" if r"\tablefootmark{*}" in r.split("&")[0] else "poorfit" if r"natural" in r.split("&")[0] else "assoc"
    cells = [c.strip() for c in re.sub(r"\\\\\s*$", "", r.strip()).split("&")]
    z, lam, m500, m200, c200 = (num(c) for c in cells[2:7])
    out.append(dict(name=name, flag=flag, z=z, lam=lam, M500WL=m500, M200WL=m200, c200WL=c200))
assert len(out) == 78, len(out)
E = fits.open(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"))[1].data
idx = {str(s).strip().replace("1eRASS ", ""): k for k, s in enumerate(E["NAME"])}
X = np.load(os.path.join(REPO, "rebuild_2026_10_22", "X7_cluster_core_significance", "x7_measure_percluster.npz"))
q13, q23 = np.quantile(np.asarray(X["Mgas500"], float), [1 / 3, 2 / 3])
nm = 0
for o in out:
    k = idx.get(o["name"])
    o["in_primary"] = k is not None
    if k is None: continue
    nm += 1
    o.update(cat_z=float(E["BEST_Z"][k]), MGAS500=float(E["MGAS500"][k]), R500_kpc=float(E["R500"][k]), M500cat=float(E["M500"][k]),
             FGAS500=float(E["FGAS500"][k]), RA=float(E["RA"][k]), DEC=float(E["DEC"][k]))
    o["tercile_like"] = int(np.digitize(o["MGAS500"] * 1e11, [q13, q23]))   # catalogue MGAS500 in 1e11 M_sun; X7 in M_sun
fl = {f: sum(1 for o in out if o["flag"] == f) for f in ("assoc", "poorfit", "misassoc")}
a63 = [o for o in out if o["flag"] == "assoc"]
zb = {"z>0.4": [o for o in a63 if o["z"] > 0.4], "0.2<z<=0.4": [o for o in a63 if 0.2 < o["z"] <= 0.4], "0.1<z<=0.2": [o for o in a63 if 0.1 < o["z"] <= 0.2]}
summ = dict(n_rows=len(out), flags=fl, matched_primary=nm, X7_Mgas500_tercile_edges=[float(q13), float(q23)],
            zbins={k: dict(n=len(v), matched=sum(o["in_primary"] for o in v), M3_like=sum(o.get("tercile_like") == 2 for o in v),
                           median_MGAS500=float(np.median([o["MGAS500"] for o in v if o["in_primary"]])) if v else None) for k, v in zb.items()},
            all63_M3_like=sum(o.get("tercile_like") == 2 for o in a63), max_dz_cat=max(abs(o["z"] - o["cat_z"]) for o in out if o["in_primary"]), dz_gt_0p02=[(o["name"], o["flag"], o["z"], o["cat_z"]) for o in out if o["in_primary"] and abs(o["z"] - o["cat_z"]) > 0.02])
print(json.dumps(summ, indent=1))
json.dump(dict(summary=summ, clusters=out), open(os.path.join(HERE, "esh1_clusters.json"), "w"), indent=1)
