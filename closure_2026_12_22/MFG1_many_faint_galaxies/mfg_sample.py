#!/usr/bin/env python3
"""MFG1: the list of galaxies and clusters. Without --open no cluster distance is computed or printed: only galaxy masses, sizes, distances and cluster brightnesses.
  python3 -I mfg_sample.py QUERYDIR            writes mfg_sample_blind.json
  python3 -I mfg_sample.py QUERYDIR --open     adds the projected distances (kpc), measured from the catalogues' sky positions; writes mfg_sample.json
QUERYDIR holds the answers of the VizieR queries listed in README.md. Cluster mass: 2 x V light. kappa = 1/2 FITTED. Adopts nothing."""
import json, os, re, sys
import numpy as np
Q = sys.argv[1]; OPEN = "--open" in sys.argv; HERE = os.path.dirname(os.path.abspath(__file__))
f = lambda s: float(s) if s.strip() else np.nan
def rd(p): return [l.rstrip("\n").split("\t") for l in open(os.path.join(Q, p)) if l.strip() and not l.startswith("#")][3:]
def deg(s, ra=False): a = [float(x) for x in s.strip().replace("+", "").replace("-", "").replace(":", " ").split()]; v = a[0] + a[1] / 60 + (a[2] if len(a) > 2 else 0) / 3600; return v * 15 if ra else (-v if "-" in s else v)
U = {re.sub(r"\s+", "", r[0]).upper(): dict(name=r[0].strip(), ra=deg(r[1], True), de=deg(r[2]), a=f(r[3]), q=f(r[4]), B=f(r[6]) - (f(r[5]) if r[5].strip() else 0), TT=r[9].strip(), mcl=r[10].strip(), D=f(r[11]), fD=r[12].strip(), K=f(r[13]), HI=f(r[14]), th=f(r[15]), md=r[16].strip()) for r in rd("ungc.tsv")}
EL = [(r[0].strip(), float(r[2]), float(r[3]), f(r[6]), f(r[8]) / 1000) for r in rd("elves.tsv")]
def find(n):
    """catalogue name of Georgiev or Sharina -> name in the Updated Nearby Galaxy Catalogue"""
    n = n.strip().upper().replace(" ", ""); c = [n]
    m = re.match(r"^E(\d+)-?(\d+)?$", n)
    if m and m[2]: c += [f"ESO{int(m[1]):03d}-{int(m[2]):03d}", f"ESO{int(m[1]):03d}-{int(m[2]):02d}"]
    m = re.match(r"^(UA|U|N|KKH|KKS|KK|KDG|DDO|IC)(\d+)$", n)
    if m: p = {"UA": "UGCA", "U": "UGC", "N": "NGC"}.get(m[1], m[1]); c += [f"{p}{int(m[2]):0{w}d}" for w in (1, 2, 3, 4, 5)]
    c += {"HOIX": ["HOLMIX", "HOIX"], "UA438": ["UGCA438"], "DDO78": ["DDO078"], "SC22": ["SC22", "SCULPTOR-DE1"], "KKS55": ["KKS55", "[KK2000]55", "KKS055"], "U7369": ["UGC07369"], "U3974": ["UGC03974", "DDO047"], "DDO113": ["DDO113", "UGCA276"], "KK17": ["KK017"], "KK16": ["KK016"], "KK65": ["KK065"], "KK84": ["KK084"], "KK27": ["KK027"], "D565-06": ["D565-06", "AGC198507", "LEOSPUR"]}.get(n, [])
    return next((U[x] for x in c if x in U), None)
def galaxy(g):
    """stellar mass and circular effective radius: measured by ELVES where it has the galaxy, else from K light and the Holmberg isophote (rules set on the galaxies in both)"""
    d = [np.hypot((g["ra"] - e[1]) * np.cos(np.radians(g["de"])), g["de"] - e[2]) * 3600 for e in EL]; i = int(np.argmin(d)); e = EL[i] if d[i] < 40 else None; re_ = 0.92 * g["a"] / 2 * 60 * g["D"] / 206.265 * np.sqrt(g["q"])
    return dict(logM=e[3] if e and np.isfinite(e[3]) else g["K"] - 0.36, Re=e[4] if e and np.isfinite(e[4]) else re_, src="ELVES" if e and np.isfinite(e[4]) else "rule", eM=0.2 if e and np.isfinite(e[3]) else 0.35, eR=0.08 if e and np.isfinite(e[4]) else 0.22)
geoD = {r[1].strip(): f(r[2]) for r in rd("geo_clusters.tsv")}; miss, gal, out = set(), {}, []
def add(src, gname, cid, V, col, Dold, ra=None, de=None, rp=None):
    g = find(gname)
    if g is None or not np.isfinite(g["D"]): miss.add(gname); return
    k = g["name"]; gal.setdefault(k, dict(galaxy(g), D=g["D"], HI=g["HI"], th=g["th"], TT=g["TT"], md=g["md"], src2=src))
    if gal[k]["src2"] != src: return                                                         # Georgiev first; Sharina only for galaxies Georgiev does not have
    V2 = V - 5 * np.log10(g["D"] / Dold) if Dold else V; c = dict(gal=k, id=cid, V=round(V2, 2), col=col, m=float(2 * 10 ** (-0.4 * (V2 - 4.83))), src=src)
    if OPEN and ra is not None: c["R"] = float(np.hypot((ra - g["ra"]) * np.cos(np.radians(g["de"])), de - g["de"]) * 3600 / 206.265 * g["D"]); c["arcsec"] = float(c["R"] / g["D"] * 206.265); c["Rcat"] = rp * g["D"] / Dold if rp is not None and Dold else rp
    out.append(c)
P = {}
if OPEN: P = {r[0].strip(): r for r in rd("geo_places.tsv")}; PS = {i: r for i, r in enumerate(rd("sha_places.tsv"))}
for t, n, D, col, V, lm in rd("geo_clusters.tsv"):
    n = n.strip(); g = re.sub(r"-\d+$", "", n); p = P.get(n); add("G", g, n, f(V), f(col), f(D), *((deg(p[1], True), deg(p[2]), f(p[3])) if p else ()))
Dsh = {}
for r in rd("sha_gal.tsv"):
    for nm in r[1].split(","): Dsh[nm.strip().upper()] = f(r[3])
for i, (n, rh, V, col) in enumerate(rd("sha_clusters.tsv")):
    g = re.sub(r"-\d+-\d+$", "", n.strip()); g = {"E490-017": "E490-17"}.get(g, g); p = PS.get(i) if OPEN else None; k = g.upper(); Do = Dsh.get(k) or next((v for q, v in Dsh.items() if q.replace("-", "").lstrip("0") == k.replace("-", "")), None); add("S", g, n.strip(), f(V), f(col), Do, *((deg(p[1], True), deg(p[2]), f(p[3])) if p else ()))
use = lambda c: 0.7 <= c["col"] <= 1.0 and c["V"] <= -6 and 6.0 <= gal[c["gal"]]["logM"] <= 9.0 and c["gal"] not in ("HolmIX",) and np.isfinite(gal[c["gal"]]["Re"])
sel = [c for c in out if use(c)]
print("not matched:", sorted(miss)); print(len(out), "clusters matched,", len(sel), "used, in", len({c["gal"] for c in sel}), "galaxies;", sum(c["src"] == "G" for c in sel), "from Georgiev")
for k in sorted({c["gal"] for c in sel}, key=lambda k: gal[k]["logM"]):
    g = gal[k]; print(f"  {k:16s} log M {g['logM']:.2f} Re {g['Re']:.2f} ({g['src']}) D {g['D']:.2f} HI {g['HI']} tidal index {g['th']} {g['src2']}: M_V", " ".join("%.1f" % c["V"] for c in sorted(sel, key=lambda c: c["V"]) if c["gal"] == k))
json.dump(dict(dict(galaxies={k: gal[k] for k in {c["gal"] for c in sel}}, clusters=sel), **(dict(all=[c for c in out if c["gal"] in {x["gal"] for x in sel}]) if OPEN else {})), open(os.path.join(HERE, "mfg_sample.json" if OPEN else "mfg_sample_blind.json"), "w"), indent=0)
