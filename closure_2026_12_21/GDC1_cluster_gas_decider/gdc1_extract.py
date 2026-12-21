#!/usr/bin/env python3
"""GDC1 extraction (FROZEN_CRITERIA.md, commit b832a2fdfc): raw eRASS1 radial counts and exposure for clusters that have
published pointed gas (sample P), eFEDS deep gas (E) or HSC lensing (H), with RAW13b's extraction code exec'd read only.
Writes tmp/prof/<set>__<name>.npz here; nothing outside this folder is written.
    python3 -I gdc1_extract.py --shard=k/n        kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import csv, glob, importlib.util, json, math, os, shutil, sys
import numpy as np
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); C9 = os.path.join(REPO, "closure_2026_12_09")
R13B = os.path.join(C9, "RAW13b_g13a_slope_and_emissivity")
def module(path, name):
    argv = sys.argv; sys.argv = [path]; sys.dont_write_bytecode = True
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); sys.argv = argv; return m
X = module(os.path.join(R13B, "raw13b_extract.py"), "raw13b_extract_ro")
OUT = os.path.join(HERE, "tmp", "prof"); DET = os.path.join(HERE, "tmp", "det"); os.makedirs(OUT, exist_ok=True); os.makedirs(DET, exist_ok=True)
SRC_DET = X.DETD; X.DETD = DET                    # detections: copied from RAW13b when present, else made here
COS, sep = X.COS, X.sep_deg
TL = json.load(open(os.path.join(X.E1, "tiles.json")))
HAVE = {int(os.path.basename(d)) for d in glob.glob(os.path.join(X.E1, "[0-9]*")) if len(glob.glob(os.path.join(d, "e?01_*_022_*_c010.fits.gz"))) >= 2}
CEN = {x["srvmap"]: (x["ra_cen"], x["de_cen"]) for v in TL.values() for x in v["tiles"] if x["srvmap"] in HAVE}
CAT = fits.getdata(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"), 1)
CNM = np.array([str(x).strip() for x in CAT["NAME"]]); CRA, CDE, CZ = (np.asarray(CAT[k], float) for k in ("RA", "DEC", "BEST_Z")); CR5 = np.asarray(CAT["R500"], float) / 1e3
XC5 = {"A3158", "A3266", "A644", "ZW1215", "A1644"}
def amin(z): return 1.0 / COS.angular_diameter_distance(z).value * 180 / math.pi * 60
def best_tile(ra, de):
    b = max(((1.8 - max(abs(((ra - a + 180) % 360 - 180) * math.cos(math.radians(de))), abs(de - d))) * 60, t) for t, (a, d) in CEN.items()); return b[1], b[0]
def erass(ra, de, z, rad):
    s = sep(ra, de, CRA, CDE) * 60 + 1e3 * (np.abs(CZ - z) > 0.03); j = int(np.argmin(s)); return j if s[j] <= rad else None
def tsv(f):
    L = [l.rstrip("\n").split("\t") for l in open(f) if not l.startswith("#") and l.strip()]; h = L[0]; r = [x for x in L[3:] if len(x) == len(h)]
    return {k: [x[i].strip() for x in r] for i, k in enumerate(h)}
def targets():
    T = []; xc = [(float(fits.getheader(f, 1)["RA"]), float(fits.getheader(f, 1)["DEC"])) for f in glob.glob(os.path.join(REPO, "real_research", "data", "xcop", "*", "*_fgas_profile.fits"))]
    groups = []                                     # sample P: rows of the published tables, one entry per cluster on the sky
    for r in csv.DictReader(open(os.path.join(REPO, "rebuild_2026_10_22", "GS4_pointed_gas_offset", "gs4_inputs.csv"))):
        try: ra, de, z, mg, r5 = float(r["ra"]), float(r["dec"]), float(r["z"]), float(r["Mgas"]), float(r["R500"]) / 1e3
        except ValueError: continue
        if not all(map(math.isfinite, (ra, de, z, mg, r5))) or z < 0.04 or mg <= 0: continue
        t, m = best_tile(ra, de)
        if m < 1.2 * r5 * amin(z): continue
        row = dict(cat=r["cat"], name=r["name"], z=z, Mgas=mg, R500=r5, h=float(r["h"] or 0.7), Om=float(r["Om"] or 0.3))
        for g in groups:
            if sep(ra, de, g["ra"], g["dec"]) * 60 < 5 and abs(z - g["z"]) < 0.02: g["rows"].append(row); break
        else: groups.append(dict(ra=ra, dec=de, z=z, tile=t, margin=m, rows=[row]))
    for g in groups:
        isx = any(float(sep(g["ra"], g["dec"], a, d)) * 60 < 5 for a, d in xc); j = erass(g["ra"], g["dec"], g["z"], 3.0)
        ra, de = (CRA[j], CDE[j]) if j is not None else (g["ra"], g["dec"])
        T.append(dict(set="X" if isx else "P", name=g["rows"][0]["name"], ra=float(ra), dec=float(de), z=g["z"], R500=float(np.median([r["R500"] for r in g["rows"]])), rows=g["rows"], erass="" if j is None else CNM[j]))
    B = tsv(os.path.join(REPO, "_external_data", "gpc1", "bahar22_table2.tsv"))
    for i in range(len(B["ID"])):
        if B["Mgas500"][i] == "" or B["l_Mgas500"][i] == "<": continue
        ra, de, z = float(B["RAJ2000"][i]), float(B["DEJ2000"][i]), float(B["z"][i]); j = erass(ra, de, z, 1.5) if z >= 0.04 else None
        if j is None or not CAT["MGAS500"][j] > 0: continue
        r5 = float(B["R500"][i]) / amin(z); t, m = best_tile(ra, de)
        if m < 1.2 * r5 * amin(z): continue
        T.append(dict(set="E", name=B["ID"][i], ra=float(CRA[j]), dec=float(CDE[j]), z=z, R500=r5, rows=[dict(cat="eFEDS", name=B["ID"][i], z=z, Mgas=float(B["Mgas500"][i]) * 1e12, R500=r5, h=0.7, Om=0.3)], erass=CNM[j]))
    for c in json.load(open(os.path.join(REPO, "closure_2026_11_19", "ESH1_erass1_independent_shear_outer", "esh1_clusters.json")))["clusters"]:
        if c["flag"] != "assoc" or c["MGAS500"] <= 0: continue
        r5 = c["R500_kpc"] / 1e3; z = c["cat_z"]; t, m = best_tile(c["RA"], c["DEC"])
        if m < 1.2 * r5 * amin(z): continue
        T.append(dict(set="H", name=c["name"], ra=c["RA"], dec=c["DEC"], z=z, R500=r5, rows=[dict(cat="eRASS1", name=c["name"], z=z, Mgas=c["MGAS500"] * 1e11, R500=r5, h=0.7, Om=0.3)], erass="1eRASS " + c["name"], terc=c["tercile_like"]))
    for t in T: t["tile"], t["margin"] = best_tile(t["ra"], t["dec"])
    return T
def main():
    T = targets(); k, n = map(int, [a for a in sys.argv if a.startswith("--shard=")][0][8:].split("/")); tiles = sorted({t["tile"] for t in T}); mine = set(tiles[k::n])
    if k == 0: json.dump(T, open(os.path.join(HERE, "gdc1_targets.json"), "w"), indent=1); print("targets", {s: sum(t["set"] == s for t in T) for s in "PXEH"}, "tiles", len(tiles), flush=True)
    for t in sorted([t for t in T if t["tile"] in mine], key=lambda t: t["tile"]):
        f = os.path.join(OUT, f"{t['set']}__{t['name'].replace(' ', '_').replace('/', '_')}.npz")
        if os.path.exists(f): continue
        d0, d1 = os.path.join(SRC_DET, f"{t['tile']:06d}.npy"), os.path.join(DET, f"{t['tile']:06d}.npy")
        if os.path.exists(d0) and not os.path.exists(d1): shutil.copyfile(d0, d1)
        era, ede, ex, w = X.tile(t["tile"]); s = sep(t["ra"], t["dec"], CRA, CDE); near = (s < 1.5) & (s > 0.05) & (CNM != t["erass"]); cm = []
        for j in np.where(near)[0]:
            if CZ[j] > 0: cm.append((CRA[j], CDE[j], 3.0 * CR5[j] * amin(CZ[j]) / 60))
        ps = X.detect(t["tile"]); ds = sep(t["ra"], t["dec"], ps[:, 0], ps[:, 1]) if len(ps) else np.zeros(0); ps = ps[(ds <= X.CAP / 60 + 0.05) & (ds > 0.1 * t["R500"] * amin(t["z"]) / 60)]
        O = X.profile(dict(z=t["z"]), t["ra"], t["dec"], era, ede, ex, w, cm, ps, np.zeros((0, 2)))
        np.savez(f + f".{os.getpid()}.npz", name=t["name"], z=t["z"], R500=t["R500"], Mgas500=t["rows"][0]["Mgas"], n_ps=len(ps), n_cm=len(cm), **O); os.replace(f + f".{os.getpid()}.npz", f)
        print(t["set"], t["name"], "tile", t["tile"], f"margin {t['margin']:.0f}'", "events < R500", int(O["C_m1.0"][: int(t["R500"] / 0.02)].sum()), flush=True)
if __name__ == "__main__": main()
