#!/usr/bin/env python3
"""RAW13c step A: RAW13b's and GDC1's own extraction (texts exec'd, read only) with one change: a photon counts only if the exposure at its pixel is above zero. Adopts nothing.
    python3 raw13c_extract.py b|g --shard=k/n        -> tmp/prof (RAW13b's 631 targets) or tmp/gdc/prof (GDC1's);      python3 raw13c_extract.py ka  -> tmp/ka.json: 12 old profiles rebuilt with the filter off"""
import glob, json, os, sys, types; sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); R13B = os.path.join(REPO, "closure_2026_12_09", "RAW13b_g13a_slope_and_emissivity"); GDC = os.path.join(REPO, "closure_2026_12_21", "GDC1_cluster_gas_decider"); TMP = os.path.join(HERE, "tmp"); KEEP = {}
def rep(t, a, b): assert t.count(a) == 1, a; return t.replace(a, b)
def filt(t, h, era, ede, ex, w):
    px, py = w.world_to_pixel_values(era, ede); a, b = np.rint(px).astype(int), np.rint(py).astype(int); k = (a >= 0) & (b >= 0) & (a < ex.shape[1]) & (b < ex.shape[0]); k[k] = ex[b[k], a[k]] > 0; KEEP[int(t)] = [int(len(k)), int(k.sum()), int(h)]; return era[k], ede[k]
def raw13b(on=True, out="prof"):
    t = open(os.path.join(R13B, "raw13b_extract.py")).read(); t = rep(t, 'ede = np.array(ev["RA"], float), np.array(ev["DEC"], float)', 'ede = np.array(ev["RA"], float), np.array(ev["DEC"], float); tot = float(np.nansum(h[0].data))')
    if on: t = rep(t, "_TC.clear(); _TC[t] = (era, ede, ex, w)", "era, ede = FILT(t, tot, era, ede, ex, w); _TC.clear(); _TC[t] = (era, ede, ex, w)")
    t = rep(t, 'OUTD = os.path.join(HERE, "tmp", "prof_cen" if CENT else "prof")', f"OUTD = {os.path.join(TMP, out)!r}"); t = rep(t, "order = order[k_::n_]", 'tt = sorted({need[q["name"]] for q in order}); tt = set(tt[k_::n_]); order = [q for q in order if need[q["name"]] in tt]')
    m = types.ModuleType("raw13b_extract_ro"); m.__file__ = os.path.join(R13B, "raw13b_extract.py"); m.FILT = filt; exec(compile(t, m.__file__, "exec"), m.__dict__); return m
if __name__ == "__main__":
    st = sys.argv[1]
    if st == "b": raw13b().main()
    elif st == "g":
        X = raw13b(); t = open(os.path.join(GDC, "gdc1_extract.py")).read(); t = rep(t, 'X = module(os.path.join(R13B, "raw13b_extract.py"), "raw13b_extract_ro")', "X = XMOD"); t = rep(t, 'json.dump(T, open(os.path.join(HERE, "gdc1_targets.json"), "w"), indent=1)', f'json.dump(T, open({os.path.join(TMP, "gdc", "gdc1_targets.json")!r}, "w"), indent=1)'); t = t.replace('os.path.join(HERE, "tmp", "prof")', repr(os.path.join(TMP, "gdc", "prof"))).replace('os.path.join(HERE, "tmp", "det")', repr(os.path.join(TMP, "gdc", "det")))
        t = rep(t, "SRC_DET = X.DETD; X.DETD = DET", "SRC_DET = os.path.join(%r, 'tmp', 'det'); X.DETD = DET" % GDC); g = {"__name__": "gdc1_extract_ro", "__file__": os.path.join(GDC, "gdc1_extract.py"), "XMOD": X}; exec(compile(t, "gdc1_extract_ro", "exec"), g); g["main"]()
    else:
        X = raw13b(False, "prof_ka"); T, cat = X.targets(); F = sorted(glob.glob(os.path.join(R13B, "tmp", "prof", "*.npz"))); F = [f for f in F if dict(np.load(f))["C_m1.0"].sum() > 50]; F = F[:: len(F) // 12][:12]; want = {str(np.load(f)["name"]) for f in F}; src = X.main.__code__; o = X.targets; r = []
        t = open(os.path.join(R13B, "raw13b_extract.py")).read(); m = raw13b(False, "prof_ka"); t0 = m.main; import inspect
        g = m.__dict__; s = t[t.index("def main():"):t.index('if __name__ == "__main__":')]; s = rep(s, "for T0 in order:", "for T0 in [q for q in order if q['name'] in WANT]:"); g["WANT"] = want; exec(compile(s, "main_ka", "exec"), g); g["main"]()
        for f in F: a, b = dict(np.load(f)), dict(np.load(os.path.join(TMP, "prof_ka", os.path.basename(f)))); r.append((str(a["name"]), max(float(np.abs(a[k] - b[k]).max()) for k in a if k[:2] in ("C_", "X_"))))
        json.dump(r, open(os.path.join(TMP, "ka.json"), "w")); print("KA", len(r), "largest difference", max(x[1] for x in r))
    if KEEP: json.dump(KEEP, open(os.path.join(TMP, f"keep_{st}_{sys.argv[-1].replace('/', '_').replace('--shard=', '')}.json"), "w"))
