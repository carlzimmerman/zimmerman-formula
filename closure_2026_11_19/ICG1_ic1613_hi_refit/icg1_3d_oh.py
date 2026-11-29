#!/usr/bin/env python3
"""ICG1 amendment A7 (reported diagnostic): the 3D free fit repeated with Oh 2015's centre, PA 73.7 and Vsys -232.2
(instead of fit F's centre / PA, which wandered to PA 50 and 160" from the optical centre), at i in {20, 30, 40, 48, 55}.
Same model and caps as icg1_3d.py. No law.   OMP_NUM_THREADS=1 python3 -I -B icg1_3d_oh.py -> icg1_3d_oh.json / .out"""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import icg1_3d as D, icg1_tr as T
def main():
    d3 = json.load(open(os.path.join(T.HERE, "icg1_3d.json")))
    g = dict(x0=0.0, y0=0.0, pa=T.OH_PA, inc=48.0)
    cb = D.Cube(g, T.OH_VSYS)
    # orientation check: PA or PA+180 from the 2D Oh-geometry curve sign
    d2 = json.load(open(os.path.join(T.HERE, "icg1_2d.json"))); V2 = np.array(d2["GH"]["O"]["V"]); pa = d2["GH"]["O"]["geom"]["pa"]
    cb.g["pa"] = pa
    S0 = np.full(len(D.NODES), 8.0); res = {}
    V0 = np.clip(np.interp(D.NODES, d2["GH"]["O"]["R"], V2) * math.sin(math.radians(48)), 0.5, 140)
    for inc in (20, 30, 40, 48, 55):
        Vn, Sn, chi, r = D.fit_free(cb, inc, np.clip(V0 / math.sin(math.radians(inc)), 0.5, 140), S0)
        res[str(inc)] = dict(V=Vn.tolist(), S=Sn.tolist(), chi=chi)
        D.P(f"  Oh geometry (PA {pa:.1f}) free i {inc}: chi2 {chi:.0f}  V {np.round(Vn,1).tolist()}")
    ch = np.array([res[k]["chi"] for k in res]); chired = ch.min() / (cb.vox.sum() - 24)
    d = (ch - ch.min()) / T.PPB / chired
    D.P(f"  Oh geometry: Delta chi2 (per beam / chi2_red {chired:.3f}) by i {list(res)}: {np.round(d,1).tolist()}; "
        f"F-geometry best chi2 {min(v['chi'] for v in d3['free'].values()):.0f} vs Oh-geometry best {ch.min():.0f}")
    res["dchi"] = d.tolist()
    json.dump(res, open(os.path.join(T.HERE, "icg1_3d_oh.json"), "w"), indent=1)
    open(os.path.join(T.HERE, "icg1_3d_oh.out"), "w").write("\n".join(D.OUT) + "\n")
if __name__ == "__main__":
    main()
