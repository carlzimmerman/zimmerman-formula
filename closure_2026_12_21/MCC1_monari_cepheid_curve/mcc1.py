#!/usr/bin/env python3
"""MCC1: measurement files and shape rows for Monari 2026 (arXiv:2612.31334), criteria FROZEN_CRITERIA.md (83ce5ecb25).

  python3 -B mcc1.py --files    write the measurement files (values of criteria section 1) and the two planted files
  python3 -B mcc1.py --shape    the information rows of section 3 (form B's sealed RM-v curve and the fitted NFW)
The scorers are run separately, unedited. kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing.
"""
import importlib.util, json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
R = [8.0, 10.5, 13.0, 16.0, 19.0, 20.0, 22.0]
T2 = {  # value, plus, minus (Table 2)
    "external": dict(R0=8.076, v0=(230.8, 1.2, 1.0), V=[(230.9, 1.2, 1.0), (223.0, 1.3, 1.2), (231.0, 1.3, 1.1), (223.5, 1.5, 1.4), (216.5, 2.9, 3.0), (217.9, 2.8, 2.8), (222.5, 4.8, 5.1)],
                     rise=(8.0, 1.1, 1.1), beta=(-0.172, 0.036, 0.034)),
    "uniform": dict(R0=7.859, v0=(226.1, 1.3, 1.1), V=[(226.0, 1.3, 1.1), (219.2, 1.5, 1.2), (226.9, 1.4, 1.2), (218.9, 1.7, 1.5), (213.4, 3.7, 3.6), (213.9, 3.2, 3.3), (215.7, 5.3, 5.6)],
                    rise=(7.7, 1.1, 1.0), beta=(-0.162, 0.042, 0.043)),
}
sym = lambda t: 0.5 * (t[1] + t[2])


def mwb1():
    sp = importlib.util.spec_from_file_location("mwb1_score", os.path.join(ROOT, "closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py"))
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m, m.Sealed(m.load_sealed())


def head(idv, R0):
    return {"id": idv, "R0_kpc": R0, "gaia_release": "DR4", "published": "2026-12-18", "ref": "arXiv:2612.31334"}


def files():
    def w(name, A):
        json.dump(A, open(os.path.join(HERE, name), "w"), indent=1); print("wrote", name)
    for k, d in T2.items():
        V = [t[0] for t in d["V"]]; s = [sym(t) for t in d["V"]]
        for tag, nf in (("", 0.0), ("_sys3", 3.0 / 225.0)):
            A = head(f"Monari26 {k} priors, curve{tag}", d["R0"]); A["curve"] = {"R": R, "V": V, "sigma_stat": s, "norm_frac": nf, "R_stretch_frac": 0.0}
            w(f"mcc1_curve_{k}{tag}.json", A)
            A = head(f"Monari26 {k} priors, scalars{tag}", d["R0"]); sy = 3.0 if tag else 0.0
            A["scalars"] = {"P2_Vc_R0": {"value": d["v0"][0], "sigma_stat": sym(d["v0"]), "sigma_sys": sy},
                            "P2_V20": {"value": d["V"][5][0], "sigma_stat": sym(d["V"][5]), "sigma_sys": sy}}
            w(f"mcc1_scalar_{k}{tag}.json", A)
    MW, S = mwb1(); d = T2["external"]
    Vm = [float(np.interp(r, S.Rc, S.curve_at_s("RMv", "canonical")[2])) for r in R]
    A = head("PLANTED M2: form B canonical RM-v s = 1", 8.122); A["curve"] = {"R": R, "V": Vm, "sigma_stat": [sym(t) for t in d["V"]], "norm_frac": 0.0, "R_stretch_frac": 0.0}
    w("mcc1_planted_M2.json", A)
    top = max(S.band(m, f, "P2_V20")[1] for m in ("RMv", "NFW") for f in MW.FOOTS)
    A = head("PLANTED M3: V20 ten sigma above every band", 8.122); A["scalars"] = {"P2_V20": {"value": top + 28.0, "sigma_stat": 2.8, "sigma_sys": 0.0}}
    w("mcc1_planted_M3.json", A)


def shape():
    MW, S = mwb1()
    print("MCC1 shape rows (INFORMATION, no word). Models: sealed CFG553 RM-v at five baryon scales s, and the NFW fitted to Ou+24.")
    print("Radii taken as printed (no R0 rescaling; 0.6 % for the external fit).")
    for k, d in T2.items():
        b, sb = d["beta"][0], sym(d["beta"]); ri, sr = d["rise"][0], sym(d["rise"]); v22, s22 = d["V"][6][0], sym(d["V"][6])
        print(f"\n== {k} priors: slope(13-19) {b:+.3f} +- {sb:.3f}; rise(10.5-13) {ri:+.1f} +- {sr:.2f} km/s; V(22) {v22} +- {s22:.2f} km/s ==")
        for model, foot in (("RMv", "canonical"), ("RMv", "alt"), ("NFW", "canonical")):
            C = S.curve_at_s(model, foot); f = lambda r: np.array([np.interp(r, S.Rc, c) for c in C])
            sl = np.log(f(19.0) / f(13.0)) / math.log(19.0 / 13.0); rs = f(13.0) - f(10.5); v = f(22.0); v13 = f(13.0); v20 = f(20.0)
            dist = lambda m, s, a: MW.dist(m, s, float(a.min()), float(a.max()))
            nm = "fitted NFW" if model == "NFW" else f"form B {foot}"
            print(f"  {nm:<17} slope {sl.min():+.3f}..{sl.max():+.3f} (d {dist(b, sb, sl):.2f}); rise {rs.min():+.2f}..{rs.max():+.2f} (d {dist(ri, sr, rs):.2f}); "
                  f"V22 {v.min():.1f}..{v.max():.1f} (d {dist(v22, s22, v):.2f}); V13 {v13.min():.1f}..{v13.max():.1f} (d {dist(d['V'][2][0], sym(d['V'][2]), v13):.2f}); "
                  f"V20 {v20.min():.1f}..{v20.max():.1f} (d {dist(d['V'][5][0], sym(d['V'][5]), v20):.2f})")


if __name__ == "__main__":
    if "--files" in sys.argv:
        files()
    if "--shape" in sys.argv:
        shape()
