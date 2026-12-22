#!/usr/bin/env python3
"""CCF1 (b6ecbb1d02): the ceilings, KA2 (V_c = 0 is the reference), KA3 (profiles of the primary, both treatments and the brackets), KA7 (V_c a
second way), and who sits on the law side. python3 -B ccf1_profiles.py -> ccf1_profiles.json / .out. Adopts nothing."""
import os, json, math
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
import numpy as np
import ccf1_lib as C
XL, X = C.XL, C.X; XL.install(); Z = X.rec(); F, L = Z["F"], Z["L"]; layout, CUR = Z["layout"], Z["CUR"]; OUT = []
def P(*a): s = " ".join(map(str, a)); print(s, flush=True); OUT.append(s)
RES = dict(lane="CCF1", criteria="b6ecbb1d02", ceilings={}, KA2={}, KA3={}, KA7={}, members={})
# KA7: SI, own algebra: t_cool = 1.5 n k T / (n_e n_H Lam), bisection in ln V from the top
K = C.cool1(); kB, mp = 1.380649e-23, 1.67262e-27
def ratio_si(V, a0, Zm, x, dens):
    T = 0.59 * mp * V * V / (2 * kB); f = K["cie"](T); lam = K["lam"](T, Zm) * 1e-13           # erg cm^3/s -> J m^3/s
    rM = V * V / a0; M = V ** 4 / (6.674e-11 * a0); rho = (1 / 3 if dens == "iso" else 1.0) * 3 * M / (4 * math.pi * rM ** 3) / (x * x if dens == "iso" else x ** 3)
    nH = 0.76 * rho / mp
    return 1.5 * f["n"] * kB * T / (f["ne"] * nH * lam) * V / (x * rM)
for ft in C.FOOTS:
    c = C.ceilings(ft); RES["ceilings"][ft] = c; dev = 0.0
    for d, x, Zm in C.CHOICES:
        g = np.geomspace(3e6, 2e4, 4000); v = [ratio_si(q, C.A0[ft], Zm, x, d) for q in g]; i = next(j for j, q in enumerate(v) if q <= 1)
        hi, lo = g[i - 1], g[i]
        for _ in range(60):
            m = math.sqrt(hi * lo)
            if ratio_si(m, C.A0[ft], Zm, x, d) <= 1: lo = m
            else: hi = m
        dev = max(dev, abs(lo / 1e3 / c["all"][f"{d} x{x:g} Z{Zm:g}"] - 1))
    RES["KA7"][ft] = dict(max_rel=dev, pass_=dev <= 1e-3)
    P(f"[{ft}] ceilings km/s: CC {c['CC']:.2f}, CL {c['CL']:.2f}, CH {c['CH']:.2f}, CZ0 {c['CZ0']:.2f}; KA7 second solve max rel {dev:.1e} -> {'PASS' if dev <= 1e-3 else 'FAIL'}")
for ft in C.FOOTS:
    c = C.ceilings(ft)
    for z in C.ZB:
        Z["set_z"](z); w = dict(inside=0.0, total=0.0, shell=0.0, tmin=math.inf); null = 0.0; n = {k: 0 for k in ("vstar", "CC", "CL", "CH", "CZ0", "CC_fast")}; Mtop = 0.0
        W = L["W_M"]; share = {k: 0.0 for k in ("vstar", "CC")}
        for j, hb in enumerate(L["HB"]):
            CUR[0] = 0.0; rR, MR, _ = layout(hb, ft, mode="Rb"); r0, M0, _ = C.make("NULL", ft, z)(hb); null = max(null, float(np.max(np.abs(M0 - MR))))
            for k in ("vstar", "CC", "CL", "CH", "CZ0"):
                b = C.below(hb, ft, z, "vstar" if k == "vstar" else c[k]); n[k] += b
                if b and k in share: share[k] += float(W[j] * hb["Mta"]) / L["RHO_M"]
            if C.below(hb, ft, z, c["CC"]): n["CC_fast"] += C.fast(hb, ft); Mtop = max(Mtop, hb["M200c"])
            for nm in ("CC", "CH", "CCT2"):
                r, M, inf = C.make(nm, ft, z)(hb)
                if "R_set" not in inf: continue
                with C.slow_branch(ft, nm == "CCT2"): CUR[0] = inf["R_set"]; rB, MB, _ = layout(hb, ft, mode="B", pre=0.0); CUR[0] = 0.0
                i = inf["i_set"]; w["inside"] = max(w["inside"], float(np.max(np.abs(M[:i + 1] / MB[:i + 1] - 1)))); w["total"] = max(w["total"], abs(M[-1] / hb["Mta"] - 1))
                w["shell"] = max(w["shell"], float(max(0.0, -np.min(np.diff(M)))) / hb["Mta"]); w["tmin"] = min(w["tmin"], inf["t"])
        ok = w["inside"] <= 1e-12 and w["total"] <= 1e-9 and w["shell"] <= 1e-9 and w["tmin"] >= -1e-12
        RES["KA3"][f"{ft}|{z}"] = dict(w, pass_=ok); RES["KA2"][f"{ft}|{z}"] = dict(max_abs=null, pass_=null == 0); RES["members"][f"{ft}|{z}"] = dict(n=n, mass_share=share, M200c_top=Mtop)
        P(f"[{ft}] z {z}: KA2 {'PASS' if null == 0 else 'FAIL'}; KA3 {'PASS' if ok else 'FAIL'} inside {w['inside']:.1e} total {w['total']:.1e} shell {w['shell']:.1e} t_min {w['tmin']:.3f}; of {len(L['HB'])} grid haloes on the law side: v* {n['vstar']}, "
          f"CC {n['CC']} (fast {n['CC_fast']}), CL {n['CL']}, CZ0 {n['CZ0']}, CH {n['CH']}; share of all mass on the law side: v* {share['vstar']:.3f}, CC {share['CC']:.3f}; heaviest on the CC side {Mtop:.2e} Msun/h")
for k in ("KA2", "KA3", "KA7"): RES[k + "_pass"] = all(v["pass_"] for v in RES[k].values()); P(f"{k}: {'PASS' if RES[k + '_pass'] else 'FAIL'}")
json.dump(RES, open("ccf1_profiles.json", "w"), indent=1, default=float); open("ccf1_profiles.out", "w").write("\n".join(OUT) + "\nAdopts nothing. kappa = 1/2 FITTED.\n")
