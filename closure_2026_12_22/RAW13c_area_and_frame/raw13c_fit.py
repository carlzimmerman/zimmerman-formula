#!/usr/bin/env python3
"""RAW13c steps A and B: RAW13b's fit and GDC1's comparison, their own code exec'd read only, on old or new profiles (p) and with the old or right camera area (a). Adopts nothing; footing-independent; kappa = 1/2 FITTED.
    python3 raw13c_fit.py terc VER LAB     per-third gas factor and slope        VER: p0a0 (as before), p0a1 (area only), p1a0 (photons only), p1a1 (both)
    python3 raw13c_fit.py null VER         random places: K2 and the flatness of the background (KC);      python3 raw13c_fit.py xcop VER;      python3 raw13c_fit.py gdc VER PX|E|H"""
import glob, importlib.util, json, math, os, sys, types, warnings
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
os.environ["RAW13B_EMIS"] = "apec"; warnings.filterwarnings("ignore"); sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); R13B = os.path.join(REPO, "closure_2026_12_09", "RAW13b_g13a_slope_and_emissivity"); GDC = os.path.join(REPO, "closure_2026_12_21", "GDC1_cluster_gas_decider"); TMP = os.path.join(HERE, "tmp"); AREA, BR = 1.4693, 1.171
st, ver = sys.argv[1], sys.argv[2]; NEW, FIX = ver[1] == "1", ver[3] == "1"
s_ = importlib.util.spec_from_file_location("raw13b_fit_ro", os.path.join(R13B, "raw13b_fit.py")); F = importlib.util.module_from_spec(s_); s_.loader.exec_module(F)
if FIX: _o = F.arf_on; F.arf_on = lambda norm=1.0: _o(norm * AREA)
PROF = os.path.join(TMP if NEW else os.path.join(R13B, "tmp"), "prof"); SW = {"central": {}, "kT 2": dict(kT=2.), "kT 8": dict(kT=8.), "abund 0.2": dict(ab=.2), "abund 0.5": dict(ab=.5), "NH 1e20": dict(NH=1e20), "NH 8e20": dict(NH=8e20), "area x0.9": dict(arfn=.9), "area x1.1": dict(arfn=1.1), "area x1.17": dict(arfn=BR), "mask 0": dict(mask=0.), "mask 1.5": dict(mask=1.5), "rin 0.10": dict(rin=.1), "rin 0.40": dict(rin=.4)}
def out(n, o): json.dump(o, open(os.path.join(TMP, f"fit_{ver}_{n}.json"), "w"), indent=1, default=float); print(ver, n, "done", flush=True)
if st == "terc":
    lab = sys.argv[3].replace("_", " "); PR = F.load(PROF); r = {}
    for t in (1, 2, 3): it = F.prep_items(PR, [n for n in PR if not n.startswith(("XCOP_", "RAND_")) and F.terc(float(PR[n]["Mgas500"])) == t], **SW[lab]); r[t] = F.fit_set(it); r[t]["d_s2777"] = F.fixed_s(it); r[t]["d_s2825"] = F.fixed_s(it, 2.825)
    out("terc_" + lab.replace(" ", "_"), r)
elif st == "null":
    PR = F.load(PROF); RN = [n for n in PR if n.startswith("RAND_")]; it = F.prep_items(PR, RN); tot = np.array([i["L"] for i in it]).sum(0)[int(np.argmin(abs(F.SG - F.SREF)))]; Z = math.sqrt(max(0., 2 * (tot.max() - tot[0]))) if tot.argmax() else 0.; q = []
    for n in RN:
        p = PR[n]; idx, nb = F.annuli(p); C, Xx = np.asarray(p["C_m1.0"], float), np.asarray(p["X_m1.0"], float); i = (F.RC >= .25) & (F.RC < 3.) & (idx < nb - 1); b = idx == nb - 1; q.append((C[i].sum(), Xx[i].sum(), C[b].sum(), Xx[b].sum()))
    q = np.array(q); q = q[(q[:, 1] > 0) & (q[:, 3] > 0) & (q[:, 0] > 20)]; f = lambda k: q[k, 2].sum() / (q[k, 3] * q[k, 0] / q[k, 1]).sum(); g = np.random.default_rng(3); n = len(q); e = np.std([f(g.integers(0, n, n)) for _ in range(500)]); out("null", dict(K2_Z=Z, K2_lg=float(F.LG[tot.argmax()]), n=len(it), KC=f(np.arange(n)), KC_err=e, KC_n=n))
elif st == "xcop":
    X5 = {k: v for k, v in F.load(PROF).items() if k.startswith("XCOP_")}; r = {lab: F.xcop_d(X5, **kw) for lab, kw in (("central", {}), ("area x1.17", dict(arfn=BR)))}; out("xcop", {k: dict(per=v[0], med=v[1]) for k, v in r.items()})
else:
    D = os.path.join(TMP, f"gdc_{ver}"); os.makedirs(D, exist_ok=True); L = os.path.join(D, "prof"); os.path.islink(L) or os.symlink(os.path.join(TMP, "gdc", "prof") if NEW else os.path.join(GDC, "tmp", "prof"), L)
    t = open(os.path.join(GDC, "gdc1_fit.py")).read()
    def rep(a, b, n=1):
        global t
        assert t.count(a) == n, (a, t.count(a)); t = t.replace(a, b)
    rep('s_ = importlib.util.spec_from_file_location("raw13b_fit_ro", os.path.join(R13B, "raw13b_fit.py")); F = importlib.util.module_from_spec(s_); s_.loader.exec_module(F)', f"F = FMOD; R13B = {TMP if NEW else os.path.join(R13B, 'tmp')!r}"); t = t.replace('os.path.join(R13B, "tmp", "prof"', 'os.path.join(R13B, "prof"'); rep('TMP = os.path.join(HERE, "tmp")', f"TMP = {D!r}"); rep('"ARF x1.1": dict(arfn=1.1)', f'"ARF x1.1": dict(arfn=1.1), "area x1.17": dict(arfn={BR})')
    sys.argv = ["gdc1_fit.py", sys.argv[3]]; exec(compile(t, "gdc1_fit_ro", "exec"), {"__name__": "__main__", "__file__": os.path.join(GDC, "gdc1_fit.py"), "FMOD": F})
