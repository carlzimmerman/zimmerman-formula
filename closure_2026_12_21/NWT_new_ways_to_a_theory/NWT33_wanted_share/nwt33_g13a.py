#!/usr/bin/env python3
"""NWT33 G13a: ZN4's G-OUT-M3 with M = law(M_b) (or M_b) + keep x counted cold lump, cluster by cluster. Harness: HSX3 / LFX1, exec'd read-only; caches and temporary files stay in this folder.
The kept share comes in as a table on (lg M_200, lg r/R_200) per footing, so any function keep(M_200, r, type) can be run as it is. Import run_table(); or
    nice -n 10 python3 -B nwt33_g13a.py basis I N     the runs the search needs (12 puff and share cells + 4 controls), part I of N -> cache/g13a_*.json; 'fair I N' the same 12 cells with fair-share lumps
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys, time, hashlib
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True; _HERE = os.path.dirname(os.path.abspath(__file__)); CJ = os.path.join(_HERE, "cache"); os.makedirs(CJ, exist_ok=True)
CNT = json.load(open(os.path.join(_HERE, "nwt33_count.json"))); COLDF = 5.41 / 6.41; FEET = ("canonical", "alt")
GM = np_GM = [13.0 + 0.05 * i for i in range(61)]; GX = [-3.0 + 0.02 * i for i in range(226)]          # lg M200, lg r/R200
INJ = r'''    Mt = _LFX1["mult"] * M200 * _lfx1_m(np.minimum(RM, rt) / rs) / _lfx1_m(c)
    _a0 = _LFX1["a0"][foot]; Mb_ = np.maximum(np.asarray(pp["Mb"], float), 0.0); _r = np.asarray(RM, float); _T = _LFX1["table"]
    if _T == "lfx1": add_ = np.maximum(Mt, Mb_) - Mb_; lM_ = math.log10(M200 / MSUNE); share_ = float("nan")
    else:
        if "N33" not in globals(): globals()["N33"] = dict(np.load(_T))
        lM_ = float(np.interp(math.log10(float(np.interp(R5c, _r, Mb_)) / (1 + FSTAR) / MSUNE), N33["g"], N33["y"])); M2_ = 10 ** lM_; c2_ = _lfx1_c(M2_, z, h); R2_ = (3 * M2_ * MSUNE / (4 * math.pi * 200 * rcz)) ** (1 / 3)
        _k = N33[foot]; _j = min(max(int((lM_ - 13.0) / 0.05), 0), len(N33["GM"]) - 2); _t = min(max((lM_ - N33["GM"][_j]) / 0.05, 0.0), 1.0); _row = (1 - _t) * _k[_j] + _t * _k[_j + 1]
        _x = np.log10(np.maximum(_r, 1e-30) / R2_); add_ = np.interp(_x, N33["GX"], _row) * float(N33["coldf"]) * M2_ * MSUNE * _lfx1_m(np.minimum(_r, float(N33["cut"]) * R2_) * c2_ / R2_) / _lfx1_m(c2_)
    _law = 0.5 * Mb_ + np.sqrt(0.25 * Mb_ * Mb_ + _a0 * _r ** 2 * Mb_ / GE) if _LFX1["law"] else Mb_
    cold = np.maximum.accumulate(np.maximum(_law - Mb_ + add_, 0.0))
    LFX1_LOG["L|%s|%s|%d" % (foot, pp["_hk"], pp["_i"])] = dict(lM=lM_, z=float(z), terc=int(T3M[pp["_i"]]), lMb5=math.log10(float(np.interp(R5c, _r, Mb_)) / MSUNE))
'''
_lib = {}
def harness():
    if _lib: return _lib
    S7 = os.path.join(_HERE, "..", "NWT7_capped_cold", "nwt7_g13a.py"); t = open(S7).read(); keep = sys.argv; sys.argv = [os.path.abspath(__file__)] + (["--worker"] if "--worker" in keep else [])
    G = {"__file__": os.path.abspath(__file__), "__name__": "n7"}; exec(compile(t[:t.index("def cfg_of(nm):")], S7, "exec"), G); sys.argv = keep; G["INJ"] = INJ; G["__file__"] = os.path.abspath(__file__)
    O = 'cl = f"{foot}|{hk}"; o = M[cl]; vB = bsum(V); vC = bsum(DC_[(foot, hk)]);'; D = O + ' LFX1_LOG["V|" + cl] = dict(vB=np.asarray(vB).tolist(), vC=np.asarray(vC).tolist(), T3M=np.asarray(T3M).tolist());'
    x0 = G["xfile"]; G["xfile"] = lambda cfg: x0(cfg) + f"sub({O!r}, {D!r})\n"; _lib.update(G); return _lib
def run_table(tab, law=True, cut=2.0, coldf=COLDF, name=None, count=None):
    """tab = {footing: array (61 lg M200, 226 lg r/R200) of kept shares} or "lfx1"; returns Z, keys, per-cluster vectors; cached by content"""
    import numpy as np
    cn = CNT if count is None else count; key = "lfx1" if isinstance(tab, str) else hashlib.sha1(b"".join(np.round(np.asarray(tab[f], float), 9).tobytes() for f in FEET) + repr((cut, coldf)).encode() + np.asarray(cn["lgM200"], float).tobytes()).hexdigest()[:16]
    f = os.path.join(CJ, f"g13a_{name or key}_{'law' if law else 'newton'}.json")
    if os.path.exists(f):
        O = json.load(open(f))
        if O["key"] == key: return O
    G = harness(); p = "lfx1"
    if key != "lfx1": p = os.path.join(CJ, f"tab_{key}_{os.getpid()}.npz"); np.savez(p, g=cn["lgMgas"], y=cn["lgM200"], GM=GM, GX=GX, cut=cut, coldf=coldf, **{q: np.asarray(tab[q], float) for q in FEET})
    lg = f[:-5] + f"_log{os.getpid()}.json"; FG = G["FG"]; cfg = dict(mode="lcdm", conc="D", hse=1.0, rt="2R200", mult=1.0, fgas=[FG["intercept"], FG["slope"]], a0=G["A0"], table=p, law=bool(law), log=lg); t0 = time.time()
    R = G["NS"]["run"]("0.034", "fs", G["xfile"](cfg), G["NS"]["SH"]); L = json.load(open(lg)); os.remove(lg); O = dict(key=key, sec=time.time() - t0, keys={}, V={}, lM={})
    if p != "lfx1": os.remove(p)
    for ft in FEET:
        C = G["cellsf"](R, ft); O["keys"][ft] = {h: {k: dict(Z=v["Z"], meas=v["meas"], s=v["s"], pred=v["pred"]) for k, v in C[h].items()} for h in G["HH"]}
        for h in G["HH"]: O["V"][f"{ft}|{h}"] = L[f"V|{ft}|{h}"]; q = {int(k.split("|")[3]): v for k, v in L.items() if k.startswith(f"L|{ft}|{h}|")}; O["lM"][f"{ft}|{h}"] = [[i, q[i]["lM"], q[i]["z"], q[i]["terc"], q[i]["lMb5"]] for i in sorted(q)]
    json.dump(O, open(f + f".{os.getpid()}", "w"), default=float); os.replace(f + f".{os.getpid()}", f); return O
def Zof(O, ft): return [O["keys"][ft][h]["G-OUT-M3"]["Z"] for h in ("h0672", "h0686")]
PUFF = (1.0, 1.25, 1.5, 2.0, 3.0, 4.0)
def puff_table(s, p, cut=2.0):
    """constant share s, puffed by p: s m(min(r/p, cut)c)/m(min(r, cut)c), c at z 0.3"""
    import numpy as np
    m = lambda x: np.log1p(x) - x / (1 + x); x = 10 ** np.array(GX); o = []
    for l in GM: c = 5.71 * (10 ** l / (2e12 / 0.7)) ** -0.084 * 1.3 ** -0.47; o.append(s * m(np.minimum(x / p, cut) * c) / m(np.minimum(x, cut) * c))
    return {f: np.array(o) for f in FEET}
if __name__ == "__main__":
    if "--worker" in sys.argv: harness(); sys.exit(0)                     # the harness starts this file again as its worker
    J = [(f"basis_s{s}_p{p}", puff_table(s, p), True, 2.0) for s in (1.0, 0.5) for p in PUFF]; J = [("law", puff_table(0, 1), True, 2.0), ("lfx1", "lfx1", False, 2.0), ("newton0", puff_table(0, 1), False, 2.0), ("cutR200", puff_table(1.0, 1, 1.0), True, 1.0)] + J
    if sys.argv[1:2] == ["fair"]:                                           # information: the hot systems' lumps at their fair share of gas, lg M200 = lg Mgas500 + lg(6.41 x 1.13 x 1.35)
        cf = dict(lgMgas=CNT["lgMgas"], lgM200=[x + math.log10(6.41 * 1.13 * 1.35) for x in CNT["lgMgas"]]); json.dump(cf, open(os.path.join(CJ, "fair_count.json"), "w"))
        for nm, tab, law, cut in J[4:][int(sys.argv[2])::int(sys.argv[3])]: nm = nm.replace("basis", "fair"); O = run_table(tab, law, cut, name=nm, count=cf); print(nm, {f: [round(z, 3) for z in Zof(O, f)] for f in FEET}, f"{O['sec']:.0f} s", flush=True)
    if sys.argv[1:2] == ["basis"]:
        for nm, tab, law, cut in J[int(sys.argv[2])::int(sys.argv[3])]: O = run_table(tab, law, cut, name=nm); print(nm, {f: [round(z, 3) for z in Zof(O, f)] for f in FEET}, f"{O['sec']:.0f} s", flush=True)
