#!/usr/bin/env python3
"""SPS5: raw KiDS-Legacy cosmic shear (357 points) against SPS4's action (calm cold dark energy reads ordinary matter only), versions a1 and a3 (FROZEN_CRITERIA.md).
    python3 -B sps5_shear.py [jobs=4] [--sps1-coupling | --zero-extra]  -> sps5_shear.out/.json, sps5_shear_mut_sps1.*, sps5_shear_mut_zero.*
Likelihood: TTG1's route (ttg1_shear.py -> OVL1's ovl1_light.py), exec'd read-only, nothing written in their folders. Two fits per row:
"lowered" (HEADLINE): sigma8 down to 0.15, HMcode-2020 tables below 0.40 made here with OVL1's CAMB settings (cache_sps5/, not committed); "floored": the harness as it is (sigma8 >= 0.40).
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, json, time
sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
from scipy.interpolate import RegularGridInterpolator
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
MUT1, ZERO = "--sps1-coupling" in sys.argv, "--zero-extra" in sys.argv; jobs = int(next((q[5:] for q in sys.argv if q.startswith("jobs=")), 4))
TAG = "_mut_sps1" if MUT1 else "_mut_zero" if ZERO else ""
TT = os.path.join(HERE, "../../closure_2026_12_22/TTG1_three_theory_gates/ttg1_shear.py"); src = open(TT).read(); g = {"__name__": "ttg1_rec", "__file__": os.path.abspath(TT)}
argv = sys.argv; sys.argv = ["x"]; so = sys.stdout; sys.stdout = open(os.devnull, "w")
try: exec(compile(src, TT, "exec"), g)
finally: sys.stdout = so; sys.argv = argv
fit, KK, Z, KEEP, ROW, IS, klass, mine, FEET = [g[k] for k in ("fit", "KK", "Z", "KEEP", "ROW", "IS", "klass", "mine", "FEET")]
O = g["g"]                                                                       # OVL1's namespace (pmat, SG, ONL live here)
import sps5_lib as S5
OUT, BAD, T0 = [], [], time.time()
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
WORD = {"EXCLUDED": "EXCLUDED", "TENSION": "STRAINED", "CONSISTENT": "ALLOWED", "NOT DIAGNOSTIC": "CANNOT TELL"}

# ---- sigma8 below the harness's 0.40: HMcode-2020 with OVL1's own CAMB settings
SGL = np.round(np.arange(0.15, 0.401, 0.05), 2)                                  # 0.40 made too, for K6 only
CDIR = os.path.join(HERE, "cache_sps5"); os.makedirs(CDIR, exist_ok=True); FN = os.path.join(CDIR, "hmcode_low.npz")
if not os.path.exists(FN):
    import camb
    h, ob, oc, ns = O["h"], O["ob"], O["oc"], O["ns"]; ZT, KG, TG = O["ZT"], O["KG"], O["TG"]
    p = camb.CAMBparams(); p.set_cosmology(H0=100 * h, ombh2=ob, omch2=oc, mnu=0.06, omk=0); p.InitPower.set_params(ns=ns, As=2.1e-9); p.set_matter_power(redshifts=list(ZT[::-1]), kmax=60.0, nonlinear=True); p.NonLinearModel.set_params(halofit_version="mead2020"); r = camb.get_transfer_functions(p); r.calc_power_spectra(r.Params); s0 = r.get_sigma8_0()
    T = np.zeros((len(SGL), len(TG) + 1, len(ZT), len(KG)))
    for i, s in enumerate(SGL):
        r.Params.InitPower.set_params(ns=ns, As=2.1e-9 * (s / s0) ** 2)
        for j, t in enumerate(TG + (None,)):
            r.Params.NonLinearModel.set_params(**(dict(halofit_version="mead2020") if t is None else dict(halofit_version="mead2020_feedback", HMCode_logT_AGN=t))); r.calc_power_spectra(r.Params); f = r.get_matter_power_interpolator(nonlinear=True, hubble_units=False, k_hunit=False, extrap_kmax=250.0); T[i, j] = f.P(ZT, KG)
    np.savez(FN, P=T, SG=SGL)
PL = np.load(FN)["P"]; KG = O["KG"]; mk = (KG > 0.01) & (KG < 10)
k6 = float(np.max(np.abs(PL[-1][..., mk] / O["PT"][0][..., mk] - 1)))
LNPx = np.concatenate([np.log(PL[:-1]), O["LNP"]]); SGx = np.r_[SGL[:-1], O["SG"]]
O["ONL"] = np.array([[O["on"](LNPx[i, j]) for j in range(4)] for i in range(len(SGx))]); O["SG"] = SGx; O["S8LO"] = 0.15
fsrc = open(O["__file__"]).read(); fsrc = fsrc[fsrc.index("def fit("):fsrc.index("def klass(")]; assert fsrc.count("7.3, 0.4]") == 1
exec(compile(fsrc.replace("def fit(", "def fitx(").replace("7.3, 0.4]", "7.3, S8LO]"), O["__file__"], "exec"), O); fitx = O["fitx"]

kk = np.geomspace(1e-3, 100, 70); zz = np.r_[0.01, 0.05, np.arange(0.1, 1.51, 0.1), 1.75, 2.0, 2.5, 3.0, 3.5]
def to_grid(T):
    f = RegularGridInterpolator((zz, np.log(kk)), T, bounds_error=False, fill_value=None)
    lk = np.clip(np.log(KK), np.log(kk[0]), np.log(kk[-1])); zg = np.broadcast_to(np.clip(Z, zz[0], zz[-1]), KK.shape)
    return np.exp(f(np.stack([zg.ravel(), lk.ravel()], 1)).reshape(KK.shape))
keepL = KEEP & np.array([r[4] >= 10 if r[0] == 0 else r[4] >= 60 for r in ROW])
KW = dict(tied={}, free=dict(free=True), wide=dict(wide=2.0), noIA=dict(ia=False), large=dict(keep=keepL), half={})
ROBK = ("free", "wide", "noIA", "large", "half")
def job(q):
    name, k, mode, R = q; F = fitx if mode == "low" else fit
    return name, k, mode, F(1 + (R - 1) / 2 if k == "half" else R, **KW[k])

if __name__ == "__main__":
    import multiprocessing as mp
    P(f"SPS5{TAG}: raw KiDS-Legacy xi+- ({int(KEEP.sum())} points) against SPS4's action (calm reads ordinary matter only). Headline fit 'lowered' (sigma8 >= 0.15, CMB prior paid); 'floored' = harness (sigma8 >= 0.40). Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
    check("K6", k6 < 0.01, f"my CAMB HMcode at sigma8 0.40 against the harness's table, 0.01 < k < 10, every feedback and z: largest difference {100 * k6:.3f} per cent")
    HEADS = {"a1": "a1", "a3_eps0.1": "a3:0.1", "a3_eps0.01": "a3:0.01", "a3_eps1": "a3:1", "ctrl_SPS1": "ctrl"}
    if MUT1: SETS = [("mut1", "mut1", {}, True)]
    elif ZERO: SETS = [(f"{n}_zero", v, dict(zero=True), True) for n, v in (("a1", "a1"), ("a3_eps0.1", "a3:0.1"))]
    else:
        SETS = [(n, v, {}, True) for n, v in HEADS.items()]
        VAR = dict(S5.L.VARIANTS); VAR["V12"] = dict(fb=0.5 / 6.41)
        for base, v in (("a1", "a1"), ("a3_eps0.1", "a3:0.1")): SETS += [(f"{base}|{vn}", v, opt, False) for vn, opt in VAR.items()]
    RT = {}
    for name, ver, opt, full in SETS:
        for f in FEET:
            T, info = S5.R_table(f, kk, zz, ver=ver, **opt); RT[name, f] = (T, full)
            P(f"[{f}] {name} {opt or ''}: R at z 0.3: " + ", ".join(f"k {k} {math.exp(np.interp(math.log(k), np.log(kk), T[np.argmin(abs(zz - 0.3))])):.2f}" for k in (0.01, 0.1, 0.3, 1, 3)) + f"; at z 1.0, k 0.3: {math.exp(np.interp(math.log(0.3), np.log(kk), T[np.argmin(abs(zz - 1.0))])):.2f}; diemer20 fall-backs {sum(i['fallback'] for i in info)}")
    ONE = np.ones_like(KK)
    J = [("one", k, m, ONE) for k in KW if k != "half" for m in ("low", "flo")]
    if not (MUT1 or ZERO): J += [(f"ttg1|{f}", "tied", "flo", mine(f)) for f in FEET]
    for (name, f), (T, full) in RT.items():
        R = to_grid(T); J += [(f"{name}|{f}", k, "low", R) for k in KW]
        if full: J += [(f"{name}|{f}", k, "flo", R) for k in KW]
    if ZERO: check("K5_zero", all(float(np.max(abs(to_grid(T) - 1))) < 1e-10 for T, _ in RT.values()), "extra set to zero: R = 1 everywhere to 1e-10")
    with mp.get_context("fork").Pool(jobs) as pool: A = {(n, k, m): v for n, k, m, v in pool.imap_unordered(job, J, chunksize=1)}
    b = {m: A["one", "tied", m]["chi2"] for m in ("low", "flo")}
    check("K1", abs(b["flo"] - 416.5) < 1.0 and abs(b["low"] - b["flo"]) < 0.5, f"R = 1: Newton's web chi2 floored {b['flo']:.2f} (record 416.5), lowered {b['low']:.2f}, sigma8 {A['one', 'tied', 'low']['sigma8']:.3f}")
    RES = {"newton_chi2": b, "K6_maxdiff": k6}
    if not (MUT1 or ZERO):
        for f, rec in (("canonical", 458.3), ("alt", 501.5)): d = A[f"ttg1|{f}", "tied", "flo"]["chi2"] - b["flo"]; RES[f"ttg1|{f}"] = d; check(f"K2_{f}", abs(d - rec) < 1.0, f"TTG1's own R gives back {d:+.1f} (record {rec:+.1f})")
    for (name, f), (T, full) in RT.items():
        for m in (("low", "flo") if full else ("low",)):
            q = A[f"{name}|{f}", "tied", m]; d = q["chi2"] - b[m]
            rob = {k: A[f"{name}|{f}", k, m]["chi2"] - (A["one", k, m]["chi2"] if k != "half" else b[m]) for k in ROBK}; w = WORD[klass(d, list(rob.values()))]
            RES[f"{name}|{f}|{m}"] = dict(d=d, robust=rob, word=w, sigma8=q["sigma8"], logT=q["logT"], A=q["A"], free_sigma8=A[f"{name}|{f}", "free", m]["sigma8"])
            P(f"[{f}] {name} [{'lowered' if m == 'low' else 'floored'}]: d {d:+.1f}; " + ", ".join(f"{k} {v:+.1f}" for k, v in rob.items()) + f" -> {w}. Best fit sigma8 {q['sigma8']:.3f}, log T {q['logT']:.2f}, alignment {q['A']:.2f}; amplitude free sigma8 {RES[f'{name}|{f}|{m}']['free_sigma8']:.3f}")
    if not (MUT1 or ZERO):
        for f, rec in (("canonical", 2472.0), ("alt", 3416.3)): d = RES[f"ctrl_SPS1|{f}|flo"]["d"]; check(f"CTRL_{f}", abs(d - rec) < 1.0, f"control row (SPS3's own function) floored d {d:+.1f} (SPS3 {rec:+.1f})")
        for base, heads in (("a1", ["a1"]), ("a3", ["a3_eps0.1", "a3_eps0.01", "a3_eps1"])):
            hn = heads[0]
            for f in FEET:
                hw = RES[f"{hn}|{f}|low"]["word"]; other = {f"{hn} floored": RES[f"{hn}|{f}|flo"]["word"]}
                other.update({n: RES[f"{n}|{f}|low"]["word"] for (n, ff) in RT if ff == f and n.startswith(hn + "|")}); other.update({h2: RES[f"{h2}|{f}|low"]["word"] for h2 in heads[1:]})
                diff = sorted(n for n, w in other.items() if w != hw); RES[f"verdict|{hn}|{f}"] = dict(word=hw, fragile_from_shear=diff)
                ds = [RES[f"{n}|{f}|low"]["d"] for (n, ff) in RT if ff == f and (n == hn or n.startswith(hn + "|") or n in heads)]
                P(f"[{f}] {hn}: headline (lowered) word {hw}; rows with another word: {diff or 'none'}; smallest lowered d over its rows {min(ds):+.1f}")
    if MUT1:
        for f, lf, ll in (("canonical", 1236, 586), ("alt", 1708, 618)):
            dl, dfl = RES[f"mut1|{f}|low"]["d"], RES[f"mut1|{f}|flo"]["d"]; check(f"MUT1_{f}", dfl >= lf and dl >= ll, f"SPS1's coupling put back: floored d {dfl:+.1f} (line >= +{lf}), lowered d {dl:+.1f} (line >= +{ll})")
    if ZERO: check("MUT_zero", all(abs(RES[f"{n}|{f}|{m}"]["d"]) < 0.05 for (n, f) in RT for m in ("low", "flo")), "zero extra: |d| < 0.05 in both fits on both footings")
    P(f"checks failed: {BAD}; {time.time() - T0:.0f} s")
    json.dump(RES, open(os.path.join(HERE, f"sps5_shear{TAG}.json"), "w"), indent=1, default=float); open(os.path.join(HERE, f"sps5_shear{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
