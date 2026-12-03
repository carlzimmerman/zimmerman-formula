#!/usr/bin/env python3
"""LNG2: joint RAR (slope S, scatter R) of LCDM hydro suites vs SPARC with forward errors (FROZEN_CRITERIA.md).
Run: python3 lng2_joint.py [--fast]    reads fire2_profiles/*.npz and SOURCES.md numbers coded below; writes lng2.out / lng2_results.json"""
import os, sys, json, math, io, contextlib, glob
import numpy as np
from scipy.stats import norm, chi2
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
CFG = os.path.join(ROOT, "campaign_fresh_gravity"); sys.path.insert(0, CFG)
src = open(os.path.join(CFG, "CFG476_lcdm_dmo_rar_tightness", "cfg476_dmo_rar.py")).read()
ns = {"__file__": os.path.join(CFG, "CFG476_lcdm_dmo_rar_tightness", "cfg476_dmo_rar.py"), "__name__": "c476"}
argv = sys.argv; sys.argv = [argv[0]]
with contextlib.redirect_stdout(io.StringIO()):
    exec(src[:src.index("rng = np.random.default_rng(76)")], ns)
sys.argv = argv
C, stat, KPC = ns["C"], ns["stat"], ns["KPC"]
FAST = "--fast" in sys.argv; NM = 40 if FAST else 200; NB = 100 if FAST else 1000
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
GSI, MSUN = 6.674e-11, 1.989e30
A0 = {"canonical": 9.36e-11, "alt": 1.13e-10}
# suites with published numbers only (FROZEN_CRITERIA; SOURCES.md): intrinsic scatter per M* bin (<1e9, 1e9-10^10.3, >10^10.3)
PUB = {"NIHAO (Dutton+19, published fit)": [0.105, 0.04, 0.036], "EAGLE/APOSTLE (Ludlow+17, published fit)": [0.09, 0.09, 0.09]}

def build(qmax=2):
    out = []
    for g in C.load_sparc():
        m = g["meta"]
        if not m or m["Q"] > qmax: continue
        R = g["R"] * KPC
        b = (np.sign(g["Vgas"]) * g["Vgas"] ** 2 + 0.5 * g["Vdisk"] ** 2 + 0.7 * g["Vbul"] ** 2) * 1e6 / R
        ok = (b > 0) & (g["Vobs"] > 0)
        if ok.sum() < 3: continue
        L = m["L36"] * 1e9; vb2 = g["Vbul"][-1] ** 2; vd2 = g["Vdisk"][-1] ** 2; fb = vb2 / max(vb2 + vd2, 1e-9)
        Ms = max(L * (0.5 * (1 - fb) + 0.7 * fb), 1e6); Mg = 1.33 * m["MHI"] * 1e9; Mb = Ms + Mg
        out.append(dict(R=R[ok], gb=b[ok], V=g["Vobs"][ok], eV=np.clip(g["eV"][ok], 1, None), Ms=Ms, Mb=Mb, fgas=Mg / Mb,
                        Sig=Ms / (2 * math.pi * max(m["Reff"], 0.05) ** 2), Vg=g["Vgas"][ok], Vd=g["Vdisk"][ok], Vb=g["Vbul"][ok],
                        D=m["D"], eD=m["eD"], inc=m["Inc"], einc=m["eInc"]))
    return out

def statX(gals, gbl, gol, thr):
    w = [1 / (g["eV"] / np.sqrt(go * g["R"]) * 1e3) ** 2 for g, go in zip(gals, gol)]
    rms, a0, _ = stat(gbl, gol, w)
    gb, go = np.concatenate(gbl), np.concatenate(gol); low = gb < thr
    s = float(np.polyfit(np.log10(gb[low]), np.log10(go[low]), 1)[0]) if low.sum() > 10 else float("nan")
    return np.array([s, rms]), a0, w

def forward(gals, truef, rng, nuis=True, noise=True):
    """observed (gb, gobs) lists for one mock realisation; truef(k, gb) -> true g_obs at the galaxy's nominal g_bar."""
    zp = 10 ** rng.normal(0, 0.10) if nuis else 1.0; gbl, gol = [], []
    for k, g in enumerate(gals):
        gt = truef(k, g["gb"])
        if nuis:
            ud = 0.5 * zp * 10 ** rng.normal(0, 0.11); ub = 0.7 * zp * 10 ** rng.normal(0, 0.11)
            fD = max(rng.normal(g["D"], g["eD"]), 0.3 * g["D"]) / g["D"]
            inc = min(max(rng.normal(g["inc"], g["einc"]), 15.0), 90.0); fi = math.sin(math.radians(g["inc"])) / math.sin(math.radians(inc))
            b = (np.sign(g["Vg"]) * g["Vg"] ** 2 + ud * g["Vd"] ** 2 + ub * g["Vb"] ** 2) * 1e6 / g["R"]
            b = np.where(b > 0, b, g["gb"])
        else:
            fD, fi, b = 1.0, 1.0, g["gb"]
        V = np.sqrt(gt * g["R"]) / 1e3 * fi + (rng.normal(0, g["eV"]) if noise else 0.0)
        V = np.clip(V, 1, None); gbl.append(b); gol.append((V * 1e3) ** 2 / (g["R"] * fD))
    return gbl, gol

def ensemble(gals, truef, seed, thr, nm=NM, **kw):
    rng = np.random.default_rng(seed); X = []
    for _ in range(nm):
        gbl, gol = forward(gals, truef, rng, **kw); X.append(statX(gals, gbl, gol, thr)[0])
    return np.array(X)

def data_X(gals, gbl, gol, thr, seed=2210):
    X0 = statX(gals, gbl, gol, thr)[0]; rng = np.random.default_rng(seed); B = []
    for _ in range(NB):
        i = rng.integers(0, len(gals), len(gals))
        B.append(statX([gals[j] for j in i], [gbl[j] for j in i], [gol[j] for j in i], thr)[0])
    return X0, np.cov(np.array(B).T)

def joint(Xd, Cd, Xm):
    med = np.nanmedian(Xm, axis=0); Cm = np.cov(Xm[np.all(np.isfinite(Xm), 1)].T); Ct = Cm + Cd; d = med - Xd
    c2 = float(d @ np.linalg.solve(Ct, d)); p = float(chi2.sf(c2, 2)); zj = float(norm.isf(p / 2)) if p > 0 else 40.0
    return dict(S=float(med[0]), R=float(med[1]), zS=float(d[0] / math.sqrt(Ct[0, 0])), zR=float(d[1] / math.sqrt(Ct[1, 1])),
                chi2=c2, p=p, z=zj)
def zglob(p, n=45):
    pg = 1 - (1 - p) ** n; return float(norm.isf(pg / 2)) if 0 < pg < 1 else (0.0 if pg >= 1 else 40.0)
def word(zg): return "NO-GO" if zg >= 5 else "STRONG TENSION" if zg >= 3 else "TENSION" if zg >= 2 else "TENSION (consistent)"
def bword(z): return "PASSES" if z < 2 else "TENSION" if z < 3 else "FAILS"
def law(a0, kern=None): return lambda k, gb: C.nu_mono(gb / a0) * gb

# ------------------------------------------------------------------ FIRE-2 tracks
def load_tracks(allgas=False, rlo=0.01, rhi=0.15):
    T = {}
    for f in sorted(glob.glob(os.path.join(os.environ.get("LNG2_PROFDIR", os.path.join(HERE, "fire2_profiles")), "*.npz"))):
        d = np.load(f); r = d["radii"]; R200 = float(d["R200"]); eps = float(d["eps_dm"]) if np.isfinite(d["eps_dm"]) else 0.0
        sel = (r >= rlo * R200) & (r <= rhi * R200) & (r >= 4 * eps)
        Mb = d["Mstar"] + (d["Mgas_all"] if allgas else d["Mgas_cold"])
        rk = r[sel] * 3.0857e19
        gb = GSI * Mb[sel] * MSUN / rk ** 2; go = GSI * d["Mtot"][sel] * MSUN / rk ** 2
        # outer monotone branch: walk inward from the outermost radius while g_bar increases (DEPARTURE D-LNG2-01)
        lgb, lgo = np.log10(gb[::-1]), np.log10(go[::-1]); keep = [0]
        if os.environ.get("LNG2_LONGEST"):          # information-only reading (post hoc, labelled): longest monotone run of radii
            runs, cur = [], [0]
            for i in range(1, len(lgb)):
                if lgb[i] > lgb[cur[-1]]: cur.append(i)
                else: runs.append(cur); cur = [i]
            runs.append(cur); keep = max(runs, key=len)
        else:
          for i in range(1, len(lgb)):
            if lgb[i] > lgb[keep[-1]]: keep.append(i)
            else: break
        T[os.path.basename(f)[:-4]] = dict(lgb=lgb[keep], lgo=lgo[keep], Mb=float(d["Mbar10"]), fgas=float(d["fgas10"]),
                                           Sig=float(d["Sigma_eff"]) / 1e6)   # Msun/kpc^2 -> Msun/pc^2 (SPARC Reff in kpc -> /pc^2 below)
    return T

def match(gals, T, mbar_only=False):
    names = list(T); out = []
    for g in gals:
        sigS = g["Sig"] / 1e6                                                   # Msun/kpc^2 -> Msun/pc^2
        best, bd = None, 1e9
        for n in names:
            t = T[n]; dm = math.log10(g["Mb"] / t["Mb"])
            if abs(dm) > 0.5: continue
            d2 = (dm / 0.3) ** 2 + (0 if mbar_only else ((g["fgas"] - t["fgas"]) / 0.3) ** 2 + (math.log10(sigS / t["Sig"]) / 0.5) ** 2)
            if d2 < bd: best, bd = n, d2
        out.append(best)
    return out

def fire_subset(gals, T, mbar_only=False):
    m = match(gals, T, mbar_only); sub, trk = [], []
    for g, n in zip(gals, m):
        if n is None: continue
        t = T[n]; lg = np.log10(g["gb"]); ok = (lg >= t["lgb"].min()) & (lg <= t["lgb"].max())
        if ok.sum() < 3: continue
        h = {k: (v[ok] if isinstance(v, np.ndarray) and v.shape == g["gb"].shape else v) for k, v in g.items()}
        sub.append(h); trk.append(n)
    return sub, trk

def run_case(tag, gals, T, thr=1e-11, mbar_only=False, seeds=(2201, 2221, 2222), extra=True):
    res = {}
    Xd, Cd = data_X(gals, [g["gb"] for g in gals], [(g["V"] * 1e3) ** 2 / g["R"] for g in gals], thr)
    P(f"[{tag}] full SPARC ({len(gals)} gal): data S {Xd[0]:.4f} R {Xd[1]:.4f}  boot sd S {math.sqrt(Cd[0,0]):.4f} R {math.sqrt(Cd[1,1]):.4f}")
    res["data_full"] = dict(S=float(Xd[0]), R=float(Xd[1]))
    for fb, a0 in A0.items():
        j = joint(Xd, Cd, ensemble(gals, law(a0), seeds[1] if fb == "canonical" else seeds[2], thr))
        res[f"formB_full_{fb}"] = j; P(f"   form B {fb:9s} full: S {j['S']:.4f} R {j['R']:.4f}  zS {j['zS']:+.2f} zR {j['zR']:+.2f}  z_joint {j['z']:.2f} -> {bword(j['z'])}")
    if T:
        sub, trk = fire_subset(gals, T, mbar_only)
        Xs, Cs = data_X(sub, [g["gb"] for g in sub], [(g["V"] * 1e3) ** 2 / g["R"] for g in sub], thr)
        P(f"   FIRE-matched subset: {len(sub)} galaxies, {sum(len(g['gb']) for g in sub)} points; matches {dict((n, trk.count(n)) for n in sorted(set(trk)))}")
        P(f"   data (subset) S {Xs[0]:.4f} R {Xs[1]:.4f}")
        ff = lambda k, gb: 10 ** np.interp(np.log10(gb), T[trk[k]]["lgb"], T[trk[k]]["lgo"])
        j = joint(Xs, Cs, ensemble(sub, ff, seeds[0], thr)); j["zglob"] = zglob(j["p"]); res["FIRE2"] = j; res["fire_n"] = len(sub)
        P(f"   LCDM FIRE-2 (raw, this lane): S {j['S']:.4f} R {j['R']:.4f}  zS {j['zS']:+.2f} zR {j['zR']:+.2f}  chi2 {j['chi2']:.2f}  z_joint {j['z']:.2f}  z_glob(45) {j['zglob']:.2f}")
        for fb, a0 in A0.items():
            jb = joint(Xs, Cs, ensemble(sub, law(a0), seeds[1] if fb == "canonical" else seeds[2], thr))
            res[f"formB_sub_{fb}"] = jb; P(f"   form B {fb:9s} subset: S {jb['S']:.4f} R {jb['R']:.4f}  zS {jb['zS']:+.2f} zR {jb['zR']:+.2f}  z_joint {jb['z']:.2f} -> {bword(jb['z'])}")
        res["_fire_sub"] = (sub, trk)
    if extra:
        # published-fit suites: per-M* bin scatter, a0 fixed at the data's best
        dgo = [(g["V"] * 1e3) ** 2 / g["R"] for g in gals]; _, a0d, wd = statX(gals, [g["gb"] for g in gals], dgo, thr)
        bins = [lambda M: M < 1e9, lambda M: 1e9 <= M < 10 ** 10.3, lambda M: M >= 10 ** 10.3]
        def binR(gl, gbl, gol, a0):
            outR = []
            for bf in bins:
                idx = [i for i, g in enumerate(gl) if bf(g["Ms"])]
                gb = np.concatenate([gbl[i] for i in idx]); go = np.concatenate([gol[i] for i in idx])
                w = np.concatenate([1 / (gl[i]["eV"] / np.sqrt(gol[i] * gl[i]["R"]) * 1e3) ** 2 for i in idx])
                rr = np.log10(go) - np.log10(C.nu_mono(gb / a0) * gb); outR.append(math.sqrt(np.sum(w * rr ** 2) / np.sum(w)))
            return np.array(outR)
        Rd = binR(gals, [g["gb"] for g in gals], dgo, a0d)
        rng = np.random.default_rng(2210); Bb = []
        for _ in range(NB // 4):
            i = rng.integers(0, len(gals), len(gals)); gg = [gals[j] for j in i]
            Bb.append(binR(gg, [g["gb"] for g in gg], [dgo[j] for j in i], a0d))
        sdb = np.std(np.array(Bb), axis=0)
        rng = np.random.default_rng(2221); Em = []
        for _ in range(NM // 2):
            gbl, gol = forward(gals, law(A0["canonical"]), rng); Em.append(binR(gals, gbl, gol, statX(gals, gbl, gol, thr)[1]))
        Em = np.array(Em); Rerr = np.median(Em, axis=0); sdm = np.std(Em, axis=0)
        P(f"   per-bin data R {np.round(Rd,4).tolist()}  (boot sd {np.round(sdb,4).tolist()});  error-only R from form B forward mocks {np.round(Rerr,4).tolist()}")
        for sname, sig in PUB.items():
            pred = np.sqrt(np.array(sig) ** 2 + Rerr ** 2); zb = (pred - Rd) / np.sqrt(sdb ** 2 + sdm ** 2)
            c2 = float(np.sum(zb ** 2)); p = float(chi2.sf(c2, 3)); passes = bool(np.all(np.abs(zb) < 2))
            res[sname] = dict(pred=pred.tolist(), z_bins=zb.tolist(), chi2=c2, p=p, zglob=zglob(p), passes_scatter=passes)
            P(f"   {sname}: predicted R per bin {np.round(pred,4).tolist()}  z {np.round(zb,2).tolist()}  -> {'passes scatter, slope untested (open escape)' if passes else 'fails scatter in a bin'}  z_glob {zglob(p):.2f}")
    return res

# ------------------------------------------------------------------ run
gals = build(); T = load_tracks()
P(f"LNG2 run{' (FAST SMOKE)' if FAST else ''}: SPARC {len(gals)} galaxies; FIRE-2 tracks {sorted(T)}")
for n, t in T.items():
    P(f"   track {n}: M_bar(<0.1R200) {t['Mb']:.3e}  f_gas {t['fgas']:.3f}  Sigma_eff {t['Sig']:.1f} Msun/pc^2  log g_bar range [{t['lgb'].min():.2f}, {t['lgb'].max():.2f}]  points {len(t['lgb'])}")
k1X = statX(gals, [g["gb"] for g in gals], [(g["V"] * 1e3) ** 2 / g["R"] for g in gals], 1e-11)[0]
K1 = abs(k1X[0] - 0.6046) < 0.002 and abs(k1X[1] - 0.0994) < 0.001
k3 = ensemble(gals, law(A0["canonical"]), 2299, 1e-11, nm=3, nuis=False, noise=False); K3 = bool(np.all(k3[:, 1] < 0.005))
P(f"K1 data S {k1X[0]:.4f} R {k1X[1]:.4f}: {'PASS' if K1 else 'FAIL'};  K3 form B noiseless R {np.round(k3[:,1],4).tolist()}: {'PASS' if K3 else 'FAIL'}")
RES = dict(K1=K1, K3=K3)
prim = run_case("PRIMARY", gals, T); RES["primary"] = {k: v for k, v in prim.items() if not k.startswith("_")}
E = prim["formB_full_canonical"]["R"] - prim["data_full"]["R"]
P(f"E error-model check: form B canonical forward R minus data R = {E:+.4f} dex -> {'error model UNDER-predicts scatter by > 0.03: every R deficit may be an error-model artefact' if E < -0.03 else 'within 0.03'}")
RES["E"] = E
# twins
twins_ok = True
if T and "FIRE2" in prim:
    sub, trk = prim["_fire_sub"]
    ff = lambda k, gb: 10 ** np.interp(np.log10(gb), T[trk[k]]["lgb"], T[trk[k]]["lgo"])
    gbl, gol = forward(sub, ff, np.random.default_rng(2290)); Xd, Cd = data_X(sub, gbl, gol, 1e-11)
    t1 = joint(Xd, Cd, ensemble(sub, ff, 2201, 1e-11)); T1 = t1["z"] < 2
    P(f"T1 null twin (FIRE mock as data): FIRE z_joint {t1['z']:.2f}: {'PASS' if T1 else 'FAIL'}"); twins_ok &= T1; RES["T1"] = t1
gbl, gol = forward(gals, law(A0["canonical"]), np.random.default_rng(2291)); Xd, Cd = data_X(gals, gbl, gol, 1e-11)
t2 = joint(Xd, Cd, ensemble(gals, law(A0["canonical"]), 2221, 1e-11)); T2 = t2["z"] < 2
P(f"T2 detection twin (form B mock as data): form B z_joint {t2['z']:.2f}: {'PASS' if T2 else 'FAIL'}"); twins_ok &= T2; RES["T2"] = t2
# variants
VAR = {}
if T:
    for vn, kw in (("V1 all gas", dict(T=load_tracks(allgas=True))), ("V2 radii 0.02-0.1", dict(T=load_tracks(rlo=0.02, rhi=0.1))),
                   ("V3 thr 5e-12", dict(T=T, thr=5e-12)), ("V4 thr 2e-11", dict(T=T, thr=2e-11)),
                   ("V5 Q<=1", dict(T=T, gals=build(1))), ("V6 match M_bar only", dict(T=T, mbar_only=True))):
        r = run_case(vn, kw.get("gals", gals), kw["T"], thr=kw.get("thr", 1e-11), mbar_only=kw.get("mbar_only", False), extra=False)
        VAR[vn] = {k: v for k, v in r.items() if not k.startswith("_")}
RES["variants"] = VAR
# words
ok = K1 and K3 and twins_ok
cands = {}
if "FIRE2" in prim: cands["FIRE-2"] = prim["FIRE2"]["zglob"]
for s in PUB: cands[s] = None
both = "FIRE2" in prim and abs(prim["FIRE2"]["zS"]) < 2 and abs(prim["FIRE2"]["zR"]) < 2
openesc = [s for s in PUB if prim[s]["passes_scatter"]]
if not ok: final = "BROKEN (a control or twin failed; no word)"
elif not cands.get("FIRE-2") and "FIRE2" not in prim: final = "NO FIRE DATA (no joint word)"
else:
    zg = prim["FIRE2"]["zglob"]; final = word(zg)
    flips = [v for v, r in VAR.items() if "FIRE2" in r and word(r["FIRE2"]["zglob"]) != final]
    if flips: final += " (FRAGILE: " + ", ".join(flips) + ")"
    if both: final += "; a published LCDM suite (FIRE-2) passes both slope and scatter: the no-go fails"
    if openesc and final.startswith("NO-GO"): final += "; unless NIHAO/EAGLE's unpublished slope fails (" + ", ".join(openesc) + " pass scatter)"
    if openesc: final += f"; open escapes (scatter passes, slope untested): {', '.join(openesc)}"
P(f"\nFINAL WORD (LCDM after escapes): {final}")
RES["final"] = final
json.dump(RES, open(os.path.join(HERE, "lng2_results" + ("_FAST" if FAST else "") + ("_DEBUG" if "LNG2_PROFDIR" in os.environ else "") + ("_LONGEST_INFO" if os.environ.get("LNG2_LONGEST") else "") + ".json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "lng2" + ("_FAST" if FAST else "") + ("_DEBUG" if "LNG2_PROFDIR" in os.environ else "") + ("_LONGEST_INFO" if os.environ.get("LNG2_LONGEST") else "") + ".out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if ok else 1)
