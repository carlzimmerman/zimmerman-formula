#!/usr/bin/env python3
"""LNG1: LCDM's own predicted RAR low-acceleration slope vs SPARC (FROZEN_CRITERIA.md, committed alone before this file).
Run: python3 lng1_rar_slope.py   (writes lng1.out and lng1_results.json)"""
import os, sys, json, math, io, contextlib
import numpy as np
from scipy.stats import norm
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
CFG = os.path.join(ROOT, "campaign_fresh_gravity"); sys.path.insert(0, CFG)
src = open(os.path.join(CFG, "CFG476_lcdm_dmo_rar_tightness", "cfg476_dmo_rar.py")).read()
ns = {"__file__": os.path.join(CFG, "CFG476_lcdm_dmo_rar_tightness", "cfg476_dmo_rar.py"), "__name__": "c476"}
argv = sys.argv; sys.argv = [argv[0]]
with contextlib.redirect_stdout(io.StringIO()):
    exec(src[:src.index("rng = np.random.default_rng(76)")], ns)
sys.argv = argv
C, stat, moster, c_dm, G, MSUN, RHOC, KPC = ns["C"], ns["stat"], ns["moster"], ns["c_dm"], ns["G"], ns["MSUN"], ns["RHOC"], ns["KPC"]
from scipy.optimize import brentq
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
FAST = "--fast" in sys.argv                       # smoke only; the frozen run has no flag
NM = 40 if FAST else 200; NBOOT = 100 if FAST else 1000; NNUIS = 50 if FAST else 500

# ---------------------------------------------------------------- data (CFG476 selection, with meta kept for nuisances)
def build(qmax=2, ud=0.5, ub=0.7):
    out = []
    for g in C.load_sparc():
        m = g["meta"]
        if not m or m["Q"] > qmax: continue
        R = g["R"] * KPC
        b = (np.sign(g["Vgas"]) * g["Vgas"] ** 2 + ud * g["Vdisk"] ** 2 + ub * g["Vbul"] ** 2) * 1e6 / R
        ok = (b > 0) & (g["Vobs"] > 0)
        if ok.sum() < 3: continue
        L = m["L36"] * 1e9; vb2 = g["Vbul"][-1] ** 2; vd2 = g["Vdisk"][-1] ** 2; fb = vb2 / max(vb2 + vd2, 1e-9)
        Ms = L * (ud * (1 - fb) + ub * fb)
        out.append(dict(R=R[ok], gb=b[ok], V=g["Vobs"][ok], eV=np.clip(g["eV"][ok], 1, None), lMs=math.log10(max(Ms, 1e6)),
                        Vg=g["Vgas"][ok], Vd=g["Vdisk"][ok], Vb=g["Vbul"][ok], D=m["D"], eD=m["eD"], inc=m["Inc"], einc=m["eInc"],
                        Reff=max(m["Reff"], 0.05)))
    return out
def S_of(gals, V=None, thr=1e-11, gb=None, R=None):
    gbl = gb or [g["gb"] for g in gals]; Rl = R or [g["R"] for g in gals]; Vl = V or [g["V"] for g in gals]
    go = [(v * 1e3) ** 2 / r for v, r in zip(Vl, Rl)]; w = [1 / (g["eV"] / v) ** 2 for g, v in zip(gals, Vl)]
    if thr == 1e-11: return stat(gbl, go, w)
    gbc, goc = np.concatenate(gbl), np.concatenate(go); low = gbc < thr
    rms = stat(gbl, go, w)
    return rms[0], rms[1], float(np.polyfit(np.log10(gbc[low]), np.log10(goc[low]), 1)[0])

# ---------------------------------------------------------------- halo machinery
XG = np.logspace(-5, 2.5, 600)
def menc(a, b, g):
    rho = XG ** (-g) * (1 + XG ** a) ** (-(b - g) / a); f = XG ** 3 * rho
    return np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(np.log(XG)))])
def dc14(X):
    Xc = min(max(X, -4.1), -1.3)
    a = 2.94 - math.log10((10 ** (Xc + 2.33)) ** -1.08 + (10 ** (Xc + 2.33)) ** 2.29)
    b = 4.23 + 1.34 * Xc + 0.26 * Xc ** 2
    g = -0.06 + math.log10((10 ** (Xc + 2.56)) ** -0.68 + 10 ** (Xc + 2.56))
    return a, b, g, math.exp(3.4 * (Xc + 4.5)) * 1e-5
def fnfw(x): return np.log(1 + x) - x / (1 + x)
def halo_g(Mh, r, c, prof, X=None, Reff_m=None, force_n0=False):
    R200 = (3 * Mh * MSUN / (4 * math.pi * 200 * RHOC)) ** (1 / 3); rs = R200 / c
    if prof in ("NFW", "cNFW"):
        Me = Mh * MSUN * fnfw(r / rs) / fnfw(c)
        if prof == "cNFW":
            Mrs = Mh * MSUN * fnfw(1.0) / fnfw(c)
            tdyn = 2 * math.pi * math.sqrt(rs ** 3 / (G * Mrs)) / 3.156e16          # Gyr
            n = 0.0 if force_n0 else math.tanh(0.04 * 14.0 / tdyn); rc = 1.75 * Reff_m
            Me = Me * np.tanh(r / rc) ** n
        return G * Me / r ** 2
    a, b, g, cb = dc14(X); m = menc(a, b, g); rs = R200 / (c * (1 + cb))
    return G * Mh * MSUN * np.interp(r / rs, XG, m) / np.interp(R200 / rs, XG, m) / r ** 2
def behroozi(lM):
    le, lM1, al, de, ga = -1.777, 11.514, -1.412, 3.508, 0.316
    f = lambda x: -math.log10(10 ** (al * x) + 1) + de * (math.log10(1 + math.exp(x))) ** ga / (1 + math.exp(min(10 ** (-x), 700.0)))
    return le + lM1 + f(lM - lM1) - f(0.0)
SHMR = {"M": (moster, 0.15, 1.0), "B": (behroozi, 0.218, 1 / 1.2)}       # (relation, scatter in log M*, M200c / M_rel)
def inv(f, lMs): return brentq(lambda x: f(x) - lMs, 8.0, 15.5)
def mock(gals, recipe, seed, nm=NM, law=None):
    rng = np.random.default_rng(seed); rows = []; reps = []
    pre = []
    if law is None:
        f, sig, conv = SHMR[recipe[0]]
        for g in gals:
            l0 = inv(f, g["lMs"]); e = 1e-3; sl = (f(l0 + e) - f(l0 - e)) / (2 * e); pre.append((l0, sl))
    for it in range(nm):
        Vl = []
        for k, g in enumerate(gals):
            if law is not None:
                gm = law(g["gb"]) * g["gb"]
            else:
                l0, sl = pre[k]; Mh = 10 ** (l0 + rng.normal(0, sig) / sl) * conv
                c = c_dm(Mh) * 10 ** rng.normal(0, 0.11)
                gm = g["gb"] + halo_g(Mh, g["R"], c, recipe[1], X=g["lMs"] - math.log10(Mh), Reff_m=g["Reff"] * KPC)
            V = np.clip(np.sqrt(gm * g["R"]) / 1e3 + rng.normal(0, g["eV"]), 1, None); Vl.append(V)
        rows.append(S_of(gals, V=Vl, thr=THR)); reps.append(Vl)
    return np.array(rows), reps
def summ(rows):
    s = rows[:, 2]; return dict(S=float(np.nanmedian(s)), sig=float((np.nanpercentile(s, 84) - np.nanpercentile(s, 16)) / 2),
                               R=float(np.median(rows[:, 0])), a0=float(np.median(rows[:, 1])))

# ---------------------------------------------------------------- data-side errors
def data_errors(gals, V, seed_b=1210, seed_n=1211):
    rb = np.random.default_rng(seed_b); sb = []
    for _ in range(NBOOT):
        idx = rb.integers(0, len(gals), len(gals)); gg = [gals[i] for i in idx]; vv = [V[i] for i in idx]
        sb.append(S_of(gg, V=vv, thr=THR)[2])
    rn = np.random.default_rng(seed_n); sn = []
    for _ in range(NNUIS):
        zp = 10 ** rn.normal(0, 0.10); gbl, Rl, Vl = [], [], []
        for g, v in zip(gals, V):
            ud = 0.5 * zp * 10 ** rn.normal(0, 0.11); ub = 0.7 * zp * 10 ** rn.normal(0, 0.11)
            fD = max(rn.normal(g["D"], g["eD"]), 0.3 * g["D"]) / g["D"]
            inc = min(max(rn.normal(g["inc"], g["einc"]), 15.0), 90.0)
            fi = math.sin(math.radians(g["inc"])) / math.sin(math.radians(inc))
            R = g["R"] * fD
            b = (np.sign(g["Vg"]) * g["Vg"] ** 2 + ud * g["Vd"] ** 2 + ub * g["Vb"] ** 2) * 1e6 * fD / R
            b = np.where(b > 0, b, g["gb"]); gbl.append(b); Rl.append(R); Vl.append(v * fi)
        sn.append(S_of(gals, V=Vl, thr=THR, gb=gbl, R=Rl)[2])
    return float(np.std(sb)), float(np.std(sn))
def ztoglob(z, n=15):
    p = 2 * norm.sf(abs(z)); pg = 1 - (1 - p) ** n; return float(norm.isf(pg / 2)) if pg < 1 else 0.0
def word(zg): return "NO-GO" if zg >= 5 else "STRONG TENSION" if zg >= 3 else "TENSION" if zg >= 2 else "TENSION (consistent)"
def bword(z): return "PASSES" if abs(z) < 2 else "TENSION" if abs(z) < 3 else "FAILS"
A0 = {"canonical": 9.36e-11, "alt": 1.13e-10}

def analysis(gals, Vdata, tag, recipes, seeds, bseeds, full=True):
    d = S_of(gals, V=Vdata, thr=THR); sb, sn = data_errors(gals, Vdata)
    res = dict(data=dict(S=d[2], R=d[0], a0=d[1], sig_boot=sb, sig_nuis=sn), lcdm={}, formB={})
    P(f"[{tag}] DATA S {d[2]:.4f}  R {d[0]:.4f}  a0 {d[1]:.3e}  sigma_boot {sb:.4f}  sigma_nuis {sn:.4f}")
    for rc, sd in zip(recipes, seeds):
        s = summ(mock(gals, rc, sd)[0]); sig = math.sqrt(s["sig"] ** 2 + sb ** 2 + sn ** 2); z = (s["S"] - d[2]) / sig
        esc = rc[1] in ("DC14", "cNFW") and s["R"] <= d[0] + 0.05
        res["lcdm"]["+".join(rc)] = dict(**s, sigma=sig, z=z, escape=esc)
        P(f"   LCDM {'+'.join(rc):7s} S {s['S']:.4f} (mock half-16-84 {s['sig']:.4f})  R {s['R']:.4f}  a0 {s['a0']:.2e}  sigma {sig:.4f}  z {z:+.2f}  escape {'YES' if esc else 'no'}")
    for (fb, a0), sd in zip(A0.items(), bseeds):
        for kn, kern in (("nu_mono", C.nu_mono), ("P2", lambda y: np.sqrt(1 + 1 / y))):
            if kn == "P2" and not full: continue
            s = summ(mock(gals, None, sd if kn == "nu_mono" else sd + 2, law=lambda gb, a0=a0, kern=kern: kern(gb / a0))[0])
            sig = math.sqrt(s["sig"] ** 2 + sb ** 2 + sn ** 2); z = (s["S"] - d[2]) / sig
            res["formB"][f"{fb}/{kn}"] = dict(**s, sigma=sig, z=z, word=bword(z))
            P(f"   form B {fb:9s} {kn:7s} S {s['S']:.4f}  R {s['R']:.4f}  sigma {sig:.4f}  z {z:+.2f}  -> {bword(z)}")
    esc = {k: v for k, v in res["lcdm"].items() if v["escape"]}
    pool = esc or {k: v for k, v in res["lcdm"].items() if k.split("+")[1] in ("DC14", "cNFW")}
    kbest = min(pool, key=lambda k: abs(pool[k]["z"])); zl = pool[kbest]["z"]; zg = ztoglob(zl)
    res["escape"] = dict(recipe=kbest, z_local=zl, z_glob=zg, qualifying=bool(esc), word=word(zg))
    P(f"   AFTER ESCAPES: best LCDM recipe {kbest}{'' if esc else ' (no qualifying escape)'}  z_local {zl:+.2f}  z_glob (15 trials) {zg:.2f}  -> {word(zg)}")
    return res

THR = 1e-11
ALL = [(s, p) for s in ("M", "B") for p in ("NFW", "DC14", "cNFW")]
gals = build()
P(f"LNG1 run{' (FAST SMOKE, not the frozen run)' if FAST else ''}: N gal {len(gals)}; mocks {NM}, bootstrap {NBOOT}, nuisance {NNUIS}")
# controls
d0 = S_of(gals); k1 = abs(d0[2] - 0.605) <= 0.002 and abs(d0[0] - 0.0994) <= 0.001
P(f"K1 data S {d0[2]:.4f} (0.605 +- 0.002), R {d0[0]:.4f} (0.0994 +- 0.001): {'PASS' if k1 else 'FAIL'}")
g0 = gals[0]; r_ = g0["R"]; a_ = halo_g(1e11, r_, 10.0, "NFW"); b_ = halo_g(1e11, r_, 10.0, "cNFW", Reff_m=g0["Reff"] * KPC, force_n0=True)
k4 = float(np.max(np.abs(b_ / a_ - 1))) < 1e-6; P(f"K4 cNFW with n = 0 equals NFW: max |rel diff| {np.max(np.abs(b_/a_-1)):.1e}: {'PASS' if k4 else 'FAIL'}")
RES = dict(controls={}, primary=None, twins={}, variants={})
RES["primary"] = analysis(gals, [g["V"] for g in gals], "PRIMARY", ALL, range(1201, 1207), (1221, 1222))
k2 = abs(RES["primary"]["lcdm"]["M+NFW"]["S"] - 0.401) <= 0.01; k3 = abs(RES["primary"]["lcdm"]["M+DC14"]["S"] - 0.754) <= 0.01
P(f"K2 M+NFW median S vs CFG476 0.401: {'PASS' if k2 else 'FAIL'};  K3 M+DC14 median S vs CFG477 0.754: {'PASS' if k3 else 'FAIL'}")
RES["controls"] = dict(K1=k1, K2=k2, K3=k3, K4=k4)
# twins
_, rep = mock(gals, ("M", "DC14"), 1290, nm=1); t1 = analysis(gals, rep[0], "T1 null twin (M+DC14 mock as data)", [("M", "DC14")], [1202], (1221, 1222), full=False)
t1ok = abs(t1["lcdm"]["M+DC14"]["z"]) < 2
_, rep = mock(gals, None, 1291, nm=1, law=lambda gb: C.nu_mono(gb / A0["canonical"])); t2 = analysis(gals, rep[0], "T2 detection twin (form B canonical mock as data)", [("M", "DC14"), ("M", "cNFW")], [1202, 1203], (1221, 1222), full=False)
t2ok = abs(t2["formB"]["canonical/nu_mono"]["z"]) < 2
P(f"T1 null twin: M+DC14 |z| {abs(t1['lcdm']['M+DC14']['z']):.2f} < 2: {'PASS' if t1ok else 'FAIL'};  T2 detection twin: form B canonical |z| {abs(t2['formB']['canonical/nu_mono']['z']):.2f} < 2: {'PASS' if t2ok else 'FAIL'}")
RES["twins"] = dict(T1=t1, T2=t2, T1ok=t1ok, T2ok=t2ok)
# variants
VR = [("M", "DC14"), ("M", "cNFW")]
for vn, kw, thr in (("V1 Q<=1", dict(qmax=1), 1e-11), ("V2 thr 5e-12", {}, 5e-12), ("V3 thr 2e-11", {}, 2e-11),
                    ("V4 Upsilon_disk 0.4", dict(ud=0.4), 1e-11), ("V5 Upsilon_disk 0.6", dict(ud=0.6), 1e-11)):
    THR = thr; gv = build(**kw)
    RES["variants"][vn] = analysis(gv, [g["V"] for g in gv], vn, VR, (1202, 1203), (1221, 1222), full=False)
THR = 1e-11
ok = all(RES["controls"].values()) and t1ok and t2ok
pw = RES["primary"]["escape"]["word"]
flips = [k for k, v in RES["variants"].items() if v["escape"]["word"] != pw]
final = ("BROKEN (a control or twin failed; no word)" if not ok else pw + (" (FRAGILE: " + ", ".join(flips) + ")" if flips else ""))
P(f"\nFINAL WORD (LCDM, after escapes and look-elsewhere): {final}")
for k, v in RES["primary"]["formB"].items(): P(f"   form B {k}: z {v['z']:+.2f} -> {v['word']}")
RES["final"] = final
json.dump(RES, open(os.path.join(HERE, "lng1_results" + ("_FAST" if FAST else "") + ".json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "lng1" + ("_FAST" if FAST else "") + ".out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if ok else 1)
