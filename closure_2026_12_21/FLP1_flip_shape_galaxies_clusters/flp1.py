#!/usr/bin/env python3
"""FLP1 (FROZEN_CRITERIA 4bf4abdf33): slope of cold over baryons at the same pull in SPARC galaxies and X-COP clusters, and the speed of the flip.
python3 -B flp1.py -> flp1.json / .out / _MUTATE.out. No LCDM halo model on either side. Adopts nothing. kappa = 1/2 FITTED; footings never pooled."""
import os, sys, io, json, math, glob, contextlib
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); G, MS, KPC = 6.674e-11, 1.98892e30, 3.0856775814913673e19; A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; OUT, MUT = [], []
def P(s, m=False): print(s, flush=True); (MUT if m else OUT).append(s)
XL = lambda x: (np.sqrt(1 + 4 * x * x) - 1) / 2
# ---- SPARC, SHP1 / Lelli+2017 cuts
tab = {}
for l in open(os.path.join(REPO, "real_research", "data", "SPARC_Lelli2016c.mrt")):
    q = l.split()
    if len(q) >= 18 and os.path.exists(os.path.join(REPO, "real_research", "data", "sparc_data", q[0] + "_rotmod.dat")): tab[q[0]] = (float(q[5]), int(q[17]))
RAW = {}
for n, (inc, Q) in tab.items():
    if inc < 30 or Q == 3: continue
    d = np.atleast_2d(np.loadtxt(os.path.join(REPO, "real_research", "data", "sparc_data", n + "_rotmod.dat"))); RAW[n] = d
def sparc(ml=1.0):
    o = {}
    for n, d in RAW.items():
        r, V, e, Vg, Vd, Vb = d[:, :6].T; gb = (Vg * abs(Vg) + ml * (.5 * Vd * abs(Vd) + .7 * Vb * abs(Vb))) * 1e6 / (r * KPC); k = (e / V < .1) & (gb > 0)
        if k.sum(): o[n] = dict(r=r[k], gb=gb[k], D=(V[k] ** 2 * 1e6 / (r[k] * KPC)) / gb[k])
    return o
# ---- X-COP and groups through RB1 / SRJ1's loader, read only
SRC = os.path.join(REPO, "closure_2026_11_12", "SRJ1_settled_joint_clusters", "srj1.py"); code = open(SRC).read(); S = {"__file__": SRC, "__name__": "srj1_lib"}; _a = sys.argv; sys.argv = [SRC]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(code[:code.index("# ================================================================== CHECKS")], SRC, "exec"), S)
sys.argv = _a; li = S["li"]
def xcop(names=None, star=1.0, tilt=0.0, src="FORW"):
    o = {}
    for n in names or S["WITH"]:
        d = S["PROF"][n]; r = d["gr"]; Mg = d["gM"]; Mh = np.array([li(d["hr"], d["hM"], x) for x in r]) if src == "FORW" else hydro(n, r); Ms = np.array([li(d["sr"], d["sM"], x) if d["stars"] else S["fstar"](x / d["R500"]) * li(d["gr"], d["gM"], x) for x in r]) * star; k = np.isfinite(Mh) & np.isfinite(Ms) & (Mh > 0)
        Mb = (Mg + Ms)[k]; r = r[k]; Mh = Mh[k] / (1 - tilt * np.clip(r / d["R500"], 0, 1)); o[n] = dict(r=r, gb=G * Mb * MS / (r * KPC) ** 2, D=Mh / Mb)
    return o
def hydro(n, r):
    """second route: M = - r k T / (G mu m_p) (dln rho / dln r + dln T / dln r), smooth fits to the published gas mass and temperature points"""
    d = S["PROF"][n]; u = np.log(d["gr"]); c = np.polynomial.Polynomial.fit(u, np.log(d["gM"]), 5); lr = np.log(r); m1 = c.deriv()(lr); Mg = np.exp(c(lr)); rho = Mg * m1 / (4 * math.pi * r ** 3); f = lambda y: np.log(np.exp(c(y)) * c.deriv()(y) / np.exp(3 * y)); s = (f(lr + 1e-3) - f(lr - 1e-3)) / 2e-3
    p = os.path.join(REPO, "_external_data", "xcop_thermo_2026_11_02", n, f"{n}_temperature.fits")
    if not os.path.exists(p): return np.full(len(r), np.nan)
    with fits.open(p) as h: X, Z = h["XRAY"].data, h["XSZ"].data; R = np.r_[X["RW_X"], Z["RW_SZ"]].astype(float); T = np.r_[X["T_X"], Z["T_SZ"]].astype(float); e = np.r_[X["eT_X"], Z["eT_SZ"]].astype(float)
    with fits.open(p.replace(f"{n}_temperature", f"spectral_results_{n}")) as h: kT = np.array(h[1].data["KT"], float)
    T500 = float(np.median(kT / np.array(X["T_X"], float))); R, T, e = R * d["R500"], T * T500, e * T500          # files give R / R500 and T / T500; T500 from the same points in keV (DEPARTURES 2)
    k = np.isfinite(R) & (T > 0) & (e > 0) & (R > 30); t = np.polynomial.Polynomial.fit(np.log(R[k]), np.log(T[k]), 3, w=(T / e)[k]); M = -r * KPC * np.exp(t(lr)) * 1.602e-16 / (G * .6 * 1.6726e-27) * (s + t.deriv()(lr)) / MS; M[(r < R[k].min()) | (r > R[k].max())] = np.nan; return M
def stats(sysm, a0, win=(1.0, 3.2), law=None, vrm=False):
    o = {}
    for n, d in sysm.items():
        x = np.sqrt(a0 / d["gb"]); X = d["D"] - 1 if law is None else law(x); i = -1 if not vrm else int(np.argmin(abs(np.log(x)))); vL = (G * a0 * d["gb"][i] * (d["r"][i] * KPC) ** 2 / G) ** .25 / 1e3; k = (x >= win[0]) & (x <= win[1]) & (X > 0)
        if k.sum() < 5 or np.ptp(np.log10(x[k])) < .25: continue
        lx, lX = np.log(x[k]), np.log(X[k]); j = np.argmax(x[k]); o[n] = dict(p=float(np.polyfit(lx, lX, 1)[0]), plaw=float(np.polyfit(lx, np.log(XL(x[k])), 1)[0]), pr=float(np.polyfit(np.log(d["r"][k]), lX, 1)[0]), D=float(math.log10(X[k][j] / XL(x[k][j]))), v=float(vL), at=[float(np.interp(math.log(q), np.sort(lx), lX[np.argsort(lx)])) for q in (1, 2, 3)])
    return o
def med(v, seed=5): v = np.array(v); r = np.random.default_rng(seed); return float(np.median(v)), float(np.std(np.median(v[r.integers(0, len(v), (4000, len(v)))], 1)))
def words(g, c):
    pg, sg = med([q["p"] for q in g.values()]); pc, sc = med([q["p"] for q in c.values()]); l, _ = med([q["plaw"] for q in c.values()]); dl, sl = med([q["p"] - q["plaw"] for q in c.values()]); d, s = pc - pg, math.hypot(sg, sc)
    w1 = "DIFFERENT SHAPE" if abs(d) >= .3 and abs(d) >= 3 * s else "SAME SHAPE" if abs(d) < .3 and s <= .15 and abs(d) <= 2 * s else "NO VERDICT"
    w2 = "SET BY THE PULL" if abs(dl) <= 2 * sl and abs(pc) >= 3 * sc else "MORE CENTRAL THAN THE BARYONS" if pc < -.2 and (-.2 - pc) >= 3 * sc else "SET BY AMOUNT" if (abs(pc) <= 2 * sc or abs(pc) <= .2) and abs(dl) >= 3 * sl else "NEITHER"
    return dict(pg=pg, sg=sg, pc=pc, sc=sc, plaw=l, dlaw=dl, sdlaw=sl, diff=d, sdiff=s, w1=w1, w2=w2, ng=len(g), nc=len(c))
def groups(a0):
    o = {}
    for q in S["LOV"]: Mb = q["g5"] + 1.7e12 * (q["M5"] / 1e14) ** .6; x = math.sqrt(a0 / (G * Mb * MS / (q["R5"] * KPC) ** 2)); X = q["M5"] / Mb - 1; o[q["name"]] = dict(v=(G * a0 * Mb * MS) ** .25 / 1e3, D=math.log10(X / XL(x)), X=X, x=x)
    return o
def flip(cl):
    v = np.array([q["v"] for c in cl for q in c.values()]); D = np.array([q["D"] for c in cl for q in c.values()]); s = np.concatenate([[max(.05, 1.4826 * float(np.median(abs(np.array([q["D"] for q in c.values()]) - np.median([q["D"] for q in c.values()])))))] * len(c) for c in cl]); w = 1 / s ** 2; f = lambda k: float((w[k] * (D[k] - (w[k] * D[k]).sum() / w[k].sum()) ** 2).sum()) if k.any() else 0.0
    t = np.geomspace(30, 2500, 800); c2 = np.array([f(v < q) + f(v >= q) for q in t]); i = int(c2.argmin()); ok = t[c2 < c2[i] + 4]; lv = lambda k: float((w[k] * D[k]).sum() / w[k].sum()); return dict(best=float(t[i]), lo=float(ok.min()), hi=float(ok.max()), gain=f(np.ones(len(v), bool)) - float(c2[i]), low=lv(v < t[i]), high=lv(v >= t[i]), contiguous=bool(np.all(np.diff(np.where(c2 < c2[i] + 4)[0]) == 1)))
RES = dict(lane="FLP1", criteria="4bf4abdf33", note="Adopts nothing. kappa = 1/2 FITTED. Footings never pooled.", footings={}); SP = sparc(); XC = xcop(); P(f"SPARC {len(SP)} galaxies, {sum(len(d['r']) for d in SP.values())} points after cuts; X-COP {len(XC)} clusters with measured stars")
at5 = {p["name"]: p for p in S["xcop_last"](S["WITH"], "R500")}; ka4 = 0.0
for n in XC: d = S["PROF"][n]; q = d["R500"]; ka4 = max(ka4, abs(li(d["hr"], d["hM"], q) / (li(d["gr"], d["gM"], q) + li(d["sr"], d["sM"], q)) / (at5[n]["M_dyn"] / at5[n]["M_bar"]) - 1))   # the two masses, not their ratio (DEPARTURES 1)
P(f"KA4 X-COP M_dyn / M_b at R500 against RB1's loader: worst {ka4:.1e}")
for ft, a0 in A0.items():
    g, c, gr = stats(SP, a0), stats(XC, a0), groups(a0); W = words(g, c); R = RES["footings"][ft] = dict(main=W, clusters=c, groups=gr)
    allx = np.concatenate([np.sqrt(a0 / d["gb"]) for d in SP.values()]); allX = np.concatenate([d["D"] - 1 for d in SP.values()]); b = [float(np.median(allX[(np.log10(allx) >= u) & (np.log10(allx) < u + .25)])) for u in (0, .25)]
    k1 = max(abs(q["p"] - q["plaw"]) for s_ in (SP, XC) for q in stats(s_, a0, law=XL).values()); k2 = max(abs(q["p"]) for s_ in (SP, XC) for q in stats(s_, a0, law=lambda x: 0 * x + 5.41).values()); c2 = stats(xcop(src="T"), a0); W5 = words(g, c2) if len(c2) >= 4 else None
    KA = dict(KA1=k1 <= .02, KA2=k2 <= .02, KA3=ft == "alt" or max(abs(b[0] / 1.04 - 1), abs(b[1] / 2.21 - 1)) <= .02, KA4=ka4 <= 1e-6, KA5=bool(W5 and W5["w2"] == W["w2"])); R["KA"] = KA
    P(f"\n[{ft}] galaxies: slope {W['pg']:+.2f} +- {W['sg']:.2f} (n {W['ng']}); clusters: {W['pc']:+.2f} +- {W['sc']:.2f} (n {W['nc']}); the law on the clusters' points {W['plaw']:+.2f} (clusters minus law {W['dlaw']:+.2f} +- {W['sdlaw']:.2f})"); P(f"[{ft}] X at x = 1 / 2 / 3: galaxies " + " / ".join(f"{math.exp(np.median([q['at'][i] for q in g.values()])):.2f}" for i in range(3)) + "; clusters " + " / ".join(f"{math.exp(np.median([q['at'][i] for q in c.values()])):.2f}" for i in range(3)) + "; law " + " / ".join(f"{XL(q):.2f}" for q in (1, 2, 3)) + f"; slope in radius: galaxies {np.median([q['pr'] for q in g.values()]):+.2f}, clusters {np.median([q['pr'] for q in c.values()]):+.2f}")
    P(f"[{ft}] clusters one by one (law speed, slope, excess over the law): " + "; ".join(f"{n} {q['v']:.0f} {q['p']:+.2f} {q['D']:+.2f}" for n, q in c.items())); P(f"[{ft}] PART 1: {W['w1']} (difference {W['diff']:+.2f} +- {W['sdiff']:.2f}). PART 2: {W['w2']}")
    P(f"[{ft}] groups at R500: law speed {min(q['v'] for q in gr.values()):.0f} to {max(q['v'] for q in gr.values()):.0f}, x {np.median([q['x'] for q in gr.values()]):.1f}, X median {np.median([q['X'] for q in gr.values()]):.1f}, excess over the law {med([q['D'] for q in gr.values()])[0]:+.3f} +- {med([q['D'] for q in gr.values()])[1]:.3f}")
    F0, F1 = flip([g, c]), flip([g, gr, c]); vs = {"canonical": 668.5, "alt": 807.9}[ft]; mk = {"v*": vs, "1.185 v*": vs * (6.41 / 5.41) ** .75, "cooling ceiling, median": {"canonical": 353.2, "alt": 371.7}[ft], "cooling, lowest": {"canonical": 208.1, "alt": 223.3}[ft], "cooling, highest": {"canonical": 617.2, "alt": 656.1}[ft]}
    for lab, F in (("without groups", F0), ("with groups", F1)): F["word"] = f"FLIP BETWEEN {F['lo']:.0f} AND {F['hi']:.0f} km/s" if F["gain"] >= 9 else "NO STEP"; F["inside"] = {k: bool(F["lo"] <= v <= F["hi"]) for k, v in mk.items()}; P(f"[{ft}] PART 3, {lab}: {F['word']} (gain {F['gain']:.0f}; excess below {F['low']:+.2f}, above {F['high']:+.2f} dex{'' if F['contiguous'] else '; interval has gaps'}); inside: " + ", ".join(k for k, v in F["inside"].items() if v) + "; outside: " + ", ".join(k for k, v in F["inside"].items() if not v))
    R["flip"] = dict(without=F0, with_groups=F1); sw = {"mass-to-light x0.75": words(stats(sparc(.75), a0), c), "mass-to-light x1.25": words(stats(sparc(1.25), a0), c), "cluster stars x0.7": words(g, stats(xcop(star=.7), a0)), "cluster stars x1.5": words(g, stats(xcop(star=1.5), a0)), "hydrostatic tilt 20 %": words(g, stats(xcop(tilt=.2), a0)), "hydrostatic tilt 30 %": words(g, stats(xcop(tilt=.3), a0)), "window 0.8 to 3.2": words(stats(SP, a0, (.8, 3.2)), stats(XC, a0, (.8, 3.2))), "window 1 to 2.5": words(stats(SP, a0, (1, 2.5)), stats(XC, a0, (1, 2.5))), "all 12 clusters": words(g, stats(xcop(S["XN"]), a0)), **{f"without {n}": words(g, {k: v for k, v in c.items() if k != n}) for n in c}}
    if W5: sw["hydrostatic mass from T and n"] = W5
    R["sweeps"] = sw; f1 = [k for k, v in sw.items() if v["w1"] != W["w1"]]; f2 = [f"{k}: {v['w2']}" for k, v in sw.items() if v["w2"] != W["w2"]]; P(f"[{ft}] sweeps, cluster slope: " + "; ".join(f"{k} {v['pc']:+.2f}" for k, v in sw.items() if "without" not in k and "light" not in k) + f". Part 1 changes under: {f1 or 'none'}. Part 2 changes under: {f2 or 'none'}")
    Fv = flip([stats(SP, a0, vrm=True), gr, stats(XC, a0, vrm=True)]); P(f"[{ft}] flip with M_b taken at r_M for galaxies and clusters: {Fv['lo']:.0f} to {Fv['hi']:.0f} km/s"); R["flip"]["vrm"] = Fv
    P(f"[{ft}] known answers: KA1 {k1:.1e} KA2 {k2:.1e} KA3 medians {b[0]:.3f} / {b[1]:.3f} KA5 {W5 and W5['w2']} (n {len(c2)}): " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in KA.items()))
    # ---- after the numbers were seen (DEPARTURES 3): sets no word
    pg, pc = med([q["pr"] for q in g.values()]), med([q["pr"] for q in c.values()]); ph = dict(galaxies=pg, clusters=pc, diff=(pc[0] - pg[0]) / math.hypot(pg[1], pc[1])); P(f"[{ft}] post hoc, slope of X in radius: galaxies {pg[0]:+.2f} +- {pg[1]:.2f}, clusters {pc[0]:+.2f} +- {pc[1]:.2f}, apart by {abs(ph['diff']):.1f} sigma")
    x1g, x1c = med([q["at"][0] for q in g.values()]), med([q["at"][0] for q in c.values()]); P(f"[{ft}] post hoc, X at the law's own radius (x = 1): galaxies {math.exp(x1g[0]):.2f}, clusters {math.exp(x1c[0]):.2f}: {math.exp(x1c[0] - x1g[0]):.1f} times, {(x1c[0] - x1g[0]) / math.hypot(x1g[1], x1c[1]):.1f} sigma"); ph.update(x1=[x1g, x1c])
    al = [(q["v"], q["D"], k) for k, cl in enumerate((g, gr, c)) for q in cl.values()]; v, D, k = np.array(al).T; sg = np.array([max(.05, 1.4826 * float(np.median(abs(D[k == j] - np.median(D[k == j]))))) for j in (0, 1, 2)])[k.astype(int)]; best = min((float((((D - np.polyval(np.polyfit(t, D, 1, w=1 / sg), t)) / sg) ** 2).sum()), a, b) for a in np.geomspace(30, 900, 40) for b in np.geomspace(60, 1500, 40) if b > 1.2 * a for t in [np.clip(np.log(v / a) / np.log(b / a), 0, 1)]); one = float(((D - np.average(D, weights=1 / sg ** 2)) ** 2 / sg ** 2).sum()); ph["ramp"] = dict(gain=one - best[0], start=best[1], end=best[2]); P(f"[{ft}] post hoc, a gradual rise from {best[1]:.0f} to {best[2]:.0f} km/s gains {one - best[0]:.0f} over one level (sharp step: {F1['gain']:.0f}, one parameter fewer)"); bn = [(lo, hi, D[(v >= lo) & (v < hi)]) for lo, hi in ((30, 80), (80, 130), (130, 200), (200, 300), (400, 520), (520, 700), (1000, 1500))]; ph["bins"] = [(lo, hi, len(q), float(np.median(q)) if len(q) else None) for lo, hi, q in bn]; P(f"[{ft}] post hoc, excess over the law by law speed: " + "; ".join(f"{lo}-{hi} {np.median(q):+.2f} (n {len(q)})" for lo, hi, q in bn if len(q))); R["post_hoc"] = ph
    T = words(g, stats(XC, a0, law=lambda x: 2.5 * XL(x))); R["twin"] = T["w2"]; P(f"[{ft}] TWIN law's shape x 2.5 planted in X-COP: slope {T['pc']:+.2f} -> {T['w2']} ({'bites' if T['w2'] == 'SET BY THE PULL' else 'DOES NOT BITE'})", True)
json.dump(RES, open(os.path.join(HERE, "flp1.json"), "w"), indent=1, default=float); end = "\nAdopts nothing. kappa = 1/2 FITTED.\n"; open(os.path.join(HERE, "flp1.out"), "w").write("\n".join(OUT) + end); open(os.path.join(HERE, "flp1_MUTATE.out"), "w").write("\n".join(MUT) + end)
