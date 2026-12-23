#!/usr/bin/env python3
"""GSH1: do discs of equal ordinary mass turn equally fast, however much of it is gas? Rules: FROZEN_CRITERIA.md
  python3 -B gsh1.py check                      made-up speeds only
  python3 -B gsh1.py run                        the frozen run (refuses unless the rules are committed)
  python3 -B gsh1.py variants 1-4|5-8|9-12|13-16
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json, math, csv, subprocess; sys.dont_write_bytecode = True
import gsh1_build as B, dsc2_skies as K, dsc2_build as B2, apf1_light as LI, numpy as np
from scipy.ndimage import gaussian_filter
from scipy.interpolate import RegularGridInterpolator as RG
X, D, P = K.X, K.D, K.P; HERE = B.HERE; J = json.load(open(os.path.join(HERE, "gsh1_width.json"))); mid = np.poly1d(J["mid"]); HE = math.log10(1.33); MODELS = ("law", "count", "moster", "behroozi", "lensing", "simba", "um"); GH = np.polynomial.hermite_e.hermegauss(5); L10 = np.log10; ZC = os.path.join(B.REPO, "_external_data", "gsh1", "zlight.npy")
SYS = dict(s=0.10, sm=0.03, g=0.06, D_=0.02, ring=0.05, rlean=0.03, glean=0.025, slean=0.01)
def sample(near=False, dmin=15, lo=45, zlight=False, w20=False, snr=15, mmin=9.0, mmax=11.5, other=False, blue=False, turb=0.0, alfalfa=False, lean=True):
    if alfalfa:
        t = X.table(mmin=9.0, mmax=11.5); t["eg"] = np.full(len(t["ms"]), 0.06); t["xw"] = t["x"]; t["p1"] = X.W0["p1"]; v = t["v"]; ms, mg = t["ms"], t["mg"]
    else:
        T = dict(np.load(B.OUT)); i = B2.tilt(T["sba"]); mhi = T["mhi"] + (L10(np.maximum(T["Ss"], 1) / np.maximum(T["Sb"], 1)) if other else 0); ms = np.load(ZC) + 2 * L10(T["D"]) if zlight else T["msS"]; W = T["W"].copy()
        k = ~T["seen"] & np.isfinite(ms) & ~np.isin(T["n"], J["used"]) & (T["D"] > dmin) & (T["mhi"] > 7) & (T["snr"] >= snr) & (T["eW"] < 0.1 * T["W"]) & (i >= lo) & (i <= 80) & (T["ebv"] < 0.15) & ((T["comp"] == 0) | near) & np.isfinite(mhi)
        if blue: k &= T["gr"] < 0.65
        if w20: k &= T["W20"] > 0; a = np.polyfit(L10(W[k]), L10(T["W20"][k]), 1); W = np.where(T["W20"] > 0, 10 ** ((L10(np.maximum(T["W20"], 1)) - a[1]) / a[0]), W)
        if turb: k &= W > 3 * turb; W = np.sqrt(np.maximum(W ** 2 - (2.355 * turb) ** 2, 100))
        ms, mg = ms[k], mhi[k] + HE; xw = L10(W[k] / 2 / np.sin(np.radians(i[k])) / 150); t = dict(ms=ms, mg=mg, xw=xw, r=1.10 * 10 ** (0.506 * (mg - HE) - 3.293) / 2, eg=np.hypot(np.clip(np.nan_to_num(T["emhi"][k], nan=0.05), 0, 0.3), 0.05), p1=J["p1"], D=T["D"][k]); v = math.log10(150) + J["p0"] + J["p1"] * xw
    mb = L10(10 ** ms + 10 ** mg); q = (mb >= mmin) & (mb < mmax); p1 = t.pop("p1"); t = {a: b[q] for a, b in t.items()}; t["mb"] = mb[q]; t["x"] = t["mg"] - t["ms"] - mid(np.clip(t["mb"], 8.5, 11.5)); t["v"] = v[q] + (J["lean"] * t["x"] if lean else 0); t["p1"] = p1; return t
def slopes(ms, mg):
    """d ln(number) / d mass in both masses, from the sample's own density, smoothed by 0.15 dex"""
    h = 0.05; ex, ey = np.arange(5.5, 13, h), np.arange(6.5, 12.5, h); H = gaussian_filter(np.histogram2d(ms, mg, (ex, ey))[0], 3); G = np.log(H + 1e-3); a, b = np.gradient(G, h); c = (ex[1:] - h / 2, ey[1:] - h / 2); q = np.stack([ms, mg], 1); return tuple(np.clip(RG(c, z, bounds_error=False, fill_value=0)(q), -10, 10) for z in (a, b))
def fore(t, model, a0, e=0.12, s=0.0, sm=0.0, g=0.0, D_=0.0, dm=0.0, dc=0.0, ring=0.0, rlean=0.0, glean=0.0, slean=0.0):
    if "sl" not in t: t["sl"] = slopes(t["ms"], t["mg"])
    a, b = t["sl"]; o = 0.0; mg = 10 ** (t["mg"] + t["eg"] ** 2 * b + g + 2 * D_); r = t["r"] * 10 ** (D_ + ring + rlean * t["x"])
    for x, w in zip(*GH): ms = 10 ** (t["ms"] + e * e * a + e * x + s + sm * (t["ms"] - 10.5) + 2 * D_); o = o + w / GH[1].sum() * D.fore(dict(r=r, Ms=ms, Mg=mg, st=1.12 * 10 ** (slean * t["x"]) * P.G * ms / r, gs=1.28 * 10 ** (glean * t["x"]) * P.G * mg / r), model, a0, dm=dm, dc=dc)
    return o
def beta(y, x, mb, w0=None, step=0.25, need=20):
    """robust slope of y on x with an own level per mass step and one slope with mass inside the steps"""
    j = np.floor((mb - 9) / step).astype(int); j -= j.min(); n = np.bincount(j); k = n[j] >= need; y, x, j, m = y[k], x[k], j[k], mb[k]; w0 = np.ones(len(y)) if w0 is None else w0[k]; w = w0.copy(); p = np.zeros(2)
    for _ in range(25):
        c = np.maximum(np.bincount(j, w), 1e-12); q = lambda a: a - (np.bincount(j, w * a) / c)[j]; yy = q(y); A = np.stack([q(x), q(m)], 1); new = np.linalg.solve((A.T * w) @ A, (A.T * w) @ yy); r = yy - A @ new; sc = 1.4826 * np.median(abs(r)); w = w0 * np.minimum(1, 1.5 * sc / np.maximum(abs(r), 1e-9))
        if abs(new - p).max() < 1e-6: break
        p = new
    return float(new[0])
def judge(t, model, a0, rng, redraw=200, e=0.12):
    f = fore(t, model, a0, e); y = t["v"] - f; b = beta(y, t["x"], t["mb"]); n = len(y); st = float(np.std([beta(y, t["x"], t["mb"], np.bincount(rng.integers(0, n, n), minlength=n).astype(float)) for _ in range(redraw)])); parts = {}
    for k, v in SYS.items(): parts[k] = beta(t["v"] - fore(t, model, a0, e, **{k: v}), t["x"], t["mb"]) - b
    if model != "law": parts["dm"] = beta(t["v"] - fore(t, model, a0, e, dm=0.10), t["x"], t["mb"]) - b; parts["dc"] = beta(t["v"] - fore(t, model, a0, e, dc=0.05), t["x"], t["mb"]) - b
    parts["star error"] = 0.5 * (beta(t["v"] - fore(t, model, a0, 0.16), t["x"], t["mb"]) - beta(t["v"] - fore(t, model, a0, 0.08), t["x"], t["mb"])); parts["width slope"] = beta(y + J["cov"][1][1] ** 0.5 * t["xw"], t["x"], t["mb"]) - b; parts["rule's lean"] = J["elean"]; er = float(np.sqrt(st ** 2 + sum(v * v for v in parts.values()))); z = b / er
    th = np.percentile(t["x"], [0, 33.3, 66.7, 100]); lv = [float(np.median((y - np.interp(t["mb"], *run_med(t["mb"], y)))[(t["x"] >= a) & (t["x"] <= c)])) for a, c in zip(th[:-1], th[1:])]; raw = [float(np.median(y[(t["x"] >= a) & (t["x"] <= c)])) for a, c in zip(th[:-1], th[1:])]
    return dict(beta=b, chance=st, err=er, z=z, word="HOLDS" if abs(z) <= 2 else "STRAINED" if abs(z) <= 3 else "BREAKS", parts={k: float(v) for k, v in parts.items()}, thirds=raw, thirds_level=lv, by_mass={f"{a:.2f}": beta(y[q], t["x"][q], t["mb"][q]) for a in (9.0, 9.75, 10.25, 10.75) for q in [(t["mb"] >= a) & (t["mb"] < a + (0.75 if a in (9.0, 10.75) else 0.5))] if q.sum() > 60})
def run_med(m, y): e = np.arange(9, 11.76, 0.25); c = [(0.5 * (a + b), np.median(y[(m >= a) & (m < b)])) for a, b in zip(e[:-1], e[1:]) if ((m >= a) & (m < b)).sum() > 9]; return [a for a, _ in c], [b for _, b in c]
def resolved(rng, say):
    """the same slope from measured outer speeds: SPARC and Apertif (rungs S and P of DSC1), their own rings and V^2"""
    T = D.rungs(); k = np.isin(T["rung"], ("S", "P")); T = {a: b[k] for a, b in T.items()}; ms, mg = L10(T["Ms"]), L10(T["Mg"]); mb = L10(T["Ms"] + T["Mg"]); x = mg - ms - mid(np.clip(mb, 8.5, 11.5)); v = L10(T["V"]); c = np.polyfit(mg, ms, 2); d = ms - np.polyval(c, mg); s2 = np.var(d); sh = -0.12 ** 2 / s2 * d; O = {}
    for sub, q in (("both", mb > 0), ("SPARC", T["rung"] == "S"), ("Apertif", T["rung"] == "P")):
        for ft, a0 in P.A0.items():
            def ff(e2=1.0, s=0.0, g=0.0): u = 10 ** (sh * e2 + s); return D.fore(dict(T, Ms=T["Ms"] * u, st=T["st"] * u, Mg=T["Mg"] * 10 ** g, gs=T["gs"] * 10 ** g), "law", a0)
            y = v - ff(); g = lambda y, w=None: beta(y[q], x[q], np.maximum(mb[q], 7.0), w, 0.5, 5); b = g(y); n = int(q.sum()); st = np.std([g(y, np.bincount(rng.integers(0, n, n), minlength=n).astype(float)) for _ in range(300)]); sy = [g(v - ff(s=0.10)) - b, g(v - ff(g=0.04)) - b, 0.5 * (g(v - ff(1.78)) - g(v - ff(0.44)))]; er = float(np.sqrt(st ** 2 + sum(a * a for a in sy))); O[sub + "|" + ft] = dict(n=n, beta=b, err=er, z=b / er); say(f"  [{ft:9s}] resolved speeds, {sub:8s} n {n:3d}: law's beta {b:+.3f} +- {er:.3f} (z {b / er:+.1f})")
    return O
def lane(t, ft, rng, say, models=MODELS, e=0.12):
    R = {m: judge(t, m, P.A0[ft] if m == "law" else None, rng, e=e) for m in models}; zl = R["law"]["z"] ** 2
    for m, r in R.items():
        r["against"] = "" if m == "law" else "NEARER THAN THE LAW" if r["z"] ** 2 < zl - 9 else "FARTHER" if r["z"] ** 2 > zl + 9 else "LEVEL"; top = sorted(r["parts"].items(), key=lambda a: -abs(a[1]))[:3]
        say(f"  [{ft}] {m:9s} beta {r['beta']:+.3f} +- {r['err']:.3f} (chance {r['chance']:.3f}; largest others " + ", ".join(f"{a} {abs(b):.3f}" for a, b in top) + f") z {r['z']:+.1f} {r['word']:8s} {r['against']:20s} | miss in gas-poor, middle, gas-rich third " + " ".join(f"{a:+.3f}" for a in r["thirds"]) + " | by mass " + " ".join(f"{a}: {b:+.3f}" for a, b in r["by_mass"].items()))
    w = {"HOLDS": "EQUAL MASS, EQUAL SPEED", "STRAINED": "LEANS", "BREAKS": "GAS SHARE MATTERS, THE LAW BREAKS"}[R["law"]["word"]]; return dict(n=len(t["v"]), models=R, word=w)
V = {1: ("neighbours kept", dict(near=True)), 2: ("beyond 60 Mpc", dict(dmin=60)), 3: ("tilt 60 to 80", dict(lo=60)), 4: ("star masses from z light", dict(zlight=True)), 5: ("ring at 0.7", {}), 6: ("ring at 1.4", {}), 7: ("W20 for W50", dict(w20=True)), 8: ("signal to noise at least 30", dict(snr=30)), 9: ("above 10^10.25", dict(mmin=10.25)), 10: ("below 10^10.25", dict(mmax=10.25)), 11: ("lean of the width rule not applied", dict(lean=False)), 12: ("the other flux", dict(other=True)), 13: ("red ones out (g - r below 0.65)", dict(blue=True)), 14: ("star-mass error 0.20", {}), 15: ("10 km/s of turbulence out", dict(turb=10.0)), 16: ("ALFALFA's discs instead", dict(alfalfa=True))}
def ok(): q = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip(); return bool(q("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md")) and not q("status", "--porcelain", "--", "FROZEN_CRITERIA.md")
def save(R, say, name): json.dump(R, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=lambda v: v.tolist() if hasattr(v, "tolist") else str(v)); open(os.path.join(HERE, name + ".out"), "w").write("\n".join(say.L) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
if __name__ == "__main__":
    say = P.Out(); c = sys.argv[1]; R = {}; K.SKY.update(simba=K.Sky("simba"), um=K.Sky("um"))
    if c == "check":
        t = sample(); rng = np.random.default_rng(7); say(f"{len(t['ms'])} discs; made-up speeds only: true masses = the listed ones, then errors of 0.12 in stars and 0.06 in gas added; beta should come back as planted")
        for m in MODELS:
            for pl in (0.0, -0.10):
                o = []
                for _ in range(3): true = dict(t); f = fore(dict(t, eg=t["eg"] * 0), m, P.A0["canonical"], e=1e-6); v = f + pl * t["x"] + rng.normal(size=len(f)) * 0.06; u = dict(t, ms=t["ms"] + 0.12 * rng.normal(size=len(f)), mg=t["mg"] + 0.06 * rng.normal(size=len(f)), eg=np.full(len(f), 0.06)); u.pop("sl", None); u["mb"] = L10(10 ** u["ms"] + 10 ** u["mg"]); u["x"] = u["mg"] - u["ms"] - mid(np.clip(u["mb"], 8.5, 11.5)); o.append(beta(v - fore(u, m, P.A0["canonical"]), u["x"], u["mb"]))
                say(f"  truth {m:9s} planted {pl:+.2f}: " + " ".join(f"{a:+.3f}" for a in o))
        save(R, say, "gsh1_check")
    elif not ok(): print("the rules are not committed: nothing is run")
    elif c == "run":
        t = sample(); say(f"{len(t['v'])} fresh discs; gas over stars at one mass spreads by {1.4826 * np.median(abs(t['x'] - np.median(t['x']))):.2f} dex; beta in dex of speed per factor ten in gas over stars"); R["resolved"] = resolved(np.random.default_rng(3101), say)
        for ft in P.A0:
            R[ft] = lane(t, ft, np.random.default_rng(3102), say); q, l = R["resolved"]["both|" + ft], R[ft]["models"]["law"]
            if l["word"] == "BREAKS" and abs(q["z"]) <= 2 and abs(q["beta"] - l["beta"]) > 3 * math.hypot(q["err"], l["err"]): R[ft]["word"] = "CONTESTED"
            say(f"  LANE WORD [{ft}]: {R[ft]['word']}")
        save(R, say, "gsh1")
    elif c == "variants":
        lo, hi = map(int, sys.argv[2].split("-"))
        for j in range(lo, hi + 1):
            lab, kw = V[j]
            if kw.get("zlight") and not os.path.exists(ZC): T = np.load(B.OUT); A = [LI.light(x) for x in csv.DictReader(open(LI.SGA))]; F = json.load(open(os.path.join(HERE, "..", "APF1_apertif_fresh_outer_speeds", "apf1_light.json")))["fz"]; fz, gr = (np.array([A[i][a] for i in T["sga"]], float) for a in ("fz", "gr")); np.save(ZC, np.where((fz > 0) & (abs(gr - .6) < 1), L10(0.5 * np.where(fz > 0, fz, 1)) + F["c0"] + F["c1"] * (gr - 0.6), np.nan))
            t = sample(**kw)
            if j in (5, 6): t["r"] = t["r"] * (0.7 if j == 5 else 1.4)
            for ft in P.A0: q = R[f"x{j}|{ft}"] = lane(t, ft, np.random.default_rng(3200 + j), lambda *_: None, e=0.20 if j == 14 else 0.12); say(f"  [{ft:9s}] x{j:<2d} {lab:36s} {q['n']:5d}: {q['word']:34s} " + "; ".join(f"{m} {r['beta']:+.3f} (z {r['z']:+.1f})" for m, r in q["models"].items()))
        save(R, say, "gsh1_variants_" + sys.argv[2])
