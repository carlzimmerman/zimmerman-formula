#!/usr/bin/env python3
"""LWT1, everything that can be known before a fresh width is read against gas share.
  python3 -B lwt1_pre.py shape canonical|alt     how much gas-share lean the shape of the line makes by itself, when the law is exact (no measured width enters)
  python3 -B lwt1_pre.py curves    are measured widths what measured rotation curves and gas layouts make, at every gas share? (galaxies with curves only; no law)
  python3 -B lwt1_pre.py dust      do star masses from less dusty light lean on gas share, more so edge-on? (no width enters)
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys; sys.dont_write_bytecode = True
import lwt1_lib as L, numpy as np, json, math, os, csv
from lwt1_lib import L10
say_ = []
def say(s): print(s, flush=True); say_.append(s)
def save(n, R): json.dump(R, open(os.path.join(L.HERE, n + ".json"), "w"), indent=1, default=float); open(os.path.join(L.HERE, n + ".out"), "w").write("\n".join(say_) + "\n" + L.END + "\n")
def shape():
    t = L.level(L.table()); t = L.cut(t, t["comp"] == 0); rng = np.random.default_rng(1); t = L.cut(t, rng.random(len(t["n"])) < .5); R = {}; dS, dA = L.donors("SPARC"), L.donors("Apertif"); ns = lambda *a: (0., 0.)
    for ft in sys.argv[2:3]:
        ms, mg = t["ms"], t["mg"]; r = 1.10 * L.RH(mg - L.HE); g = (1.12 * 10 ** ms + 1.28 * 10 ** mg) * L.G / r; v = L10(L.P.law(g, r, L.A0[ft]))
        for lab, d, kw in (("as chosen", dS, {}), ("gas layouts of Apertif", dA, {}), ("own motion 6 km/s", dS, dict(sig=6.)), ("own motion 12 km/s", dS, dict(sig=12.)), ("star discs a quarter longer", dS, dict(size=.1)), ("no bulges", dS, dict(bulge=False)), ("one side 1.3 times the other", dS, dict(lop=.13))):
            w = L.logw(t, L.A0[ft], None, d, L.pick(d, t["mb"], t["x"], K=3), e=0., shrink=False, **kw) - L10(2 * np.sin(np.radians(t["inc"]))); y = v - L.J["p1"] * w; o = [L.beta(y[q], t["x"][q], t["mb"][q]) for q in ((t["inc"] < 45), (t["inc"] >= 45) & (t["inc"] < 80), (t["inc"] >= 80))]; R[f"{ft}|{lab}"] = o; say(f"  [{ft:9s}] {lab:30s} true speed at the ring over the rule's, per tenfold gas over stars: tilt 30 to 45 {o[0]:+.4f}, 45 to 80 {o[1]:+.4f}, edge-on {o[2]:+.4f}; level {np.median(y) - math.log10(150) * (1 - L.J['p1']):+.3f}")
        if ft == "canonical":
            w0 = L.logw(t, L.A0[ft], None, dS, L.pick(dS, t["mb"], t["x"], K=3), e=0., shrink=False); b = []
            for _ in range(12): u = np.unique(rng.integers(0, len(dS["mb"]), len(dS["mb"]))); w = L.logw(t, L.A0[ft], None, dS, L.pick(dS, t["mb"], t["x"], K=3, use=u), e=0., shrink=False); b.append(L.beta(w - w0, t["x"], t["mb"]))
            R["donors"] = float(np.std(b)); say(f"  other draws of the measured gas layouts move this lean by {np.std(b):.4f}")
    say(f"  for comparison, GSH1's measured lean of the rule, put into the record: {L.J['lean']:+.3f} +- {L.J['elean']:.3f}"); save("lwt1_shape_" + sys.argv[2], R)
def robust(y, x, dp, e, n=300, seed=5):
    X = np.stack([np.ones(len(x)), x, dp], 1)
    def f(w0):
        p = np.zeros(3); s = .03; w = w0 / (e * e + s * s)
        for _ in range(40): p = np.linalg.solve((X.T * w) @ X, (X.T * w) @ y); r = y - X @ p; m = 1.4826 * np.median(abs(r)); s = math.sqrt(max(m * m - np.median(e) ** 2, 1e-4)); q = np.sqrt(e * e + s * s); w = w0 / q ** 2 * np.minimum(1, 2 * q / np.maximum(abs(r), 1e-9))
        return p, s
    p, s = f(np.ones(len(y))); rng = np.random.default_rng(seed); b = np.array([f(np.bincount(rng.integers(0, len(y), len(y)), minlength=len(y)).astype(float))[0] for _ in range(n)]); return p, b.std(0), s
def curves():
    P = L.P; S = []; dS = L.donors("SPARC"); T = L.dict_all = dict(np.load(os.path.join(L.EX, "gsh1", "fashi.npz")))
    def add(src, n, r, v, w, rh, inc, W, eW, eV, ms, mg, il): S.append(dict(src=src, n=n, v=np.interp(L.U * rh, np.r_[0, r], np.r_[0, v]) if len(r) > 5 else np.interp(L.U * rh, r, v) * np.tanh(L.U * rh / (.35 * r[0]) ) , w=w, inc=inc, W=W, eW=eW, eV=eV, ms=ms, mg=mg, il=il, last=v[-1]))
    ns = {"__file__": os.path.join(L.G1, "gsh1_width.py"), "__name__": "x"}; import contextlib, io
    with contextlib.redirect_stdout(io.StringIO()): exec(open(os.path.join(L.G1, "gsh1_width.py")).read().split("one = np.ones")[0], ns)
    dA = L.donors("Apertif"); A = json.load(open(os.path.join(L.EX, "dsc1_cache", "apertif_1.0000.json"))); ker = {}
    for q in P.tsv(os.path.join(L.EX, "apf1_apertif", "kinem.tsv")): ker.setdefault(q["AWES"], []).append((P.num(q["rad-kpc"]), P.num(q["Vcirc"]), P.num(q["Vrot"])))
    dens = {}
    for q in P.tsv(os.path.join(L.EX, "apf1_apertif", "density.tsv")): dens.setdefault(q["AWES"], []).append((P.num(q["rad-kpc"]), P.num(q["SigmaHI"])))
    def layout(r, s, rh):
        k = np.isfinite(s) & (s > 0); r, s = r[k], s[k]
        if len(r) < 3: return None
        u = r / rh; ls = np.interp(L.U, u, np.log(s)); t = L.U > u[-1]; ls[t] = np.log(s[-1]) + min((np.log(s[-1]) - np.log(s[-2])) / (u[-1] - u[-2]), -.8) * (L.U[t] - u[-1]); w = np.exp(ls) * L.U; return w / w.sum()
    for c, il in zip(ns["C"], ns["il"]):
        j = c["j"]; ms = T["msS"][j]; mg = T["mhi"][j] + L.HE
        if not (np.isfinite(ms) and np.isfinite(mg) and np.isfinite(il) and T["eW"][j] < .1 * T["W"][j] and T["D"][j] > 3 and 40 <= c["inc"] <= 85): continue
        rh = L.RH(mg - L.HE)
        if c["src"] == "S":
            d = np.loadtxt(os.path.join(P.DATA, "sparc_data", c["n"] + "_rotmod.dat"), ndmin=2); d = d[(d[:, 0] > 0) & (d[:, 1] > 0)]; m = P.meta()[c["n"]]; rh = L.RH(L10(m["MHI"])); u = d[:, 0] / rh; k = (u > .05) & (u < 2.1); q = L.pick(dS, np.array([L.xof(L10(.5 * m["L"]), L10(1.33 * m["MHI"]))[0]]), np.array([L.xof(L10(.5 * m["L"]), L10(1.33 * m["MHI"]))[1]]), K=6)[0]; v2 = (d[:, 3] * abs(d[:, 3]))[k] * rh / (P.G * 1.33 * m["MHI"])
            if k.sum() < 3: continue
            fit = [np.mean((np.interp(u[k], L.U, L.PULL @ dS["w"][a]) - v2) ** 2) for a in range(len(dS["mb"]))]; w = dS["w"][int(np.argmin(fit))]; add("SPARC", c["n"], d[:, 0], d[:, 1], w, rh, c["inc"], T["W"][j], T["eW"][j], c["eV"], ms, mg, il)
        else:
            r, vc, vr = np.array(sorted(ker[c["n"]])).T; a, s = np.array(sorted(dens[c["n"]])).T; k = np.isfinite(vr) & (vr > 0); w = layout(a, s, rh)
            if k.sum() < 2 or w is None: continue
            add("Apertif", c["n"], r[k], vr[k], w, rh, c["inc"], T["W"][j], T["eW"][j], c["eV"], ms, mg, il)
    na = {"__file__": os.path.join(L.G1, "gsh1_lean.py"), "__name__": "x"}; src = open(os.path.join(L.G1, "gsh1_lean.py")).read(); src = src[src.index("# W: WALLABY"):src.index('S("WALLABY: "')]; import gsh1 as A1; na.update(os=os, csv=csv, json=json, math=math, np=np, L10=L10, mid=L.MID, A=A1, B=A1.B, P=A1.P, D=A1.D, LI=A1.LI, B2=A1.B2, HERE=L.G1)
    exec(src, na); best = na["best"]
    for g in na["G"]:
        b = best[g["n"]]; f = lambda s: np.array([na["num"](q) for q in s.split(",")]); kpc = g["D"] * 1e3 * math.pi / 648000; r, v = f(b["rad"]) * kpc, f(b["vrot_model"]); rh = L.RH(g["mg"] - L.HE); w = layout(f(b["rad_sd"]) * kpc, f(b["sd_fo_model"] if b.get("sd_fo_model") else b["sd_model"]), rh)
        if w is None or not np.all(np.isfinite(v)): continue
        add("WALLABY", g["n"], r, v, w, rh, g["inc"], g["W"], 5., g["eV"], g["ms"], g["mg"], float(A1.B2.tilt(float(g["ba"]))) if g["ba"] is not None else np.nan)
    c = {k: np.array([s[k] for s in S]) for k in S[0]}; mb, x = L.xof(c["ms"], c["mg"]); sin = np.sin(np.radians(c["inc"])); R = {}
    e = np.sqrt((c["eW"] / c["W"]) ** 2 + (np.maximum(c["eV"], 3.3) / c["last"]) ** 2) / math.log(10); ok = mb > 8.7
    say(f"galaxies with a measured curve, a gas layout and a line width: {len(mb)} (" + ", ".join(f"{q} {int((c['src'] == q).sum())}" for q in ("SPARC", "Apertif", "WALLABY")) + "). Same tilt for curve and line, so tilt errors cancel")
    for lab, kw in (("as chosen", {}), ("own motion 6", dict(sig=6.)), ("own motion 12", dict(sig=12.)), ("one side 1.3 times the other", dict(lop=.13))):
        w = L10(L.width(L.line(c["v"], c["w"], sin, **{**dict(sig=9.), **kw}))); y = L10(c["W"]) - w; o = []
        for q_, k in [("all", ok)] + [(q, ok & (c["src"] == q)) for q in ("SPARC", "Apertif", "WALLABY")]:
            p, er, s = robust(y[k], w[k] - 2.45, x[k], e[k]); o.append(f"{q_} (n {int(k.sum())}) lean {p[2]:+.3f} +- {er[2]:.3f}, level {p[0]:+.3f}, slope with width {p[1]:+.3f}, scatter {s:.3f}"); R[f"{lab}|{q_}"] = dict(n=int(k.sum()), lean=float(p[2]), err=float(er[2]), level=float(p[0]), slope=float(p[1]))
        say(f"  {lab:28s} measured width over built width: " + " | ".join(o))
    w = L10(L.width(L.line(c["v"], c["w"], sin))); p, er, s = robust((L10(c["last"]) - L10(10 ** w / 2 / sin))[ok], (w - 2.45)[ok], x[ok], e[ok]); say(f"  last measured speed over built half width: lean {p[2]:+.3f} +- {er[2]:.3f} (what the line's shape does by itself)"); p2, er2, _ = robust((L10(c["last"]) - L10(c["W"] / 2 / sin))[ok], (L10(c["W"]) - 2.45)[ok], x[ok], e[ok]); say(f"  last measured speed over measured half width: lean {p2[2]:+.3f} +- {er2[2]:.3f}"); R["shape"] = (float(p[2]), float(er[2])); R["seen"] = (float(p2[2]), float(er2[2]))
    k = ok & np.isfinite(c["il"]) & (c["il"] >= 45) & (c["il"] <= 80) & (c["src"] != "SPARC") & (abs(c["il"] - c["inc"]) < 25); d = L10(np.sin(np.radians(c["il"]))) - L10(sin); p, er, _ = robust(d[k], (mb - 10)[k], x[k], np.full(k.sum(), .03)); say(f"  atlas tilt against the gas's own (Apertif, WALLABY, atlas 45 to 80, n {int(k.sum())}): log sin(atlas) - log sin(gas) leans on gas share by {p[2]:+.4f} +- {er[2]:.4f}"); R["tilts"] = (float(p[2]), float(er[2])); save("lwt1_curves", R)
def dust():
    t = L.table(); t = L.cut(t, t["comp"] == 0); R = {}
    for lab, y in (("z light less r light", t["mz"] - t["ms"]), ("W1 light less r light", t["mw"] - t["ms"]), ("colour g - r", t["gr"])):
        for lo, hi in ((30, 45), (45, 60), (60, 80), (80, 91)):
            k = (t["inc"] >= lo) & (t["inc"] < hi) & np.isfinite(y); b = L.beta(y[k], t["x"][k], t["mb"][k]); rng = np.random.default_rng(3); n = k.sum(); e = np.std([L.beta(y[k], t["x"][k], t["mb"][k], np.bincount(rng.integers(0, n, n), minlength=n).astype(float)) for _ in range(40)]); R[f"{lab}|{lo}"] = (b, float(e), float(np.median(y[k]))); say(f"  {lab:24s} tilt {lo} to {min(hi, 90)}: middle {np.median(y[k]):+.3f}, lean on gas share {b:+.3f} +- {e:.3f}")
    save("lwt1_dust", R)
if __name__ == "__main__": {"shape": shape, "curves": curves, "dust": dust}[sys.argv[1]]()
