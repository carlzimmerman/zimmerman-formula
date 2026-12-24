#!/usr/bin/env python3
"""LWT1, after the word (no votes): the galaxies with measured curves. Same galaxies, same law, same masses: does the last measured speed fall short in gas-rich discs while the line width does not?
python3 -B lwt1_after.py edge canonical|alt
python3 -B lwt1_after.py why canonical|alt      where the law's own slope comes from
python3 -B lwt1_after.py more canonical|alt     the whole sample by tilt, blur, distance and signal
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys; sys.dont_write_bytecode = True
import lwt1_lib as L, lwt1_pre as F, numpy as np, math, os, json, io, contextlib
from lwt1_lib import L10, P
def galaxies():
    """the 253 of lwt1_curves with their atlas sizes and last radius: FASHI's for SPARC and Apertif (WALLABY's own widths are left out: atlas rows not kept there)"""
    ns = {"__file__": os.path.join(L.G1, "gsh1_width.py"), "__name__": "x"}
    with contextlib.redirect_stdout(io.StringIO()): exec(open(os.path.join(L.G1, "gsh1_width.py")).read().split("one = np.ones")[0], ns)
    T = dict(np.load(os.path.join(L.EX, "gsh1", "fashi.npz"))); a = dict(np.load(os.path.join(L.EX, "car1", "atlas.npz"))); ker = {}; o = []
    for q in P.tsv(os.path.join(L.EX, "apf1_apertif", "kinem.tsv")): ker.setdefault(q["AWES"], []).append((P.num(q["rad-kpc"]), P.num(q["Vcirc"])))
    gal = {q["AWES"]: q for q in P.tsv(os.path.join(L.EX, "apf1_apertif", "galaxies.tsv"))}; M = P.meta()
    for c, il in zip(ns["C"], ns["il"]):
        j = c["j"]; g = T["sga"][j]
        if c["src"] == "S": r = np.loadtxt(os.path.join(P.DATA, "sparc_data", c["n"] + "_rotmod.dat"), ndmin=2)[-1, 0]; D0 = M[c["n"]]["D"]
        else: k = [q for q in sorted(ker[c["n"]]) if q[1] > 0]; r = k[-1][0]; D0 = P.num(gal[c["n"]]["Dcf4-1"])
        D = T["D"][j]; o.append((c["src"] == "S", c["V"], c["eV"], c["inc"], r / D0 * D, T["W"][j], T["eW"][j], T["msS"][j], T["mhi"][j] + L.HE, L.KD * a["a50"][g] * D * 1e3 / 206265, a["n"][g], D, il))
    k = ("S", "V", "eV", "inc", "r", "W", "eW", "ms", "mg", "Rd", "sersic", "D", "il"); o = np.array(o, float); t = {q: o[:, i] for i, q in enumerate(k)}; t["sersic"] = np.nan_to_num(t["sersic"], nan=1.4); t["mb"], t["x"] = L.xof(t["ms"], t["mg"]); t["eg"] = np.full(len(o), .06)
    k = np.isfinite(t["ms"] + t["mg"] + t["Rd"] + t["r"]) & (t["Rd"] > 0) & (t["eW"] < .1 * t["W"]) & (t["D"] > 3) & (t["inc"] >= 40) & (t["inc"] <= 85) & (t["mb"] > 9) & (t["mb"] < 11.5); return L.cut(t, k)
def edge(ft):
    t = galaxies(); d = L.donors("SPARC"); a0 = L.A0[ft]; pk = L.pick(d, t["mb"], t["x"], K=3); sin = np.sin(np.radians(t["inc"])); p = np.polyfit(t["mg"], t["ms"], 2); q = t["ms"] - np.polyval(p, t["mg"]); sh = -.12 ** 2 / np.var(q) * q; R = {}
    def two(s=0., size=0., k_=1.):
        ms = t["ms"] + k_ * sh + s; rh = L.RH(t["mg"] - L.HE); w = L.logw(t, a0, None, d, pk, e=0., shrink=False, sin=sin, ms=ms, size=size); v = 0.
        for j in range(3): c = L.curve(ms, t["mg"], t["Rd"] * 10 ** size, rh, d["w"][pk[:, j]], a0, np.clip((t["sersic"] - 1) / 5, 0, .5)); u = np.clip(t["r"] / rh, L.U[0], L.U[-1]); f = (u - L.U[0]) / L.DU; i = np.minimum(f.astype(int), len(L.U) - 2); f = f - i; n = np.arange(len(u)); v = v + .5 * L10(c[n, i] * (1 - f) + c[n, i + 1] * f) / 3
        return L10(t["V"]) - v, L10(t["W"]) - w, v - L10(10 ** w / 2 / sin)
    E, W, S_ = two(); X = (t["mb"] - 10); e = np.hypot(np.maximum(t["eV"], 3.3) / t["V"], .03) / math.log(10); ew = np.hypot(t["eW"] / t["W"], .03) / math.log(10); out = []
    F.say(f"  [{ft}] {len(X)} galaxies with a measured curve and a FASHI width; slope per tenfold gas over stars at one ordinary mass")
    for lab, y, er in (("last measured speed over the law's there", E, e), ("line width over the law's line", W, ew), ("the first less the second (tilt and masses cancel in part)", E - W, np.hypot(e, ew)), ("what the law itself asks for that difference", S_, np.full(len(X), .01)), ("speed over half width, as measured", E - W + S_, np.hypot(e, ew))):
        p, b, s = F.robust(y, X, t["x"], er); q = [F.robust(two(**k)[0 if y is E else 1] if (y is E or y is W) else (lambda z: z[0] - z[1])(two(**k)), X, t["x"], er, n=2)[0][2] - p[2] for k in (dict(s=.1), dict(size=.05), dict(k_=0.), dict(k_=1.8))] if y is not S_ and lab[:5] != "speed" else [0]; tot = math.sqrt(b[2] ** 2 + sum(v * v for v in q[:2]) + (.25 * (q[3] - q[2]) ** 2 if len(q) > 2 else 0)); R[lab] = (float(p[2]), float(b[2]), tot); F.say(f"     {lab:60s} {p[2]:+.3f} +- {b[2]:.3f} (chance), {tot:.3f} (with star scale 0.1, size 0.05, star-mass error); middle {np.median(y):+.3f}")
    F.save(f"lwt1_after_edge_{ft}", R)
def more(ft):
    import lwt1 as Z; a0 = L.A0[ft]; d = L.donors("SPARC"); R = {}; O = {}
    for on in (True, False): t, slp = Z.tables(on=on)[0]; t = L.cut(t, t["comp"] == 0); y = L10(t["W"]) - L.logw(t, a0, slp, d, L.pick(d, t["mb"], t["x"], K=2)); O[on] = (t, y, L10(t["W"]) - L10(2 * np.sin(np.radians(t["inc"]))))
    def one(t, y, s, k): return L.beta(y[k], t["x"][k], t["mb"][k]), Z.boot(y[k], L.cut(t, k), np.random.default_rng(1), 40), L.beta(s[k], t["x"][k], t["mb"][k]), int(k.sum())
    for on, lab in ((False, "masses and sizes as listed"), (True, "levelled by tilt")):
        t, y, s = O[on]; F.say(f"  [{ft}] by tilt, {lab}: slope of the width over the law's line (slope of the width itself)"); F.say("      " + "; ".join(f"{lo} to {min(hi, 90)}: {b:+.3f} +- {e:.3f} ({w:+.3f})" for lo, hi in ((30, 45), (45, 60), (60, 70), (70, 80), (80, 91)) for b, e, w, n in [one(t, y, s, (t["inc"] >= lo) & (t["inc"] < hi))])); R[lab] = [one(t, y, s, (t["inc"] >= lo) & (t["inc"] < hi)) for lo, hi in ((30, 45), (45, 60), (60, 70), (70, 80), (80, 91))]
    t, y, s = O[True]; m = (t["inc"] >= 45) & (t["inc"] <= 80)
    for lab, cs in (("half-light size on the sky, arcsec (blur 1.2)", [("under 7", t["a50"] < 7), ("7 to 12", (t["a50"] >= 7) & (t["a50"] < 12)), ("over 12", t["a50"] >= 12)]), ("distance, Mpc", [(f"{a} to {b}", (t["D"] >= a) & (t["D"] < b)) for a, b in ((15, 40), (40, 70), (70, 100), (100, 150), (150, 400))]), ("signal to noise", [("15 to 20", t["snr"] < 20), ("20 to 30", (t["snr"] >= 20) & (t["snr"] < 30)), ("over 30", t["snr"] >= 30)]), ("ordinary mass", [(f"{a} to {b}", (t["mb"] >= a) & (t["mb"] < b)) for a, b in ((9, 9.75), (9.75, 10.25), (10.25, 10.75), (10.75, 11.5))])):
        q = [(l, *one(t, y, s, m & k)) for l, k in cs]; w = np.array([1 / v[2] ** 2 for v in q]); R[lab] = q; F.say(f"  [{ft}] tilt 45 to 80 by {lab}: " + "; ".join(f"{l}: {b:+.3f} +- {e:.3f} (width itself {c:+.3f}, n {n})" for l, b, e, c, n in q) + f" | mean of the parts {float((w * [v[1] for v in q]).sum() / w.sum()):+.3f}")
    F.save(f"lwt1_after_more_{ft}", R)
def why(ft):
    """GSH1's own discs, no width seen used but in the last line: what the law asks widths to do, with parts of the discs' differences switched off"""
    import lwt1 as Z; a0 = L.A0[ft]; d = L.donors("SPARC"); t, slp = Z.tables()[0]; e = Z.group(t, "O"); e = L.cut(e, np.random.default_rng(1).random(len(e["n"])) < .6); sin = L10(2 * np.sin(np.radians(e["inc"]))); pk = L.pick(d, e["mb"], e["x"], K=2); b = lambda y: L.beta(y, e["x"], e["mb"]); lean = b(L10(e["Rd"])); R = dict(size_lean=lean); F.say(f"  [{ft}] at one ordinary mass star discs grow by {lean:+.3f} dex per tenfold gas over stars")
    for lab, q, kw, p in (("as it is", e, {}, pk), ("star discs of one size at one mass", dict(e, Rd=e["Rd"] * 10 ** (-lean * e["x"])), {}, pk), ("and gas laid out alike at one mass", dict(e, Rd=e["Rd"] * 10 ** (-lean * e["x"])), {}, L.pick(d, e["mb"], 0 * e["x"], K=2))): w = L.logw(q, a0, slp, d, p, **kw); R[lab] = b(w - sin); F.say(f"     the law's slope of width on gas share, {lab:36s} {R[lab]:+.4f}")
    r = 1.10 * L.RH(e["mg"] - L.HE); v = L10(L.P.law((1.12 * 10 ** e["ms"] + 1.28 * 10 ** e["mg"]) * L.G / r, r, a0)); R["ring"] = b(v); R["far"] = b(.25 * L10(L.G * 10 ** e["mb"] * a0)); F.say(f"     the law's slope of the edge speed, GSH1's ring: {R['ring']:+.4f}; far outside: {R['far']:+.4f}"); R["seen"] = b(L10(e["W"]) - sin); F.say(f"     seen in the widths: {R['seen']:+.4f}"); F.save(f"lwt1_after_why_{ft}", R)
if __name__ == "__main__": {"edge": edge, "more": more, "why": why}[sys.argv[1]](sys.argv[2])
