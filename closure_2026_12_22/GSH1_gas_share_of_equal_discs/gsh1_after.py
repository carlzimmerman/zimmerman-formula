#!/usr/bin/env python3
"""GSH1, after the fact: what would bring the law's slope with gas share to zero, and is it plausible? Changes no word.
  python3 -B gsh1_after.py colour | alfalfa | gas | together | rivals
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, math; sys.dont_write_bytecode = True
import gsh1 as A, numpy as np
P, X, K = A.P, A.X, A.K; K.SKY.update(simba=K.Sky("simba"), um=K.Sky("um")); S = P.Out(); a0 = P.A0["canonical"]; MOD = A.MODELS; c = sys.argv[1]
def remake(t, dms=0.0, dmg=0.0):
    """the sample with star or gas masses changed galaxy by galaxy: x, mass steps and densities follow"""
    u = {k: v for k, v in t.items() if k != "sl"}; u["ms"] = t["ms"] + dms; u["mg"] = t["mg"] + dmg; u["mb"] = A.L10(10 ** u["ms"] + 10 ** u["mg"]); raw = u["mg"] - u["ms"]; k = (u["mb"] >= 9) & (u["mb"] < 11.5); u = {a: (b[k] if isinstance(b, np.ndarray) and len(b) == len(k) else b) for a, b in u.items()}; raw = raw[k]; m = np.poly1d(np.polyfit(u["mb"], raw, 2)); new = raw - m(u["mb"]); u["v"] = u["v"] + A.J["lean"] * (new - u["x"]); u["x"] = new; return u
def row(t, models=MOD, e=0.12): return {m: A.beta(t["v"] - A.fore(t, m, a0, e), t["x"], t["mb"]) for m in models}
show = lambda lab, r: S(f"  {lab:66s} " + " ".join(f"{m} {b:+.3f}" for m, b in r.items()))
if c in ("colour", "gas", "together", "rivals"):
    T = dict(np.load(A.B.OUT)); keep = A.sample; T0n = T["msS"]; T["i"] = A.B2.tilt(T["sba"]); k = ~T["seen"] & np.isfinite(T["msS"]) & ~np.isin(T["n"], A.J["used"]) & (T["D"] > 15) & (T["mhi"] > 7) & (T["snr"] >= 15) & (T["eW"] < 0.1 * T["W"]) & (T["i"] >= 45) & (T["i"] <= 80) & (T["ebv"] < 0.15) & (T["comp"] == 0); mb = A.L10(10 ** T["msS"] + 10 ** (T["mhi"] + A.HE)); k &= (mb >= 9) & (mb < 11.5); t = keep(); gr = T["gr"][k]; assert len(gr) == len(t["ms"]) and np.allclose(T["msS"][k], t["ms"])
if c == "colour":
    q = np.polyfit(t["x"], gr - np.poly1d(np.polyfit(t["mb"], gr, 2))(t["mb"]), 1)[0]; S(f"colour g - r changes by {q:+.3f} per factor ten in gas over stars at one mass; 10 to 90 per cent of colours {np.percentile(gr, 10):.2f} to {np.percentile(gr, 90):.2f}"); S("beta (canonical) if the star mass per 3.6 micron light rises with colour by k dex per magnitude of g - r (0.5 at g - r = 0.5):")
    for kk in (0.0, 0.2, 0.4, 0.6, 0.8, 1.2): show(f"k = {kk:.1f}: star mass per light {0.5 * 10 ** (kk * -0.2):.2f} at g - r 0.3, {0.5 * 10 ** (kk * 0.25):.2f} at 0.75", row(remake(t, dms=kk * (gr - 0.5))))
elif c == "gas":
    show("as frozen", row(remake(t)))
    for s in (0.1, 0.2, 0.3): show(f"all star masses {s:+.1f} dex ({0.5 * 10 ** s:.2f} per light)", row(remake(t, dms=s)))
    for h in (0.10, 0.20): show(f"molecular gas, {h:.2f} of the star mass (with helium), added to the stars' disc", row(remake(t, dms=math.log10(1 + h))))
    show("molecular gas rising to the poor side: 0.10 x 10^(-0.3 x) of the star mass", row(remake(t, dms=np.log10(1 + 0.10 * 10 ** (-0.3 * t["x"])))))
    u = dict(t); u.pop("sl", None); u["eg"] = np.hypot(t["eg"], 0.10); show("error of gas masses 0.10 dex larger", row(u)); show("star-mass error 0.05", row(t, e=0.05)); show("star-mass error 0.20", row(t, e=0.20))
elif c == "together":
    S("several corrections at once: k = colour slope of star mass per light, h = molecular gas over star mass, s = all star masses; beside beta the law's middle miss (measured minus forecast, dex of speed)")
    S("published for 3.6 micron light: k between about 0 and 0.4; h about 0.05 to 0.20; s: 0.10 is the rules' error")
    for ft, a in P.A0.items():
        for lab, kk, h, s in (("as frozen", 0, 0, 0), ("middle of the published: k 0.2, h 0.10", 0.2, 0.10, 0), ("top of the published: k 0.4, h 0.20", 0.4, 0.20, 0), ("top of the published and s +0.10", 0.4, 0.20, 0.10), ("s +0.10", 0, 0, 0.1), ("s +0.20", 0, 0, 0.2), ("s +0.30", 0, 0, 0.3), ("s -0.10", 0, 0, -0.1)):
            u = remake(t, dms=kk * (gr - 0.5) + math.log10(1 + h) + s); f = A.fore(u, "law", a); y = u["v"] - f; r = {m: A.beta(u["v"] - (f if m == "law" else A.fore(u, m, a)), u["x"], u["mb"]) for m in (("law", "count", "moster", "behroozi", "lensing", "simba", "um") if ft == "canonical" else ("law",))}; S(f"  [{ft:9s}] {lab:42s} law's middle miss {np.median(y):+.3f} | " + " ".join(f"{m} {b:+.3f}" for m, b in r.items()))
elif c == "rivals":
    S("what the blind reader found could soften the law's slope, applied to every model alike (canonical; the frozen errors are about 0.017 to 0.021)")
    def steps(y, u, dist):
        """own level per mass step and, if asked, per distance step"""
        j = np.floor((u["mb"] - 9) / 0.25).astype(int); d = np.digitize(u["D"], np.percentile(u["D"], np.arange(12.5, 100, 12.5))) if dist else 0 * j; k = 50 * d + j; return A.beta(y, u["x"], 9 + 0.25 * k + ((u["mb"] - 9) / 0.25 - j) * 0.2499, None, 0.25, 8)
    u0, u1 = remake(t), remake(t, dms=-0.08 * t["x"]); u1["v"] = u1["v"] + 0; full = {}
    for lab, u, lean, dist in (("as frozen", u0, A.J["lean"], False), ("lean of the width rule -0.015 (atlas tilts, second program)", u0, -0.015, False), ("lean -0.008 (one tilt for speed and width)", u0, -0.008, False), ("own level per distance step", u0, A.J["lean"], True), ("star masses 0.08 dex lower per factor ten in gas share", u1, A.J["lean"], False), ("lean -0.008 and distance steps", u0, -0.008, True), ("all three", u1, -0.008, True)):
        S(f"  {lab:60s} " + " ".join(f"{m} {steps(u['v'] + (lean - A.J['lean']) * u['x'] - A.fore(u, m, a0), u, dist):+.3f}" for m in MOD))
    f = {m: A.fore(u0, m, a0) for m in MOD}; S("law's slope in thirds of colour g - r: " + " ".join(f"{A.beta((u0['v'] - f['law'])[q], u0['x'][q], u0['mb'][q]):+.3f}" for lo, hi in ((-1, 0.5), (0.5, 0.7), (0.7, 3)) for q in [(gr >= lo) & (gr < hi)]) + "; simba's " + " ".join(f"{A.beta((u0['v'] - f['simba'])[q], u0['x'][q], u0['mb'][q]):+.3f}" for lo, hi in ((-1, 0.5), (0.5, 0.7), (0.7, 3)) for q in [(gr >= lo) & (gr < hi)]))
elif c == "alfalfa":
    S("ALFALFA's discs (DSC2's sample), three ways to star masses, same rule and lean")
    for m, lab in (("msS", "atlas light on SPARC's scale (0.5 per 3.6 micron light)"), ("msM", "SDSS, McGaugh & Schombert's colour rule"), ("msT", "SDSS, Taylor et al.'s colour rule")):
        T = X.T0; t = X.table(mass=m, mmin=9.0, mmax=11.5); mb = A.L10(10 ** t["ms"] + 10 ** t["mg"]); raw = t["mg"] - t["ms"]; t.update(mb=mb, eg=np.full(len(mb), 0.06)); t["x"] = raw - np.poly1d(np.polyfit(mb, raw, 2))(mb); t["v"] = t["v"] + A.J["lean"] * t["x"]; show(f"{lab} (n {len(mb)})", row(t))
        if m != "msS": k = np.isfinite(T["msS"]) & np.isfinite(T[m]) & (T["msS"] > 8.5) & np.isfinite(T["gi"]) & (T["code"] == 1); q = np.polyfit(T["gi"][k], (T[m] - T["msS"])[k], 1); d = (T[m] - T["msS"])[k] - np.polyval(q, T["gi"][k]); g = abs(d) < 0.3; q = np.polyfit(T["gi"][k][g], (T[m] - T["msS"])[k][g], 1); S(f"      its star masses minus the atlas's: {q[0]:+.2f} dex per magnitude of g - i, about {q[0] * 1.35:+.2f} per magnitude of g - r")
open(os.path.join(A.HERE, f"gsh1_after_{c}.out"), "w").write("\n".join(S.L) + "\nAfter the fact. Adopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
