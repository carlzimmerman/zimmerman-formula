#!/usr/bin/env python3
"""FTC1B: blind second reading of FTC1 sections 4 and 5 for G10c, G12, G13a, G15, G16 (G11a in ftcb_g11a.py). Own code; reads repository sources only.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math
os.environ["OMP_NUM_THREADS"] = "1"; sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2 as X2
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.dirname(os.path.dirname(H)); F = ("canonical", "alt"); L = math.log10
OUT = []
def P(s=""): print(s); OUT.append(s)
def pm(x, e):
    x, e = np.array(x, float), np.array(e, float); n = len(x)
    def q(s): w = 1 / (e**2 + s**2); m = (w * x).sum() / w.sum(); return (w * (x - m)**2).sum() - (n - 1)
    return 0.0 if q(0) <= 0 else brentq(q, 0, 10 * (np.ptp(x) + e.max()))
def wm(x, e, s=0.): w = 1 / (np.array(e, float)**2 + s**2); return float((w * np.array(x)).sum() / w.sum()), float(w.sum()**-.5)
def word(d): return "PASSES" if d <= 2 else "STRAINED" if d < 3 else "FAILS EVEN SO"
def fneed(fun):   # smallest f in [0,1] from which fun(f) <= 2 stays true up to 1
    g = np.linspace(0, 1, 401); ok = [fun(f) <= 2 + 1e-9 for f in g]
    if not ok[-1]:
        b = [f for f in np.linspace(1, 8, 1401) if fun(f) <= 2]; return f"needs {b[0]:.2f}" if b else "none to 8"
    i = len(g) - 1
    while i > 0 and ok[i - 1]: i -= 1
    return f"{g[i]:.2f}" + (" THIN" if g[i] > .5 else "")

P("== G10c ==")
H1 = {"canonical": [(-.3472, -.4666, -.2454), (-.627, -.758, -.516), (-.170, -.264, -.076)], "alt": [(-.3861, -.5049, -.2836), (-.666, -.797, -.554), (-.209, -.303, -.114)]}
A2 = {"canonical": -.7190, "alt": -.7577}; T = np.array([25, 31, 32, 35.7, 37.7]); dT = np.array([4, 2, 3, 5.7, 4.2])
rec = lambda i: -2 * L(math.sin(math.radians(i)) / math.sin(math.radians(31)))        # V ~ 1/sin i, g ~ V^2
P(f"  check: tilt 25 moves the offset by {rec(25):+.4f} (record: -0.4810 -> -0.3092, i.e. +0.1718); 19.40 deg {rec(19.4):+.4f} (record +0.3810)")
for f in F:
    v = [a[0] for a in H1[f]]; e = [(a[2] - a[1]) / 3.92 for a in H1[f]]; s = pm(v, e); m, em = wm(v, e, s)
    d = (-.10 - m) / em; fn = lambda k: (-.10 - wm(v, e, k * s)[0]) / wm(v, e, k * s)[1]
    P(f"  {f} half 1: mean {m:+.3f} +- {em:.3f} (s {s:.3f}); mean+2err {m + 2 * em:+.3f}; {d:.2f} errors below -0.10: {word(d)}; f {fneed(fn)}; Newton +0.280..+0.750 away")
    p2 = [H1[f][0], (H1[f][1][0] + 0, 0, 0)]
    # P and Z are the SAME 112 galaxies: count them as one reading (mean, half their spread as error)
    z = (v[1] + v[2]) / 2; ez = abs(v[1] - v[2]) / 2; s2 = pm([v[0], z], [e[0], ez]); m2, e2 = wm([v[0], z], [e[0], ez], s2); P(f"     two samples (P and Z are the same 112 galaxies): {m2:+.3f} +- {e2:.3f}, reaches {m2 + 2 * e2:+.3f}, {(-.1 - m2) / e2:.2f} errors")
    st = pm(T, dT); it, et = wm(T, dT, st); s_dex = 2 * et * math.radians(1) / math.tan(math.radians(it)) / math.log(10); sD = L(81 / 76)
    for nm, i0 in (("moved to the mean tilt", it), ("left at 31 deg", 31.)):
        c = A2[f] + rec(i0); er = math.sqrt(.119**2 + s_dex**2 + sD**2); P(f"  {f} half 2 {nm}: tilt {it:.1f} +- {et:.1f} (s {st:.1f}); {c:+.3f} +- {er:.3f}; reaches {c + 2 * er:+.3f}; {(-.1 - c) / er:.2f} errors: {word((-.1 - c) / er)}")
    er = math.sqrt(.119**2 + (2 * T.std(ddof=1) * math.radians(1) / math.tan(math.radians(31)) / math.log(10))**2 + sD**2); P(f"     with the full spread of the five tilts ({T.std(ddof=1):.1f} deg) as the error: {(-.1 - A2[f]) / er:.2f} errors")

P("\n== G12 ==")
def tab(fn): return np.array([[float(x) for x in l.split("\t")[:4]] for l in open(os.path.join(R, "real_research/data", fn)) if l[0].isdigit()])
E, O = tab("mw_rc_eilers2019_table1.tsv"), tab("mw_rc_ou2024_table1.tsv")
def at(t, r): return float(np.interp(r, t[:, 0], t[:, 1])), float(np.interp(r, t[:, 0], (t[:, 2] + t[:, 3]) / 2))
BAND = {"canonical": {"Sun": (217.6, 234.7), "20": (193.9, 204.8), "50": (176.1, 184.5)}, "alt": {"Sun": (222.9, 240.0), "20": (200.9, 212.0), "50": (183.8, 192.4)}}
def rows(r0=8.2):
    es, os_, e2, o2 = at(E, r0), at(O, r0), at(E, 20), at(O, 20)
    return {"Sun": [("Monari", 230.8, 1.1, 3.), ("Khoperskov", 236.8, 2.1, 0), ("Eilers", *es, .035 * es[0]), ("Ou", *os_, .03 * os_[0])],
            "20": [("Monari", 217.9, 2.8, 3.), ("Dillamore", 214.9, 3.5, 0), ("Eilers", *e2, .035 * e2[0]), ("Ou", *o2, .03 * o2[0])], "50": [("Brooks", 169.5, 3.0, 0), ("DESI", 197., 6., 0)]}
def g12(rw, band, k=1., s=None):
    x = [a[1] for a in rw]; e = [math.hypot(a[2], k * a[3]) for a in rw]; s = (pm(x, [math.hypot(a[2], a[3]) for a in rw]) if s is None else s) * k; m, em = wm(x, e, s)
    return m, em, s, max(0, band[0] - m, m - band[1]) / em
RW = rows()
for r in RW: P("  " + r + ": " + "; ".join(f"{n} {v:.1f} +- {a:.1f} (+{b:.1f})" for n, v, a, b in RW[r]))
for f in F:
    ds = []
    for r in RW:
        m, em, s, d = g12(RW[r], BAND[f][r]); ds.append(d); P(f"  {f} {r:>3}: {m:.1f} +- {em:.1f} (s {s:.1f}) band {BAND[f][r]}: {d:.2f} errors {word(d)}; f {fneed(lambda k: g12(RW[r], BAND[f][r], k)[3])}")
        x = np.array([a[1] for a in RW[r]]); e1 = math.sqrt(np.mean([a[2]**2 + a[3]**2 for a in RW[r]]) + x.var(ddof=1))
    P(f"  {f} G12 word: {word(max(ds))}")
    P("     beside: 20 kpc, Gaia DR4 only: %.1f +- %.1f, %.2f errors" % (lambda q: (q[0], q[1], q[3]))(g12(RW["20"][:2], BAND[f]["20"])) + "; " + "; ".join("%s without %s %.2f" % (r, RW[r][i][0], g12(RW[r][:i] + RW[r][i + 1:], BAND[f][r])[3]) for r in RW for i in range(len(RW[r]))))
    rr = [(a[0], a[1], a[2], a[3]) for a in RW["20"]] + [("Khoperskov, model curve", 225., 2.1, 0)]; q = g12(rr, BAND[f]["20"]); P(f"     20 kpc with Khoperskov's model curve (224 to 226, stars end at 9.2 kpc) added: {q[0]:.1f} +- {q[1]:.1f}, {q[3]:.2f}")
    nv = [math.sqrt(4.30091e-6 * 6.5e10 / x) for x in (8.2, 20, 50)]; P("     Newton, 6.5e10 suns as a point (rough): " + ", ".join("%.0f" % v for v in nv) + " km/s, distances %.1f / %.1f / %.1f errors" % tuple((g12(RW[r], BAND[f][r])[0] - v) / g12(RW[r], BAND[f][r])[1] for r, v in zip(("Sun", "20", "50"), nv)))
    for b in (175., 182., 189.): q = g12([("Brooks redone", b, 3., 0), RW["50"][1]], BAND[f]["50"]); P(f"     50 kpc with Brooks at {b:.0f}: {q[0]:.1f} +- {q[1]:.1f}, {q[3]:.2f}")
    # less favourable: Eilers and Ou use the same red giants, so one vote of older data
    rr = RW["20"]; old = (rr[2][1] + rr[3][1]) / 2; ow = [rr[0], rr[1], ("older giants", old, 2., .0325 * old)]; q = g12(ow, BAND[f]["20"]); P(f"     20 kpc, Eilers and Ou as one vote (same giants): {q[0]:.1f} +- {q[1]:.1f} (s {q[2]:.1f}), {q[3]:.2f} errors {word(q[3])}")

P("\n== G13a ==")
OFF = {.672: (.101, .034), .686: (.127, .042)}
sys.path.insert(0, os.path.join(R, "closure_2026_12_21/CLD_ten_cluster_doors")); import cld_combine as CC
tm = CC.L["c06"]["terms"]; P(f"  CLD06's measured scales: tau {tm['tau']}, centres {tm['cen']}")
def g13(h, k=1., sh=.059, gasc=.017, gase=.032, c=0.): m, e = OFF[h]; return m + k * 1.15 * gasc + c, math.sqrt(e**2 + k**2 * (sh**2 + (1.15 * gase)**2 + (1.15 * .02)**2))
for h in OFF:
    m, e = g13(h); P(f"  heavy third h {h}: {m:+.4f} +- {e:.4f}: {m / e:.2f} errors {word(m / e)}; f {fneed(lambda k: g13(h, k)[0] / g13(h, k)[1])}; bias left where it is: {OFF[h][0] / e:.2f}; bias moved, not scaled by f: f {fneed(lambda k: (OFF[h][0] + 1.15 * .017) / g13(h, k)[1])}")
    sh = tm["tau"][0]; a, b = g13(h, sh=sh); P(f"     shear scale from CLD06 ({sh:.3f}) instead of 0.059: {a / b:.2f} {word(a / b)}; with GS4's 45-cluster gas scale (+0.005 +- 0.017 -> centre -0.005): " + "%.2f" % (lambda q: q[0] / q[1])(g13(h, sh=sh, gasc=-.005, gase=.017)) + "; GS4 gas with 0.059: %.2f" % (lambda q: q[0] / q[1])(g13(h, gasc=-.005, gase=.017)))
    P(f"     rival, cold part 25 per cent less / more: {L((1 + 5.41 * .75) / 6.41):+.3f} / {L((1 + 5.41 * 1.25) / 6.41):+.3f} dex = {abs(L((1 + 5.41 * .75) / 6.41)) / e:.1f} / {L((1 + 5.41 * 1.25) / 6.41) / e:.1f} errors -> [WEAK] if under 2")
hi = CC.L["c06"]["formb"]["KiDS outer, heavy"]; g7 = CC.L["c07"]["formb"]["KiDS outer, heavy"]
for h in OFF:   # the later lanes' own measured sizes: CLD06 (shear scale, hidden sources), CLD07 (gas of this very row)
    k = str(h); base = OFF[h][0] + g7[k][0] + hi[k][0]; e = math.sqrt(OFF[h][1]**2 + g7[k][1]**2 + tm["tau"][0]**2 + hi[k][1]**2)
    P(f"  CLD06 + CLD07 sizes, h {h}: shifts gas {g7[k]}, hidden sources {hi[k]}: {base:+.3f} +- {e:.3f}: {base / e:.2f} {word(base / e)}; with KiDS's own centre (+{tm['cen'][0]}) {(base + tm['cen'][0]) / e:.2f} {word((base + tm['cen'][0]) / e)}")
for f in F:
    for h in OFF:
        o = CC.run("formb", f, h, on=(), gal=False); r, C = o["rt"], o["C"]; c = float(r @ np.linalg.solve(C, r)); q = []
        for a in (L((1 + 5.41 * .75) / 6.41), L((1 + 5.41 * 1.25) / 6.41)): q.append(float(math.sqrt(np.ones(17) @ np.linalg.solve(C, np.ones(17))) * abs(a)))
        S = o["S"]; ps = []
        for k in np.linspace(0, 1, 101): Ck = S + k**2 * (C - S); y = r; ps.append((k, float(X2.sf(y @ np.linalg.solve(Ck, y), 17))))
        i = len(ps) - 1
        while i > 0 and ps[i - 1][1] >= .05: i -= 1
        g = CC.run("formb", f, h, on=()); P(f"  17 rows {f} h {h}: chi2 {c:.2f}, p {X2.sf(c, 17):.3f} (stored {o['chi2']:.2f}); f {ps[i][0]:.2f}; rival 25 per cent less / more: {q[0]:.1f} / {q[1]:.1f} errors; with galaxy motions 18 rows p {g['p']:.3f}")

P("\n== G15 ==")
for f, a0, rv in (("canonical", (1.1375, .0629), 1.1614), ("alt", (1.1575, .0572), 1.1917)):
    ec = math.sqrt(.99), .055 / 2 / math.sqrt(.99); base = [("ours", *a0), ("Devine", 1.0129, .0093), ("Bayraktar", 1.054, .075), ("Eckert", *ec), ("Prodromov", 1.05, .05)]
    def go(t, d, pr=True):
        x, e = [q[1] for q in d], [q[2] for q in d]; s = pm(x, e); m, em = wm(x, e, s); X = np.array(x); m1 = X.mean(); e1 = math.sqrt(np.mean(np.square(e)) + X.var(ddof=1)); m2 = m
        f1 = fneed(lambda k: abs(wm(x, e, k * s)[0] - 1) / wm(x, e, k * s)[1]); f2 = fneed(lambda k: abs(m1 - 1) / math.sqrt(np.mean(np.square(e)) + k * k * X.var(ddof=1)))
        P(f"  {f} {t}: independent {m:.4f} +- {em:.4f} (s {s:.4f}) {abs(m - 1) / em:.2f} errors from 1, {(rv - m) / em:.1f} from the unscreened law, f {f1} | one set of stars {m1:.4f} +- {e1:.4f}: {abs(m1 - 1) / e1:.2f}, rival {(rv - m1) / e1:.1f}, f {f2} | about the weighted mean {abs(m - 1) / e1:.2f}")
    x, e = [q[1] for q in base], [q[2] for q in base]; m, em = wm(x, e, pm(x, e)); X = np.array(x); e1 = math.sqrt(np.mean(np.square(e)) + X.var(ddof=1)); P(f"  {f} the gate's OWN line (unscreened law at least 3 errors above): independent {(rv - m) / em:.1f}, one set {(rv - X.mean()) / e1:.1f}")
    go("five", base); [go("without " + base[i][0], base[:i] + base[i + 1:]) for i in range(5)]
    b2 = list(base); b2[2] = ("Bayraktar E1", 1.1332, .0684); go("Bayraktar's other estimator E1", b2)
    b3 = list(base); n = {"canonical": (1.11, .0622), "alt": (1.145, .054)}[f]; b3[0] = ("ours, own parallax", *n); go("ours with v2.1 parallaxes", b3)
    b5 = list(base); b5[1] = ("Devine", 1.0129, .0221); go("Devine with the record's own systematic (0.0221)", b5)
    b4 = list(base); b4[1] = ("our estimator on Devine's pairs",) + {"canonical": (1.17, .05), "alt": (1.1625, .0525)}[f]; go("Devine's pairs read by our estimator", b4)

P("\n== G16 ==")
J = json.load(open(os.path.join(R, "closure_2026_12_07/RKZ2_vertical_bracket_halo_free_rows/rkz2_pulsars.json")))
for f in F:
    for S in ("Moran2024", "Donlon2024"):
        q = [J[k] for k in J if k.startswith(f"{S}|{f}|")]; assert len(q) == 4
        for nm in ("exact field", "halo M117"):
            d = [abs(a["line"][nm][0]) / a["line"][nm][1] for a in q]; d1 = [abs(a["line"][nm][0] - 1) / a["line"][nm][1] for a in q]
            c = [a["rows"][1][1] for a in q]; s = [math.sqrt(ci / (24 + di * di)) for ci, di in zip(c, d)]   # scale used by RKZ2, recovered
            near = [min(a, b) if nm == "exact field" else a for a, b in zip(d, d1)]; med = float(np.median(near)); fn = fneed(lambda k: float(np.median([x * si / math.sqrt(1 + k * k * (si * si - 1)) for x, si in zip(near, s)])))
            sep = [1 / a["line"][nm][1] for a in q]
            P(f"  {f} {S} line to {nm:11s}: form B's RM-v off by {[round(float(x), 2) for x in d]}, other end {[round(float(x), 2) for x in d1]}; middle {med:.2f} {word(med)} (worst row {max(near):.2f}); f {fn}; the two ends are {np.median(sep):.2f} errors apart; scale {np.mean(s):.2f}")
P("\n== known answers =="); P("  G12 Monari canonical 20 %.2f; Dillamore %.2f; Brooks alt 50 %.2f (4.7, 2.9, 4.7)" % ((217.9 - 204.8) / 2.8, (214.9 - 204.8) / 3.5, (183.8 - 169.5) / 3)); P("  G15 %.2f / %.2f (2.19 / 2.75)" % (.1375 / .0629, .1575 / .0572)); P("  G10c AGC upper ends %.3f / %.3f (-0.481 / -0.520); class upper ends read directly -0.245 / -0.284" % (A2["canonical"] + .238, A2["alt"] + .238))
open(os.path.join(H, "ftcb_gates.out"), "w").write("\n".join(OUT) + "\n")
