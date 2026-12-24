"""UGS1, companions: the law on all ordinary matter, unseen gas included, through CGS1's kernel. python3 -W ignore -B ugs1_comp.py check | read
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(HERE, "..", "CGS1_companions_by_gas_share")]
MY = HERE; import numpy as np, ugs1_gas as U, cgs1 as CG; from cgs1_lib import *; HERE = MY; from cgs1_models import GH, lsq; LG = []; OBS, EO = -.059, .017
def S(s): print(s, flush=True); LG.append(s)
def v2u(ms, mg, s, ft):
    M = 10 ** ms + 10 ** mg; ms, mg = ms[:, None], mg[:, None]; g = U.G * (M[:, None] + U.molec(ms, s) * 10 ** ms + U.halo(ms, mg, RR[None], s)) / RR ** 2; return RR * (g / 2 + np.sqrt(g * g / 4 + A0[ft] * g))
def logs(s, ft="canonical", K=None, e=.12, tilt=0., pieces=GH):
    """as cgs1_models.logsig, with the unseen gas; tilt: star masses in truth lower by tilt dex per unit of x"""
    K = SK.K if K is None else K; i0, i = SK.u, SK.inv; H = SK.H; a, b = (z[i0] for z in H["dens"]); x = H["x"][i0]; ms, mg = H["ms"][i0] - tilt * x, H["mg"][i0] + H["eg"][i0] ** 2 * b; o = 0
    for n, w in zip(*pieces): o = o + w / pieces[1].sum() * L10(sigma(v2u(ms + e * e * a + e * n, mg, s, ft), i, SK.R, K))
    return o
def slope(y, k=slice(None)): return lsq(y[k], SK.x[k], SK.mb[k])
SK = CG.Sky(); NO = U.SET("NONE"); IN = SK.R < 150; read = lambda t: .91 * t + .012; readb = lambda t: .78 * t
if sys.argv[1] == "check":
    ok = []; b = SK.b(); l = slope(logs(NO)); ok.append(abs(b + .059) < .003 and abs(read(l) - .015) < .003); S("no gas put in: companions' slope %+.4f (record -0.059), the law's forecast true %+.4f, read %+.4f (record +0.015): %s" % (b, l, read(l), ok[-1]))
    rg = np.random.default_rng(5201); i0, inv, H = SK.u, SK.inv, SK.H; W = SK.W; r = {}
    for h in (0., 2.):
        s = lambda S_, r_, h=h: h * S_ * U.line(r_, 30.); y = slope(logs(s)); o = []
        for _ in range(25):
            a, d = (z[i0] for z in H["dens"]); ms = H["ms"][i0] + .0144 * a + .12 * rg.normal(size=len(i0)); mg = H["mg"][i0] + H["eg"][i0] ** 2 * d + H["eg"][i0] * rg.normal(size=len(i0)); q = sigma(v2u(ms, mg, s, "canonical"), inv, SK.R, SK.K) * 10 ** (.10 * rg.normal(size=len(i0)))[inv]; n = len(q); bg = rg.random(n) < .17; v = np.where(bg, rg.uniform(-W, W, n), rg.normal(size=n) * np.sqrt(q * q + EV ** 2)); v = np.where(abs(v) < W, v, rg.uniform(-W, W, n)); o.append(SK.b(dv=v))
        r[h] = (y, np.mean(o)); S("%g star masses planted inside 30 kpc: true %+.3f, read %+.3f, scatter %.3f; left over once the gas is put in %+.3f" % (h, y, np.mean(o), np.std(o), np.mean(o) - y))
    ok.append(r[2.][1] - r[0.][1] < -.03 and abs(r[2.][1] - r[2.][0]) < .012); S("the planted gas is seen (%+.3f) and taken away: %s" % (r[2.][1] - r[0.][1], ok[-1])); S("ALL PASSED" if all(ok) else "NOT ALL PASSED"); S(U.END); open(os.path.join(HERE, "ugs1_comp_check.out"), "w").write("\n".join(LG) + "\n")
if sys.argv[1] == "read":
    R = {}; fs = 1 / (1 + 10 ** (SK.H["mg"][SK.i] - SK.H["ms"][SK.i])); S("%d companions; star share of the hosts' ordinary mass (16/50/84) %s; the most any gas in step with the stars can do, -(1 - f)/4 averaged: %+.3f" % (len(SK.i), "/".join("%.2f" % q for q in np.percentile(fs, (16, 50, 84))), -np.mean((1 - fs) / 4)))
    big = slope(logs(lambda S_, r_: 1e5 * S_ * np.ones(np.shape(r_)))); S("the same worked out in full, with endless gas: true %+.3f, read %+.3f" % (big, read(big)))
    for ft in FT:
        y0 = logs(NO, ft); l = slope(y0); S("[%s] law alone: true %+.3f, read %+.3f; 30-150 %+.3f, 150-300 %+.3f" % (ft, l, read(l), slope(y0, IN), slope(y0, ~IN))); S("  %-26s | true, read | miss (errors) | share c, other reading line | 30-150, 150-300, outer less inner (seen -0.106 -0.035 +0.071 +- 0.033) | speeds up by, dex (inner, outer) | pull at 100, 300 kpc over the law's" % "gas")
        el = json.load(open(os.path.join(HERE, '..', 'CGS1_companions_by_gas_share', 'cgs1_word.json')))['F'][ft]['law'][2]
        for n, s in U.VAR.items():
            if ft == 'alt' and n not in ('BEST', 'LOW', 'HIGH'): continue
            y = logs(s, ft); t = slope(y); q = read(t); m = OBS - q; e = math.hypot(EO, el); c = (q - read(l)) / (OBS - read(l)); cb = (readb(t) - readb(l)) / (-.051 - readb(l)); a, z = slope(y, IN), slope(y, ~IN); up = [np.median((y - y0)[k]) for k in (IN, ~IN)]; ms, mg = np.array([10.4]), np.array([10.1]); lens = [float(np.interp(r_, RR, (v2u(ms, mg, s, ft) / v2u(ms, mg, NO, ft))[0])) for r_ in (100, 300)]
            R[ft + "|" + n] = dict(true=t, read=q, z=m / e, err=e, c=c, c_err=EO / abs(OBS - read(l)), c_blindline=cb, inner=a, outer=z, up=up, lens=lens); S("  %-26s | %+.3f %+.3f | %+.3f (%+.1f) | %4.0f%% %4.0f%% | %+.3f %+.3f %+.3f | %+.3f %+.3f | %.2f %.2f" % (n, t, q, m, m / e, 100 * c, 100 * cb, .91 * a + .012, .91 * z + .012, .91 * (z - a), *up, *lens))
    S("Star masses wrong by tilt dex per unit of x, the law, no gas (canonical):")
    g0 = slope(logs(NO))
    for tl in (.1, .2, .3, .4): y = logs(NO, tilt=tl); t, a, z = slope(y), slope(y, IN), slope(y, ~IN); S("  tilt %.1f: read %+.3f, 30-150 %+.3f, 150-300 %+.3f, outer less inner %+.3f" % (tl, read(t), .91 * a + .012, .91 * z + .012, .91 * (z - a))); R["tilt|%g" % tl] = dict(read=read(t), inner=a, outer=z)
    want = (OBS - .012) / .91; want1 = want + EO * 1 / .91; S("How much is needed (canonical): true slope %+.3f, or %+.3f one error up, or %+.3f two errors up" % (want, want1, want1 + EO / .91)); G1 = tuple(np.array(v) for v in ([0.], [1.])); f1 = slope(logs(NO)) - slope(logs(NO, pieces=G1))
    for n, sh in [q for q in U.SHAPES if q[0] in ('beta 0.43 core 6 edge 250', 'beta 0.60 core 6 edge 250', 'beta 0.43 core 6 edge 100', 'mass as r, edge 160', 'mass as r, edge 300')]:
        x = np.geomspace(.5, 500, 9); yy = np.array([slope(logs((lambda S_, r_, h=h: h * S_ * sh(r_)), pieces=G1)) + f1 for h in x]); o = []
        for w in (want, want1, want1 + EO / .91): k = np.flatnonzero(yy <= w); o.append(None if not len(k) else float(x[0]) if k[0] == 0 else float(np.exp(np.interp(-w, (-yy[k[0] - 1], -yy[k[0]]), np.log((x[k[0] - 1], x[k[0]]))))))
        R["need|" + n] = o; S("  %-28s total star masses: %s; inside 30 / 100 / 300 kpc of the middle one: %s; best slope reached %+.3f" % (n, " / ".join("none" if q is None else "%.3g" % q for q in o), "" if o[1] is None else " / ".join("%.2g" % (o[1] * float(sh(r_))) for r_ in (30, 100, 300)), yy.min()))
    h = recipes(); S("Cosmic budget, 0.157 of the halo mass matched to the stars (lensing / Moster), star masses: stars + hydrogen (middle disc) + BEST gas")
    for m in (9.7, 10.2, 10.6, 11.0): S("  log stars %.1f: room %s; held %.1f with BEST, %.1f with HIGH, %.1f with LOW" % (m, " / ".join("%.1f" % (.157 * 10 ** (np.interp(m, *h["TAB"][k]) - m)) for k in ("lensing", "moster")), *[1 + 10 ** float(MID_OF(m)) + float(U.molec(m, U.SET(k))) + float(U.halo(m, 0., np.array(250.), U.SET(k)) / 10 ** m) for k in ("BEST", "HIGH", "LOW")]))
    S(U.END); json.dump(R, open(os.path.join(HERE, "ugs1_comp.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "ugs1_comp.out"), "w").write("\n".join(LG) + "\n")
