"""OMW1, the fits: python3 -B omw1.py fit. Writes omw1_fit.json / .out. Rules: FROZEN_CRITERIA.md. Information only."""
import math, time, json, sys
import numpy as np
import omw1 as O
from scipy.stats import chi2 as CHI2
FT = ("canonical", "alt")
def ranges(f, x, i, best, h0, lim):
    """where chi^2 has risen by 1 when number i is held and the rest fitted again"""
    from scipy.optimize import minimize
    out = []
    for sg in (-1, 1):
        lo, hi = 0.0, h0; g = lambda d: (f(np.array([x[i] + sg * d])) if len(x) == 1 else minimize(lambda y: f(np.insert(y, i, x[i] + sg * d)), np.delete(x, i), method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-4, maxiter=600)).fun) - best - 1.0
        while g(hi) < 0 and hi < lim: lo, hi = hi, 2 * hi
        if hi >= lim: out.append(None); continue
        for _ in range(12): m = 0.5 * (lo + hi); lo, hi = (m, hi) if g(m) < 0 else (lo, m)
        out.append(float(x[i] + sg * 0.5 * (lo + hi)))
    return out
def zones(ft, tau, over={}):
    """measured over model speed in three zones, form B with the census star mass; star mass error and method error carried along"""
    V2, d = O.law_sph(ft), 0.01; Vp, Vm = O.law_sph(ft, 1 + d), O.law_sph(ft, 1 - d); y, C, g, z = [], [], [], []; pl = lambda V, R, s: 0.5 * np.log(O.plane(V, R, s)); sp = lambda V, r: 0.5 * np.interp(np.log(r), O.lnR, np.log(V)); n = 17 + 2 + 5 + 3; K = np.zeros((n, n)); V1 = O.D1["V"]
    y += (np.log(V1) - pl(V2, O.D1["R"], 1.0)).tolist(); g += ((pl(Vp, O.D1["R"], 1 + d) - pl(Vm, O.D1["R"], 1 - d)) / (2 * d)).tolist(); K[:17, :17] = O.D1["C"] / np.outer(V1, V1); z += [0] * 17; i = 17
    for k, (R, V, a, b) in O.DISC.items(): q = math.log(V) - float(pl(V2, R, 1.0)); y.append(q); g.append(float(pl(Vp, R, 1 + d) - pl(Vm, R, 1 - d)) / (2 * d)); K[i, i] = ((a if q > 0 else b) / V) ** 2; z.append(0); i += 1
    for k, (r, u, a, b) in O.HALO.items(): u, a, b = over.get(k, (u, a, b)); q = u - float(sp(V2, r)); y.append(q); g.append(float(sp(Vp, r) - sp(Vm, r)) / (2 * d)); K[i, i] = (a if q > 0 else b) ** 2 + tau ** 2; z.append(1 if r < 70 else 2); i += 1
    y += (O.H2["y"] - sp(V2, O.H2["r"])).tolist(); g += ((sp(Vp, O.H2["r"]) - sp(Vm, O.H2["r"])) / (2 * d)).tolist(); K[i:, i:] = O.H2["C"] + tau ** 2; z += [1, 1, 2]; y, g, z = np.array(y), np.array(g), np.array(z); K = K + O.ES ** 2 * np.outer(g, g)
    A = np.stack([(z == j).astype(float) for j in range(3)], 1); iK = np.linalg.inv(K); C = np.linalg.inv(A.T @ iK @ A); m = C @ A.T @ iK @ y; return m, C
def mock(ft, tau, rng, V2, s):
    """one made-up set of rows from a known field (Sagittarius row left out)"""
    R = O.D1["R"]; o = dict(D1=dict(V=np.sqrt(O.plane(V2, R, s)) + rng.multivariate_normal(np.zeros(17), O.D1["C"])))
    for k, (r, V, a, b) in O.DISC.items(): o[k] = float(np.sqrt(O.plane(V2, r, s))) + rng.normal(0, 0.5 * (a + b))
    for k, (r, u, a, b) in O.HALO.items(): e = 0.5 * (a + b); o[k] = (0.5 * float(np.interp(math.log(r), O.lnR, np.log(V2))) + rng.normal(0, math.hypot(e, tau)), e, e)
    o["H2"] = 0.5 * np.interp(np.log(O.H2["r"]), O.lnR, np.log(V2)) + rng.multivariate_normal(np.zeros(3), O.H2["C"]) + rng.normal(0, tau); return o
def main():
    say, R, t0 = O.Out(), {}, time.time(); O.sag_load(); say("OMW1: one form B field for the Milky Way at every distance. f(r) = measured over model")
    eps, tau, c0, c1 = O.find_errors(); q = O.fit_free(tau); R["errors"] = dict(eps=eps, tau=tau, rings_at_0=c0, halo_at_0=c1); say(f"free curve alone, published errors: the 17 rings give chi^2 {c0:.1f}, the halo rows {c1:.1f} (11 numbers). Further errors (AMENDMENT_A1.md): eps = {eps:.1f} km/s for each ring, tau = {100 * tau:.1f} per cent of the speed for each halo method; chi^2 of the free curve is then {q.fun:.1f} for 24")
    H = O.errs(lambda p: O.rows(O.free_V2(p), 1.0, O.ALL, tau), q.x); e = np.sqrt(np.diag(H)); r = np.exp(O.KN); R["free"] = dict(r=r.tolist(), V=np.exp(q.x).tolist(), err=(np.exp(q.x) * e).tolist(), cov_ln=H.tolist()); say("  the free curve (round field, km/s) at " + ", ".join(f"{a:.0f}: {math.exp(v):.0f} +- {math.exp(v) * s:.0f}" for a, v, s in zip(r, q.x, e)))
    for ft in FT: say(f"    form B {ft:9s} " + ", ".join(f"{a:.0f}: {math.sqrt(np.interp(math.log(a), O.lnR, O.law_sph(ft))):.0f}" for a in r))
    U = [k for k in O.ALL if k != "H5"]; rng = np.random.default_rng(11); z = []   # K3; the true star mass of each made-up Galaxy is drawn from the same prior the fit uses
    for i in range(300): s0 = 1 + O.ES * rng.normal(); o = mock("alt", tau, rng, O.law_sph("alt", s0), s0); y, c, f, w = O.fit_B("alt", tau, U, o, shape=True); C = O.errs(f, w); z.append((y["b"] / math.sqrt(C[2, 2]), y["A"] / math.sqrt(C[1, 1]), y["b"]))
    z = np.array(z); s2 = float(np.mean(np.abs(z[:, 0]) > 2)); ok = 0.02 <= s2 <= 0.08 and abs(z[:, 0].mean()) <= 0.2; R["K3"] = dict(share=s2, mean=float(z[:, 0].mean()), scatter=float(z[:, 0].std()), ok=ok); say(f"K3: 300 made-up sets from form B alt (Sagittarius row left out): |b| beyond 2 errors in {100 * s2:.1f} per cent, mean {z[:, 0].mean():+.2f}, scatter {z[:, 0].std():.2f} errors -> {'PASS' if ok else 'FAIL'}  [{time.time() - t0:.0f} s]")
    d = []   # K4
    for i in range(60): s0 = 1 + O.ES * rng.normal(); o = mock("alt", tau, rng, O.law_sph("alt", s0, e=0.02), s0); y, c, f, w = O.fit_B("alt", tau, U, o, free=("e",)); d.append(y["e"])
    d = np.array(d); ok4 = abs(np.median(d) - 0.02) <= 2 * d.std() / math.sqrt(len(d)) * 1.25 + 0.004; R["K4"] = dict(median=float(np.median(d)), scatter=float(d.std()), ok=bool(ok4)); say(f"K4: a planted outside pull of 0.020 a0 comes back as {np.median(d):.3f} (scatter {d.std():.3f}) -> {'PASS' if ok4 else 'FAIL'}  [{time.time() - t0:.0f} s]")
    nq, nc, nf, nx = O.fit_nfw(tau); parts = nf(nx, True)[1]; NV = O.nfw_sph(*nx); R["NFW2"] = dict(nq, chi2=nc, p=float(CHI2.sf(nc, 28)), parts=parts); say(f"\nRival NFW2: chi^2 {nc:.1f} for 30 numbers and 2 free (p {R['NFW2']['p']:.2g}); star mass x {nq['s']:.3f}, halo log M {nq['lM']:.2f}, c {10 ** nq['lc']:.1f}; round V at 20 / 50 / 100 / 222 kpc {[round(float(np.sqrt(np.interp(math.log(a), O.lnR, NV)))) for a in (20, 50, 100, 221)]}")
    VARS = [("without " + k, dict(use=tuple(j for j in O.ALL if j != k))) for k in O.ALL] + [("tau = 0", dict(tau=0.0)), ("tau doubled", dict(tau=2 * tau)), ("eps doubled", dict(eps=2 * eps)), ("FHS2 without its K giant", dict(over=dict(H6=(math.log(131.0), 13 / 131, 13 / 131)))), ("flattened reading in the plane", dict(pd=True))]
    for ft in FT:
        g = O.grade(ft, tau, rival=nc); vs = {}
        for nm, kw in VARS: O.set_eps(kw.get("eps", eps)); vs[nm] = O.grade(ft, kw.get("tau", tau), **{k: v for k, v in kw.items() if k not in ("tau", "eps")}); O.set_eps(eps)
        moved = [k for k, v in vs.items() if v["word"] != g["word"]]; g["fragile"] = moved; g["variants"] = {k: {a: v[a] for a in ("word", "b", "eb", "zb", "A", "zA", "chi2", "p", "shape", "level", "overall")} for k, v in vs.items()}; m, C = zones(ft, tau); g["zones"] = dict(ratio=np.exp(m).tolist(), err=(np.exp(m) * np.sqrt(np.diag(C))).tolist(), cov=C.tolist()); dz = m[0] - m[2]; ez = math.sqrt(C[0, 0] + C[2, 2] - 2 * C[0, 2]); g["disc_minus_outer"] = [float(dz), ez]
        R[ft] = g; say(f"\n[{ft}] {g['word']}{' FRAGILE' if moved else ''}: shape b = {g['b']:+.3f} +- {g['eb']:.3f} ({g['zb']:+.1f} errors, {g['shape']}), level at 30 kpc {100 * (math.exp(g['A']) - 1):+.1f} +- {100 * g['eA']:.1f} per cent ({g['zA']:+.1f}, {g['level']}); unchanged model chi^2 {g['chi2']:.1f} for {g['n']} (p {g['p']:.2g}, {g['overall']}), star mass x {g['star']:.3f}; against the rival {g['against_rival']:+.1f} ({g['rival']})")
        say("  measured over model by zone: " + ", ".join(f"{n} {a:.3f} +- {b:.3f}" for n, a, b in zip(("8 to 20 kpc", "30 to 60", "80 to 230"), g["zones"]["ratio"], g["zones"]["err"])) + f"; inner minus outer {100 * dz:+.1f} +- {100 * ez:.1f} per cent ({dz / ez:+.1f} errors)")
        say("  chi^2 by row: " + ", ".join(f"{k} {v:.1f}/{O.NDAT.get(k, 1)}" for k, v in g["parts"].items()) + "   rival: " + ", ".join(f"{k} {v:.1f}" for k, v in parts.items()))
        for k, v in vs.items(): say(f"    {k:32s} b {v['b']:+.3f} +- {v['eb']:.3f} ({v['zb']:+.1f})  level {100 * (math.exp(v['A']) - 1):+5.1f}% ({v['zA']:+.1f})  chi^2 {v['chi2']:6.1f} (p {v['p']:.2g})  {v['word']}")
        say(f"  FRAGILE through: {', '.join(moved) or 'nothing'}   [{time.time() - t0:.0f} s]")
    say("\nWhat would mend it, one change at a time (information). gain = fall of chi^2; the star mass keeps its prior unless named"); R["mend"] = {}; lim = dict(canonical=0.0127, alt=0.0105)
    MEND = [("outside pull", ("e",)), ("cold cloud ends", ("lrend",)), ("star mass free", ("sfree",)), ("a0 free", ("a",)), ("more round gas", ("hot",)), ("outside pull + star mass free", ("e", "sfree")), ("cloud ends + star mass free", ("lrend", "sfree")), ("outside pull + a0 free", ("e", "a"))]
    for ft in FT:
        base = R[ft]["chi2"]; R["mend"][ft] = {}
        for nm, fr in MEND:
            y, c, f, x = O.fit_B(ft, tau, free=fr); nfree = len([k for k in fr]); names = list(y); rg = {}
            for i, k in enumerate(names):
                if k == "s" and "sfree" not in fr: continue
                rg[k] = ranges(f, x, i, c, {"s": 0.05, "e": 0.004, "lrend": 0.1, "a": 0.05, "hot": 0.2}[k], {"s": 1.5, "e": 0.4, "lrend": 3.0, "a": 5.0, "hot": 15.0}[k])
            p = float(CHI2.sf(c, 30 - nfree)); T = dict(s=lambda v: f"star mass x {v:.2f}", e=lambda v: f"e {v:.4f}", lrend=lambda v: f"r_end {math.exp(v):.0f} kpc", a=lambda v: f"a0 x {v:.2f} ({v * O.MOD.A0[ft] * 1e10:.2f}e-10)", hot=lambda v: f"gas {v:.2f}e11"); S = lambda k, v: "open" if v is None else f"{math.exp(v):.0f}" if k == "lrend" else f"{v:.4f}" if k == "e" else f"{v:.2f}"
            okv = dict(s=abs(y["s"] - 1) <= O.ES, e=y.get("e", 0) <= lim[ft], lrend=None, a=(0.999 <= y.get("a", 1) <= 1.208) if ft == "canonical" else (0.828 <= y.get("a", 1) <= 1.001), hot=y.get("hot", 0) <= 1.0); al = [f"{k}: {'allowed' if okv[k] else 'NOT ALLOWED' if okv[k] is False else 'open question'}" for k in rg]
            ys, cs, fs, ws = (None,) * 4; R["mend"][ft][nm] = dict(gain=base - c, free=nfree, values=y, ranges=rg, p=p, allowed=al, chi2=c); say(f"  [{ft}] {nm:32s} gain {base - c:5.1f} for {nfree}; " + ", ".join(T[k](y[k]) + f" [{S(k, rg[k][0])}, {S(k, rg[k][1])}]" for k in rg) + f"; star mass x {y['s']:.2f}; p {p:.2g}; " + "; ".join(al))
    say(f"[{time.time() - t0:.0f} s]\n\nMistakes on purpose"); R["mutations"] = {}
    for ft in FT:
        g = R[ft]; ov = {k: (u + 0.5 * math.log(1.5), a, b) for k, (r, u, a, b) in O.HALO.items()}; ov["H2"] = O.H2["y"] + 0.5 * math.log(1.5); c1 = O.fit_B(ft, tau, over=ov)[1]; c2 = O.fit_B(ft, tau, a_mult=2.0)[1]; V2 = O.law_sph(ft); fl = {"D1": dict(V=2 * np.sqrt(O.plane(V2, O.D1["R"], 1.0)) - O.D1["V"])}
        for k, (r, V, a, b) in O.DISC.items(): fl[k] = 2 * float(np.sqrt(O.plane(V2, r, 1.0))) - V
        y3 = O.fit_B(ft, tau, over=fl, shape=True)[0]; ok = (c1 - g["chi2"] > 9, c2 - g["chi2"] > 9, abs(y3["b"] - g["b"]) > g["eb"]); R["mutations"][ft] = dict(M1=c1 - g["chi2"], M2=c2 - g["chi2"], M3=y3["b"] - g["b"], bites=[bool(x) for x in ok]); say(f"  [{ft}] M1 halo masses x 1.5: chi^2 {c1 - g['chi2']:+.1f} {'BITES' if ok[0] else 'does not bite'}; M2 a0 x 2: {c2 - g['chi2']:+.1f} {'BITES' if ok[1] else 'does not bite'}; M3 the disc's excess flipped: b moves by {y3['b'] - g['b']:+.3f} ({'BITES' if ok[2] else 'does not bite'})")
    say(f"[{time.time() - t0:.0f} s]"); O.save(R, say, "omw1_fit")
