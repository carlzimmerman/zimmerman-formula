"""TCL1 main program: K(r) = G M_cold(r)/(a0 r^2) in real clusters against the ceiling of the threshold clock, 1. FROZEN_CRITERIA.md (4571fd13f5), section 3.
  python3 -W ignore -B tcl1.py check | real | MUTATE      -> tcl1_check.out, tcl1_real.out / .json, tcl1_MUTATE.out (exit 1)
Loaders are OFC1's, taken with Newton's pull. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, json, math, glob; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); sys.path.insert(0, UP + "/OFC1_clock_in_clusters")
import numpy as np, ofc1_core as O
G, X, A0 = O.G, O.X, O.A0; FT = ("canonical", "alt"); RS = (50, 100, 150, 200, 300, 500, 700, 1000); CE = .2; ND = 1000; LG = []
END = "TCL1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
def P(*a): s = " ".join(str(x) for x in a); print(s, flush=True); LG.append(s)
def xcop(C, a0, r, names=O.NAMES, st=1., mf=1., newton=True, cut=None, seed=11):
    """per cluster: ln K(r), own error, total over cold mass"""
    o = []
    for i, n in enumerate(names):
        c = C[n]; rng = np.random.default_rng(seed + i); fm, fg, fs = O.draws(c, rng, ND); K = lambda Mc: O.at(Mc, r) * G / (a0 * r * r)
        if cut is not None: Mc0 = np.atleast_2d(cut * a0 * X ** 2 / G); Mc = np.maximum(Mc0 * fm, 0)
        else: Mc0 = O.cold(c, a0, fm=mf, fs=st, newton=newton)[1]; Mc = O.cold(c, a0, fm=mf * fm, fg=fg, fs=st * fs, newton=newton)[1]
        k0 = np.log(max(K(Mc0)[0], .05)); k = np.log(np.maximum(K(Mc), .05)); tot = float(O.at(np.atleast_2d(c["M"] * mf), r)[0]) if cut is None else O.at(Mc0, r)[0] * 1.15; o.append((k0, k.std(), tot / max(O.at(Mc0, r)[0], 1e10)))
    return np.array(o).T
def clash(T, a0, r, st=1., mf=1., newton=True, cut=None, seed=31):
    o = []
    for i, n in enumerate(sorted(k for k in T if k.upper().replace(" ", "") not in O.MERGERS and not any(m in k.upper().replace(" ", "") for m in O.MERGERS))):
        t = T[n].copy(); t[1] = t[1] + math.log10(st); t[2] = t[2] + math.log10(mf); K = lambda Mc: O.at(Mc, r) * G / (a0 * r * r); g0, M0 = O.clash_fields(t, a0, newton=newton); g, M = O.clash_fields(t, a0, np.random.default_rng(seed + i), ND, newton)
        if cut is not None: z = np.random.default_rng(seed + i).standard_normal(ND); M0 = np.atleast_2d(cut * a0 * X ** 2 / G); M = M0 * 10 ** (z[:, None] * t[4].mean())
        k0 = np.log(max(K(M0)[0], .05)); k = np.log(np.maximum(K(M), .05)); tot = O.at(g0, r)[0] * r * r / G if cut is None else O.at(M0, r)[0] * 1.15; o.append((k0, k.std(), tot / max(O.at(M0, r)[0], 1e10)))
    return np.array(o).T
def method(o, ce=CE): k, e, q = o; n = len(k); own = math.sqrt((e ** 2).sum()) / n; return k.mean(), own, ce * q.mean(), math.sqrt(own ** 2 + (ce * q.mean()) ** 2), int((k > 2 * e).sum()), n
def joint(a, b, shared=False):
    w = np.array([1 / a[3] ** 2, 1 / b[3] ** 2]); w /= w.sum(); m = w[0] * a[0] + w[1] * b[0]
    e = math.sqrt((w[0] * a[1]) ** 2 + (w[1] * b[1]) ** 2 + (w[0] * a[2] + w[1] * b[2]) ** 2) if shared else math.sqrt((w[0] * a[3]) ** 2 + (w[1] * b[3]) ** 2); return m / e, m, e
def word(a, b, C, nx=12, need=None):
    na, nb = (9, 12) if need is None else need
    if C >= 5 and a[0] / a[3] >= 3 and b[0] / b[3] >= 3 and a[4] >= na and b[4] >= nb: return "SHUT"
    return "WINDOW" if C < 3 else "CANNOT TELL"
if __name__ == "__main__":
    md = sys.argv[1]; C = O.load(); CN = O.load(col="M_NFW"); T = O.clash(); bad = 0
    if md == "check":
        c = C["A2029"]; h = .7; R200 = (3 * 1e15 / (4 * math.pi * 200 * 3 * (100 * h / 1e3) ** 2 / (8 * math.pi * G))) ** (1 / 3); M = O.nfw(1e15, 4., R200); d = dict(c, M=M, fe=0 * X)
        for f in FT:
            a0 = A0[f]; K = O.at(O.cold(d, a0, newton=True)[1], 100.)[0] * G / (a0 * 1e4); m = lambda x: math.log(1 + x) - x / (1 + x); by = 1e15 * m(4 * 100 / R200) / m(4.) - O.at(c["gas"], 100.) - O.at(c["star"], 100.); k2 = by * G / (a0 * 1e4); ok = abs(K / k2 - 1) < .01; bad += not ok
            P(f"{'PASS' if ok else 'FAIL'} (a) {f}: made-up NFW cluster, 1e15 Msun, concentration 4: K(100) {K:.3f} by program, {k2:.3f} by formula")
            Kl = []
            for n in O.NAMES: q = C[n]; b = q["gas"] + q["star"]; g = O.law(G * b / X ** 2, a0); Kl.append(((X ** 2 * g / G - b) * G / (a0 * X ** 2)).max())
            ok = max(Kl) < 1; bad += not ok; P(f"{'PASS' if ok else 'FAIL'} (b) {f}: the twelve clusters' own ordinary matter with the law's halo at rest: largest K at any radius {max(Kl):.3f}, below 1")
        i = C["A2029"]; P("units: X-COP mass inside R500 over the listed M500, twelve clusters:", " ".join(f"{O.at(C[n]['M'], C[n]['R500']) / C[n]['M500']:.2f}" for n in O.NAMES)); P("CLASH clusters used:", len(clash(T, A0["canonical"], 100.)[0]), "; radii of the first:", next(iter(T.values()))[0].round(0).tolist())
        P("ALL PASS" if not bad else f"{bad} FAIL"); P(END); open(HERE + "/tcl1_check.out", "w").write("\n".join(LG) + "\n"); sys.exit(bad > 0)
    if md == "MUTATE":
        for f in FT: a, b = method(xcop(C, A0[f], 100., cut=.9)), method(clash(T, A0[f], 100., cut=.9)); J = joint(a, b); P(f"{f}: cold mass put at 0.9 of the ceiling: C {J[0]:.2f} -> {word(a, b, J[0])}")
        P("the planted clusters stay below the ceiling, so SHUT is refused: exit 1"); P(END); open(HERE + "/tcl1_MUTATE.out", "w").write("\n".join(LG) + "\n"); sys.exit(1)
    assert "ALL PASS" in open(HERE + "/tcl1_check.out").read(); J_ = {}
    for f in FT:
        a0 = A0[f]; xa, cb = xcop(C, a0, 100.), clash(T, a0, 100.); a, b = method(xa), method(cb); J = joint(a, b); w = word(a, b, J[0]); P(f"\n{f}: X-COP mean ln K(100 kpc) {a[0]:.3f} +- {a[3]:.3f} (own {a[1]:.3f}, common {a[2]:.3f}): {a[0] / a[3]:.1f} errors, K {math.exp(a[0]):.2f}, {a[4]} of {a[5]} above by 2 own errors")
        P(f"   CLASH mean ln K {b[0]:.3f} +- {b[3]:.3f} (own {b[1]:.3f}, common {b[2]:.3f}): {b[0] / b[3]:.1f} errors, K {math.exp(b[0]):.2f}, {b[4]} of {b[5]}"); P(f"   joined: C = {J[0]:.2f} (ln K {J[1]:.3f} +- {J[2]:.3f}), K = {math.exp(J[1]):.2f}: {w}"); rows = {}
        def row(n, x, y, ce=CE, sh=False, need=None): p, q = method(x, ce), method(y, ce); j = joint(p, q, sh); rows[n] = (j[0], word(p, q, j[0], need=need), p[0] / p[3], q[0] / q[3], p[4], p[5], q[4], q[5])
        for r in (50., 150., 200.): row(f"radius {r:g} kpc", xcop(C, a0, r), clash(T, a0, r))
        row("stars twice as heavy (CLASH: all ordinary matter 1.2 times)", xcop(C, a0, 100., st=2.), clash(T, a0, 100., st=1.2)); row("all masses 20 per cent lower", xcop(C, a0, 100., mf=.8), clash(T, a0, 100., mf=.8)); no = [n for n in O.NAMES if n != "A2319"]; row("without A2319", xcop(C, a0, 100., no), cb, need=(9, 12)); row("seven with measured stars", xcop(C, a0, 100., O.STARS), cb, need=(6, 12)); row("M_NFW for M_FORW", xcop(CN, a0, 100.), cb); row("common error 0.3", xa, cb, ce=.3); row("one common error for both", xa, cb, sh=True); row("the law on top of all matter", xcop(C, a0, 100., newton=False), clash(T, a0, 100., newton=False))
        for n, z in rows.items(): P(f"   row {n:58s} C {z[0]:5.2f} {z[1]:12s} (X-COP {z[2]:.1f}, {z[4]} of {z[5]}; CLASH {z[3]:.1f}, {z[6]} of {z[7]}){'  <- turns it' if z[1] != w else ''}")
        fr = [n for n, z in rows.items() if z[1] != w]; P(f"   WORD {f}: {w}{', FRAGILE (' + '; '.join(fr) + ')' if fr else ''}"); J_[f] = dict(C=J[0], lnK=J[1], err=J[2], word=w, fragile=fr, rows={n: list(z) for n, z in rows.items()}, xcop=xa.tolist(), clash=cb.tolist())
        P(f"   no vote. K at {', '.join(map(str, RS))} kpc:"); Kc = {n: O.cold(C[n], a0, newton=True)[1][0] * G / (a0 * X ** 2) for n in O.NAMES}
        for n in O.NAMES: k = Kc[n]; R5 = C[n]["R500"]; up = X[(k >= 1)]; P(f"      {n:8s} " + " ".join(f"{O.at(k[None], r)[0]:5.2f}" for r in RS) + f" | at R500 ({R5:.0f}) {O.at(k[None], R5)[0]:.2f}; above the ceiling out to {up.max() if len(up) else 0:.0f} kpc")
        P("      mean     " + " ".join(f"{np.mean([O.at(Kc[n][None], r)[0] for n in O.NAMES]):5.2f}" for r in RS)); sh = {r: np.mean([1 - 1 / max(O.at(Kc[n][None], r)[0], 1e-3) for n in O.NAMES]) for r in (100, 200, 300)}; P("      share of the cold mass inside 100, 200, 300 kpc that something else would have to hold: " + ", ".join(f"{v:.2f}" for v in sh.values()))
        kc = np.array([[O.at(O.clash_fields(T[n], a0, newton=True)[1] * G / (a0 * X ** 2), r)[0] for r in (50, 100, 200, 400, 600)] for n in sorted(T) if not any(m in n.upper().replace(" ", "") for m in O.MERGERS)]); P("      CLASH, mean K at 50, 100, 200, 400, 600 kpc: " + " ".join(f"{v:.2f}" for v in kc.mean(0)) + f"; smallest at 100 kpc {kc[:, 1].min():.2f}")
        S = []
        for p in sorted(glob.glob(O.DATA + "/sparc_data/*_rotmod.dat")):
            d = np.loadtxt(p, ndmin=2); r, v, ev, vg, vd, vb = d.T[:6]; bar = (np.abs(vg) * vg + .5 * vd ** 2 + .7 * vb ** 2) / r; g = v * v / r; e = 2 * v * ev / r; k = (g - bar) / a0; ek = e / a0; i = np.argmax(k); S.append((k[i], ek[i], (k - 2 * ek).max()))
        S = np.array(S); P(f"      SPARC, {len(S)} galaxies: largest (measured less ordinary pull)/a0 in each: median {np.median(S[:, 0]):.2f}, 90 per cent below {np.percentile(S[:, 0], 90):.2f}; above 1 by 2 errors at some radius: {int((S[:, 2] > 1).sum())}")
        for lab, ML in (("big half", 3.5e14), ("small half", 2.3e14)):
            x = np.linspace(1e-3, 1, 4000); R = 500.; rho = np.sinc(x); s = np.linspace(0, .6, 400); z = np.linspace(-1, 1, 1601); pr = np.array([np.trapezoid(np.where(np.hypot(q, z) < 1, np.sinc(np.hypot(q, z)), 0), z) for q in s]); m2 = np.trapezoid(2 * np.pi * s * pr, s) if hasattr(np, "trapezoid") else 0; M3 = np.concatenate([[0], np.cumsum(.5 * (4 * np.pi * x[1:] ** 2 * rho[1:] + 4 * np.pi * x[:-1] ** 2 * rho[:-1]) * np.diff(x))]); Mr = ML / 1.17 / m2 * M3; k = G * Mr / (a0 * (x * R) ** 2); P(f"      the Bullet's {lab} as CXC2 made it (n = 1, 0.5 Mpc, light sees {ML:.1e} inside 300 kpc, gas 0.17 of the clock): largest K {k[20:].max():.2f} at {x[20:][k[20:].argmax()] * R:.0f} kpc")
    json.dump(J_, open(HERE + "/tcl1_real.json", "w"), indent=0); P("\n" + END); open(HERE + "/tcl1_real.out", "w").write("\n".join(LG) + "\n")
