"""WFI18 part B: nine candidates with one number each against light, speeds and numbers, with WFI10's tables and errors. python3 -W ignore -B wfi18_joint.py prep <kids|new|far> <noise> | predict | checks | fit
prep: class amplitudes of the light and how each candidate moves the simulated ones -> STORE18/light_*.pkl. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing."""
import sys; A_ = sys.argv[1:]; sys.argv = [sys.argv[0], "x", "x"]
from wfi18_lib import *; SG = (0., .1, .2, .3); OUT = []; f2 = lambda x, d=2: " ".join(f"{v:.{d}f}" for v in np.atleast_1d(x)); k0 = list(K).index(0.); NB = {("desi", 0.): (1, 2), ("desi", .1): (1, 2), ("desi", .2): (1, 2), ("desi", .3): (1, 2), ("fresh", 0.): (1, 2), ("fresh", .1): (1,), ("fresh", .2): (1,), ("fresh", .3): (1,)}
def P_(s=""): print(s, flush=True); OUT.append(s)
def farsky():
    """DECADE with its two far distance bins only, extra sources taken out, as in wfi7_rival.py"""
    from wfi7_new import repair, hidden, join; Z, B = np.load(os.path.join(STORE, "lens_new.npz")), np.load(os.path.join(STORE, "bins_new.npz")); O2 = repair(B["O"], B["R"], Z["z"], Z["kl"] * 2 + Z["red"], hidden(B["O"], B["R"], Z["z"], Z["kl"]))[0]; b = (2, 3); s = Sky("new"); s.O = join(O2, Z["z"], bins=b); s.R = sum(join(B["R"][i], Z["z"], bins=b) for i in (0, 1)); s.W = s.O[:, 2, :IN].sum(1); return s
def prep(nm, sg):
    sky = farsky() if nm == "far" else Sky(nm); sim = Sim("2720" + (f"_{sg}" if sg else "")); l = light(sky, sim); r = Run(sky, sim); tab = tables(); l["X"], l["Q"] = {}, {}
    for k, g in GRID.items():
        l["X"][k], l["Q"][k] = np.zeros((len(g), NC)), np.zeros((len(g), NC, 3))
        for i in range(NC):
            c = r.c[i, "all"]
            for j, x in enumerate(g): T, p = changed(sim, i, c["sv"], k, x, tab); l["X"][k][j, i] = (c["w"] * c["T"] * T).sum() / (c["w"] * c["T"] ** 2).sum(); l["Q"][k][j, i] = p
    pickle.dump(l, open(os.path.join(ST18, f"light_{nm}_{sg}.pkl"), "wb"), 4)
def lit(which, sg):
    """light tables, skies joined by inverse variance of WFI7's own errors"""
    L = [pickle.load(open(os.path.join(ST18, f"light_{n}_{sg}.pkl"), "rb")) for n in which]; w = np.array([1 / l["s"] ** 2 for l in L]); w /= w.sum(0); m = lambda v: sum(a * b for a, b in zip(w, v)); return dict(a=m([l["a"] for l in L]), s=np.sqrt(sum(a * a * l["s"] ** 2 for a, l in zip(w, L))), G=m([l["G"] for l in L]), D=m([l["D"] for l in L]), ess=np.min([l["ess"] for l in L], 0), X={k: m([l["X"][k] for l in L]) for k in GRID}, Q={k: np.mean([l["Q"][k] for l in L], 0) for k in GRID})
class World:
    """light, speeds and numbers for one pairing of skies, tables at four noises"""
    def __init__(s, which, nm, cut="all", half=1., use=("light", "speed", "number"), nd=45):
        s.use, s.half = use, half; s.T = [(lit(which, g), speeds_n(nm, g, cut)) for g in SG]; J = [Joint(l, v, half=half, use=use) for l, v in s.T]; s.J = J; s.ax = [np.linspace(J[0].lo[i], J[0].hi[i], nd) for i in range(3)]; z = [np.append(a, 0.) for a in s.ax]; s.R = []
        for (l, v), j in zip(s.T, J):
            t = lambda tab, own, i: np.interp(z[i], own["D"][::-1, i], tab[::-1, i]); s.R.append(dict(G=[t(l["G"], l, i) for i in range(3)], P=[[t(v["P"][:, q], v, i) for i in range(3)] for q in range(len(Q))], M=[[t(v["M"][:, q], v, i) for i in range(3)] for q in range(len(Q))]))
        l, v = s.T[0]; s.resp = np.array([(np.interp(-.2, v["D"][::-1, i], (v["P"][:, 2, i])[::-1]) - v["P"][k0, 2, i]) / (.2 * np.log(10) * 2 / 3) for i in range(3)])      # how much of a change in the virial speed squared (mass^(2/3)) the box's companions show; half the orphans
    def res(s, q, c):
        sg = c.get("N", 0.) * 10; a = min(int(sg), 2); u = sg - a; t = q * (len(Q) - 1); j = min(int(t), len(Q) - 2); f = t - j; mix = lambda A, B: (1 - u) * A + u * B; R0, R1 = s.R[a], s.R[a + 1]; l0, l1 = s.T[a][0], s.T[a + 1][0]; m = np.full(3, c.get("S", 1.)); dp = np.full(3, math.log(c.get("V", 1.))); dn = np.full(3, math.log(c.get("K", 1.)))
        for k in GRID:
            if k in c: m = m * np.array([np.interp(c[k], GRID[k], mix(l0["X"][k], l1["X"][k])[:, i]) for i in range(3)]); dp = dp + s.resp * np.log([np.interp(c[k], GRID[k], s.T[0][0]["Q"][k][:, i, 0]) for i in range(3)])
        o = {}; o["light"] = [mix(l0["a"], l1["a"])[i] - m[i] * mix(R0["G"][i], R1["G"][i]) for i in range(3)]
        for nm, tb, d in (("speed", "P", dp), ("number", "M", dn)): o[nm] = [(1 - f) * mix(R0[tb][j][i], R1[tb][j][i]) + f * mix(R0[tb][j + 1][i], R1[tb][j + 1][i]) - d[i] for i in range(3)]
        return o
    def cov(s, u, c): sg = c.get("N", 0.) * 10; a = min(int(sg), 2); f = sg - a; return (1 - f) * s.J[a].C[u] + f * s.J[a + 1].C[u]          # errors at that noise
    def chi(s, q, c, free):
        """lowest chi-square over the halo masses (free) or with them as simulated, and where"""
        o = s.res(q, c); t = 0.; sl = slice(0, -1) if free else slice(-1, None); sh = lambda x, i: x[sl].reshape([-1 if k == i else 1 for k in range(3)])
        for u in s.use:
            C = s.cov(u, c); r = [sh(o[u][i], i) for i in range(3)]
            for i in range(3):
                t = t + C[i, i] * r[i] ** 2
                for j in range(i): t = t + 2 * C[i, j] * r[i] * r[j]
        t = np.where(np.isfinite(t), t, 1e9); k = np.unravel_index(np.argmin(t), t.shape); return float(t[k]), (np.array([s.ax[i][k[i]] for i in range(3)]) if free else np.zeros(3)), {u: [float(o[u][i][:-1][k[i]] if free else o[u][i][-1]) for i in range(3)] for u in s.use}
    def best(s, free, grids, qs=np.linspace(0, 1, 11)):
        """grids: {candidate: values}; coarse net, then finer round the best"""
        import itertools; ks = list(grids); o = (1e9,)
        for q in qs:
            for x in itertools.product(*grids.values()):
                c = dict(zip(ks, x)); v = s.chi(q, c, free)
                if v[0] < o[0]: o = (*v, q, c)
        for _ in range(3):
            c0 = o[4]; near = []
            for k in ks: g = np.asarray(grids[k], float); d = np.abs(np.diff(g)).max() / 2 ** (_ + 1) if len(g) > 1 else 0; near.append(np.unique(np.clip([c0[k] - d, c0[k], c0[k] + d], g.min(), g.max())))
            for q in np.unique(np.clip([o[3] - .05 / (_ + 1), o[3], o[3] + .05 / (_ + 1)], 0, 1)):
                for x in itertools.product(*near):
                    c = dict(zip(ks, x)); v = s.chi(q, c, free)
                    if v[0] < o[0]: o = (*v, q, c)
        return s.polish(o) if free else o
    def polish(s, o):
        """halo masses and orphans' share off the grid, the candidate's number held"""
        c = o[4]; at = lambda r: {u: np.array([np.interp(x, s.ax[i], r[u][i][:-1]) for i, x in enumerate(at.D)]) for u in s.use}
        CV = {u: s.cov(u, c) for u in s.use}
        def fun(p):
            at.D = p[:3]; r = at(s.res(p[3], c)); v = sum(float(r[u] @ CV[u] @ r[u]) for u in s.use); return v if np.isfinite(v) else 1e6
        m = minimize(fun, np.r_[o[1], o[3]], method="Powell", bounds=[(a[0], a[-1]) for a in s.ax] + [(0, 1)], options=dict(xtol=1e-3, ftol=1e-5))
        if m.fun >= o[0]: return o
        fun(m.x); r = at(s.res(m.x[3], c)); return float(m.fun), m.x[:3], {u: r[u].tolist() for u in s.use}, float(m.x[3]), c
FREE = dict(S=np.linspace(.3, 1.4, 23), V=np.linspace(.6, 3., 25), G=np.linspace(0, 3, 13), E=GRID["E"], C=GRID["C"], N=np.linspace(0, .3, 13), K=np.exp(np.linspace(np.log(.4), np.log(6), 28)))
LIM = dict(S=np.linspace(.90, 1.1, 5), V=np.linspace(1., 1.2, 5), G=np.linspace(0, 1, 5), E=GRID["E"], C=np.array([0., .05, .1, .15, .2]), N=np.linspace(0, .15, 7), K=np.exp(np.linspace(np.log(.7), np.log(1.4), 9)))       # S: a slip that acts everywhere (each E_G survey about 10 per cent)
REAL, ORD = ("S", "V", "E", "C"), ("N", "K", "G"); FULL = dict(S="slip, light over motion", V="companions faster than the mass says", G="gas pushed out", E="halo ends early, virial radii", C="core, virial radii", N="star-mass noise, dex", K="companions per halo", D="one shift of halo mass, dex")
def speeds_n(nm, sg, cut):
    """WFI10's speeds and numbers at noise sg; on DESI the numbers are set beside the untouched box, WFI5's yardstick, as WFI13 repaired it (departure D7)"""
    B = boxes(nm, sg, NB[nm, sg]); v = speeds(nm, B, cut)
    if nm == "desi": wn = 1 / E5.reshape(3, 3) ** 2; wn /= wn.sum(0); v["M"] = v["M"] - (np.log(B["N"][k0, -1] / boxes(nm, 0., NB[nm, 0.])["N"][k0, -1]).reshape(3, 3) * wn).sum(0)
    return v
def shift(w):
    """candidate D: one shift of log halo mass, all classes, orphans free"""
    o = (9e9,); g = np.linspace(-.6, .3, 37)
    for q in np.linspace(0, 1, 11):
        r = w.res(q, {})
        for d in g:
            c = 0.
            for u in w.use: x = np.array([np.interp(d, w.ax[i], r[u][i][:-1]) for i in range(3)]); c += float(x @ w.cov(u, {}) @ x)
            if c < o[0]: o = (c, d, q)
    return o
def show(b, dof, w): p = chi2.sf(b[0], dof); return f"chi-square {b[0]:5.1f} for {dof} (chance {p:.2g}); " + ", ".join(f"{k} {v:.2f}" for k, v in b[4].items()) + f"; orphans {b[3]:.2f}; halo mass {f2(b[1])}; left: " + "; ".join(f"{u} {f2(v)}" for u, v in b[2].items())
if __name__ == "__main__":
    np.seterr(all="ignore"); mode = A_[0]
    if mode == "prep": prep(A_[1], float(A_[2]) if float(A_[2]) else 0.); sys.exit()
    W = {(l, n): World(w, n) for n in ("desi", "fresh") for l, w in (("both", ("kids", "new")), ("kids", ("kids",)))}
    if mode == "predict":
        L = lit(("kids", "new"), 0.); w = W["both", "desi"]; P_("Factor on light (60 to 300 kpc) | on the pull read from speeds (30 to 300 kpc), light middle heavy class; from the simulation's hosts, no sky signal"); P_(f"share of a change in the virial speed that the box's companions show: DESI {f2(w.resp)}, fresh {f2(W['both', 'fresh'].resp)}")
        for k, g in GRID.items():
            for j, x in enumerate(g): P_(f"{k} {FULL[k]:32s} {x:5.2f}: {f2(L['X'][k][j])} | {f2(np.exp(w.resp * np.log(L['Q'][k][j, :, 0])))} | inside 150 kpc {f2(np.exp(w.resp * np.log(L['Q'][k][j, :, 1])))}, outside {f2(np.exp(w.resp * np.log(L['Q'][k][j, :, 2])))}")
        v = w.T[0][1]
        for d in (-.1, -.2, -.3, -.4): P_(f"D {FULL['D']:32s} {d:5.2f}: {f2([np.interp(d, L['D'][::-1, i], L['G'][::-1, i]) for i in range(3)])} | {f2([np.exp(v['P'][k0, 2, i] - np.interp(d, v['D'][::-1, i], v['P'][::-1, 2, i])) for i in range(3)])} | numbers {f2([np.exp(v['M'][k0, 2, i] - np.interp(d, v['D'][::-1, i], v['M'][::-1, 2, i])) for i in range(3)])}")
        for a, g in enumerate(SG[1:], 1): l, u = w.T[a]; P_(f"N {FULL['N']:32s} {g:5.2f}: {f2(L['a'] / l['a'])} | {f2(np.exp(u['P'][k0, 2] * -1 + v['P'][k0, 2]))} | numbers {f2(np.exp(v['M'][k0, 2] - u['M'][k0, 2]))}")
    if mode == "checks":
        bad = 0
        def ck(ok, s):
            global bad; bad += not ok; P_(("PASS " if ok else "FAIL ") + s)
        for n, ref in (("desi", 28.9), ("fresh", 21.6)): b = W["kids", n].best(True, {}, np.linspace(0, 1, 21)); ck(abs(b[0] - ref) < .3, f"(1) {n}: no candidate, KiDS light: {b[0]:.2f}, WFI10 {ref}; halo mass {f2(b[1])}, orphans {b[3]:.2f}")
        for n, ref in (("desi", (23.2, 17.6, 12.7)), ("fresh", (18.1, 12.9, 8.9))): x = [W["kids", n].best(True, {"N": [g]}, np.linspace(0, 1, 21))[0] for g in SG[1:]]; ck(np.abs(np.array(x) - ref).max() < .3, f"(1b) {n}: noise 0.1, 0.2, 0.3, KiDS light: {f2(x, 1)}, WFI13 {f2(ref, 1)}")
        for n in ("desi", "fresh"):
            w = World(("kids", "new"), n); D0 = np.array([-.1, -.1, -.1])
            for l, v in w.T: l["a"] = .7 * np.array([np.interp(D0[i], l["D"][::-1, i], l["G"][::-1, i]) for i in range(3)])
            z = w.res(.5, {}); off = {u: [np.interp(D0[i], w.ax[i], z[u][i][:-1]) for i in range(3)] for u in ("speed", "number")}
            for r in w.R:
                for tb, u in (("P", "speed"), ("M", "number")):
                    for q in range(len(Q)):
                        for i in range(3): r[tb][q][i] = r[tb][q][i] - off[u][i]
            o = {k: w.best(True, {k: g}, np.linspace(0, 1, 6)) for k, g in FREE.items()}; ck(abs(o["S"][4]["S"] - .7) < .05 and o["S"][0] < .3 and min(x[0] for k, x in o.items() if k != "S") > o["S"][0], f"(2) {n}: slip 0.70 planted with halos 0.10 dex lighter and half the orphans: found {o['S'][4]['S']:.2f}, chi-square {o['S'][0]:.2f}; the others " + ", ".join(f"{k} {x[0]:.1f}" for k, x in o.items() if k != "S"))
        P_("ALL PASS" if not bad else f"{bad} FAIL")
    if mode == "fit":
        assert "ALL PASS" in open(os.path.join(HERE, "wfi18_checks.out")).read(); far = os.path.exists(os.path.join(ST18, "light_far_0.0.pkl")); bo = ("kids", "new")
        ROWS = {"as graded": {}, "light KiDS": dict(which=("kids",)), "light DECADE": dict(which=("new",)), **({"light DECADE far bins": dict(which=("far",))} if far else {}), "speeds within 1000 km/s": dict(cut="slow"), "common errors halved": dict(half=.5)}; V = {}
        for row, kw in ROWS.items():
            kw = dict(kw); wh = kw.pop("which", bo); R = {}
            for n in ("desi", "fresh"):
                w = World(wh, n, **kw); main = row == "as graded"; qs = np.linspace(0, 1, 11 if main else 6)
                if main: P_(f"== {n}: light {f2(w.T[0][0]['a'])} +- {f2(w.T[0][0]['s'])}; pull and numbers over the box with all orphans {f2(np.exp(w.T[0][1]['P'][k0, -1]))} | {f2(np.exp(w.T[0][1]['M'][k0, -1]))}")
                for free in ((False, True) if main else (True,)):
                    dof = 5 if free else 8; b = w.best(free, {}, qs); R[n, free, "0"] = b[0]
                    if main: P_(f"-- setting {2 if free else 1} ({'halo masses free' if free else 'halo masses as simulated'}): nothing added: " + show(b, dof, w))
                    for k in REAL + ORD:
                        for lim, G_ in ((False, FREE), (True, LIM)):
                            b = w.best(free, {k: G_[k]}, qs); R[n, free, k, lim] = (b[0], b[4][k])
                            if main: P_(f"   {k} {FULL[k]:36s} {'within limits' if lim else 'any value    '}: " + show(b, dof - 1, w))
                    if main and not free: d = shift(w); R[n, "D"] = d; P_(f"   D one shift of halo mass: chi-square {d[0]:.1f} for 7, {d[1]:+.2f} dex, orphans {d[2]:.2f}")
                    for lab, g, m in (("N, K and G together, within limits", {k: LIM[k][::2] for k in ORD}, 3), ("noise at most 0.15 and any slip", dict(S=FREE["S"], N=LIM["N"][::3]), 2), ("noise at most 0.15 and companions per halo within limits", dict(K=LIM["K"][::2], N=LIM["N"][::3]), 2)) if main or free else ():
                        b = w.best(free, g, qs[::2]); R[n, free, lab] = b[0]
                        if main: P_(f"   {lab}: " + show(b, dof - m, w))
                if main:        # range of the slip and of the companions' factor, one error
                    for k in ("S", "K"): c = np.array([min(w.chi(q, {k: x}, True)[0] for q in qs) for x in FREE[k]]); y = FREE[k][c < c.min() + 1]; P_(f"   {k} with halo masses free: {FREE[k][c.argmin()]:.2f} [{y.min():.2f}, {y.max():.2f}] at one error; chi-square at 1: {np.interp(1., FREE[k], c):.1f}")
            sf = lambda c, d: chi2.sf(c, d); S = ("desi", "fresh"); lab3 = "N, K and G together, within limits"; ordn = {n: min(R[n, True, k, True][0] for k in ORD) for n in S}; fav = [k for k in REAL if all(sf(R[n, True, k, True][0], 4) >= .05 and ordn[n] - R[n, True, k, True][0] >= 9 for n in S)]
            conf = all(sf(R[n, True, "S", False][0], 2) >= .05 and R[n, True, lab3] - R[n, True, "S", False][0] >= 9 for n in S); need = any(all(sf(R[n, True, k, True][0], 4) >= .05 for n in S) for k in ORD) or all(sf(R[n, True, lab3], 2) >= .05 for n in S)
            wd = f"A REAL EFFECT IS FAVOURED ({', '.join(fav) or 'a slip confined to these radii'})" if fav or conf else "NOT NEEDED" if need else "CANNOT TELL"; ex = [k for k in REAL + ORD if all(sf(R[n, True, k, True][0], 4) < 1e-3 for n in S)]; V[row] = wd; P_(f"[{row}] WORD: {wd}; excluded with the best allowed value: {', '.join(ex) or 'none'}; chi-square DESI / fresh within limits: " + ", ".join(f"{k} {R['desi', True, k, True][0]:.1f} / {R['fresh', True, k, True][0]:.1f}" for k in REAL + ORD) + f"; any value: " + ", ".join(f"{k} {R['desi', True, k, False][0]:.1f} / {R['fresh', True, k, False][0]:.1f} at {R['desi', True, k, False][1]:.2f} / {R['fresh', True, k, False][1]:.2f}" for k in REAL + ORD) + f"; N, K, G together {R['desi', True, lab3]:.1f} / {R['fresh', True, lab3]:.1f}")
        ch = [r for r in V if V[r] != V["as graded"]]; P_(f"rows that change the word: {len(ch)} of {len(V) - 1}{' -> FRAGILE: ' + ', '.join(ch) if ch else ''}")
    open(os.path.join(HERE, f"wfi18_{mode}.out"), "w").write("\n".join(OUT) + "\n")
