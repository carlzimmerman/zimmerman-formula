"""UNL2: one group shifted, or two kinds (FROZEN_CRITERIA.md). HBM5's first program as repaired, unchanged, behind its own door.

    python3 -B unl2.py task FOOTING:KIND:...     one piece of work, restartable, one file each in _external_data/unl2
        FT:check                 known answers 2 and 3
        FT:one:S                 ONE on sample S (AC, A or C)
        FT:two:S:WHICH:K         TWO; WHICH top (largest concentration) or lo (3); K the kept share. AC:top:1 also walks u and reads galaxy by galaxy
        FT:three:AC              THREE, and the walk over D_u
        FT:sab:AC                sabotage: the second group placed on the law
        alt:sky:M | alt:sky:O    the planted control: a made-up sky with two kinds, and one with one group
    python3 -B unl2.py list                      every task of the page
    python3 -B unl2.py grade                     -> unl2.out, unl2.json, unl2_SAB_on_the_law.out
"""
import os, sys, json, time, inspect
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path[:0] = [ROOT + "/closure_2026_12_25/HBM5_why_the_two_programs_differ", ROOT + "/closure_2027_01_01/UNL1_bodies_below_the_threshold"]
import warnings; warnings.filterwarnings("ignore")
import numpy as np
W = ROOT + "/_external_data/" + os.environ.get("UNL2_WORK", "unl2"); os.makedirs(W, exist_ok=True)
FEV = tuple(int(x) for x in os.environ.get("UNL2_FEV", "2500,1500").split(","))
OUT = HERE if W.endswith("/unl2") else W; FTS = ("alt", "canonical"); UGRID = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95); DGRID = (-0.9, -0.8, -0.7, -0.6, -0.5, -0.4, -0.3, -0.2, -0.1)
SKY = dict(M=dict(seed=100, u=0.7, s=0.10), O=dict(seed=101, D=-0.352, s=0.179))

def tasks():
    t = []
    for ft in FTS: t += ["%s:%s" % (ft, x) for x in ("check", "one:AC", "two:AC:top:1", "two:AC:lo:1", "two:AC:top:0.5", "one:A", "two:A:top:1", "one:C", "two:C:top:1", "three:AC", "sab:AC")]
    return t + ["alt:sky:M", "alt:sky:O"]
def fn(name): return "%s/%s.json" % (W, name.replace(":", "_"))

def offsets(Mb, R, a0, k=1., which="top"):
    """UNL1's sum for each galaxy: log10 of the unlit pull over the law's"""
    import unl1 as U
    Mc = U.RATIO * Mb / k; r200 = U.edge(Mc + Mb, U.RHOC); ct = U.c_top(Mc, r200, a0); c = ct if which == "top" else np.minimum(3., ct)
    gN = U.G * Mb * U.MSUN / (R * U.KPC) ** 2; return np.log10((gN + U.G * U.cold_in(Mc, r200, c, R) * U.MSUN / (R * U.KPC) ** 2) / U.law(gN, a0)), np.sqrt(U.law(gN, a0) * R * U.KPC) / 1e3

def door():
    import both, fixed, refit; return both, fixed, refit
def make_mix(fixed, both):
    class Mix(fixed.P1R):
        """TWO (free False) and THREE (free True): lit at 0, unlit at its own offset or at one free offset Du; u the share of unlit"""
        def __init__(m, s, ft, X, off, free=False):
            super().__init__(s, ft, X); m.off, m.free = off, free; m.names = ["u"] + (["Du"] if free else []) + [n for n in m.names if n != "D"]; box = dict(both.BOX, u=(0., 1.), Du=both.BOX["D"])
            m.lo = np.array([box[n][0] for n in m.names], float); m.hi = np.array([box[n][1] for n in m.names], float)
        def mix(m, k, d):
            r0 = m.gal(k, {**d, "D": 0.}); r1 = m.gal(k, {**d, "D": np.full(m.X[k].S.n, d["Du"]) if m.free else m.off[k]})
            with np.errstate(divide="ignore"): a, b = np.log(d["u"]) + r1, np.log1p(-d["u"]) + r0
            t = np.logaddexp(a, b); return t, np.exp(a - t)
        def like(m, p): d = dict(zip(m.names, p)); return float(sum(m.mix(k, d)[0].sum() for k in m.X))
    return Mix

def search(m, p0, fixed=None, fev=None):
    """largest ln posterior from p0: Powell, then the simplex, inside the box; names in `fixed` are held"""
    from scipy.optimize import minimize
    fev = fev or FEV; fixed = fixed or {}; idx = [i for i, n in enumerate(m.names) if n not in fixed]; base = np.array(p0, float)
    for n, v in fixed.items(): base[m.names.index(n)] = v
    lo, hi = m.lo[idx], m.hi[idx]; pad = 1e-6 * (hi - lo); calls = [0]
    def f(x):
        calls[0] += 1
        if (x <= lo).any() or (x >= hi).any(): return 1e30
        p = base.copy(); p[idx] = x; v = m.lnp(p); return -v if np.isfinite(v) else 1e30
    x0 = np.clip(base[idx], lo + 100 * pad, hi - 100 * pad)
    r = minimize(f, x0, method="Powell", bounds=list(zip(lo + pad, hi - pad)), options=dict(xtol=1e-3, ftol=1e-6, maxfev=fev[0]))
    r = minimize(f, r.x, method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-4, maxfev=fev[1], adaptive=True))
    p = base.copy(); p[idx] = r.x; return p, -float(r.fun), calls[0]

def starts(m, ft, s, n, seed=20270101):
    both, _, _ = door(); f = json.load(open(both.W + "/re_%s_%s_base.json" % (ft, s)))["pars"]; rg = np.random.default_rng(seed); extra = dict(u=(0.5, 0.7, 0.9), Du=(-0.6, -0.5, -0.4)); out = []
    for i in range(n): out.append(np.array([(q[1] if i == 0 else rg.uniform(q[0], q[2])) for q in ((f.get(nm) or extra[nm]) for nm in m.names)]))
    return out
def best(m, ft, s, n, fixed=None):
    """n starts; two more if they differ by more than 0.5"""
    S = starts(m, ft, s, n + 2); got = [search(m, p, fixed) for p in S[:n]]
    if max(g[1] for g in got) - min(g[1] for g in got) > 0.5: got += [search(m, p, fixed) for p in S[n:]]
    i = int(np.argmax([g[1] for g in got])); return dict(p=dict(zip(m.names, map(float, got[i][0]))), M=got[i][1], all=[g[1] for g in got], calls=int(sum(g[2] for g in got)))

def real(s):
    both, fixed, refit = door(); A, C = refit.samples(3, 1, s); return {k: v for k, v in (("A", A), ("C", C)) if v is not None}
def offs(X, ft, k=1., which="top"):
    import unl1 as U; return {n: offsets(x.S.Mb, x.S.R, U.A0[ft], k, which)[0] for n, x in X.items()}

def plant(kind, ft):
    """HBM3's own routine for a made-up sky, its text taken as it stands, with the offset set galaxy by galaxy and the fit at its end cut off"""
    both, fixed, refit = door(); import hbm3 as h, unl1 as U
    src = inspect.getsource(h.plant); cfg = SKY[kind]; par = json.load(open(both.W + "/re_%s_AC_base.json" % ft))["pars"]; mid = lambda n: par[n][1]
    def sub(a, b, n=1):
        nonlocal src
        assert src.count(a) == n, (src.count(a), a); src = src.replace(a, b)
    sub('L.A0["canonical"]', "L.A0[FT]", 2); sub('S.setV("canonical",', "S.setV(FT,"); sub('2 * lv[j] + Dt + p["s"]', '2 * lv[j] + DJ[n][j] + p["s"]'); sub("R.append(m);", "R.append(m); KEPT[n].append(j);")
    sub("S = L.Sample(rows, None, kind); lv =", "S = L.Sample(rows, None, kind); DJ[n] = MAKE(S); KEPT[n] = []; lv =")
    a, b = src.index("p = dict(D=Dt"), src.index("q = lambda c"); src = src[:a] + "p = dict(PAR); " + src[b:]; a = src.index("t1 = time.time(); r, *_ = fit("); src = src[:a] + "return X\n"
    l = h.L; l.V0G = np.arange(-40, 40.5, 1.); l.AG = np.linspace(-.5, .5, 21); w = np.exp(-.5 * (l.AG / .25) ** 2); l.AW = w / w.sum()          # the repaired steps, as HBM5 planted its skies
    rs = np.random.default_rng(777 + cfg["seed"]); truth = {}
    def MAKE(S):
        if kind == "O": return np.full(S.n, cfg["D"])
        un = rs.random(S.n) < cfg["u"]; return np.where(un, offsets(S.Mb, S.R, U.A0[ft])[0], 0.)
    g = dict(vars(h)); DJ, KEPT = {}, {}
    g.update(FT=ft, DJ=DJ, KEPT=KEPT, MAKE=MAKE, PAR=dict(D=0., s=cfg["s"], f=mid("f"), sig=mid("sig0"), rt=mid("rt0"), ts=mid("ts"), tr=mid("tr"), q0=mid("q0"), gA=mid("ggA"), eA=mid("eA"), gB=mid("ggC"), eB=mid("eC")))
    exec(src, g); X = g["plant"](cfg["seed"])
    return X, {n: DJ[n][np.array(KEPT[n], int)] for n in X}

def run(name):
    if os.path.exists(fn(name)): print("there", name); return
    t0 = time.time(); q = name.split(":"); ft, kind = q[0], q[1]; both, fixed, refit = door(); Mix = make_mix(fixed, both); import unl1 as U; o = dict(name=name)
    if kind == "check":
        X = real("AC"); m1 = fixed.P1R("AC", ft, X); f = json.load(open(both.W + "/re_%s_AC_base.json" % ft))["pars"]; d = {n: f[n][1] for n in m1.names}; worst = 0.
        for dv in (-0.4, 0.):
            m2 = Mix("AC", ft, X, {n: np.full(x.S.n, -0.4) for n, x in X.items()})
            for k in X: worst = max(worst, float(np.abs(m2.mix(k, {**d, "u": 1. if dv else 0.})[0] - m1.gal(k, {**d, "D": dv})).max()))
        off = offs(X, ft); sp = np.concatenate([np.abs(offsets(x.S.Mb, x.S.R, U.A0[ft])[1] / 10 ** x.S.V[ft] - 1) for x in X.values()])
        o.update(K2=worst, K3_speed=float(sp.max()), K3_mean=float(np.concatenate(list(off.values())).mean()), n={n: int(x.S.n) for n, x in X.items()})
    elif kind == "one": s = q[2]; m = fixed.P1R(s, ft, real(s)); o.update(best(m, ft, s, 3 if s == "AC" else 2))
    elif kind in ("two", "sab", "three"):
        s = q[2]; X = real(s); which, k = (q[3], float(q[4])) if kind == "two" else ("top", 1.); off = offs(X, ft, k, which)
        if kind == "sab": m = Mix(s, ft, X, {n: np.zeros(x.S.n) for n, x in X.items()}); o.update(best(m, ft, s, 2, fixed=dict(u=0.5)))
        else: m = Mix(s, ft, X, off, free=kind == "three"); o.update(best(m, ft, s, 3 if name.endswith("two:AC:top:1") else 2))
        p = np.array([o["p"][n] for n in m.names])
        if name.endswith("two:AC:top:1"):
            d = o["p"]; wts = {n: m.mix(n, d)[1] for n in X}; o["unlit_weight"] = {n: [float(x) for x in w] for n, w in wts.items()}; o["Mb"] = {n: [float(x) for x in X[n].S.Mb] for n in X}; o["R"] = {n: [float(x) for x in X[n].S.R] for n in X}
            o["walk_u"] = [[u, search(m, p, fixed=dict(u=u), fev=(FEV[0] // 2, FEV[1] // 2))[1]] for u in UGRID]
        if kind == "three": o["walk_Du"] = [[x, search(m, p, fixed=dict(Du=x), fev=(FEV[0] // 2, FEV[1] // 2))[1]] for x in DGRID]
    elif kind == "sky":
        X, truth = plant(q[2], ft); o["make_seconds"] = time.time() - t0; o["n"] = {n: int(x.S.n) for n, x in X.items()}; o["unlit_planted"] = float(np.mean(np.concatenate([t != 0 for t in truth.values()]))) if q[2] == "M" else None
        m1 = fixed.P1R("AC", ft, X); a = best(m1, ft, "AC", 2); m2 = Mix("AC", ft, X, offs(X, ft)); b = best(m2, ft, "AC", 2); o.update(one=a, two=b, delta=b["M"] - a["M"])
    o["seconds"] = time.time() - t0; json.dump(o, open(fn(name) + ".tmp", "w")); os.replace(fn(name) + ".tmp", fn(name)); print("done", name, "%.0f s" % o["seconds"], flush=True)

def word(d): return "TWO KINDS FIT BETTER" if d >= 3 else "ONE GROUP FITS BETTER" if d <= -3 else "CANNOT TELL"
def rng2(walk, M):
    ok = [x for x, v in walk if v >= M - 2]; return (min(ok), max(ok)) if ok else (None, None)
def grade():
    L = []; SAB = []
    def P(*a, to=L):
        s = " ".join(str(x) for x in a); print(s, flush=True); to.append(s)
    miss = [t for t in tasks() if not os.path.exists(fn(t))]
    if miss: P("NOT COMPLETE: %d of %d pieces are missing: %s" % (len(miss), len(tasks()), ", ".join(miss))); open(OUT + "/unl2.out", "w").write("\n".join(L) + "\n"); return
    G = {t: json.load(open(fn(t))) for t in tasks()}; both, _, _ = door(); out = {}; ok = True
    P("UNL2: one group shifted, or two kinds. HBM5's first program as repaired; the largest ln posterior of each description."); P(); P("Known answers:")
    for ft in FTS:
        c = G[ft + ":check"]; one = G[ft + ":one:AC"]; st = json.load(open(both.W + "/re_%s_AC_base.json" % ft))["pars"]["D"]; unl1 = dict(alt=-0.519, canonical=-0.499)[ft]
        k1 = st[0] <= one["p"]["D"] <= st[2]; k2 = c["K2"] < 1e-9; k3 = c["K3_speed"] < 1e-3 and abs(c["K3_mean"] - unl1) < 0.01; ok &= k1 and k2 and k3
        P("  K1 %-9s ONE's search ends at D = %+.3f; HBM5's stored range %+.3f to %+.3f: %s   (starts: %s)" % (ft, one["p"]["D"], st[0], st[2], "holds" if k1 else "DOES NOT HOLD", ", ".join("%.2f" % x for x in one["all"])))
        P("  K2 %-9s TWO with one offset for all and u at 1 or 0 against ONE: largest difference %.1e: %s" % (ft, c["K2"], "holds" if k2 else "DOES NOT HOLD"))
        P("  K3 %-9s the law's speed against this lane's, largest difference %.1e; mean unlit offset %+.3f, UNL1's %+.3f: %s" % (ft, c["K3_speed"], c["K3_mean"], unl1, "holds" if k3 else "DOES NOT HOLD"))
    sm, so = G["alt:sky:M"], G["alt:sky:O"]; k4 = sm["delta"] >= 3 and so["delta"] < 3
    P("  K4 the planted control (alt): sky M, %.2f of %d unlit: Delta %+.2f, u comes back %.2f; sky O, one group: Delta %+.2f, u %.2f: %s" % (sm["unlit_planted"], sum(sm["n"].values()), sm["delta"], sm["two"]["p"]["u"], so["delta"], so["two"]["p"]["u"], "holds" if k4 else "THE CONTROL FAILS"))
    if not ok: P(); P("WORD: NOT EVALUABLE, a known answer does not hold"); open(OUT + "/unl2.out", "w").write("\n".join(L) + "\n"); return
    for ft in FTS:
        one, two, three, sab = (G[ft + ":" + x] for x in ("one:AC", "two:AC:top:1", "three:AC", "sab:AC")); d = two["M"] - one["M"]; w = word(d); frag = []; P()
        P("%s" % ft); P("  M(ONE) %.2f   M(TWO) %.2f   Delta %+.2f   (TWO's starts: %s)" % (one["M"], two["M"], d, ", ".join("%.2f" % x for x in two["all"])))
        rows = (("unlit offsets at concentration 3", G[ft + ":two:AC:lo:1"]["M"] - one["M"]), ("kept share 0.5", G[ft + ":two:AC:top:0.5"]["M"] - one["M"]), ("sample A alone", G[ft + ":two:A:top:1"]["M"] - G[ft + ":one:A"]["M"]), ("sample C alone", G[ft + ":two:C:top:1"]["M"] - G[ft + ":one:C"]["M"]))
        for tag, dd in rows:
            P("    %-34s Delta %+.2f   %s" % (tag, dd, word(dd)))
            if word(dd) != w: frag.append(tag)
        full = ("THE FIT CANNOT TELL ONE FROM TWO" if not k4 else w) + (", FRAGILE (" + "; ".join(frag) + ")" if frag and k4 else "")
        P("  WORD: %s" % full)
        P("  shown, no vote:"); lo, hi = rng2(two["walk_u"], two["M"])
        P("    1. share of unlit galaxies at TWO's maximum: %.2f; within 2 of the maximum on the walk: %s to %s" % (two["p"]["u"], lo, hi))
        lo, hi = rng2(three["walk_Du"], three["M"]); ul = dict(alt=(-0.596, -0.519, -0.447), canonical=(-0.558, -0.499, -0.435))[ft]
        P("    2. THREE: second group at D_u = %+.3f with share %.2f; within 2 on the walk: %s to %s; UNL1's interval %+.3f to %+.3f (to %+.3f with a kept share of 0.5); M(THREE) - M(ONE) = %+.2f, one more free number" % (three["p"]["Du"], three["p"]["u"], lo, hi, ul[0], ul[1], ul[2], three["M"] - one["M"]))
        P("    3. spread s: ONE %.3f, TWO %.3f, THREE %.3f; ONE's D %+.3f" % (one["p"]["s"], two["p"]["s"], three["p"]["s"], one["p"]["D"]))
        wt = np.concatenate([two["unlit_weight"][n] for n in ("A", "C")]); import unl1 as U
        sys.argv = ["x"]; S4 = U.hbm4.load(); fast = []; matched = 0
        for n in ("A", "C"):
            b = U.body(S4[n], U.A0[ft]); tf = S4[n]["W50"] / 2 > 1.15 * b["V_top"]; mb, rr = np.array(two["Mb"][n]), np.array(two["R"][n])
            for j in range(len(tf)):
                dist = np.abs(np.log10(mb / b["Mb"][j])) + np.abs(np.log10(rr / b["R"][j])); i = int(np.argmin(dist))
                if dist[i] < 0.02:
                    matched += 1
                    if tf[j]: fast.append(float(two["unlit_weight"][n][i]))
        P("    4. galaxy by galaxy at TWO's maximum: %d of %d more likely unlit than lit. UNL1's galaxies that turn too fast to be unlit (matched %d of 143 by mass and radius): %d, of which the fit puts %d on the law" % (int((wt > 0.5).sum()), len(wt), matched, len(fast), int(sum(x < 0.5 for x in fast))))
        ds = sab["M"] - one["M"]; P("sabotage, %s: the second group placed on the law: M %.2f, against ONE %+.2f: %s" % (ft, sab["M"], ds, "BITES" if ds <= -3 else "DOES NOT BITE"), to=SAB)
        out[ft] = dict(word=full, delta=d, M=dict(one=one["M"], two=two["M"], three=three["M"]), u=two["p"]["u"], Du=three["p"]["Du"], u3=three["p"]["u"], rows={t: v for t, v in rows}, fragile=frag, sab=ds)
    P(); P("    5. the planted skies (alt): sky M put in %.2f unlit, %.2f comes back, Delta %+.2f; sky O Delta %+.2f. Making a sky took %.0f and %.0f s." % (sm["unlit_planted"], sm["two"]["p"]["u"], sm["delta"], so["delta"], sm["make_seconds"], so["make_seconds"]))
    P("    seconds in all: %.0f" % sum(g["seconds"] for g in G.values())); out["control"] = dict(holds=bool(k4), M=sm["delta"], O=so["delta"])
    open(OUT + "/unl2.out", "w").write("\n".join(L) + "\n"); open(OUT + "/unl2_SAB_on_the_law.out", "w").write("\n".join(SAB) + "\n"); json.dump(out, open(OUT + "/unl2.json", "w"), indent=1)

if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "list": print("\n".join(tasks()))
    elif a[0] == "task": [run(x) for x in a[1:]]
    else: grade()
