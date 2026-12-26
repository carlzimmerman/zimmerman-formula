"""WKS1: which ONE quantity does the shortfall of gas run with? python3 -W ignore -B wks1.py pre FOOT | power FOOT A B | powersum | word | rows
pre and power use made-up speeds only. word and rows need FROZEN_CRITERIA.md committed.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wks1_lib import *; import glob, subprocess; from scipy.stats import chi2, norm; LG = []; say = lambda s="": (print(s, flush=True), LG.append(s)); PUT = lambda n, R=None: (say(END), open(os.path.join(OUT, n + ".out"), "w").write("\n".join(LG) + "\n"), R is not None and json.dump(R, open(os.path.join(OUT, n + ".json"), "w"), default=lambda v: v.tolist()))
MAIN = ("F", "A", "C", "K"); GAP, LEAN, KSH, PRICE, TELL = .015, .07, .013 / C1.PL["share"], 2., 4.; GROUP = dict(PLACE=("length", "time", "density"), GALAXY=("speed", "mass"), PULL=("pull",)); HAL = ("lensing", "moster", "behroozi"); N = sum(SIZE); idx = lambda names: np.concatenate([np.arange(N)[COL[n]] for n in names]); sig = lambda c, n: float(norm.isf(max(chi2.sf(c, max(n, 1)), 1e-300) / 2))
def curves_fake(e, ft, n, seed=1):
    """made-up curves where the law holds, with DSP1's listed errors: slopes in every cell"""
    D = {k: v for k, v in e.D.items() if k != "V"}; rg = np.random.default_rng(seed); o = []
    for _ in range(n): f = S1.fake(D, "LAW", rg, A0[ft], ft); m = L10(10 ** f["ms"] + 10 ** f["mg"]); x = f["mg"] - f["ms"] - S1.A.mid(np.clip(m, 8.5, 11.5)); o.append(e.slopes(L10(f["V"]) - S1.law(np.maximum(f["st"] + f["gs"], 1.), f["r"], A0[ft]), m, x))
    return np.array(o)
def comps_fake(e, ft, n, seed=2):
    """made-up companions round hosts that obey the law, with CGS1's scatter, strangers and errors"""
    s, H, h = e.s, e.s.H, e.h; rg = np.random.default_rng(seed); o = []; a, d = (z[h] for z in H["dens"]); g = lambda: rg.normal(size=len(h))
    for _ in range(n): S = CL.sigma(CL.v2("law", H["ms"][h] + .0144 * a + .12 * g(), H["mg"][h] + H["eg"][h] ** 2 * d + H["eg"][h] * g(), ft=ft), e.inv, s.R, s.K) * 10 ** (.10 * g())[e.inv]; q = len(S); bg = rg.random(q) < .17; v = np.where(bg, rg.uniform(-s.W, s.W, q), rg.normal(size=q) * np.sqrt(S * S + CL.EV ** 2)); v = np.where(abs(v) < s.W, v, rg.uniform(-s.W, s.W, q)); o.append(read_comps(e, v))
    return np.array(o)
read_comps = lambda e, dv=None, w=None: (np.array([e.s.b(dv=dv, w=w, sub=k) for k in e.cells]) - C1.PL["shift"]) / C1.PL["share"]
def shared(E, ft):
    """what a common error does to the slope of the law's miss, all witnesses at once: stars heavier by 0.10, by 0.03 per dex of mass, gas by 0.06, gas pull leaning 0.025, stars leaning on gas share by LEAN"""
    a0 = A0[ft]; O = {}
    for n, f in dict(s=lambda ms, x: (.1 + 0 * x, 0 * x), sm=lambda ms, x: (.03 * (ms - 10.5), 0 * x), g=lambda ms, x: (0 * x, .06 + 0 * x), glean=lambda ms, x: (0 * x, .025 * x), lean=lambda ms, x: (-LEAN * x, 0 * x)).items():
        v = []
        for e in E:
            if isinstance(e, Widths): a, b = f(e.t["ms"], e.x); v.append(-e.slopes(.5 * L10(v2law(e.st * 10 ** a + e.gs * 10 ** b, e.r, a0) / v2law(e.b, e.r, a0))))
            elif isinstance(e, Curves): i = e.D["id"]; a, b = (z[i] for z in f(e.D["ms"], e.x)); Y = e.at(.5 * L10(v2law((e.b - e.gs) * 10 ** a + e.gs * 10 ** b, e.r, a0) / v2law(e.b, e.r, a0))); v.append(-np.array([p @ Y[k, u] for p, (k, u, X) in zip(e.L, e.P)]))
            else: a, b = f(e.ms, e.s.H["x"][e.h]); v.append(-e.slopes(e.ls(v2law((e.b - e.gs) * 10 ** a[:, None] + e.gs * 10 ** b[:, None], e.RR, a0)) - e.ls(v2law(e.b, e.RR, a0))))
        O[n] = np.concatenate(v)
    return O
def pre(ft, nc=200, nk=40):
    """expected slopes where the law holds, all errors, and what ordinary halos by star mass say, in every cell"""
    E = everyone(); a0 = A0[ft]; f, w = (json.load(open(os.path.join(C24, "WOG1_does_gas_count", n + ".json"))) for n in ("wog1_forecast", "wog1_word")); off, ch, hal = np.zeros(N), np.zeros((N, N)), np.zeros((3, N)); V = shared(E, ft); X = []
    for n, lab, e in (("F", "FASHI", E[0]), ("A", "ALFALFA", E[1])):
        q = f.get(f"{lab}|{ft}", f[f"{lab}|canonical"]); off[COL[n]] = q["e law, gas counts fully"]["beta"]; ch[COL[n], COL[n]] = np.diag(np.array(w[f"{lab}|{ft}"]["ch"]) ** 2); X.append(W.errs(e.t, ft, W.speeds(e.t, "law", ft, np.random.default_rng(9)), 2)[2])
        for j, h in enumerate(("lensing", "Moster", "Behroozi")): hal[j, COL[n]] = q["c halos by star mass, " + h]["beta"]
    own = [i for i, k in enumerate(list(W.Q.SYS) + ["e", "width", "elean"]) if k not in ("s", "sm", "g", "glean")]      # the rest of GSH1's list belongs to the widths alone, the same in both surveys
    U = np.zeros((len(own), N)); U[:, COL["F"]], U[:, COL["A"]] = X[0][own], X[1][own]
    for n, e, F in (("C", E[2], None), ("CS", E[3], None), ("K", E[4], None), ("K1", E[5], None)):
        if n[0] == "C":
            q = curves_fake(e, ft, nc); off[COL[n]] = q.mean(0); ch[COL[n], COL[n]] = np.cov(q.T); D = e.D; i = D["id"]
            for j, h in enumerate(HAL): Y = e.at(W.D.fore(dict(r=e.r, Ms=10 ** D["ms"][i], Mg=10 ** D["mg"][i], st=np.maximum(e.b - e.gs, 1.), gs=e.gs), h, a0) - .5 * L10(v2law(e.b, e.r, a0))); hal[j, COL[n]] = off[COL[n]] + np.array([p @ Y[k, u] for p, (k, u, _) in zip(e.L, e.P)])
        else:
            q = comps_fake(e, ft, nk); g = lambda m: e.slopes(C1.logsig(e.s.H, e.s.Q, m, e.s.K, ft=ft)); b0 = e.slopes(e.ls(v2law(e.b, e.RR, a0))); off[COL[n]] = g("law") - b0; ch[COL[n], COL[n]] = np.cov(q.T); say("   %s made-up law skies read %s +- %s, expected %s" % (n, np.round(q.mean(0) - b0, 3), np.round(q.std(0) / nk ** .5, 3), np.round(off[COL[n]], 3)))
            for j, h in enumerate(HAL): hal[j, COL[n]] = g(h) - b0
    ks = np.zeros(N); ks[COL["K"]] = ks[COL["K1"]] = KSH; np.savez(os.path.join(EXT, f"pre_{ft}.npz"), off=off, ch=ch, hal=hal, U=np.vstack([U, ks]), S=np.array([V[k] for k in ("s", "sm", "g", "glean")]), lean=V["lean"], counts=np.array([len(p[0]) for e in E for p in (e.P if not isinstance(e, Comps) else e.L)]))
    z = np.load(os.path.join(EXT, f"pre_{ft}.npz")); T = tot(z); say("[%s] cell: things in it | law expects | error by chance, all | halos by star mass: lensing, Moster, Behroozi" % ft)
    for n in NAMES:
        for k in range(COL[n].start, COL[n].stop): say("   %-3s %2d: %5d | %+.3f | %.3f %.3f | %s" % (n, k - COL[n].start, z["counts"][k], off[k], ch[k, k] ** .5, T[k, k] ** .5, " ".join("%+.3f" % h for h in hal[:, k])))
def tot(z, ch=None, gap=GAP, lean=1.):
    S = np.vstack([z["U"], z["S"], lean * z["lean"]]); T = (z["ch"] if ch is None else ch) + S.T @ S; g = np.zeros(N); g[COL["F"]] = g[COL["A"]] = gap ** 2; return T + np.diag(g)
class Grade:
    """chi-square of every ramp of every kind against a set of slopes, and the word"""
    def __init__(s, ft, form="extra", cells=None, names=MAIN, kinds=KINDS, **kw):
        z = s.z = np.load(os.path.join(EXT, f"pre_{ft}.npz")); s.i = idx(names) if cells is None else cells; s.T = tot(z, **kw)[np.ix_(s.i, s.i)]; s.L = np.linalg.cholesky(s.T); s.off = z["off"][s.i]; s.kinds = kinds; s.R, s.Q, s.k = [], [], []; w = lambda M: np.linalg.solve(s.L, M.T).T; s.w = w; s.n = len(s.i)
        for k in ("length",) + tuple(q for q in kinds if q != "length"):
            l = np.load(os.path.join(EXT, f"lib_{ft}_{form}_{k}.npz")); P, Q = l["P"][:, s.i], l["Q"]; c = Q[:, 0] == Q[:, 1]
            if k == "length": cw = Q[c, 0]; u = np.argsort(cw); cw = cw[u]; cp = P[c][u]; keep = (cw >= (0 if form != "wide" else -1)) & (cw <= (1 if form != "wide" else 3)); cw, cp = cw[keep], cp[keep]; f = np.linspace(cw[0], cw[-1], 101); s.R.append(w(np.array([np.interp(f, cw, cp[:, j]) for j in range(s.n)]).T)); s.Q.append(np.c_[f, f]); s.k += ["constant"] * 101
            if k in kinds: s.R.append(w(P[~c])); s.Q.append(Q[~c]); s.k += [k] * (~c).sum()
        s.R, s.Q, s.k = np.vstack(s.R), np.vstack(s.Q), np.array(s.k); s.h = w(z["hal"][:, s.i] - s.off); s.g = [np.flatnonzero(s.k == k) for k in ("constant",) + tuple(kinds)]; s.sq = (s.R ** 2).sum(1)
    def chi(s, y):
        """best chi-square and ramp of each: constant (1 free number), kinds (2 free), halos (none)"""
        v = s.w(np.atleast_2d(y - s.off)); C = (v ** 2).sum(1)[:, None] - 2 * v @ s.R.T + s.sq[None]; j = np.array([g[C[:, g].argmin(1)] for g in s.g]).T; return np.take_along_axis(C, j, 1), j, ((v[:, None] - s.h[None]) ** 2).sum(2)
    def word(s, c):
        """which groups of scales are left, on chi-squares priced 2 for each free number"""
        p = c + PRICE * np.r_[1, np.full(len(c) - 1, 2)]; b = int(p.argmin())
        if sig(c[b], s.n - (1 if b == 0 else 2)) > 3: return "NO SINGLE SCALE MAKES THIS RUN"
        if p[0] - p[1:].min() < TELL: return "NO SCALE CALLED FOR"
        g = {n: min(p[1 + s.kinds.index(k)] for k in v) for n, v in GROUP.items()}; m = min(g.values()); left = [n for n in g if g[n] - m < TELL]; return "CANNOT TELL" if len(left) == 3 else "IT RUNS WITH THE " + left[0] if len(left) == 1 else "LEFT: " + " OR ".join(left)
def power(ft, a, b, n=200):
    """planted skies: each kind at a full step in the middle, at a gentle ramp; constants; halos"""
    G_ = Grade(ft); rg = np.random.default_rng(77); R = {}; Tr = [("law, gas counts fully", 0 * G_.off), ("constant 0.2", G_.L @ G_.R[G_.g[0][20]]), ("constant 0.5", G_.L @ G_.R[G_.g[0][50]])] + [("halos " + h, G_.L @ G_.h[j]) for j, h in enumerate(HAL)]
    for k in KINDS:
        g = G_.g[1 + KINDS.index(k)]
        for lab, q in (("up", (0, 1)), ("down", (1, 0)), ("sharp up", (-3, 4)), ("sharp down", (4, -3))): j = g[(G_.Q[g] == q).all(1)]; Tr.append((k + " " + lab, G_.L @ G_.R[j[0]]))
    for lab, t in Tr[a:b]:
        y = G_.off + t + rg.normal(size=(n, G_.n)) @ G_.L.T; c, _, h = G_.chi(y); o = {}
        for q in c: u = G_.word(q); o[u] = o.get(u, 0) + 1
        k = lab.split()[0]; mine = [n for n, v in GROUP.items() if k in v]; R[lab] = dict(words=o, right=sum(v for u, v in o.items() if mine and u == "IT RUNS WITH THE " + mine[0]) / n, lost=sum(v for u, v in o.items() if mine and (u.startswith("IT RUNS") or u.startswith("LEFT")) and mine[0] not in u) / n, n=n)
    json.dump(R, open(os.path.join(EXT, f"power_{ft}_{a}.json"), "w"))
def planted(ft="canonical", n=24):
    """whole made-up speeds, not slopes: gas counts fully near the centre and one tenth far out (WOG1's form); do the slopes come out where the library says?"""
    E = everyone(); a0 = A0[ft]; l = np.load(os.path.join(EXT, f"lib_{ft}_whole_length.npz")); lo, hi = l["span"]; wf = lambda r: np.clip(1.4 - 1.6 * (L10(r) - lo) / (hi - lo), .1, 1.); f = lambda B, r, M: wf(r); z = np.load(os.path.join(EXT, f"pre_{ft}.npz")); ok = True; rg = np.random.default_rng(3)
    for name, e in zip(NAMES, E):
        want = z["off"][COL[name]] + e.pred(f, a0, "whole"); o = []
        for q in range(n):
            if isinstance(e, Widths): v = W.speeds(e.t, "law", ft, rg, w=wf(e.r)); y = v - W.fore(e.t, a0); o.append([W.beta(e.t, y, k) for k in e.K])
            elif isinstance(e, Curves): w = wf(e.r); D = {**{k: v for k, v in e.D.items() if k != "V"}, "st": e.b - e.gs, "gs": w * e.gs}; g = S1.fake(D, "LAW", rg, a0, ft); g["gs"] = g["gs"] / w; m = L10(10 ** g["ms"] + 10 ** g["mg"]); x = g["mg"] - g["ms"] - S1.A.mid(np.clip(m, 8.5, 11.5)); o.append(e.slopes(L10(g["V"]) - S1.law(np.maximum(g["st"] + g["gs"], 1.), g["r"], a0), m, x))
            else: S = 10 ** e.ls(heavy(e.b, e.gs, wf(e.RR), e.RR, a0, "whole")); u = len(S); bg = rg.random(u) < .17; v = np.where(bg, rg.uniform(-e.s.W, e.s.W, u), rg.normal(size=u) * np.sqrt(S * S + CL.EV ** 2)); v = np.where(abs(v) < e.s.W, v, rg.uniform(-e.s.W, e.s.W, u)); o.append([e.s.b(dv=v, sub=k) for k in e.cells])
        o = np.array(o); d = o.mean(0) - want; er = np.hypot(o.std(0) / n ** .5, .010); good = (abs(d) < 3 * er).all(); ok &= good; say("   %-3s read less wanted %s, wanted %s: %s" % (name, " ".join("%+.3f" % v for v in d), " ".join("%+.3f" % v for v in want), good))
    say("ALL PASSED" if ok else "A CHECK FAILED"); return dict(ok=bool(ok))
def read(ft, n=60):
    """the real slopes in every cell and their errors from redraws of whole discs"""
    E = everyone(); a0 = A0[ft]; w = json.load(open(os.path.join(C24, "WOG1_does_gas_count", "wog1_word.json"))); y, e = np.zeros(N), np.zeros(N); rg = np.random.default_rng(4)
    for nm, lab in (("F", "FASHI"), ("A", "ALFALFA")): y[COL[nm]], e[COL[nm]] = w[f"{lab}|{ft}"]["b"], w[f"{lab}|{ft}"]["ch"]
    for nm, c in zip(NAMES[2:], E[2:]):
        if isinstance(c, Curves): Y = L10(np.maximum(c.D["V"], 1.)) - S1.law(c.b, c.r, a0); f = lambda b=None: c.slopes(Y, w=b); k = len(c.m); g = np.arange(k)
        else: f = lambda b=None: read_comps(c, w=b); k = len(c.h); g = c.inv
        y[COL[nm]] = f(); e[COL[nm]] = np.std([f(np.bincount(rg.integers(0, k, k), minlength=k)[g] + 1e-9) for _ in range(n)], 0)
    np.savez(os.path.join(OUT if OUT != HERE else EXT, f"read_{ft}.npz"), y=y, e=e); return y, e
def errs(z, e):
    """chance table: the larger of made-up skies and redraws in each cell, tied together as in the made-up skies"""
    c = z["ch"]; d = np.diag(c) ** .5; f = np.maximum(e, d) / d; return c * np.outer(f, f)
ALL = np.arange(N); NO = lambda *b: np.setdiff1d(idx(MAIN), np.concatenate(b))
ROWS = [("FASHI widths alone", dict(names=("F", "C", "K"))), ("ALFALFA widths alone", dict(names=("A", "C", "K"))), ("surveys taken as agreeing", dict(gap=0.)), ("survey gap twice as large", dict(gap=.03)), ("no measured curves", dict(names=("F", "A", "K"))), ("no companions", dict(names=("F", "A", "C"))), ("no line widths", dict(names=("C", "K"))), ("weight on all the gas's pull", dict(form="whole")), ("weight from -1 to 3", dict(form="wide")), ("discs below 10^9 out", dict(cells=NO(ALL[COL["F"]][:1], ALL[COL["A"]][:1], ALL[COL["C"]][:5]))), ("heaviest widths out", dict(cells=NO(ALL[COL["F"]][5:], ALL[COL["A"]][5:]))), ("companions of the loneliest hosts", dict(names=("F", "A", "C", "K1"))), ("SPARC's curves alone", dict(names=("F", "A", "CS", "K"))), ("inner two places out", dict(cells=NO(ALL[COL["C"]][[0, 1, 5, 6, 10, 11, 15, 16]]))), ("star masses may lean twice as much", dict(lean=2.)), ("all stars 0.2 dex heavier", dict(shift=2.))]
def show(lab, g, c, j, h, w): p = c + PRICE * np.r_[1, np.full(len(c) - 1, 2)]; say("   %-36s %2d cells | " % (lab, g.n) + ", ".join("%s %.1f (%.1f)" % (k, v, sig(v, g.n - (1 if q == 0 else 2))) for q, (k, v) in enumerate(zip(("constant",) + tuple(g.kinds), c))) + " | halos " + " ".join("%.1f (%.1f)" % (v, sig(v, g.n)) for v in h) + " -> " + w)
def judge(ft, lab, y, e, **kw):
    kw = dict(kw); sh = kw.pop("shift", 0.); z = np.load(os.path.join(EXT, f"pre_{ft}.npz")); g = Grade(ft, ch=errs(z, e), **kw); v = (y + sh * z["S"][0])[g.i]; c, j, h = (q[0] for q in g.chi(v)); w = g.word(c); show(lab, g, c, j, h, w); return g, c, j, h, w
def committed(): q = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip(); return bool(q("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md")) and not q("status", "--porcelain", "--", "FROZEN_CRITERIA.md", "wks1.py", "wks1_lib.py")
if __name__ == "__main__" and ARGV[1] == "checks": PUT("wks1_checks", planted())
if __name__ == "__main__" and ARGV[1] == "word":
    assert committed() and json.load(open(os.path.join(HERE, "wks1_checks.json")))["ok"]; R = {}
    for ft in A0:
        y, e = read(ft); say("[%s] chi-square (errors off) of the best constant weight, the best ramp of each kind, and halos by star mass (lensing, Moster, Behroozi)" % ft); g, c, j, h, w = judge(ft, "MAIN", y, e); say("   best: " + "; ".join("%s w %.2f -> %.2f" % (k, *g.Q[q]) for k, q in zip(("constant",) + KINDS, j))); b = g.L @ g.R[j[1 + int(c[1:].argmin())]] + g.off
        for q, i in enumerate(g.i): say("      %-2s %2d: seen %+.3f +- %.3f | law %+.3f, best constant %+.3f, best ramp %+.3f | halos %s" % (*[(n, i - COL[n].start) for n in NAMES if COL[n].start <= i < COL[n].stop][0], y[i], g.T[q, q] ** .5, g.off[q], (g.L @ g.R[j[0]] + g.off)[q], b[q], " ".join("%+.3f" % v for v in g.z["hal"][:, i])))
        R[ft] = dict(word=w, chi=c, halos=h, y=y, e=e, best=[g.Q[q] for q in j])
    PUT("wks1_word", R)
if __name__ == "__main__" and ARGV[1] == "rows":
    assert committed(); B = json.load(open(os.path.join(OUT, "wks1_word.json"))); R = {}
    y, e = (np.array(B["canonical"][k]) for k in ("y", "e")); bad = [lab for lab, kw in ROWS if R.setdefault(lab, judge("canonical", lab, y, e, **kw)[4]) != B["canonical"]["word"]]; say("counted rows that change the word: %d of %d %s -> %s" % (len(bad), len(ROWS), bad, "FRAGILE" if bad else "FIRM"))
    say("shown, no vote: lines r ~ M^q, best chi-square with 2 free numbers"); q = [("q-1", -1), ("q-0.5", -.5), ("q-0.25", -.25), ("length", 0), ("q0.15", .15), ("q0.25", .25), ("density", 1 / 3), ("q0.4", .4), ("pull", .5), ("q0.7", .7), ("q1", 1), ("q2", 2), ("qinf", 99)]; g = Grade("canonical", ch=errs(np.load(os.path.join(EXT, "pre_canonical.npz")), e), kinds=tuple(k for k, _ in q)); c = g.chi(y[g.i])[0][0]; say("   constant %.1f; " % c[0] + ", ".join("q %s: %.1f" % ("inf" if v == 99 else "%.2f" % v, x) for (_, v), x in zip(q, c[1:]))); PUT("wks1_rows", R)
if __name__ == "__main__" and ARGV[1] == "pre": pre(ARGV[2]); PUT("wks1_pre_" + ARGV[2])
if __name__ == "__main__" and ARGV[1] == "power": power(ARGV[2], int(ARGV[3]), int(ARGV[4]))
if __name__ == "__main__" and ARGV[1] == "powersum":
    for ft in A0:
        R = {}; [R.update(json.load(open(f))) for f in sorted(glob.glob(os.path.join(EXT, f"power_{ft}_*.json")), key=lambda f: int(f.split("_")[-1][:-5]))]; say("[%s] planted | its group named | its group wrongly dropped | words" % ft)
        for k, r in R.items(): say("   %-24s | %3.0f%% | %3.0f%% | %s" % (k, 100 * r["right"], 100 * r["lost"], "; ".join("%s %d%%" % (u, round(100 * v / r["n"])) for u, v in sorted(r["words"].items(), key=lambda a: -a[1])[:4])))
    PUT("wks1_power")
