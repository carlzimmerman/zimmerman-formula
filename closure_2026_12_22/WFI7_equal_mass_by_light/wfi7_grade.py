"""WFI7 step 4: how hard do lone galaxies of equal star mass bend light, against simulated halos chosen alike and against the law on plain stars. python3 -W ignore -B wfi7_grade.py <kids|new> <forecast|checks|mutate|real> [area] -> wfi7_<sky>_<mode>.out, .json
forecast and checks read counts, weights, the cross shear and planted signals only; real reads the tangential shear. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing."""
from wfi7_lib import *; import json; from scipy.stats import chi2; NP, NRD = 20, 60; LB = .05; NBT = 400; LAWN = (1.15, 2.); KAP = 1.; SYS_CAL = .03; ROOMS = 3
class Sim:
    """mean signal of simulated lone hosts, weighted to a given histogram of star mass"""
    def __init__(s, area="2720", strict=False):
        F = np.load(os.path.join(STORE, f"sim_{area}.npz")); s.C = []
        for i in range(NC):
            D = {}
            for k in (("mult", "strict") if strict else ("mult",)) + ("lm", "sat", "M", "ss", "xyz"): D[k] = np.concatenate([F[f"{i}{a}_{k}"] for a in range(3)]).astype(float)
            for k in "BN": D[k] = np.concatenate([F[f"{i}{a}_{k}"] for a in range(3)], 1).astype(float)
            if strict: D["mult"] = D["strict"]
            D["b"] = np.clip(((D["lm"] - EB[i]) / LB + 1e-6).astype(int), 0, 39); D["room"] = (np.clip((D["xyz"] / (250. / ROOMS)).astype(int), 0, ROOMS - 1) @ np.array([ROOMS ** 2, ROOMS, 1])).astype(int); s.C.append(D)
        s.L = {f: lawtab(f) for f in FT}
    def weights(s, i, lm, w, on=None):
        """simulated hosts of class i weighted to the star masses lm (weights w) of the sky's lenses"""
        D = s.C[i]; hs = np.bincount(np.clip(((lm - EB[i]) / LB + 1e-6).astype(int), 0, 39), w, 40); m = D["mult"] * (1. if on is None else on); hm = np.bincount(D["b"], m, 40); return m * np.where(hm > 0, hs / np.maximum(hm, 1e-9), 0.)[D["b"]]
    def halo(s, i, v, kern="B", kap=KAP, part=None):
        y = s.C[i][kern]; a = [(v[:, None] * x).sum(0) / v.sum() for x in y]; return ring(a[0] + a[1] + kap * a[2] if part is None else a[0] if part == "own" else a[1] + kap * a[2])
    def law(s, i, lm, w, v, foot, N, around=True):
        """the law on N star masses of each lens; around: with the simulated matter of the surroundings added"""
        j = np.clip((lm + np.log10(N) - LG[0]) / .05, 0, len(LG) - 1.001); a = j.astype(int); f = (j - a)[:, None]; t = (1 - f) * s.L[foot][a] + f * s.L[foot][a + 1]; return ring((w[:, None] * t).sum(0) / w.sum()) + (s.halo(i, v, part="around") if around else 0.)
class Sky:
    def __init__(s, nm, tag="2"):
        Z, F = np.load(os.path.join(STORE, f"lens_{nm}.npz")), np.load(os.path.join(STORE, f"sums_{nm}.npz")); s.__dict__.update({k: Z[k] for k in Z.files}); s.pt = F["pt"]; s.O, s.Rh = F["O" + tag], F["R" + tag]; s.R = s.Rh.sum(0); s.nm = nm; s.n = len(s.z); V = np.load(os.path.join(EXT, "lvm1", "light.npz")) if nm == "kids" else np.load(os.path.join(STORE, "cal_new.npz")); s.c = np.interp(s.z, V["GR"], V["cal" if tag == "2" else "cal3"]); s.W = s.O[:, 2, :IN].sum(1)
    def y(s, k, n, comp=0, src=None, boost=False, sub=True):
        """excess surface density per ring; k: lenses, n: [redraw, lens] multiplicities; divided by the lenses' own weights (WGH1, amendment A1), random points taken off"""
        O = s.O if src is None else src; W = n @ s.O[k, 2]; b = n @ (O[k, comp] * s.c[k, None]); r, Wr = n @ (s.R[k, comp] * s.c[k, None]), n @ s.R[k, 2]; return b / (Wr / NRD if boost else W) - (r / Wr if sub else 0.)
    def var(s, k, n=None): x = s.O[k, 1] * s.c[k, None]; q = np.ones(len(k)) if n is None else n; return ((q[:, None] * x) ** 2).sum(0) / (q @ s.O[k, 2]) ** 2
def redraws(s, k, seed):
    """rows: all; without each patch; bootstrap over lenses"""
    g = np.random.default_rng(seed); n = len(k); B = np.array([np.bincount(g.integers(0, n, n), minlength=n) for _ in range(NBT)], float); J = np.array([(s.pt[k] != p).astype(float) for p in range(NP)]); return np.concatenate([np.ones((1, n)), J, B])
def spread(a):
    """value, the larger of jackknife and bootstrap error; a: rows as redraws() gives them"""
    j, b = a[1:NP + 1], a[NP + 1:]; return a[0], max(math.sqrt((NP - 1) / NP * ((j - j.mean()) ** 2).sum()), float(np.std(b)))
class Run:
    """amplitudes per class and colour for one set of choices"""
    def __init__(s, sky, sim, comp=0, rings=slice(0, IN), cut=None, wt=None, kern="B", kap=KAP, src=None, boost=False, sub=True, lens=None):
        s.sky, s.sim, s.rg = sky, sim, rings; s.c = {}; w0 = np.ones(sky.n) if wt is None else wt; cut = np.ones(sky.n, bool) if cut is None else cut; s.kern, s.kap = kern, kap; s.sel = dict(cut=cut, w=w0, comp=comp, src=src, boost=boost, sub=sub)
        for i in range(NC):
            for col in ("all", "red", "blue"):
                k = np.flatnonzero((sky.kl == i) & cut & (True if col == "all" else sky.red == (col == "red")))
                if len(k) < 30: continue
                n = redraws(sky, k, 100 * i + ("all", "red", "blue").index(col)) * w0[k]; Y = sky.y(k, n, comp, src, boost, sub); v = sky.var(k, w0[k]); W = sky.W[k] * w0[k]; sv = sim.weights(i, sky.lm[k], W); T = sim.halo(i, sv, kern, kap); w = np.zeros(NR); w[rings] = 1 / v[rings]; a = (Y * w * T).sum(1) / (w * T * T).sum(); s.c[i, col] = dict(k=k, Y=Y[0], v=v, T=T, w=w, A=a, W=W, sv=sv, n=len(k), sig=float((w * T * T).sum() ** -.5))
    def f(s, col="all"):
        """plain mean of the three classes: rows as redraws() gives them"""
        return np.mean([s.c[i, col]["A"] for i in range(NC)], 0)
    def flaw(s, foot, N, around=True):
        g, o = [], []
        for i in range(NC):
            x = s.c[i, "all"]; T = s.sim.law(i, s.sky.lm[x["k"]], x["W"], x["sv"], foot, N, around); o.append((x["w"] * x["T"] * T).sum() / (x["w"] * x["T"] ** 2).sum()); g.append(x["sig"] ** -2)
        return float(np.mean(o)), np.array(o)
    def trend(s, col="all"):
        """slope of the amplitude with mean log star mass"""
        q = [(s.c[i, col], s.sky.lm[s.c[i, col]["k"]]) for i in range(NC)]; x = np.array([np.average(l, weights=a["W"]) for a, l in q]); g = np.array([a["sig"] ** -2 for a, _ in q]); xm = (g * x).sum() / g.sum(); return sum(gg * (xx - xm) * a["A"] for gg, xx, (a, _) in zip(g, x, q)) / (g * (x - xm) ** 2).sum()
    def ratio(s):
        """blue over red at equal star mass, joined over the classes by least squares, both amplitudes against the same colour-blind halos"""
        b, r = (np.array([s.c[i, c]["A"] for i in range(NC)]) for c in ("blue", "red")); eb, er = (np.array([s.c[i, c]["sig"] for i in range(NC)]) for c in ("blue", "red")); R = np.full(b.shape[1], .8)
        for _ in range(60): u = 1 / (eb[:, None] ** 2 + R ** 2 * er[:, None] ** 2); t = (r * er[:, None] ** -2 + R * b * eb[:, None] ** -2) / (er[:, None] ** -2 + R ** 2 * eb[:, None] ** -2); R = (b * t * eb[:, None] ** -2).sum(0) / (t * t * eb[:, None] ** -2).sum(0)
        return R, b / r
def colours(sim, sky, m, seed, cut=None):
    """simulated hosts made blue by the sky's share in bins of 0.1 dex; blue = light halo at equal star mass, strength m; satellites at random. Returns T(blue) / T(red) per class and halo mass blue over red in dex, centrals"""
    o, d = [], []
    for i in range(NC):
        D = sim.C[i]; g = np.random.default_rng(seed + i); x, y = D["lm"] - 11, np.log10(D["M"]); c = D["sat"] == 0; r = y - np.polyval(np.polyfit(x[c], y[c], 1), x); r = np.where(c, r / r[c].std(), g.standard_normal(len(x))); L = -m * r + math.sqrt(max(1 - m * m, 0)) * g.standard_normal(len(x)); k = sky.kl == i; q = np.clip(((sky.lm - EB[i]) / .1 + 1e-6).astype(int), 0, 9); h = np.clip(((D["lm"] - EB[i]) / .1 + 1e-6).astype(int), 0, 9); B = np.zeros(len(x), bool)
        for t in range(10):
            a = h == t; sh = np.mean(~sky.red[k & (q == t)]) if (k & (q == t)).any() else 0.
            if a.any() and sh > 0: B[a] = L[a] > np.quantile(L[a], 1 - sh)
        w = 1 / sky.var(np.flatnonzero(k)); w[IN:] = 0; T = []; ref = sim.halo(i, sim.weights(i, sky.lm[k], sky.W[k]))
        for col in (True, False): kk = k & (sky.red != col); v = sim.weights(i, sky.lm[kk], sky.W[kk], (B == col).astype(float)); T.append(((w * ref * sim.halo(i, v)).sum()) / (w * ref * sim.halo(i, sim.weights(i, sky.lm[kk], sky.W[kk]))).sum()); d.append(np.log10(np.average(D["M"][c], weights=v[c])))
        o.append(T[0] / T[1])
    return np.array(o), np.array(d[::2]) - np.array(d[1::2])
def table(r):
    """the law's three amplitudes for every N of NG, per footing: [footing][N, class]"""
    return {ft: np.array([r.flaw(ft, N)[1] for N in NG]) for ft in FT}
def systematic(sky, sim, f0, sims=(), **kw):
    """3 per cent for the shear calibration, half the range over the ways to draw a halo, half the difference of the two areas"""
    v = [Run(sky, sim, kern=k, kap=p, **kw).f()[0] for k in "BN" for p in (1., 9.)]; u = [Run(sky, x, **kw).f()[0] for x in sims]; return math.sqrt(((max(v) - min(v)) / 2) ** 2 + (SYS_CAL * f0) ** 2 + ((max(u) - min(u)) / 2 if u else 0.) ** 2), v, u
NG = np.linspace(1.15, 2, 18)
def cov3(sg): return np.diag(np.asarray(sg) ** 2 + .05 ** 2) + .04 ** 2
def judge(a, sg, lw, f=None):
    """a: three amplitudes, sg: their own errors, lw: the law's three amplitudes for the N of NG. -> word, chi-square against halos and against the law, best N"""
    Ci = np.linalg.inv(cov3(sg)); h = float((a - 1) @ Ci @ (a - 1)); c = np.array([(a - l) @ Ci @ (a - l) for l in lw]); k = c.argmin(); l = float(c[k]); ph, pl = chi2.sf(h, 3), chi2.sf(l, 3); f = a.mean() if f is None else f
    w = "LIGHT SAYS ORDINARY HALOS" if l - h >= 9 and ph > .01 and .85 <= f <= 1.15 else "LIGHT SAYS THE LAW ON PLAIN STARS" if h - l >= 9 and pl > .01 else "NEITHER" if ph < .01 and pl < .01 else "CANNOT TELL"; return w, h, l, float(NG[k])
def cword(R, e): return "BLUE PULLS LESS IN LIGHT TOO" if R + 3 * e < 1 else "NO DIFFERENCE" if R + 2 * e >= 1 and R - 2 * e > .70 else "CANNOT TELL"
if __name__ == "__main__":
    nm, mode = sys.argv[1:3]; OUT, J = [], {}; np.seterr(all="ignore"); fm = lambda x, d=1: " ".join(f"{v:.{d}f}" for v in np.atleast_1d(x)); NAMES = ("light", "middle", "heavy")
    def P_(t=""): print(t, flush=True); OUT.append(t)
    sky, sim = Sky(nm), Sim()
    if mode == "forecast":
        r = Run(sky, sim, comp=1); P_(f"{nm}, area 2720. Forecast from the simulation, the source weights and the cross shear; no tangential shear is read. Rings (kpc) {ED.astype(int).tolist()}, the first {IN} count")
        for i in range(NC):
            x = r.c[i, "all"]; P_(f"class {i} ({EB[i]} to {EB[i + 1]}): {x['n']:,} lenses, simulated hosts {len(sim.C[i]['lm']):,}; simulated signal {fm(x['T'])}; of it other halos {fm(sim.halo(i, x['sv'], part='around'))}; noise {fm(np.sqrt(x['v']))} Msun/pc^2"); alt = {f"{k}{int(p)}": sim.halo(i, x["sv"], k, p) for k in "BN" for p in (1., 9.)}; P_("   amplitude of the other recipes against the main one: " + ", ".join(f"{k} {(x['w'] * x['T'] * v).sum() / (x['w'] * x['T'] ** 2).sum():.3f}" for k, v in alt.items()) + f"; noise on the amplitude: all {x['sig']:.3f}, red {r.c[i, 'red']['sig']:.3f}, blue {r.c[i, 'blue']['sig']:.3f}")
            D = sim.C[i]; full = (x["w"] * x["T"]); val = lambda on: (full * sim.halo(i, x["sv"] * on)).sum() / (full * x["T"]).sum(); jk = np.array([val(D["room"] != t) for t in range(ROOMS ** 3)]); P_(f"   the box's own scatter (27 rooms left out in turn): {math.sqrt(26 / 27 * ((jk - jk.mean()) ** 2).sum()):.3f}; mean halo mass of its lone hosts {np.log10(np.average(D['M'], weights=x['sv'])):.2f}")
        s0 = np.array([r.c[i, "all"]["sig"] for i in range(NC)]); e = (s0 ** -2).sum() ** -.5; sy = systematic(sky, sim, 1., comp=1)[0]; ex = [spread(r.c[i, "all"]["A"]) for i in range(NC)]; fx = spread(r.f()); P_(f"noise on f: {e:.3f} from the cross shear by ring; jackknife or bootstrap of the cross-shear amplitude {fx[1]:.3f}")
        for ft in FT:
            l = {(N, a): r.flaw(ft, N, a) for N in LAWN for a in (True, False)}; P_(f"[{ft}] the law would read f = " + "; ".join(f"{l[N, True][0]:.2f} on {N} star masses ({fm(l[N, True][1], 2)} by class; {l[N, False][0]:.2f} without surroundings)" for N in LAWN))
        sb, sr = (np.array([r.c[i, c]["sig"] for i in range(NC)]) for c in ("blue", "red")); g = np.random.default_rng(4); infl = fx[1] / e if fx[1] > e else 1.
        for R in (1., .7, .6, .5):
            z = np.array([(lambda b, a, eb, er: ((lambda q: q[np.argmin([(((b - x * a) ** 2) / (eb ** 2 + x * x * er ** 2)).sum() for x in q])])(np.linspace(.01, 2, 400))))(R + infl * g.normal(0, sb), 1 + infl * g.normal(0, sr), sb, sr) for _ in range(1500)]); eR = z.std(); w = [cword(x, eR) for x in z]; P_(f"colours, truth blue over red {R}: error {eR:.3f}; " + ", ".join(f"{k} {np.mean([y == k for y in w]):.2f}" for k in ("BLUE PULLS LESS IN LIGHT TOO", "NO DIFFERENCE", "CANNOT TELL")))
        xx = np.array([np.average(sky.lm[r.c[i, "all"]["k"]], weights=r.c[i, "all"]["W"]) for i in range(NC)]); gg = s0 ** -2.; P_(f"trend with star mass, noise on the slope per dex: {((gg * (xx - (gg * xx).sum() / gg.sum()) ** 2).sum()) ** -.5:.3f}")
        for m in (0., .2, .4, .6, .8): t = np.mean([np.array(colours(sim, sky, m, 1000 * q)) for q in range(3)], 0); u = 1 / sb ** 2; P_(f"simulated colours, link {m:.1f} (blue = light halo at equal star mass): light of blue over red by class {fm(t[0], 2)}, mean {(u * t[0]).sum() / u.sum():.2f}; halo mass blue over red {fm(t[1], 2)} dex, mean {(u * t[1]).sum() / u.sum():+.2f}")
    if mode in ("checks", "mutate"):
        r = Run(sky, sim, comp=1); LT = table(r); sg = [spread(r.c[i, "all"]["A"])[1] for i in range(NC)]; bad = 0
        def ck(ok, s):
            global bad; bad += not ok; P_(("PASS " if ok else "FAIL ") + s)
    if mode == "checks":
        P = np.load(os.path.join(STORE, f"plant_{nm}.npz"))["P"]; a = [((x["w"] * x["T"] * (P[x["k"]].sum(0) / sky.O[x["k"], 2].sum(0))).sum() / (x["w"] * x["T"] ** 2).sum()) for x in (r.c[i, "all"] for i in range(NC))]; ck(max(abs(x - 1) for x in a) < .02, f"(a) the simulated signal planted source by source comes back as {fm(a, 4)} in the three classes")
        fx = spread(r.f()); X = np.concatenate([r.c[i, "all"]["Y"] / np.sqrt(r.c[i, "all"]["v"]) for i in range(NC)]); x2 = float((X ** 2).sum()); ck(abs(fx[0]) < 3 * fx[1] and chi2.sf(x2, len(X)) > .01, f"(b) cross shear: f_x {fx[0]:+.3f} +- {fx[1]:.3f}; by class {fm([r.c[i, 'all']['A'][0] for i in range(NC)], 3)}; chi-square {x2:.1f} for {len(X)}, p {chi2.sf(x2, len(X)):.2f}; red {r.f('red')[0]:+.3f} +- {spread(r.f('red'))[1]:.3f}, blue {r.f('blue')[0]:+.3f} +- {spread(r.f('blue'))[1]:.3f}")
        w = 0; T_ = []
        for i in range(NC):
            k = r.c[i, "all"]["k"]; n = redraws(sky, k, 900 + i); o = NRD * (n @ sky.O[k, 2]) / (n @ sky.R[k, 2]); e = o[NP + 1:].std(0); w = max(w, ((o[0] - 1) / e).max()); T_.append(f"{NAMES[i]} {fm(o[0], 2)}")
        ck(w < 3, f"(d) sources round lenses over round random points, highest excess {w:.1f} errors: " + " | ".join(T_))
        RN = Run(sky, sim, comp=1, sub=False); P_("cross shear round the random points alone, Msun/pc^2, by class: " + " | ".join(fm((sky.R[x["k"], 1]).sum(0) / sky.R[x["k"], 2].sum(0), 2) for x in (r.c[i, "all"] for i in range(NC))))
        g = np.random.default_rng(5); fresh = Run(sky, sim, comp=1, cut=sky.fresh) if nm == "kids" else None
        for lab, q in (("all lenses", r), ("fresh sky", fresh), ("read by no lane", Run(sky, sim, comp=1, cut=sky.unread) if nm == "kids" else None)):
            if q is None: continue
            s_ = np.array([spread(q.c[i, "all"]["A"])[1] for i in range(NC)]); L_ = table(q); LC = np.linalg.cholesky(cov3(s_))
            for ft in FT:
                for tn, tr in (("halos", np.ones(3)), ("halos at 0.88", np.full(3, .88)), ("the law on 2", L_[ft][-1])): ws = [judge(tr + LC @ g.standard_normal(3), s_, L_[ft])[0] for _ in range(1500)]; P_(f"power, {lab} [{ft}], own errors {fm(s_, 3)}, truth {tn}: " + ", ".join(f"{k} {np.mean([y == k for y in ws]):.2f}" for k in ("LIGHT SAYS ORDINARY HALOS", "LIGHT SAYS THE LAW ON PLAIN STARS", "NEITHER", "CANNOT TELL")))
        P_("ALL PASS" if not bad else f"{bad} FAIL")
    if mode == "mutate":        # random points in place of the lenses: one half of them against the other
        s2 = Sky(nm); s2.O, s2.R = s2.Rh[0].copy(), s2.Rh[1] * 2; q = Run(s2, sim, comp=0); f = spread(q.f()); sg = [spread(q.c[i, "all"]["A"])[1] for i in range(NC)]; W_ = [judge(np.array([q.c[i, "all"]["A"][0] for i in range(NC)]), sg, LT[ft])[0] for ft in FT]; ck(abs(f[0]) < 3 * f[1] and all(x != "LIGHT SAYS ORDINARY HALOS" for x in W_), f"(c) random points in place of the lenses: f {f[0]:+.3f} +- {f[1]:.3f}; words {W_[0]} / {W_[1]}: the check that must not read halos")
        P_("tangential shear round the random points alone, Msun/pc^2, by class: " + " | ".join(fm((sky.R[x["k"], 0]).sum(0) / sky.R[x["k"], 2].sum(0), 2) for x in (r.c[i, "all"] for i in range(NC)))); P_("ALL PASS" if not bad else f"{bad} FAIL")
    if mode == "real":
        rd = lambda x: open(os.path.join(HERE, f"wfi7_{nm}_{x}.out")).read(); assert "ALL PASS" in rd("mutate") and ("ALL PASS" in rd("checks") if nm == "kids" else "FAIL (d)" in rd("checks") and "1 FAIL" in rd("checks") and "ALL PASS" in rd("extra"))        # addendum A2: on the new sky check (d) failed and is repaired
        S26, S30 = Sim("2600"), Sim("3000"); r = Run(sky, sim); LT = table(r)
        def grade(q, lt=None, lab=""):
            lt = table(q) if lt is None else lt; a = np.array([spread(q.c[i, "all"]["A"]) for i in range(NC)]); w = {ft: judge(a[:, 0], a[:, 1], lt[ft]) for ft in FT}; f = spread(q.f()); R_ = spread(q.ratio()[0]); t = spread(q.trend()); return dict(a=a.tolist(), f=f, R=R_, trend=t, word={ft: w[ft] for ft in FT}, cword=cword(*R_), n=int(sum(q.c[i, "all"]["n"] for i in range(NC))))
        def line(lab, g): P_(f"{lab:44s} {g['n']:6d}: a {' '.join(f'{x:.2f}+-{e:.2f}' for x, e in g['a'])}; f {g['f'][0]:.3f} +- {g['f'][1]:.3f}; R {g['R'][0]:.2f} +- {g['R'][1]:.2f}; trend {g['trend'][0]:+.2f} +- {g['trend'][1]:.2f}; " + " / ".join(f"{g['word'][ft][0]} ({g['word'][ft][1]:.1f}, {g['word'][ft][2]:.1f})" for ft in FT) + f"; {g['cword']}")
        M = grade(r, LT); sy, v, u = systematic(sky, sim, M["f"][0], (S26, S30)); nzs = 0. if nm == "kids" else abs(Run(Sky(nm, "b"), sim).f()[0] - M["f"][0]) / 2; xs = 0. if nm == "kids" else abs(Run(Sky(nm, "n"), sim).f()[0] - M["f"][0]) / 2; sy = math.hypot(sy, nzs, xs); M["syst"] = sy; J["all"] = M; P_(f"{nm}. a: signal over simulated signal in the light, middle and heavy class; in brackets chi-square against halos and against the law, for 3"); line("ALL LENSES", M)
        P_(f"f_light {M['f'][0]:.3f} +- {M['f'][1]:.3f} (own) +- {sy:.3f} (calibration, recipes {fm(v, 3)}, areas 2600 / 3000 {fm(u, 3)}, shape of the source redshifts {nzs:.3f}{'' if nm == 'kids' else f', extra sources {xs:.3f}'}) = {math.hypot(M['f'][1], sy):.3f}"); P_(f"R by class {fm([x[0] for x in r.ratio()[1]], 2)} +- {fm([spread(x)[1] for x in r.ratio()[1]], 2)}; f red {r.f('red')[0]:.3f} +- {spread(r.f('red'))[1]:.3f}, f blue {r.f('blue')[0]:.3f} +- {spread(r.f('blue'))[1]:.3f}; a red " + " ".join(f"{spread(r.c[i, 'red']['A'])[0]:.2f}+-{spread(r.c[i, 'red']['A'])[1]:.2f}" for i in range(NC)) + "; a blue " + " ".join(f"{spread(r.c[i, 'blue']['A'])[0]:.2f}+-{spread(r.c[i, 'blue']['A'])[1]:.2f}" for i in range(NC)))
        for ft in FT: w = M["word"][ft]; P_(f"[{ft}] WORD, all galaxies: {w[0]}; chi-square halos {w[1]:.1f} (chance {chi2.sf(w[1], 3):.3f}), law {w[2]:.1f} at N {w[3]:.2f} (chance {chi2.sf(w[2], 3):.1e}); the law reads {fm(LT[ft][-1], 2)} on 2, {fm(LT[ft][0], 2)} on 1.15")
        P_(f"WORD, colours: {M['cword']}, R {M['R'][0]:.3f} +- {M['R'][1]:.3f}")
        rgm = [np.sqrt((ED[1:] ** 2 + ED[:-1] ** 2) / 2)][0]; P_("ring, kpc       " + " ".join(f"{x:6.0f}" for x in rgm)); J["rings"] = {}
        for i in range(NC):
            for col in ("all", "red", "blue"):
                x = r.c[i, col]; a = x["A"][0]; z = (x["Y"] - a * x["T"]) ** 2 / x["v"]; z1 = (x["Y"] - x["T"]) ** 2 / x["v"]; J["rings"][f"{i}{col}"] = dict(Y=x["Y"].tolist(), e=np.sqrt(x["v"]).tolist(), T=x["T"].tolist()); P_(f"{NAMES[i]:6s} {col:4s} sky  " + " ".join(f"{v_:6.1f}" for v_ in x["Y"])); P_("            +-   " + " ".join(f"{v_:6.1f}" for v_ in np.sqrt(x["v"]))); P_("       simulated " + " ".join(f"{v_:6.1f}" for v_ in x["T"]) + f"   shape chi-square {z[:IN].sum():.1f} for {IN - 1}; to 1 Mpc {z.sum():.1f} for {NR - 1}; against the simulation as it is {z1[:IN].sum():.1f} for {IN}")
                if col == "all": P_("       law on 2  " + " ".join(f"{v_:6.1f}" for v_ in sim.law(i, sky.lm[x["k"]], x["W"], x["sv"], "canonical", 2.)) + "   (canonical)")
        # star masses the law must be fed, per class and colour
        GN = np.exp(np.linspace(np.log(.3), np.log(40), 60))
        for ft in FT:
            o = []
            for col in ("all", "red", "blue"):
                for i in range(NC): x = r.c[i, col]; l = np.array([(x["w"] * x["T"] * sim.law(i, sky.lm[x["k"]], x["W"], x["sv"], ft, N)).sum() / (x["w"] * x["T"] ** 2).sum() for N in GN]); a, e = spread(x["A"]); o.append(f"{col} {NAMES[i]} {np.interp(a, l, GN):.1f} [{np.interp(a - e, l, GN):.1f}, {np.interp(a + e, l, GN):.1f}]")
            P_(f"[{ft}] star masses the law must be fed: " + "; ".join(o))
        for lab, c_ in ((("fresh sky alone", sky.fresh), ("read by no lane", sky.unread), ("old sky", ~sky.fresh)) if nm == "kids" else (("north", sky.fresh), ("south", ~sky.fresh))): J[lab] = grade(Run(sky, sim, cut=c_)); line(lab, J[lab])
        zm = np.zeros(sky.n, bool)
        for i in range(NC): k = sky.kl == i; zm[k] = sky.z[k] < np.median(sky.z[k])
        s3 = Sky(nm, "3"); sc = Sky(nm); sc.c = np.ones(sky.n); wh = 1 / np.clip(np.nan_to_num(sky.ch, nan=.8), .3, 1); no = lambda a, b: [x for x in range(IN) if not a <= x < b]
        R = [("sources behind z + 0.3", lambda: Run(s3, sim)), *((("no calibration factor", lambda: Run(sc, sim)),) if nm == "kids" else (("other shape of the source redshifts", lambda: Run(Sky(nm, "b"), sim)), ("two far bins of sources only", lambda: Run(Sky(nm, "f"), sim)), ("extra sources left in", lambda: Run(Sky(nm, "n"), sim)), ("hiding as on KiDS", lambda: Run(Sky(nm, "k"), sim)))), ("halos cut, light ones nine times", lambda: Run(sky, sim, kern="N", kap=9.)), ("area 2600", lambda: Run(sky, S26)), ("area 3000", lambda: Run(sky, S30)), ("scatter 0.1 dex in simulated star masses", lambda: Run(sky, Sim("2720_0.1"))), ("lone by 0.5 dex", lambda: Run(sky, Sim(strict=True), cut=sky.strict)), ("weighted by chance of a redshift", lambda: Run(sky, sim, wt=wh)), ("DESI redshifts only", lambda: Run(sky, sim, cut=sky.fl == 0)), ("without 60 to 95 kpc", lambda: Run(sky, sim, rings=no(0, 2))), ("without 95 to 190 kpc", lambda: Run(sky, sim, rings=no(2, 5))), ("without 190 to 300 kpc", lambda: Run(sky, sim, rings=no(5, 7))), ("all rings to 1 Mpc", lambda: Run(sky, sim, rings=slice(0, NR))), ("nearer half", lambda: Run(sky, sim, cut=zm)), ("farther half", lambda: Run(sky, sim, cut=~zm))]; ch = {k: [] for k in FT + ("colour",)}
        for lab, q in R:
            g = J[lab] = grade(q()); line(lab, g)
            for ft in FT: ch[ft] += [lab] if g["word"][ft][0] != M["word"][ft][0] else []
            ch["colour"] += [lab] if g["cword"] != M["cword"] else []
        for k in ch: P_(f"rows that change the word [{k}]: {len(ch[k])} of {len(R)}{' -> FRAGILE: ' + ', '.join(ch[k]) if ch[k] else ''}")
        if nm == "new":             # addendum A2: a word that hangs on the repair is NOT EVALUABLE; addendum A1: KiDS and DECADE joined, weighted by own errors
            for ft in FT: P_(f"[{ft}] FINAL WORD, all galaxies: {'NOT EVALUABLE (hangs on the repair); the KiDS word stays, on sky read before' if 'extra sources left in' in ch[ft] else M['word'][ft][0]}")
            P_(f"FINAL WORD, colours: {'NOT EVALUABLE (hangs on the repair); the KiDS word stays, on sky read before' if 'extra sources left in' in ch['colour'] else M['cword']}")
            Q = json.load(open(os.path.join(HERE, "wfi7_kids_real.json")))["all"]; jn = lambda a, b: ((a[0] / a[1] ** 2 + b[0] / b[1] ** 2) / (1 / a[1] ** 2 + 1 / b[1] ** 2), (1 / a[1] ** 2 + 1 / b[1] ** 2) ** -.5, (b[0] - a[0]) / math.hypot(a[1], b[1])); ja = [jn(a, b) for a, b in zip(Q["a"], M["a"])]; jf, jr, jt = (jn(Q[x], M[x]) for x in ("f", "R", "trend")); P_(f"JOINED with KiDS (value, own error, difference in joint errors): a by class {'; '.join(f'{x[0]:.3f} +- {x[1]:.3f} ({x[2]:+.1f})' for x in ja)}; f_light {jf[0]:.3f} +- {jf[1]:.3f} ({jf[2]:+.1f}); R {jr[0]:.3f} +- {jr[1]:.3f} ({jr[2]:+.1f}); trend {jt[0]:+.2f} +- {jt[1]:.2f} ({jt[2]:+.1f})"); a_ = np.array(ja); J["joined"] = dict(a=ja, f=jf, R=jr, trend=jt)
            for ft in FT: w = judge(a_[:, 0], a_[:, 1], LT[ft]); P_(f"[{ft}] the lines of section 6 on the joined numbers (no word frozen for them): {w[0]} ({w[1]:.1f}, {w[2]:.1f} at N {w[3]:.2f})")
            P_("NOT EVALUABLE: KiDS and DECADE differ by more than 3 joint errors in f_light" if abs(jf[2]) > 3 else "KiDS and DECADE agree in f_light within 3 joint errors")
        J["changes"] = ch; P_("reported, not counted:"); J.update({"0.2": grade(Run(sky, Sim("2720_0.2")))} if os.path.exists(os.path.join(STORE, "sim_2720_0.2.npz")) else {}); [line("scatter 0.2 dex in simulated star masses", J[k]) for k in ("0.2",) if k in J]; J["boost"] = grade(Run(sky, sim, boost=True)); line("divided by the random points' weights", J["boost"])
        ms = np.linspace(0, .95, 8); sb = np.array([r.c[i, "blue"]["sig"] for i in range(NC)]) ** -2.; G = np.array([np.mean([np.array(colours(sim, sky, m, 1000 * q)) @ sb / sb.sum() for q in range(4)], 0) for m in ms]); a, e = M["R"]; dx = [np.interp(-v_, -G[:, 0], G[:, 1]) for v_ in (a, a - e, a + e)]; J["dex"] = dx; P_(f"halo mass blue over red that R asks for (colours tied to halo mass at equal star mass): {dx[0]:+.2f} dex [{dx[1]:+.2f}, {dx[2]:+.2f}]; published -0.35 +- 0.07; companions' speeds -0.46. Link, light ratio, mass ratio: " + "; ".join(f"{m:.2f} {g[0]:.2f} {g[1]:+.2f}" for m, g in zip(ms, G)))
        json.dump(J, open(os.path.join(HERE, f"wfi7_{nm}_real.json"), "w"), indent=0, default=float)
    open(os.path.join(HERE, f"wfi7_{nm}_{mode}.out"), "w").write("\n".join(OUT) + "\n")
