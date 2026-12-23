"""KWH2B step 2: own signal, errors, models and fit on CLF5's grids. python3 -W ignore -B kwh2b_fit.py checks -> checks (c), (d), (e), (f) and planted halos, no tangential signal of DECADE; ... real -> scores, sum, words.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from kwh2b_lib import *
from scipy.stats import chi2, norm
import glob
mode = sys.argv[1]; L = []; BAD = 0; T0 = time.time()
def P(s=""): print(s, flush=True); L.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s); return ok
DN = math.log10(3 / .7) / 32; NG = .7 * 10 ** (DN * np.arange(33)); LM = 9.6 + DN * np.arange(139); YF = np.geomspace(1, 3000, 96); AG = np.linspace(.2, 1.8, 65); XK = np.r_[0., np.geomspace(.3, 150, 127)]
CP = np.load(os.path.join(EXT, "clf5", "company.npz")); CO, RV12 = CP["CO"], float(CP["RV12"]); ALLR = np.arange(NV)
# ---- models
def nfw_rings():
    """halo of mass Y 10^LM, concentration 9 (M/1e12)^-0.1, mean over each ring's area [mass, Y, ring]"""
    k = 60; nd = np.array([np.sqrt(ED[r] ** 2 + (np.arange(k) + .5) / k * (ED[r + 1] ** 2 - ED[r] ** 2)) for r in range(NR)]); M = (10 ** LM[:, None] * YF).ravel(); c = 9 * (M / 1e12) ** -.1; rs = RV12 * (M / 1e12) ** (1 / 3) / c; o = np.empty((len(M), NR)); n = M / (np.log1p(c) - c / (1 + c)) / np.pi / 1e6
    for r in range(NR):
        x = nd[r] / rs[:, None]; x = np.where(abs(x - 1) < 1e-4, 1.0001, x); s = np.sqrt(abs(x * x - 1)); F = np.where(x < 1, np.arccosh(1 / np.minimum(x, 1)), np.arccos(1 / np.maximum(x, 1))) / s; o[:, r] = (n[:, None] * (np.log(x / 2) + F - x * x * (1 - F) / (2 * (x * x - 1))) / nd[r] ** 2).mean(1)
    return o.reshape(len(LM), len(YF), NR)
STAR = 2 * np.log(ED[1:] / ED[:-1]) / (ED[1:] ** 2 - ED[:-1] ** 2) / np.pi / 1e6; ORDB = nfw_rings(); TAB = {}
for th, lab, mus in ((.5, "HALF", (3.5, 5., 6.3)), (.8, "WHOLE", (6.3, 10.))):
    for mu in mus:
        for ft in FT: TAB[ft, th, mu] = np.concatenate([np.load(os.path.join(EXT, "kwh1b", f"light_{lab}_{ft}_{mu:g}_{k:03d}.npz"))["o"] for k in range(0, 171, 6)])
for th, mu in ((.5, 7.), (.8, 7.), (.5, 8.), (.8, 8.), (.5, 10.), (.95, 6.3), (.95, 7.), (.95, 8.), (.8, 3.5), (.8, 5.), (.95, 3.5), (.95, 5.), (.95, 10.)):
    f = {ft: [os.path.join(BIG, f"light_{th:g}_{ft}_{mu:g}_{k:03d}.npz") for k in range(0, 171, 6)] for ft in FT}
    if all(os.path.exists(p) for v in f.values() for p in v):
        for ft in FT: TAB[ft, th, mu] = np.concatenate([np.load(p)["o"] for p in f[ft]])
for v in TAB.values(): assert v.shape == (171, 128, 12) and np.isfinite(v).all()
SETS = sorted({k[1:] for k in TAB})
def model(key, h):
    """[N, share, ring] for mass weights h [ring, mass]"""
    if key == "ORD": return NG[:, None, None] * ((h @ 10 ** LM) * STAR) + np.einsum("rm,mxr->xr", h, ORDB)[None]
    b = TAB[key]; return np.array([np.einsum("rm,mxr->xr", h, b[n:n + 139]) for n in range(33)])
def hist(lm, w, s):
    i = np.clip(((lm - LM[0]) / DN + .5).astype(int), 0, 138); h = np.array([np.bincount(i, w[:, r], 139) for r in range(NR)]); k = int(3.5 * s / DN); g = np.exp(-.5 * (np.arange(-k, k + 1) * DN / s) ** 2); g /= g.sum(); h /= h.sum(1)[:, None]; return np.array([np.convolve(v, g, "same") for v in h])
# ---- the two skies
class Sky: pass
K = Sky(); z5, q5, cal = np.load(os.path.join(EXT, "clf5", "lenses.npz")), np.load(os.path.join(EXT, "clf5", "sums.npz")), np.load(os.path.join(EXT, "lvm1", "light.npz")); K.b, K.lm, K.z, K.l6, K.pt = z5["b"], z5["lm"], z5["z"], z5["l6"], q5["pt"]; K.n = 40
def kids(b, src): return q5["O" + src], q5["R" + src], float(np.interp(np.median(K.z[b]), cal["GR"], cal["cal" if src == "0.2" else "cal3"]))
KO = {s: (q5["O" + s], q5["R" + s]) for s in ("0.2", "0.3")}
D = Sky(); zd, qd = np.load(BIG + "/lens.npz"), np.load(BIG + "/sums.npz"); D.b, D.lm, D.z, D.l6, D.pt, D.red = (zd[k] for k in ("b", "lm", "z", "l6", "pt", "red")); RO, RR, PL = qd["O"], qd["R"], qd["PL"]; ISC = bend(D.z); DO = {}
use = lambda b, dz: ZM[b] > D.z + dz
def ratio(g, bins):
    """weights round lenses over round random points, per ring"""
    a = sum((RO[b, g & use(b, .2), 2] * ISC[b, g & use(b, .2), None] ** 2).sum(0) for b in bins); r = sum((RR[:, b][:, g & use(b, .2), 2].sum(0) * ISC[b, g & use(b, .2), None] ** 2).sum(0) for b in bins); return a / (r / NRD)
HH = ratio(D.b == 0, (2, 3)); FAC = np.ones((4, 4, 2, NR))
for m in range(NB):
    for c in (0, 1):
        for b in range(4):
            g = (D.b == m) & (D.red == c)
            if (g & use(b, .2)).any(): FAC[b, m, c] = ratio(g, (b,)) / HH
def decade(dz=.2, repair=True, bins=range(4)):
    """[lens, 3 sums, ring] and the same for the two halves of the random points: sums of w e/Sigma_c and w/Sigma_c^2"""
    o = np.zeros((len(D.z), 3, NR)); r = np.zeros((2, len(D.z), 3, NR))
    for b in bins:
        s = (ISC[b] * use(b, dz))[:, None]; f = FAC[b][D.b, D.red.astype(int)] if repair else 1.
        for i in (0, 1): o[:, i] += RO[b, :, i] * s * f; r[:, :, i] += RR[:, b, :, i] * s
        o[:, 2] += RO[b, :, 2] * s ** 2; r[:, :, 2] += RR[:, b, :, 2] * s ** 2
    return o, r
def cut(S, O, R, k, comp, scat, f=1.):
    """signal less that of the random points, delete-one-patch errors, mass weights"""
    pt = S.pt[k]; ids, pt = np.unique(pt, return_inverse=True); n = len(ids); add = lambda a: np.array([np.bincount(pt, a[:, r], n) for r in range(NR)]).T; dl = lambda a: a.sum(0) - a
    if comp == "half": A = [add(x) for x in (R[0][k, 0], R[0][k, 2], R[1][k, 0], R[1][k, 2])]
    elif comp == "rand": A = [add(x) for x in (R.sum(0)[k, 0], R.sum(0)[k, 2])] + [np.zeros((n, NR)), np.ones((n, NR))]
    else: A = [add(x) for x in (O[k, comp], O[k, 2], R.sum(0)[k, comp], R.sum(0)[k, 2])]
    a, w, c, u = A; y = f * (a.sum(0) / w.sum(0) - c.sum(0) / u.sum(0)); j = f * (dl(a) / dl(w) - dl(c) / dl(u)); j -= j.mean(0); return dict(y=y, C=(n - 1) / n * j.T @ j, n=n, h=hist(S.lm[k], O[k, 2], scat), N=int(k.sum()))
def weight(x, r): return np.linalg.inv(x["C"][np.ix_(r, r)]) * (x["n"] - len(r) - 2) / (x["n"] - 1)
ROWS = {"main": {}, "A 1 +- 0.3": dict(sA=.3), "no rings inside 84 kpc": dict(r=ALLR[2:]), "no rings beyond 400 kpc": dict(r=ALLR[:10]), "lone by 0.6 dex": dict(l6=1), "sources 0.3 behind": dict(dz=.3), "scatter 0.25 dex": dict(scat=.25), "extra sources left in": dict(rep=False), "two far bins only": dict(bins=(2, 3))}; COMMON = list(ROWS)[:7]; _d, _m = {}, {}
def data(sky, row, comp):
    o = ROWS[row]; key = (sky, o.get("l6", 0), o.get("dz", .2), o.get("scat", .15), *((o.get("rep", True), tuple(o.get("bins", range(4)))) if sky == "D" else ()))
    if (key, comp) not in _d:
        S = K if sky == "K" else D; out = []
        if sky == "D":
            q = (key[2], key[4], key[5])
            if q not in DO: DO[q] = decade(*q)
        for m in range(NB):
            k = (S.b == m) & (S.l6 if key[1] else True)
            if sky == "K": s = "%.1f" % key[2]; f = float(np.interp(np.median(K.z[k]), cal["GR"], cal["cal" if s == "0.2" else "cal3"])); out.append(cut(K, *KO[s], k, comp, key[3], f))
            else: out.append(cut(D, *DO[key[2], key[4], key[5]], k, comp, key[3]))
        _d[key, comp] = out
    return key, _d[key, comp]
def mods(key, comp, hk):
    if (key, hk) not in _m: _m[key, hk] = [model(hk, x["h"]).astype("f4") for x in _d[key, comp]]
    return _m[key, hk]
def fit(items, sA, xcols=None):
    """items: list of (y, W, model, company, rings) per bin. Least chi-square over N, share per bin and one A; returns chi2, A, [(N, share index, chi-square)]"""
    tot = ((AG - 1) / sA) ** 2; keep = []
    for sk in items:
        c = 0.
        for y, W, M, k, r in sk:
            M = M if xcols is None or M.shape[1] != 128 else M[:, xcols]; d = (y[r] - M[:, :, r].astype(float)); Wd = d @ W; q = (Wd * d).sum(-1); l = Wd @ k[r]; e = k[r] @ W @ k[r]; c = c + q[..., None] - 2 * l[..., None] * AG + e * AG ** 2
        c = c.reshape(-1, len(AG)); keep.append((c, M.shape[1])); tot = tot + c.min(0)
    i = int(tot.argmin()); par = []
    for c, nx in keep: j = int(c[:, i].argmin()); par.append((float(NG[j // nx]), j % nx, float(c[j, i])))
    return float(tot[i]), float(AG[i]), par
def solve(skies, row, hk, comp=0, truth=None, xcols=None, xcomp=None):
    """truth: function (key, bin) -> planted signal laid on the cross shear"""
    o = ROWS[row]; r = o.get("r", ALLR); it = [[] for _ in range(NB)]
    for s in skies:
        key, X = data(s, row, comp); M = mods(key, comp, hk)
        for m in range(NB): x = X[m]; y = (0 if NOISELESS[0] else x["y"]) + (truth(key, comp, m, o.get("l6", 0)) if truth else 0); it[m].append((y, weight(x, r), M[m], CO[o.get("l6", 0), m], r))
    return fit(it, o.get("sA", .15), xcols)
NOISELESS = [False]
def score(skies, rows, comp=0, truth=None, xcols=None):
    """per row: chi-square of ordinary halos, of each setting, and S"""
    out = {}
    for row in rows:
        o = solve(skies, row, "ORD", comp, truth); out[row] = dict(ORD=o)
        for ft in FT:
            c = {s: solve(skies, row, (ft, *s), comp, truth, xcols) for s in SETS}; ref = min([o[0]] + [v[0] for v in c.values()]); out[row][ft] = {s: (math.sqrt(max(v[0] - ref, 0)), *v) for s, v in c.items()}
    return out
def weakest(R, ft, s, rows): w = min(rows, key=lambda r: R[r][ft][s][0]); return R[w][ft][s][0], w
# ---- the sum of section 5
U = os.path.join(UP, "CLR1_closing_rule"); KW = json.load(open(os.path.join(UP, "KWH1_whole_halo_of_the_soft_clock", "kwh1_joint.json"))); ROT = json.load(open(U + "/addendum2_rotation.json")); ROT.update(json.load(open(U + "/addendum2_rotation_seven.json"))); WIN = json.load(open(U + "/addendum2_window_all.json")); MW = json.load(open(os.path.join(UP, "SCM1_soft_clock_in_the_milky_way", "scm1.json"))); W = {(f, t[1], t[0]): (t[2], t[5], t[6]) for f in FT for t in KW[f]["table"]}
for k, v in json.load(open(U + "/addendum2_seven.json")).items(): f, th, _ = k.split("|"); W[f, float(th), 7.] = (v["light"], *v["clusters"][:2])
def nsig(c, k): return max(0., float(norm.isf(chi2.sf(c, k) / 2)))
def parts(f, s):
    r = ROT["%s|%g|%g" % (f, *s)]; b = [x["bullet"] for x in WIN[f] if (x["th"], x["mu"]) == s]; return dict(kids=W[f, s[0], s[1]][0], cl=W[f, s[0], s[1]][1], cl3=W[f, s[0], s[1]][2], rot=min(r["light"], r["kind"]), all=b[0][1], near=b[0][0], mw=MW[f]["S"]["%g|%g" % (s[1], s[0])])
SUMS = [s for s in SETS if all((f, *s) in W and any((x["th"], x["mu"]) == s for x in WIN[f]) for f in FT)]
def total(f, light, cl="cl", bullet="all", mw=True):
    """least sum in squares over the settings; in plain errors with five numbers (four without the Milky Way)"""
    b = min((light[s] ** 2 + sum(parts(f, s)[k] ** 2 for k in (cl, "rot", bullet) + (("mw",) if mw else ())), s) for s in SUMS); return nsig(b[0], 5 if mw else 4), math.sqrt(b[0]), b[1], nsig(b[0], 3)
word = lambda p: "THE LAST CORNER SHUTS" if p >= 5 else "STAYS STRAINED" if p >= 3 else "OPENS"
fmt = lambda s: f"theta {s[0]:g}, {s[1]:g} per Mpc"
def table(name, R, rows):
    P(f"\n{name}: S per setting; rows " + ", ".join(rows)); P("  chi-square of ordinary halos " + ", ".join(f"{R[r]['ORD'][0]:.1f}" for r in rows))
    for ft in FT:
        for s in SETS: v, w = weakest(R, ft, s, rows); P(f"  {ft} {fmt(s)}: main {R['main'][ft][s][0]:.2f}, WEAKEST {v:.2f} ({w}); all " + " ".join(f"{R[r][ft][s][0]:.2f}" for r in rows))
XC = np.flatnonzero(XK <= 60); P("KWH2B " + mode + "; settings: " + "; ".join(fmt(s) for s in SETS)); P(f"lenses per bin: KiDS {np.bincount(K.b).tolist()}, DECADE {np.bincount(D.b).tolist()}")
RK = score("K", COMMON); BK = RK["main"]["ORD"]
def ordtruth(key, comp, m, l6): n, j, _ = BK[2][m]; return mods(key, comp, "ORD")[m][int(np.argmin(abs(NG - n))), j] + BK[1] * CO[l6, m]
if mode == "checks":
    J = json.load(open(os.path.join(UP, "KWH1B_blind_whole_halo", "kwh1b_light_add.json"))); df = 0
    five = [(.8, 6.3), (.8, 10.), (.5, 3.5), (.5, 5.), (.5, 6.3)]; nm = dict(zip(COMMON, list(J)))
    for r in COMMON:
        for ft in FT:
            ref = min([RK[r]["ORD"][0]] + [RK[r][ft][s][1] for s in five])
            for s in five: df = max(df, abs(math.sqrt(max(RK[r][ft][s][1] - ref, 0)) - J[nm[r]][f"{ft}|{s[0]:g}|{s[1]:g}|five"]["S"]))
    ck(df < .02, f"(c) KiDS's sums through this fit: ordinary halos chi-square {BK[0]:.2f} (48.7); largest difference to KWH1B's 70 scores (7 rows, 5 settings, 2 footings) {df:.3f}")
    P("(d) DECADE. H, share of far sources left round the lightest lenses: " + " ".join(f"{v:.3f}" for v in HH))
    for m in range(NB):
        for c in (1, 0): P(f"    extra sources, bin {BE[m]}-{BE[m + 1]} {('blue', 'red')[c]}: " + " | ".join(" ".join(f"{v:.2f}" for v in FAC[b, m, c, :6]) for b in range(4)) + "  (first six rings, distance bins 1 to 4)")
    key, X = data("D", "main", 1); t = 0
    for m in range(NB): x = X[m]; q = float(x["y"][:NV] @ weight(x, ALLR) @ x["y"][:NV]); t += q; P(f"    cross shear, bin {BE[m]}-{BE[m + 1]}: {q:.1f} for 11, p {chi2.sf(q, 11):.2f}; errors " + " ".join(f"{e:.1f}" for e in np.sqrt(np.diag(x['C']))[:NV]))
    ck(chi2.sf(t, 44) > .01, f"(d) cross shear, all bins: chi-square {t:.1f} for 44, p {chi2.sf(t, 44):.3f}")
    for nm_, lab in (("half", "one half of the random points against the other"), ("rand", "all random points, nothing taken off")):
        a = e = 0; _, Q = data("D", "main", nm_)
        for m in range(NB): tm = mods(key, 1, "ORD")[m][int(np.argmin(abs(NG - BK[2][m][0]))), BK[2][m][1], :NV].astype(float); w = weight(Q[m], ALLR); a += tm @ w @ Q[m]["y"][:NV]; e += tm @ w @ tm
        s_ = f"(d) {lab}: {a / e:+.4f} +- {e ** -.5:.4f} of an ordinary halo's signal, {a / e ** .5:+.1f} errors"
        if nm_ == "half": ck(abs(a / e ** .5) < 2.5, s_)
        else: P("     " + s_)
    k = 60; nd = np.array([np.sqrt(ED[r] ** 2 + (np.arange(k) + .5) / k * (ED[r + 1] ** 2 - ED[r] ** 2)) for r in range(NR)]); pr = ((nd / 100) ** -.9).mean(1) * 100; big = 0
    for m in range(NB):
        g = D.b == m; num = den = ex = 0
        for b in range(4): s = (ISC[b] * use(b, .2))[g, None] ** 2; num = num + (PL[b, g] * s).sum(0); den = den + (RO[b, g, 2] * s).sum(0); ex = ex + (RO[b, g, 2] * s * 10 ** (.7 * (D.lm[g] - 11))[:, None]).sum(0) * pr
        big = max(big, abs(num / ex - 1)[:NV].max()); P(f"    planted source by source, bin {BE[m]}-{BE[m + 1]}: back over put in " + " ".join(f"{v:.3f}" for v in (num / ex)[:NV]))
    ck(big < .03, f"(d) planted signal comes back within {100 * big:.1f} per cent in every ring")
    E = score("D", list(ROWS), 1, ordtruth); table("(e) ordinary halos (KiDS's best fit) planted, DECADE's cross shear, DECADE alone", E, list(ROWS)); pw = {}
    for ft in FT: v, w = weakest(E, ft, (.5, 6.3), list(ROWS)); bad = [r for r in ROWS if E[r][ft][(.5, 6.3)][0] < 2]; pw[ft] = bool(ck(v >= 2, f"(e) power, {ft}, theta 0.5, 6.3 per Mpc, DECADE alone: main {E['main'][ft][(.5, 6.3)][0]:.2f}, weakest row {v:.2f} ({w}); line 2; rows below the line: {', '.join(bad) or 'none'}"))
    NOISELESS[0] = True; E0 = score("D", list(ROWS), 1, ordtruth); NOISELESS[0] = False
    for ft in FT: P(f"     beside it, no vote: the same with no noise at all, {ft}: " + ", ".join(f"{E0[r][ft][(.5, 6.3)][0]:.2f}" for r in ROWS))
    EJ = score("KD", list(ROWS), 1, ordtruth); table("added check: the same halos planted on both skies, each with its own cross shear, one N, X and A", EJ, list(ROWS))
    for ft in FT:
        lt = {s: weakest(EJ, ft, s, list(ROWS))[0] for s in SETS}; p1 = total(ft, lt); ld = {s: weakest(E, ft, s, list(ROWS))[0] for s in SETS}; pd = total(ft, ld); b = RK["main"][ft][(.5, 6.3)]
        tr = lambda key, comp, m, l6: mods(key, comp, (ft, .5, 6.3))[m][int(np.argmin(abs(NG - b[3][m][0]))), b[3][m][1]] + b[2] * CO[l6, m]
        G = score("D", list(ROWS), 1, tr); lg = {s: weakest(G, ft, s, list(ROWS))[0] for s in SETS}; pg = total(ft, lg); ck(pg[0] < pd[0] and word(pg[0]) != word(pd[0]), f"(f) {ft}, DECADE alone in the sum: ordinary halos planted {pd[0]:.2f} plain errors ({word(pd[0])}); KiDS's best clock halo at theta 0.5, 6.3 per Mpc planted {pg[0]:.2f} ({word(pg[0])}), its S there {lg[(.5, 6.3)]:.2f}, main {G['main'][ft][(.5, 6.3)][0]:.2f}; milder word: {'yes' if pg[0] < pd[0] and word(pg[0]) != word(pd[0]) else 'no'}. Ordinary halos on both skies: {p1[0]:.2f} ({word(p1[0])})")
    json.dump(pw, open(BIG + "/power.json", "w"))
else:
    pw = json.load(open(BIG + "/power.json")); RD = score("D", list(ROWS)); RJ = score("KD", list(ROWS)); table("KiDS alone, this fit", RK, COMMON); table("S_D, DECADE alone", RD, list(ROWS)); table("S_J, both skies", RJ, list(ROWS)); o = {}
    for nm_, R in (("KiDS", RK), ("DECADE", RD), ("both", RJ)):
        z = R["main"]["ORD"]; P(f"\n{nm_}, main row: ordinary halos chi-square {z[0]:.1f}, A {z[1]:.2f}, N {[round(p[0], 2) for p in z[2]]}, halo over star mass {[round(YF[p[1]]) for p in z[2]]}")
        for ft in FT: s = min(SETS, key=lambda s: R["main"][ft][s][1]); v = R["main"][ft][s]; P(f"  best clock halo, {ft}: {v[1]:.1f} at {fmt(s)}, A {v[2]:.2f}, N {[round(p[0], 2) for p in v[3]]}, X {[round(float(XK[p[1]]), 1) for p in v[3]]}")
    d = RJ["main"]["ORD"][0] - RK["main"]["ORD"][0] - RD["main"]["ORD"][0]; p = float(chi2.sf(d, 9)); dis = p < .01; P(f"\nagreement of the skies: {d:.1f} for 9, p {p:.3f}" + ("  [SKIES DISAGREE]" if dis else ""))
    JX = score("KD", list(ROWS), xcols=XC); al = list(ROWS)
    for ft in FT:
        mild = lambda lt: {s: min(lt[s], parts(ft, s)["kids"]) if dis else lt[s] for s in SUMS}; wk = lambda R: mild({s: weakest(R, ft, s, al)[0] for s in SUMS}); one = lambda R, r: mild({s: R[r][ft][s][0] for s in SUMS}); m = total(ft, wk(RJ)); P(f"\n{ft}. S_J, clusters, rotation, Bullet, Milky Way, sum in squares, plain errors with five numbers:")
        for s in SUMS: q = parts(ft, s); l = wk(RJ)[s]; t = l * l + sum(q[k] ** 2 for k in ("cl", "rot", "all", "mw")); P(f"  {fmt(s)}: {l:.2f}, {q['cl']:.2f}, {q['rot']:.2f}, {q['all']:.2f}, {q['mw']:.2f} | {math.sqrt(t):.2f} | {nsig(t, 5):.2f}")
        V = {"DECADE alone": total(ft, {s: weakest(RD, ft, s, al)[0] for s in SUMS}), "main row": total(ft, one(RJ, "main")), "extra sources left in": total(ft, one(RJ, "extra sources left in")), "far bins only": total(ft, one(RJ, "two far bins only")), "X to 60": total(ft, wk(JX)), "common cluster error 0.3": total(ft, wk(RJ), cl="cl3"), "Bullet starts to 300 kpc": total(ft, wk(RJ), bullet="near"), "without the Milky Way": total(ft, wk(RJ), mw=False)}
        P(f"  LEAST: {m[1]:.2f} in squares = {m[0]:.2f} plain errors at {fmt(m[2])}; with three numbers {m[3]:.2f}"); 
        for k, v in V.items(): P(f"    {k}: {v[1]:.2f} = {v[0]:.2f} at {fmt(v[2])}" + (f" ({word(v[0])})" if pw[ft] else ""))
        fr = [k for k, v in V.items() if word(v[0]) != word(m[0])]; P(f"  WORD, {ft}: " + (word(m[0]) + (" [FRAGILE]: " + ", ".join(fr) if fr else "") if pw[ft] else "NO POWER") + ("  [SKIES DISAGREE]" if dis else ""))
P("\n" + (("ALL PASS" if not BAD else f"{BAD} FAIL") + "\n" if mode == "checks" else "") + END); open(os.path.join(HERE, f"kwh2b_{mode}.out"), "w").write("\n".join(L) + "\n")
