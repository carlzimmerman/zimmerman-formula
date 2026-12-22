"""WFI6 step 2: one curve of pull against Newton's pull of the ordinary matter, for companions of red and blue galaxies and for discs (SPARC)? kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing."""
import glob, json, os, sys, numpy as np, wfi6_lib as L, wfi6_mock as K
from scipy.optimize import least_squares
from scipy.stats import chi2 as CH, norm
import wfi6_colour as Q
np.seterr(all="ignore"); LN = np.log(10); G0 = 1e-12 / L.KU; out = []; say = lambda t: (print(t, flush=True), out.append(t)); HOT, COLD = (.91, .55), (.03, .20)
def discs(seed=5):
    """SPARC: quality 1 or 2, inclination 30 degrees or more, points with errors below 15 per cent, stars 0.5 and 0.7: mean ln g in bins of log gN 0.25 dex below 1e-11, one vote per galaxy and bin"""
    D = os.path.join(os.path.dirname(os.path.dirname(L.HERE)), "real_research", "data"); ok = {}
    for l in open(os.path.join(D, "SPARC_Lelli2016c.mrt")):
        f = l.split()
        if len(f) >= 18 and f[0][0].isalpha():
            try: ok[f[0]] = float(f[5]) >= 30 and int(f[17]) <= 2
            except ValueError: pass
    e = np.arange(-13., -10.99, .25); rows = []
    for p in sorted(glob.glob(os.path.join(D, "sparc_data", "*_rotmod.dat"))):
        n = os.path.basename(p)[:-11]
        if not ok.get(n): continue
        r, v, ev, vg, vd, vb = np.loadtxt(p, usecols=range(6), ndmin=2).T; gb = (vg * np.abs(vg) + .5 * vd ** 2 + .7 * vb ** 2) / r * L.KU; k = (gb > 0) & (v > 0) & (ev / np.maximum(v, 1) < .15); x, y = np.log10(gb[k]), np.log(v[k] ** 2 / r[k] * L.KU); b = np.searchsorted(e, x, "right") - 1
        for i in range(len(e) - 1):
            if (b == i).any(): rows.append((i, n, x[b == i].mean(), y[b == i].mean()))
    I = np.array([r[0] for r in rows]); X, Y = np.array([[r[2], r[3]] for r in rows]).T; use = [i for i in range(len(e) - 1) if (I == i).sum() >= 8]; nm = np.array([r[1] for r in rows]); al = np.unique(nm); g = np.random.default_rng(seed); ix = {a: np.flatnonzero(nm == a) for a in al}; B = []
    f = lambda k: np.array([[X[k][I[k] == i].mean(), Y[k][I[k] == i].mean()] if (I[k] == i).any() else [np.nan, np.nan] for i in use])
    for _ in range(300): B.append(f(np.concatenate([ix[a] for a in g.choice(al, len(al))]))[:, 1])
    m = f(np.arange(len(I))); C = np.ma.cov(np.ma.masked_invalid(np.array(B)).T).filled(0) + (.04 * LN) ** 2; return m[:, 0] * LN, m[:, 1] - np.log(L.KU), C, [int((I == i).sum()) for i in use]
STARS = dict(light=(1., 1.), weighed=(2.15, 1.37))
def matter(lm, c, cs, bare):
    """ordinary mass inside r (Msun on RR) of a host of light's star mass 10^lm, colour c, companions' stars cs (over the host's, inside 300 kpc)"""
    if bare == "weighed": s = STARS["weighed"][c]; return matter(lm, c, cs, False) + (s - 1) * 10. ** lm
    if bare: return 10. ** lm * np.ones(len(L.RR))
    r = L.RR; return 10. ** lm * (1 + COLD[c] + HOT[c] * np.minimum(r / 250., 2.) ** 1.5 + cs * np.minimum(r / 300., 2.))
class Data:
    """ln speed squared, 2 colours x 5 bins x 4 rings"""
    def __init__(s, m, cal, bare=False, widen=1.):
        B = len(m["s2"]); s.a, s.b = (x[0] for x in L.profile(m["N"][:1])); s.y = np.log(m["s2"][..., :4]).reshape(B, -1); lab = np.repeat(np.arange(10), 4); s.C = widen ** 2 * L.block(L.shrink(s.y[1:]), lab) + .06 ** 2 * np.eye(40) + .10 ** 2; s.y0 = s.y[0] - np.tile(cal.ravel(), 2); w = m["N"][0][..., :4]; s.lm = (m["lm"][..., :4] * w).sum(-1) / w.sum(-1); s.cs = m["cs"][..., :4].sum(-1) / .804; s.bare = bare
    def gn(s, d, dc): return np.array([[L.G * matter(s.lm[c, i], c, s.cs[c, i], s.bare) / L.RR ** 2 * 10 ** (d + (.5 - c) * dc) for i in range(5)] for c in (0, 1)])
    def model(s, th, col=(0, 1)):
        a, p, c2, q, off = th[:5]; g = s.gn(th[5], th[6]); x = np.log(g / G0); lg = a + p * x + c2 * np.clip(x, -5, 5) ** 2 + q * (s.lm - 11.05)[..., None] * LN + off * (np.array([.5, -.5]))[:, None, None]; r = np.array([[np.log(L.s2ring(np.exp(lg[c, i]), s.a[c, i], s.b[c, i])[:4]) for i in range(5)] for c in (0, 1)]); return r.ravel()
def solve(D, S, col=(0, 1), disc=True, free=(1, 1, 1, 0, 0), doff=False, y=None):
    """free: a, p, c, q (star mass beside M/r^2), colour step; doff: step between companions and discs. returns best, chi-square, errors"""
    k = np.concatenate([np.arange(20) + 20 * c for c in col]) if D is not None else np.arange(0); W = np.linalg.cholesky(np.linalg.inv(D.C[np.ix_(k, k)])).T if len(k) else None; Ws = np.linalg.cholesky(np.linalg.inv(S[2])).T; two = len(col) > 1 and D is not None; y = (D.y0 if y is None else y) if D is not None else None
    ix = [i for i in range(5) if free[i]] + ([5] if D is not None else []) + ([6] if two else []) + ([7] if doff else [])
    def res(v):
        th = np.zeros(8); th[1] = .5; th[ix] = v; r = [th[5:6] / .1, th[6:7] / .1]
        if D is not None: r.append(W @ (y[k] - D.model(th)[k]))
        if disc: x = S[0] - np.log(1e-12); r.append(Ws @ (S[1] - (th[0] + th[7] + th[1] * x + th[2] * x ** 2)))
        return np.concatenate(r)
    v0 = np.zeros(8); v0[0] = np.log(np.sqrt(G0 * 9.36e-11 / L.KU)); v0[1] = .5; f = least_squares(res, v0[ix], method="lm" if len(res(v0[ix])) >= len(ix) else "trf"); th = np.zeros(8); th[1] = .5; th[ix] = f.x; V = np.linalg.inv(f.jac.T @ f.jac); e = np.zeros(8); e[ix] = np.sqrt(np.diag(V)); n = (len(k) if D is not None else 0) + (len(S[1]) if disc else 0) - sum(free) - doff; return th, 2 * f.cost, e, n
def fits(D, S, tag, brief=False):
    r = {}; q = lambda nm, *a, **k: r.setdefault(nm, solve(D, S, *a, **k))
    for nm, c, d in (("red", (0,), False), ("blue", (1,), False), ("both colours", (0, 1), False), ("red and discs", (0,), True), ("blue and discs", (1,), True), ("red, blue and discs", (0, 1), True)): q(nm, c, d); q(nm + " line", c, d, free=(1, 1, 0, 0, 0))
    T = r["red, blue and discs"]; pr = CH.sf(T[1], T[3]); w = "ONE CURVE FITS" if pr > .05 else "NO ONE CURVE" if pr < .001 else "CANNOT TELL"; er = lambda x: np.sqrt(max(x, 0))
    for nm, c in (("red", (0,)), ("blue", (1,)), ("both", (0, 1))): q("q " + nm, c, False, free=(1, 1, 1, 1, 0)); q("disc step " + nm, c, True, doff=True)
    q("colour step", (0, 1), False, free=(1, 1, 1, 0, 1)); br = {"star mass against distance, red": r["q red"][0][3] / r["q red"][2][3], "the same, blue": r["q blue"][0][3] / r["q blue"][2][3], "red against blue": np.sign(r["colour step"][0][4]) * er(r["both colours"][1] - r["colour step"][1]), "red against discs": np.sign(-r["disc step red"][0][7]) * er(r["red and discs"][1] - r["disc step red"][1]), "blue against discs": np.sign(-r["disc step blue"][0][7]) * er(r["blue and discs"][1] - r["disc step blue"][1]), "both against discs": np.sign(-r["disc step both"][0][7]) * er(r["red, blue and discs"][1] - r["disc step both"][1])}
    say(f"{tag}: red, blue and discs on one curve: chi-square {T[1]:.1f} for {T[3]}, chance {pr:.1e}: {w}; breaks (errors): " + ", ".join(f"{k} {v:+.1f}" for k, v in br.items()))
    if not brief:
        for nm in ("red", "blue", "both colours", "red and discs", "blue and discs", "red, blue and discs"):
            for k in ("", " line"): t = r[nm + k]; say(f"    {nm}{' (power law)' if k else ''}: pull at gN 1e-12 {np.exp(t[0][0]) * L.KU / 1e-11:.2f}e-11 (+-{100 * t[2][0]:.0f} per cent), p {t[0][1]:.2f} +- {t[2][1]:.2f}, bend {t[0][2]:+.3f} +- {t[2][2]:.3f}; star masses moved {t[0][5]:+.2f}, colours {t[0][6]:+.2f} dex; chi-square {t[1]:.1f} for {t[3]}, chance {CH.sf(t[1], t[3]):.1e}")
        for nm in ("q red", "q blue", "q both"): t = r[nm]; say(f"    {nm[2:]}: pull climbs with star mass at equal gN by the power {t[0][3]:+.2f} +- {t[2][3]:.2f} (a law wants 0), chi-square {t[1]:.1f} for {t[3]}")
        for nm in ("red", "blue", "both"): t = r["disc step " + nm]; say(f"    {nm}: discs' curve must be multiplied by {np.exp(-t[0][7]):.2f} (+-{100 * t[2][7]:.0f} per cent) to serve companions")
    return dict(word=w, chance=pr, chi=T[1], n=T[3], breaks=br)
def lawat(foot): return L.law(G0 * L.RR[0] ** 2 / L.G, L.RR[0], foot) * L.KU
CK = json.load(open("wfi6_check.json")); CALS = {"law": Q.CAL, "halo": np.log(np.array(CK["cal"]["halo bins"])), "none": np.zeros((5, 4))}
if __name__ == "__main__":
    st = sys.argv[1]; S = discs(); P = L.sky(); R = {}
    if st == "check":
        x, y, C, n = S; say("discs: log gN " + " ".join(f"{v / LN:.2f}" for v in x) + " | log g " + " ".join(f"{(v + np.log(L.KU)) / LN:.3f}" for v in y) + " | errors dex " + " ".join(f"{v / LN:.3f}" for v in np.sqrt(np.diag(C))) + " | galaxies " + " ".join(map(str, n)))
        t = solve(None, S, disc=True); say(f"discs alone: pull at 1e-12 {np.exp(t[0][0]) * L.KU / 1e-11:.2f}e-11 (+-{100 * t[2][0]:.0f} per cent), p {t[0][1]:.2f} +- {t[2][1]:.2f}, bend {t[0][2]:+.3f} +- {t[2][2]:.3f}, chi-square {t[1]:.1f} for {t[3]}; the law gives {lawat('canonical') / 1e-11:.2f}e-11 canonical, {lawat('alt') / 1e-11:.2f}e-11 alt")
        D = Data(L.measure(P, L.FB, L.draws(P, 200), match=False), CALS["law"]); mu = D.model(np.r_[t[0][:3], np.zeros(5)]); g = np.random.default_rng(8); c = np.linalg.cholesky(D.C); cs = np.linalg.cholesky(S[2]); ys = t[0][0] + t[0][1] * (S[0] - np.log(1e-12)) + t[0][2] * (S[0] - np.log(1e-12)) ** 2; w, z = [], []
        for i in range(100): dl = g.normal(0, .1, 2); th = np.r_[t[0][:5], dl, 0]; r = solve(D, (S[0], ys + cs @ g.normal(size=len(ys)), S[2]), y=D.model(th) + c @ g.normal(size=40)); w.append(CH.sf(r[1], r[3]) > .05); z.append(r[1])
        say(f"KA5 one curve planted on all, real errors: ONE CURVE FITS in {sum(w)} of 100, mean chi-square {np.mean(z):.1f} for {r[3]}: {'PASS' if sum(w) >= 80 else 'FAIL'}"); ka5 = sum(w) >= 80; w = []
        for i in range(60): th = np.r_[t[0][:5], g.normal(0, .1, 2), 0]; yy = D.model(th) + c @ g.normal(size=40); yy[:20] += np.log(2.); r = solve(D, (S[0], ys + cs @ g.normal(size=len(ys)), S[2]), y=yy); w.append(CH.sf(r[1], r[3]) < .001)
        say(f"twin: red galaxies pulling twice as hard: NO ONE CURVE in {sum(w)} of 60"); json.dump(dict(ok=bool(ka5)), open("wfi6_curve_check.json", "w"))
    else:
        assert json.load(open("wfi6_curve_check.json"))["ok"]; M = L.draws(P, 300 if st == "real" else 100)
        if st == "real":
            m = L.measure(P, L.FB, M, match=False); say("speeds km/s by star-mass bin (10.6 10.75 10.9 11.05 11.25 11.7), rings 30 70 130 200 300: red " + " | ".join(" ".join(f"{v:.0f}" for v in x) for x in m["s2"][0, 0, :, :4] ** .5) + "; blue " + " | ".join(" ".join(f"{v:.0f}" for v in x) for x in m["s2"][0, 1, :, :4] ** .5)); R["main"] = fits(Data(m, CALS["law"]), S, "MAIN, everything counted")
            for nm, a in (("bare stars", dict(cal=CALS["law"], bare=True)), ("reading corrected as for halos", dict(cal=CALS["halo"])), ("reading not corrected", dict(cal=CALS["none"])), ("(post hoc) stars as weighed inside, 2.15 red and 1.37 blue", dict(cal=CALS["law"], bare="weighed")), ("(post hoc) every error of the cells 1.3 times larger", dict(cal=CALS["law"], widen=1.3))): R[nm] = fits(Data(m, **a), S, nm, brief=nm != "bare stars" and "weighed" not in nm)
            Z = K.load(); zero = K.colours(Z, K.share(P), .5, 9); m2 = L.measure(Z, L.FB, L.draws(Z, 60), match=False, blue=zero); d = Data(m2, CALS["law"]); d.C = Data(m, CALS["law"]).C; R["halos"] = fits(d, S, "ordinary halos (simulation, colour tied to halo mass 0.5), sky's errors", brief=True)
        else:
            ROW = {"every host once": dict(vote=True), "window 1000 km/s": dict(W=1000.), "floor as at 500 to 1000 kpc": dict(floor="outer"), "purer colours": dict(pure=True), "margin 0": dict(margin=0.), "margin 0.5 (lone)": dict(margin=.5), "near": dict(samples=("near",)), "far": dict(samples=("far",)), "deep": dict(samples=("deep",)), "no weights": dict(wt=False), "quiescent companions": dict(qonly=True)}
            for nm, o in ROW.items(): o = {**L.BASE, **o}; Z = L.sky(o); R[nm] = fits(Data(L.measure(Z, L.FB, L.draws(Z, 100), o, match=False), CALS["law"]), S, nm, brief=True)
            w0 = json.load(open("wfi6_curve_real.json"))["main"]["word"]; ch = [n for n in R if R[n]["word"] != w0]; say(f"{w0}" + (f" [FRAGILE: {', '.join(n + ' -> ' + R[n]['word'] for n in ch)}]" if ch else ", no voting row changes it"))
    json.dump(R, open(f"wfi6_curve_{st}.json", "w"), indent=0, default=float) if st != "check" else None; open(f"wfi6_curve_{st}.out", "w").write("\n".join(out) + "\n")
