"""STW1 addendum A3, second program, written from ADDENDUM_A3.md alone: a0 from lines built (LWT1's second builder) for ALFALFA's discs, FASHI's discs and the discs with curves.
    nice -n 5 python3 -B -W ignore b_stw1_a3.py known FIRST LAST | nets A|F|C | read | halos A|F | rows A|F | after | join       in that order; parts are kept in the folder named by STW1_A1_WORK, outside the repository
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, glob, math, pickle
import numpy as np, pandas as pd
from scipy.interpolate import CubicSpline
import b_stw1_a2 as Q, b_stw1_a1 as A1, b_stw1 as S1
B = Q.B; L = np.log10; WORK = os.path.join(A1.WORK, "a3"); os.makedirs(WORK, exist_ok=True); OUT = []; END = Q.END; H0 = 67.4; HE = L(1.33); UN = B.UNIT
LA = np.arange(-11.8, -8.2, .4); FINE = np.arange(-11.8, -8.599, .01); LO, HI, DMIN, SN = 9.3, 11.3, 30., 15.; SHARED = .045; u10 = lambda a: 10 ** (a + 10)
def say(s=""): print(s, flush=True); OUT.append(s)
def save(n, o): pickle.dump(o, open(os.path.join(WORK, n + ".pkl"), "wb")); open(os.path.join(WORK, n + ".txt"), "w").write("\n".join(OUT) + "\n")
def load(n): return pickle.load(open(os.path.join(WORK, n + ".pkl"), "rb"))

# ---------------------------------------------------------------- samples: masses, sizes and distances on 67.4, star masses corrected for redshift, all levelled by tilt as LWT1's second program does
def levels():
    T = Q.table(); Tk = dict(T, msS=T["msS"] + T["dk"]); return T, {a: B.drift(Tk, Tk[b], law_of=True) for a, b in (("ms", "msS"), ("lre", "lre"), ("ln", "ln"), ("w1", "w1"))}
def ba(inc): return np.sqrt(.04 + .96 * np.cos(np.radians(inc)) ** 2)
def finish(ms, w1, mg, lre, ln, inc, W, D, eg, tel, snr, snb, wt, h, fn, ra, dec, level=True):
    f = 2 * L(h / H0); q, mhi = ba(inc), mg - HE; d = {k: (v(q, mhi) if level else 0.) for k, v in fn.items()}; t = dict(ms=ms - d["ms"] + f, w1=w1 - d["w1"] + f, mg=mg + f, lre=lre - d["lre"] + f / 2, n=10 ** np.clip(ln - d["ln"], L(.5), L(6)), inc=inc, sini=np.sin(np.radians(inc)), W=W, lw=L(W), D=D * h / H0, eg=eg, tel=np.array([tel] * len(ms)), snr=snr, snb=snb, wt=wt, ra=ra, dec=dec, fd=np.full(len(ms), h / H0), hoff=np.full(len(ms), -2 * L(74 / H0))); return t
def cut(t, wide=.5): k = np.isfinite(t["ms"]) & (t["ms"] > LO - wide) & (t["ms"] < HI + wide) & (t["D"] >= DMIN) & (t["inc"] >= 45) & (t["snr"] >= SN) & (t["snb"] >= SN) & (t["mg"] > 8) & np.isfinite(t["lre"]); return {a: b[k] for a, b in t.items()}
ATL = None
def atlas():
    global ATL
    if ATL is None: z = np.load(os.path.join(B.EXT, "car1", "atlas.npz")); ATL = {k: z[k] for k in z.files}
    return ATL
def alfalfa(fn, level=True, R=None, raw=False):
    """R: a table like LSP1's, or None for the real one; widths are divided by 1 + z here"""
    if R is None:
        R = pd.read_pickle(os.path.join(B.EXT, "lsp1", "radio_all.pkl")); R = R[R.tel == "A"].reset_index(drop=True); X = S1.tsv(os.path.join(S1.RR, "alfalfa_a100_haynes2018.tsv")).apply(pd.to_numeric, errors="coerce").drop_duplicates("AGC").set_index("AGC"); X = X.reindex(R.id.astype(str).str.extract(r"(\d+)")[0].astype(int)); assert np.abs(X.W50.values - R.W.values).max() < 1e-9; R["eW"] = X.e_W50.values; R["snt"], R["snr"] = R.snr, X.SNR.values;          # the survey's listed signal to noise; the table's column is that times (W50 / 200)^0.5 for 3,503 rows and the listed one for 128
        R["a50"], R["n_"] = atlas()["a50"][R.k], np.nan_to_num(atlas()["n"][R.k], nan=1.1); R["comp"] = 1.
    if raw: return R
    R = R.copy(); R["W"] = R.W / (1 + R.cz / A1.CL); R = A1.prepare(R); lre = L(R.a50.values / 206265 * R.D.values * 1e3 * B.RE_K); w1 = L(np.where(R.w1 > 0, R.w1, np.nan)) + 2 * L(R.D.values); w1 = w1 + np.nanmedian(R.msk - w1); return cut(finish(R.msk.values, w1, R.lmhi.values + HE, lre, L(np.clip(R.n_.values, .5, 6)), R.inc.values, R.W.values, R.D.values, R.egas.values, "A", R.snr.values, R.snb.values, np.ones(len(R)), 70., fn, R.ra.values, R.dec.values, level))
def fashi(T, fn, level=True):
    P = Q.mend(T); k = (P["i"] >= 45) & (P["snr"] >= SN) & (P["eW"] < .1 * P["W"]) & np.isfinite(T["msS"]); g = lambda a: np.asarray(a)[k]; return cut(finish(g(T["msS"] + T["dk"]), g(T["w1"] + T["dk"]), g(T["mg"]), g(T["lre"]), g(T["ln"]), g(P["i"]), g(P["W"]), g(T["D"]), g(T["eg"]), "F", g(P["snr"]), g(P["snb"]), g(P["wt"]), 74., fn, g(T["ra"]), g(T["dec"]), level))
def curved(fn, level=True):
    """the discs with curves of A1: T with the curve's numbers, t for the line. Their distances are on 67.4 already. Three of the eight without proper light have no listed size either: they get the usual size for their star mass"""
    T = A1.curves(); D = S1.sparc() + S1.others(); S1.pictures(D); P = {q["name"]: q["pic"] for q in D if q["pic"]}; A = atlas(); j = []
    for n in T.name: s = np.hypot((A["ra"] - P[n]["ra"]) * math.cos(math.radians(P[n]["dec"])), A["dec"] - P[n]["dec"]); j.append(int(np.argmin(s))); assert s[j[-1]] < 1e-4
    j = np.array(j); z = np.array([P[n]["z_leda"] for n in T.name]); W = T.w.values / np.where(T.tel == "A", 1 + z, 1.); lre = L(A["a50"][j] / 206265 * T.D.values * 1e3 * B.RE_K); g = np.isfinite(lre); lre = np.where(g, lre, np.polyval(np.polyfit(T.msW.values[g], lre[g], 1), T.msW.values)); ln = L(np.clip(np.where(np.isfinite(A["n"][j]), A["n"][j], 1.1), .5, 6)); o = np.ones(len(T)); t = finish(T.msW.values, T.msW.values, T.hiW.values + HE, lre, ln, T.i.values, W, T.D.values, .06 * o, "F", T.snr.values, o * 99, o, H0, fn, T.ra.values, T.dec.values, level); t["tel"] = T.tel.values; return T, t

# ---------------------------------------------------------------- the a0 each disc asks for
def net(t, full=True, **kw):
    """log built widths for a0 along LA, with star and gas masses shifted (full) or not"""
    f = lambda la: B.grid(t, a0=10 ** la / 1 * UN, **kw) if full else B.built(t, a0=10 ** la * UN, **kw)[None, None]
    return np.stack([f(la) for la in LA])
def rootw(w, lw):
    """a0 at which the built width (w: a0 by discs) is the width seen"""
    g = CubicSpline(LA, w, axis=0)(FINE); i = np.clip((g < lw).sum(0), 1, len(FINE) - 1); n = np.arange(len(lw)); a, b = g[i - 1, n], g[i, n]; return np.clip(FINE[i - 1] + .01 * (lw - a) / np.maximum(b - a, 1e-6), LA[0], FINE[-1])
def rootr(t, ms, mg):
    """the old rule: width to speed at the ring, on the same masses. Shares and rings as in A1: masses on the survey's own distances, the ring then scaled"""
    f = 2 * L(t["fd"]); hi = mg - HE; x = A1.share(ms - f, hi - f); lv = A1.lspeed(pd.DataFrame(dict(tel=t["tel"], W=t["W"], inc=t["inc"])), x); r = A1.ring(hi - f) * t["fd"]; return S1.root(2 * lv - L(r), S1.simple(ms, hi, r) / r)
def shifted(t, F, reps=4, seed=11, rule=False, es=.12):
    """LWT1's way of undoing errors: the roots with more and more error laid on the masses; list over LAM of lists of (root, ms, mg)"""
    rng = np.random.default_rng(seed); N = len(t["ms"]); Z = [(rng.normal(size=N), rng.normal(size=N)) for _ in range(reps)]; Z += [(-a, -b) for a, b in Z]; o = []
    for lam in B.LAM:
        v = []
        for a, b in Z if lam else Z[:1]:
            s, g = math.sqrt(lam) * es * a, math.sqrt(lam) * t["eg"] * b; ms, mg = t["ms"] + s, t["mg"] + g
            if rule: v.append((rootr(t, ms, mg), ms, mg)); continue
            w = F[:, 2, 1] if lam == 0 else np.einsum("in,jn,aijn->an", B.lagr(B.DS, np.clip(s, -.5, .5)), B.lagr(B.DG, np.clip(g, -.3, .3)), F); v.append((rootw(w, t["lw"]), ms, mg))
        o.append(v)
    return o
def two(S, stat, first=None):
    """a statistic of (root, ms, mg): masses as listed, and errors undone. first: use only so many of the pairs"""
    o = [np.mean([stat(*q) for q in (v if first is None or len(v) == 1 else v[:first] + v[len(v) // 2:len(v) // 2 + first])], 0) for v in S]; return np.array([o[0], np.polyval(np.polyfit(B.LAM, np.array(o).reshape(len(o), -1), 2), -1.).reshape(np.shape(o[0]))])
inr = lambda ms: (ms >= LO) & (ms < HI)
def level(w): return lambda r, ms, mg: A1.wmed(r[inr(ms)], w[inr(ms)])
def fall(w, D):
    def f(r, ms, mg): i = inr(ms) & (w > 0); a = A1.wmed(r[i], w[i]); return A1.lad(np.c_[np.ones(i.sum()), ms[i] - 10.2, mg[i] - HE - 9.8, L(D[i]) - 2.1], a + np.clip(r[i] - a, -1.5, 1.5), w[i])[3]
    return f
def boot(n, draws, seed): rng = np.random.default_rng(seed); return [np.bincount(rng.integers(0, n, n), minlength=n).astype(float) for _ in range(draws)]

# ---------------------------------------------------------------- made-up ALFALFA surveys
def survey(R, fn, rng, la, more=3):
    """parents: ALFALFA's own discs with new tilts, each turning by the law with a0 = la; errors in every listed number, light in shifted bands, widths too broad by 1 + z; S/N 10 and more, as LSP1's table"""
    P = R[(R.D > 25) & R.msk.between(8.5, 11.9)]; P = P.iloc[rng.integers(0, len(P), more * len(P))].reset_index(drop=True); N = len(P); n = lambda s: rng.normal(size=N) * s; f = 2 * L(70 / H0); mg = P.lmhi.values + HE; m = P.msk.values - fn["ms"](ba(P.inc.values), P.lmhi.values); c = np.polyfit(mg, m, 3); d = m - np.polyval(c, mg); v = (1.4826 * np.median(abs(d))) ** 2; ms = np.polyval(c, mg) + d * math.sqrt(max(1 - .12 ** 2 / v, .3)); lre = L(P.a50.values / 206265 * P.D.values * 1e3 * B.RE_K) - fn["lre"](ba(P.inc.values), P.lmhi.values); ln = L(np.clip(P.n_.values, .5, 6))
    ci = rng.uniform(0, math.cos(math.radians(40)), N); q0 = np.clip(.2 + n(.04), .1, .35); q = np.clip(np.sqrt(q0 ** 2 + (1 - q0 ** 2) * ci ** 2) + n(.02), .07, 1); V, _ = B.speeds(ms + f, mg + f, lre + f / 2, 10 ** ln, "law", 10 ** la * UN, rh=n(.06)); V = V * 10 ** n(.035)[:, None]; W = B.width(V, np.sqrt(1 - ci ** 2)) * np.maximum(1 + n(1.) * np.hypot(P.eW / P.W, .02).values, .3); dd, fl = n(.025), n(1.) * P.egas.values
    o = P.copy(); o["W"] = W * (1 + P.cz.values / A1.CL); o["snr"] = P.snr.values * A1.sn_w(o.W.values) / A1.sn_w(P.W.values) * 10 ** fl; o["snt"] = o.snr * np.where(P.table.isna(), np.sqrt(o.W / 200), 1.); o["D"] = P.D.values * 10 ** dd; o["inc"] = B.tilt(q); o["lmhi"] = mg - HE + fl + 2 * dd; o["lms"] = ms + n(.12) + 2 * dd + fn["ms"](q, o.lmhi.values) - P.dk.values; o["a50"] = 10 ** (lre + n(.05) + fn["lre"](q, o.lmhi.values)) * 206265 / P.D.values / 1e3 / B.RE_K; o["n_"] = 10 ** (ln + n(.03)); return o[(o.snt >= 10) & (o.inc >= 45) & np.isfinite(o.lms)].reset_index(drop=True)
def known(a, b):
    _, fn = levels(); R = A1.prepare(alfalfa(fn, raw=True)); la = L(.8e-10); r = []
    for s in range(int(a), int(b) + 1):
        t = alfalfa(fn, R=survey(R, fn, np.random.default_rng(3300 + s), la)); S = shifted(t, net(t), reps=3); q = shifted(t, None, reps=3, rule=True); w = t["wt"]; x = two(S, level(w)); r.append(np.r_[x - la, two(q, level(w)) - la, two(S, fall(w, t["D"])), inr(t["ms"]).sum()]); say(f"   survey {s}: {int(r[-1][6])} discs, a0 by lines built less planted: as listed {r[-1][0]:+.3f}, undone {r[-1][1]:+.3f}; by the rule {r[-1][2]:+.3f}, {r[-1][3]:+.3f}; fall {r[-1][4]:+.3f}, {r[-1][5]:+.3f}")
    save(f"known_{a}", np.array(r))
def knowns():
    r = np.concatenate([load(os.path.basename(f)[:-4]) for f in sorted(glob.glob(os.path.join(WORK, "known_*.pkl")))]); m, e = r.mean(0), r.std(0, ddof=1); ok = max(abs(m[:2])) < .03; return ok, f"   {'PASS' if ok else 'FAIL'} (b) {len(r)} made-up ALFALFA surveys, a0 0.80 planted, {m[6]:.0f} discs each: by lines built {m[0]:+.3f} as listed, {m[1]:+.3f} with errors undone (one survey {e[0]:.3f}, {e[1]:.3f}); by the rule {m[2]:+.3f}, {m[3]:+.3f}; fall with distance, none planted, {m[4]:+.3f}, {m[5]:+.3f} (one survey {e[4]:.3f}, {e[5]:.3f})"

# ---------------------------------------------------------------- readings
def gate(): assert knowns()[0], "the known answer failed: no reading"
def nets(which):
    gate(); T, fn = levels(); T_, t = curved(fn) if which == "C" else (None, alfalfa(fn) if which == "A" else fashi(T, fn)); F = net(t); save("net_" + which, dict(t=t, T=T_, S=shifted(t, F), q=shifted(t, None, rule=True)))
DR = 200
def alike(T, t, ms, hi, wt, near=60, far=.4):
    d = np.hypot(T[0][:, None] - ms, T[1][:, None] - hi); s = np.hypot(((t["ra"][:, None] - T[2]["ra"] if 0 else T[2]["ra"][:, None] - t["ra"]) + 180) % 360 - 180, T[2]["dec"][:, None] - t["dec"]); d = np.where((s * 3600 < 90) | ~inr(ms), 99, d); o = np.argsort(d, 1)[:, :near]; return o, np.take_along_axis(d, o, 1)[:, -1] <= far
def steps(C, P, keep, draws=DR):
    """the discs with curves less their look-alikes in P: curve less line built, curve less rule, line built less line built; both ways; errors from redraws of the discs and of the survey"""
    T, t = C["T"], P["t"]; c = {k: v[keep] for k, v in C["t"].items()}; yC, gC, _, _ = S1.cw(T[keep]); rc = S1.root(yC, gC); hw = (c["ms"], c["mg"] - HE, c); n = len(rc); w = t["wt"]; own = {k: [[(r[keep], a[keep], b[keep]) for r, a, b in v] for v in C[k]] for k in ("S", "q")}; J = [[alike(hw, t, ms, mg - HE, w) for _, ms, mg in v] for v in P["S"]]; ok = J[0][0][1]
    def go(i, m, first=None):
        o = []
        for k in ("S", "q"):
            v = []
            for lam, (vP, vJ, vO) in enumerate(zip(P[k], J, own[k])):
                u = list(range(len(vP))) if first is None or len(vP) == 1 else [0, len(vP) // 2]; v.append(np.mean([(A1.wmed(vP[a][0][vJ[a][0][i]].ravel(), (w * m)[vJ[a][0][i]].ravel() + 1e-12), np.median(vO[a][0][i])) for a in u], 0))
            v = np.array(v); o.append([v[0], [np.polyval(np.polyfit(B.LAM, v[:, h], 2), -1.) for h in (0, 1)]])
        o = np.array(o); cu = np.median(rc[i]); N, W = o[..., 0], o[..., 1]; return np.array([[N[0], W[0]], [N[1], W[1]]]), cu
    I = np.flatnonzero(ok); a, cu = go(I, np.ones(len(w))); rng = np.random.default_rng(5); e = []
    for m in boot(len(w), draws, 6): x, y = go(rng.choice(I, len(I)), m, 1); e.append(np.r_[y, x.ravel(), (y - x).ravel(), (x[:, 1] - x[:, 0]).ravel(), (x[1] - x[0]).ravel()])
    e = np.std(e, 0, ddof=1); s = lambda k: e[k:k + 8].reshape(2, 2, 2); return dict(n=len(I), C=cu, eC=e[0], a=a, ea=s(1), d=cu - a, ed=s(9), like=a[:, 1] - a[:, 0], elike=e[17:21].reshape(2, 2), rb=a[1] - a[0], erb=e[21:25].reshape(2, 2), far=float(np.median(t["D"][J[0][0][0][I]])))
def read():
    gate(); P = {k: load("net_" + k) for k in "AFC"}; R = {}
    for k in "AF":
        p = P[k]; t = p["t"]; w = t["wt"]; N = len(w); o = {}
        for n, S in (("built", p["S"]), ("rule", p["q"])): o[n], o[n + "_fall"] = two(S, level(w)), two(S, fall(w, t["D"]))
        e = [[two(p["S"], level(w * m), 1), two(p["q"], level(w * m), 1)] + ([two(p["S"], fall(w * m, t["D"]), 1), two(p["q"], fall(w * m, t["D"]), 1)] if i < 80 else [np.full(2, np.nan)] * 2) for i, m in enumerate(boot(N, DR, 3))]; e = np.array(e); s = np.nanstd(e, 0, ddof=1); o.update(ebuilt=s[0], erule=s[1], ebuilt_fall=s[2], erule_fall=s[3], ediff=(e[:, 1] - e[:, 0]).std(0, ddof=1), n=int(inr(t["ms"]).sum()), D=float(np.median(t["D"][inr(t["ms"])]))); R[k] = o
    good = ~P["C"]["T"].total.values
    for k in "AF": R["C" + k], R["C" + k + "all"] = steps(P["C"], P[k], good), steps(P["C"], P[k], np.ones(len(good), bool))
    save("read", R)
def halos(which):
    """halos of light on the same discs: their lines are built and read as if seen, masses as listed and undone (the halo's line keeps the listed masses). PLG1's six classes of DESI's star mass; class numbers as in A1's last reading"""
    import b_stw1_a1_new as NW
    gate(); p = load("net_" + which); t = p["t"]; w = t["wt"]; F = net(t); lmd = Q.XL[0] + Q.XL[1] * (t["ms"] + t["hoff"] - 10.4); cl = np.digitize(lmd, NW.EF) - 1; R = {}
    def climb(m):
        def f(r, ms, mg):
            i = inr(ms) & (m > 0); mb = B.tot(ms, mg); a = [(A1.wmed(mb[j], m[j]), A1.wmed(r[j], m[j])) for j in (np.flatnonzero(i & (cl == c)) for c in range(6)) if len(j) >= 5]; a = np.array(a); return np.polyfit(a[:, 0], a[:, 1], 1)[0]
        return f
    seen = two(p["S"], level(w)), two(p["S"], climb(w)); D = {}
    for pic in ("light", "light1"): D[pic] = shifted(dict(t, lw=B.built(t, pic)), F, reps=2); a = two(D[pic], level(w)), two(D[pic], climb(w)); R[pic] = dict(L1=a[0] - seen[0], L2=a[1] - seen[1], a0=a[0], climb=a[1])
    e = np.array([[two(p["S"], climb(w * m), 1), two(p["S"], level(w * m), 1)] for m in boot(len(w), 100, 4)]).std(0, ddof=1); R.update(climb_seen=seen[1], a0_seen=seen[0], eclimb=e[0], classes=[int((inr(t["ms"]) & (cl == c)).sum()) for c in range(6)]); save("halos_" + which, R)
def rows(which):
    gate(); T, fn = levels(); mk = lambda **k: alfalfa(fn, **k) if which == "A" else fashi(T, fn, **k); t = mk(); R = {}
    def a(t, **kw): r = rootw(net(t, False, **kw)[:, 0, 0], t["lw"]); return level(t["wt"])(r, t["ms"], t["mg"])
    b = R["as read"] = a(t)
    for n, kw in (("hydrogen radius +0.05 dex", dict(rh=.05)), ("hydrogen radius -0.05 dex", dict(rh=-.05)), ("own motion 6 km/s", dict(own=6.)), ("own motion 12 km/s", dict(own=12.)), ("star discs +0.05 dex", dict(sz=.05)), ("star discs -0.05 dex", dict(sz=-.05))): R[n] = a(t, **kw)
    k = inr(t["ms"]); v = t["w1"] - np.nanmedian((t["w1"] - t["ms"])[k]); g = np.isfinite(v); R["W1 star masses, middle on r's"] = a({q: x[g] for q, x in dict(t, ms=v).items()}); t0 = mk(level=False); R["masses and sizes not levelled by tilt"] = a(t0); w = lambda t: level(t["wt"])(rootr(t, t["ms"], t["mg"]), t["ms"], t["mg"]); R["RULE as read"], R["RULE, not levelled"] = w(t), w(t0)
    if which == "A": t1 = dict(t, W=t["W"] * (1 + t["D"] * H0 / A1.CL)); t1["lw"] = L(t1["W"]); R["widths left as ALFALFA lists them"], R["RULE, widths left as listed"] = a(t1), w(t1)
    save("rows_" + which, R)
def after():
    """no vote: sources both surveys list. Are ALFALFA's widths, put at rest, the widths FASHI lists; and what a0 do the same FASHI discs give with either width"""
    gate(); X = pd.read_csv(os.path.join(B.EXT, "fashi_dr2_2026_10_18", "fashi_alfalfa.csv")); X.columns = [c.strip() for c in X.columns]; T, fn = levels(); t = fashi(T, fn); P = Q.mend(T); X = X.drop_duplicates("FASHI_ID").set_index("FASHI_ID"); say("After the reading, no vote: sources that both surveys list")
    k = (P["i"] >= 45) & (P["snr"] >= SN) & (P["eW"] < .1 * P["W"]) & np.isfinite(T["msS"]); ids, z = T["n"][k], T["cz"][k] / A1.CL; ra = T["ra"][k]; j = {r: i for i, r in enumerate(ra)}; i = np.array([j[r] for r in t["ra"]]); ids, z = ids[i], z[i]
    wa = X.ALFALFA_W50.reindex(ids).values / (1 + z); fr = L(X.ALFALFA_S.reindex(ids).values / X.FASHI_S.reindex(ids).values); d = L(wa) - t["lw"]; g = np.isfinite(d) & (abs(d) < .15) & inr(t["ms"]) & np.isfinite(fr); say(f"   {g.sum()} of FASHI's discs here: log width ALFALFA's at rest less FASHI's, middle {np.median(d[g]):+.4f} +- {1.2533 * np.std(d[g]) / g.sum() ** .5:.4f}; log flux {np.median(fr[g]):+.4f}")
    for a, b in ((0, 200), (200, 300), (300, 400), (400, 900)): q = g & (t["W"] >= a) & (t["W"] < b); say(f"      FASHI's width {a} to {b} km/s: {np.median(d[q]):+.4f} ({q.sum()})")
    sub = {n: v[g] for n, v in t.items()}; F = net(sub, False)[:, 0, 0]; o = np.ones(g.sum()); f = lambda x, m=o: level(m)(rootw(F, x), sub["ms"], sub["mg"]); u = dict(sub, W=wa[g], lw=L(wa[g])); a, b = f(sub["lw"]), f(u["lw"]); e = np.std([f(u["lw"], m) - f(sub["lw"], m) for m in boot(g.sum(), 200, 9)], ddof=1); say(f"   the same discs, weight one, a0 by lines built with FASHI's widths {u10(a):.3f}, with ALFALFA's {u10(b):.3f}: {b - a:+.3f} +- {e:.3f}"); u["tel"] = np.array(["A"] * g.sum()); r = [level(o)(rootr(v, v["ms"], v["mg"]), v["ms"], v["mg"]) for v in (sub, u)]; say(f"   by the rule of each survey: {u10(r[0]):.3f}, {u10(r[1]):.3f}: {r[1] - r[0]:+.3f}")
    A = load("net_A")["t"]; FF = load("net_F"); AA = load("net_A"); say("   ALFALFA less FASHI by lines built, masses as listed, FASHI's discs given ALFALFA's mix")
    ra_, rf = AA["S"][0][0][0], FF["S"][0][0][0]; tf = FF["t"]; ki, kf = inr(A["ms"]), inr(tf["ms"]); from scipy.spatial import cKDTree
    for nm, C in (("star and hydrogen mass", lambda t: np.c_[t["ms"], t["mg"]]), ("the same and distance", lambda t: np.c_[t["ms"], t["mg"], L(t["D"])]), ("the same, distance and tilt", lambda t: np.c_[t["ms"], t["mg"], L(t["D"]), t["inc"] / 100])): _, m = cKDTree(C(tf)[kf]).query(C(A)[ki], 20); v = A1.wmed(rf[kf][m].ravel(), tf["wt"][kf][m].ravel()); say(f"      {nm}: {np.median(ra_[ki]) - v:+.3f}")
    G = pd.read_csv(os.path.join(B.EXT, "fashi_dr2_2026_10_18", "fashi_dr2.csv"), usecols=["fashi_id", "ra", "dec", "distance", "rms_beam"]); uv = lambda a, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(a)), np.cos(np.radians(d)) * np.sin(np.radians(a)), np.sin(np.radians(d))]; tr = cKDTree(uv(G.ra.values, G.dec.values)); say("   ALFALFA's discs here are those without a FASHI line in LSP1's table. By how many FASHI sources of any kind lie within one degree")
    AR = alfalfa(fn, raw=True); nn = np.array([len(x) for x in tr.query_ball_point(uv(A["ra"], A["dec"]), math.radians(1.))]); rr = AA["q"][0][0][0]; near, _ = tr.query(uv(A["ra"], A["dec"])); w1 = np.ones(len(nn))
    for a, b in ((0, 1), (1, 5), (5, 10), (10, 20), (20, 999)):
        q = ki & (nn >= a) & (nn < b)
        if q.sum() > 20: e = np.std([A1.wmed(ra_[q], m[q] + 1e-12) for m in boot(len(nn), 200, 2)], ddof=1); say(f"      {a} to {b - 1}: {q.sum()} discs, a0 by lines built {u10(np.median(ra_[q])):.3f} ({e:.3f} dex), rule {u10(np.median(rr[q])):.3f}; middle width {np.median(A['W'][q]):.0f} km/s, star mass {np.median(A['ms'][q]):.2f}, S/N {np.median(A['snr'][q]):.0f}; share with a FASHI source within 2 arcmin {np.mean(near[q] < math.radians(2 / 60)):.2f}")
    dd = L(X.ALFALFA_logMH * 0 + pd.to_numeric(S1.tsv(os.path.join(S1.RR, "alfalfa_a100_haynes2018.tsv")).drop_duplicates("AGC").assign(AGC=lambda q: q.AGC.astype(int)).set_index("AGC").Dist.reindex(X.AGCNr.astype(int)), errors="coerce").values * 70) - L(G.set_index("fashi_id").distance.reindex(X.index).values * 74); q = np.isfinite(dd) & (G.set_index("fashi_id").distance.reindex(X.index).values > 30); say(f"   distances of common sources on one Hubble constant, ALFALFA's less FASHI's: {np.median(dd[q]):+.4f} dex")
    km = dict(zip(AR.ra, AR.k)); ka = np.array([km[x] for x in A["ra"]]); mf = dict(zip(T["ra"], T["sga"])); kf_ = {mf[x]: i for i, x in enumerate(tf["ra"])}; say(f"   ALFALFA's discs that stand in LWT1's FASHI table as well: {np.isin(ka, T['sga'])[ki].sum()} of {ki.sum()}"); J = np.array([(i, kf_[v]) for i, v in enumerate(ka) if v in kf_ and ki[i]]); i, l = J.T; x, y = ra_[i], rf[l]; e = np.std([A1.wmed(x, m + 1e-12) - A1.wmed(y, m + 1e-12) for m in boot(len(i), 200, 12)], ddof=1)
    say(f"   {len(i)} of them pass FASHI's cuts too, the same galaxies read twice: a0 by lines built from ALFALFA's numbers {u10(np.median(x)):.3f}, from FASHI's {u10(np.median(y)):.3f}: {np.median(x) - np.median(y):+.3f} +- {e:.3f}; ALFALFA's less FASHI's: log width {np.median(A['lw'][i] - tf['lw'][l]):+.4f}, distance {np.median(L(A['D'][i] / tf['D'][l])):+.4f}, gas mass {np.median(A['mg'][i] - tf['mg'][l]):+.4f}, star mass {np.median(A['ms'][i] - tf['ms'][l]):+.4f}"); say(f"   the rest of H1's step, these galaxies by FASHI's numbers against all of FASHI's: {np.median(y) - level(tf['wt'])(rf, tf['ms'], tf['mg']):+.3f}"); o = ki & ~np.isin(ka, list(kf_)); say(f"   ALFALFA's discs that are not among FASHI's here: {o.sum()}, a0 by lines built {u10(np.median(ra_[o])):.3f}, rule {u10(np.median(rr[o])):.3f}: against FASHI's {np.median(ra_[o]) - level(tf['wt'])(rf, tf['ms'], tf['mg']):+.3f}")
    save("after", {})
def join():
    ok, l = knowns(); say("STW1 addendum A3, second program. a0 in 1e-10 m/s^2, steps in dex; two numbers = masses as listed, errors of masses undone"); say(); say(l); say(); R = load("read"); nm = dict(A="ALFALFA", F="FASHI"); pr = lambda v, e=None: ", ".join(f"{x:+.3f}" + (f" +- {y:.3f}" if e is not None else "") for x, y in zip(v, v if e is None else e)); ua = lambda v, e: ", ".join(f"{u10(x):.3f} ({y:.3f} dex)" for x, y in zip(v, e))
    for k in "AF": o = R[k]; say(f"{nm[k]}'s discs, {o['n']}, middle distance {o['D']:.0f} Mpc: a0 by lines built {ua(o['built'], o['ebuilt'])}; by the rule {ua(o['rule'], o['erule'])}; rule less built {pr(o['rule'] - o['built'], o['ediff'])}; fall with distance, lines built {pr(o['built_fall'], o['ebuilt_fall'])}; by the rule {pr(o['rule_fall'], o['erule_fall'])}")
    say()
    for s, n in (("", "without the eight that lack proper light"), ("all", "all")):
        for k in "AF":
            o = R["C" + k + s]; say(f"Discs with curves, {n}, {o['n']}, against {nm[k]}'s like them (middle distance {o['far']:.0f} Mpc)"); say(f"   the discs themselves: by curve {u10(o['C']):.3f} ({o['eC']:.3f} dex); by lines built {ua(o['a'][0, 1], o['ea'][0, 1])}; by the rule {ua(o['a'][1, 1], o['ea'][1, 1])}"); say(f"      curve less lines built {pr(o['d'][0, 1], o['ed'][0, 1])}; curve less rule {pr(o['d'][1, 1], o['ed'][1, 1])}; rule less lines built {pr(o['rb'][1], o['erb'][1])}")
            say(f"   those like them: by lines built {ua(o['a'][0, 0], o['ea'][0, 0])}; by the rule {ua(o['a'][1, 0], o['ea'][1, 0])}"); say(f"   step, curve less those like them: lines built {pr(o['d'][0, 0], o['ed'][0, 0])}; rule {pr(o['d'][1, 0], o['ed'][1, 0])}"); say(f"   step, discs read the same way: lines built {pr(o['like'][0], o['elike'][0])}; rule {pr(o['like'][1], o['elike'][1])}")
    say(); say(f"WORDS for this program; errors: chance, then with the {SHARED} dex shared by a0 from built lines where it does not cancel"); A, F, C = R["A"], R["F"], R["CA"]
    for i, w in enumerate(("masses as listed", "errors undone")):
        a, e = A["built"][i] - F["built"][i], math.hypot(A["ebuilt"][i], F["ebuilt"][i]); say(f"   {w}: H1 {a:+.3f} +- {e:.3f}: {'SAME' if abs(a) <= .06 or abs(a) <= 2 * e else 'NOT THE SAME'}")
        a, e = C["d"][0, 0][i], C["ed"][0, 0][i]; g = math.hypot(e, SHARED); say(f"   {w}: H2 {a:+.3f} +- {e:.3f} ({g:.3f}): by chance alone {'GONE' if a < .05 or a < 2 * e else 'STANDS'}, with the shared error {'GONE' if a < .05 or a < 2 * g else 'STANDS'}")
        a, e = A["rule"][i] - A["built"][i], A["ediff"][i]; g = math.hypot(e, SHARED); wd = lambda e: "THE RULE READS LOW" if a < -.05 and a < -3 * e else "NOT SHOWN"; say(f"   {w}: H3 {a:+.3f} +- {e:.3f} ({g:.3f}): by chance alone {wd(e)}, with the shared error {wd(g)}")
        a, e = A["built_fall"][i], A["ebuilt_fall"][i]; say(f"   {w}: H4 {a:+.3f} +- {e:.3f}: {'GONE' if abs(a) <= .10 or abs(a) <= 2 * e else 'NOT GONE'}")
    say(); say("PLG1's first two lines, line against line: halos of light on the same discs, lines built and read as if seen; PLG1's errors 0.151, 0.143")
    for k in "AF":
        h = load("halos_" + k); say(f"   {nm[k]}: measured a0 {u10(h['a0_seen'][0]):.3f}, {u10(h['a0_seen'][1]):.3f}; climb {pr(h['climb_seen'], h['eclimb'])}; discs in the six classes {h['classes']}")
        for p, n in (("light", "three times the light"), ("light1", "as frozen")): q = h[p]; say(f"      {n}: a0 {u10(q['a0'][0]):.3f}, {u10(q['a0'][1]):.3f}; L1 {pr(q['L1'])} = {abs(q['L1'][0]) / .151:.2f}, {abs(q['L1'][1]) / .151:.2f} errors; L2 {pr(q['L2'])} = {abs(q['L2'][0]) / .143:.2f}, {abs(q['L2'][1]) / .143:.2f} errors: {'BOTH PASS' if max(abs(q['L1'])) <= .302 and max(abs(q['L2'])) <= .286 else 'NOT BOTH'}")
    say(); say("Rows: change of log a0 by lines built, masses as listed; ALFALFA, FASHI"); a, f = load("rows_A"), load("rows_F")
    for n in a: b = "RULE as read" if n.startswith("RULE") else "as read"; say(f"   {n:42s} " + (f"{u10(a[n]):.3f}, {u10(f[n]):.3f}" if n == b else f"{a[n] - a[b]:+.3f}" + (f", {f[n] - f[b]:+.3f}" if n in f else "")))
    say(); [say(l.rstrip()) for l in open(os.path.join(WORK, "after.txt"))]
    f = os.path.join(A1.WORK, "a3_first", ""); o = pickle.load(open(f + "read.pkl", "rb")); A, F, C, h = o["A"], o["F"], o["CA"], pickle.load(open(f + "halos_A.pkl", "rb")); say(); say("AS FIRST READ, with the table's own column taken for ALFALFA's signal to noise (it is the listed one times (W50 / 200)^0.5): replaced by the reading above"); [say("   " + l.strip()) for l in open(f + "b_stw1_a3.out") if "(b)" in l]
    say(f"   ALFALFA's discs, {A['n']}: a0 by lines built {ua(A['built'], A['ebuilt'])}; by the rule {ua(A['rule'], A['erule'])}"); say(f"   H1 {pr(A['built'] - F['built'], np.hypot(A['ebuilt'], F['ebuilt']))}; H2 {pr(C['d'][0, 0], C['ed'][0, 0])}; H3 {pr(A['rule'] - A['built'], A['ediff'])}; H4 {pr(A['built_fall'], A['ebuilt_fall'])}; halos of light three times the light L1 {pr(h['light']['L1'])}, L2 {pr(h['light']['L2'])}"); say(f"   the 910 discs in both tables, ALFALFA's numbers less FASHI's: +0.056 +- 0.008")
    say(); say(END); open(os.path.join(HERE, "b_stw1_a3.out"), "w").write("\n".join(OUT) + "\n")
HERE = os.path.dirname(os.path.abspath(__file__))
if __name__ == "__main__": globals()[sys.argv[1]](*sys.argv[2:])
