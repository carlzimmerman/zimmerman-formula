"""LHL1B source S: speeds of satellites in Simba against UniverseMachine with lost galaxies moved by (q, t). PLAN.md. python3 -B lhl1b_s.py -> lhl1b_s.out, lhl1b_s.json. Information only; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, json; sys.dont_write_bytecode = True; os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np, h5py
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); EXT = os.path.join(REPO, "_external_data"); G = 4.30091727e-6
RAT = np.array([[.73 / .46, .80 / .48, .74 / .63, .78 / 1.06, .93 / 1.22], [.84 / .49, .83 / .47, .74 / .54, .68 / .78, .69 / .92], [.91 / .49, .86 / .50, .74 / .49, .67 / .49, .62 / .66]])
RB = np.array([.08, .20, .35, .60, 1.]); TT = np.arange(-.5, 2.0001, .01); CLS = ("P", "A"); QN = ("main", "one", "half"); LG = []
def P(s=""): print(s, flush=True); LG.append(s)
f_ = lambda x, d=2: " ".join(f"{v:.{d}f}" for v in np.atleast_1d(x))
def qd(d, n): m = np.array([.32, .55, .75, .92, 1.])[np.searchsorted([60, 100, 150, 250.], d, "right")]; return dict(one=1. + 0 * m, main=m, half=.5 * m)[n]
mu = lambda x: np.log1p(x) - x / (1 + x)
CG = np.linspace(1., 60, 6000)
def rhoc(z_E2, h): return 2.77536627e11 * h * h * z_E2 / 1e9            # Msun / kpc^3 physical
def rooms(X, box): return (np.floor(X % box / box * 3).astype(int).clip(0, 2) * [9, 3, 1]).sum(1)
def um():
    b = dict(np.load(EXT + "/ktp1/sc/simbase.npz").items()); z = np.load(EXT + "/lhl1b/prep.npz"); a, h, Om = .842842, .678, .307; E2 = Om / a ** 3 + 1 - Om; HZ = 100 * h * np.sqrt(E2) / 1e3; k = 1e3 * a / h; host, orp = z["host"], z["orp"]
    M, Rv, vm = b["M"].astype(float), b["Rv"].astype(float), z["v"].astype(float); y = vm ** 2 * Rv / (G * M); g = CG[CG >= 4]; g = g[g <= 40]; c = np.interp(y, .21622 * g / mu(g), g)       # floor 4, ceiling 40
    rr = np.linspace(.3, 1.5, 241)[None]; 
    def r200(i): x = np.linspace(.4, 1.2, 161)[None]; d = M[i, None] * mu(c[i, None] * x) / mu(c[i, None]) / (4 / 3 * np.pi * (x * Rv[i, None]) ** 3) / (200 * rhoc(E2, h)); j = (d > 1).sum(1).clip(1, 160); return x[0, j] * Rv[i]
    s = np.flatnonzero((host >= 0) & (b["lm"] > 9.95)); hh = host[s]; q = (b["lm"][hh] > 10.6) & b["cen"][hh]; s, hh = s[q], hh[q]; D = b["P"][s].astype(float) - b["P"][hh]; D -= 250 * np.round(D / 250); D *= k; d = np.sqrt((D ** 2).sum(1)); R2 = np.concatenate([r200(hh[i:i + 20000]) for i in range(0, len(hh), 20000)]); q = (d > 40) & (d < R2) & (d > .08 * R2); s, hh, D, d, R2 = s[q], hh[q], D[q], d[q], R2[q]
    v = b["V"][s].astype(float) - b["V"][hh] + HZ * D; v2 = (v ** 2).sum(1); Vc2 = G * M[hh] * mu(c[hh] * d / Rv[hh]) / mu(c[hh]) / d; lM = np.log10(M[hh]); f = RAT[np.clip(np.searchsorted((12, 12.7, 13.2, 14.), lM) - 1, 0, 2), np.clip(np.searchsorted([0, .15, .3, .5, .75, 1.], d / Rv[hh]) - 1, 0, 4)]
    cen = np.flatnonzero(b["cen"]); vc = lambda x: .5 * np.log(G * M[cen] * mu(c[cen] * x / Rv[cen]) / mu(c[cen]) / x)
    return dict(ls=b["lm"][s].astype(float), lh=b["lm"][hh].astype(float), x=d / R2, d=d, s2=v2 / 3 / Vc2, o=orp[s], f=f, X=b["P"][hh].astype(float), room=rooms(b["P"][hh], 250.), V=(250 / h) ** 3, hid=hh, M=M[hh]), dict(lm=b["lm"][cen].astype(float), dl=vc(80.) - vc(300.), M=M[cen]), np.sort(b["lm"].astype(float))[::-1]
def simba(rank, Vu):
    h = h5py.File(EXT + "/simba_m100n1024_s50_caesar/m100n1024_140.hdf5", "r"); g, hd = h["galaxy_data"], h["halo_data"]; at = h["simulation_attributes"].attrs; a = float(at["scale_factor"]); E2 = .3 / a ** 3 + .7; HZ = 68 * np.sqrt(E2) / 1e3; box = float(at["boxsize"]); V = (box / 1e3) ** 3
    ms = g["dicts/masses.stellar"][:].astype(float); X, v0, p, cen = g["pos"][:].astype(float), g["vel"][:].astype(float), g["parent_halo_index"][:], g["central"][:].astype(bool); Q = lambda n: hd["dicts/virial_quantities." + n][:].astype(float)
    o = np.argsort(-ms); n = np.empty(len(ms)); n[o] = np.arange(1, len(ms) + 1) * Vu / V; lm = np.interp(n, np.arange(1, len(rank) + 1), rank, right=-9.); lm[n > len(rank)] = -9.
    Mk, Rk = [Q("m%sc" % t) for t in ("2500", "500", "200")], [Q("r%sc" % t) * a for t in ("2500", "500", "200")]
    for t, M_, R_ in zip((2500, 500, 200), Mk, Rk): k = M_ > 1e12; P(f"Simba R{t}c times a against its mass: ratio {np.median((M_[k] / (4 / 3 * np.pi * t * rhoc(E2, .68))) ** (1 / 3) / R_[k]):.4f} (radii are comoving)")
    c = np.full(len(Mk[0]), -1); q = np.flatnonzero(cen); c[p[q]] = q
    def menc(H, st, r):
        M2, M5, M20 = (m[H] for m in Mk); R2, R5, R20 = (m[H] for m in Rk); bad = (M2 <= 0) | (M5 <= 0) | (R2 <= 0) | (M2 - st <= 0); L = np.log(np.maximum(np.c_[M2, M5, M20], 1.)); R = np.log(np.maximum(np.c_[R2, R5, R20], 1e-3)); lr = np.log(r); y = np.where(lr < R[:, 1], L[:, 0] + (L[:, 1] - L[:, 0]) * (lr - R[:, 0]) / (R[:, 1] - R[:, 0]), L[:, 1] + (L[:, 2] - L[:, 1]) * (lr - R[:, 1]) / (R[:, 2] - R[:, 1])); out = np.exp(y)
        rat = np.clip((M2 - st) / (M20 - st), 0, 1); xx = R2 / R20; cc = np.empty(len(H)); g_ = np.linspace(.5, 60, 600)
        for i in range(0, len(H), 5000): t = mu(g_[None] * xx[i:i + 5000, None]) / mu(g_)[None]; cc[i:i + 5000] = g_[np.abs(t - rat[i:i + 5000, None]).argmin(1)]
        inn = st + (M2 - st) * mu(cc * r / R20) / mu(cc * R2 / R20); return np.where(bad, st + (M20 - st).clip(0) * mu(6 * r / R20) / mu(6.), np.where(r < R2, inn, out)), bad
    s = np.flatnonzero(~cen & (p >= 0) & (lm > 9.95)); hh = c[p[s]]; q = hh >= 0; s, hh = s[q], hh[q]; q = lm[hh] > 10.6; s, hh = s[q], hh[q]; D = X[s] - X[hh]; D -= box * np.round(D / box); D *= a; d = np.sqrt((D ** 2).sum(1)); R2 = Rk[2][p[s]]; q = (d > 40) & (d < R2) & (d > .08 * R2); s, hh, D, d, R2 = s[q], hh[q], D[q], d[q], R2[q]; H = p[s]; m, bad = menc(H, ms[hh], d); v = v0[s] - v0[hh] + HZ * D
    P(f"Simba satellites used {len(s)}, halo profile missing in {bad.sum()}; galaxies {len(ms)}, lowest star mass on the common scale {lm[lm > 0].min():.2f}")
    q = np.flatnonzero(cen & (lm > 10.55)); f = lambda r: .5 * np.log(G * menc(p[q], ms[q], np.full(len(q), r))[0] / r); f80, f300 = f(80.), f(300.); big = Rk[2][p[q]]
    return dict(ls=lm[s], lh=lm[hh], x=d / R2, d=d, s2=(v ** 2).sum(1) / 3 / (G * m / d), o=np.zeros(len(s), bool), f=np.ones(len(s)), X=X[hh], room=rooms(X[hh], box), V=V, hid=hh, M=Mk[2][H]), dict(lm=lm[q], dl=f80 - f300, M=Mk[2][p[q]])
def cls(T, c): return (T["lh"] > 10.6) & ((T["ls"] > 10.6) & (np.abs(T["ls"] - T["lh"]) <= .5) if c == "P" else (T["ls"] > 9.95))
def table(T, k, q, NR=27):
    """by room and bin: weights, and weighted s^2 as a + b t + c t^2"""
    b = np.searchsorted(RB, T["x"][k], "right") - 1; b = np.clip(b, 0, 3); w = np.where(T["o"][k], qd(T["d"][k], q), 1.); e = np.where(T["o"][k], T["f"][k] - 1, 0.); i = T["room"][k] * 4 + b; B = lambda y: np.bincount(i, y, NR * 4).reshape(NR, 4); s = T["s2"][k] * w; return np.stack([B(w), B(s), B(2 * s * e), B(s * e * e)]), np.bincount(b, minlength=4)
def lns(S, t): return .5 * np.log((S[1] + S[2] * t + S[3] * t * t) / S[0])
def jk(S, t):
    j = np.array([lns(S.sum(1) - S[:, r], t) for r in range(S.shape[1])]); return j, np.sqrt((len(j) - 1) / len(j) * ((j - j.mean(0)) ** 2).sum(0))
def fit(y, e, SU, use=slice(None), full=False):
    """least chi-square on the grid; the common factor (sigma 0.05 in ln) solved exactly"""
    m = np.array([lns(SU, t) for t in TT]); d = (y - m)[:, use]; w = 1 / e[use] ** 2; A = (d * w).sum(1) / (w.sum() + 1 / .05 ** 2); c = ((d - A[:, None]) ** 2 * w).sum(1) + (A / .05) ** 2; i = c.argmin()
    return (TT[i], c[i], A[i], c) if full else TT[i]
def main():
    U, CU, rank = um(); S, CS = simba(rank, U["V"]); out = {}
    P("Bins of r/R200c: 0.08-0.20-0.35-0.60-1; s = speed of one direction over the pull's circular speed")
    YS = {}
    for c in CLS:
        kS, kU = cls(S, c), cls(U, c); tS, nS = table(S, kS, "one"); y = lns(tS.sum(1), 0.); jS, e = jk(tS, 0.); e = np.maximum(e, 1 / np.sqrt(6 * nS)); YS[c] = (y, e)
        P(f"\nCLASS {c}: Simba satellites by bin {nS.tolist()} in {len(np.unique(S['hid'][kS]))} hosts; s {f_(np.exp(y))} +- {f_(np.exp(y) * e)}; median log M200c {np.log10(np.median(S['M'][kS])):.2f}")
        V = S["V"] / U["V"]; no, nn = (np.histogram(U["x"][kU & U["o"]], RB)[0], np.histogram(U["x"][kU & ~U["o"]], RB)[0]); P(f"  UM by bin: orphans {no.tolist()}, others {nn.tolist()}; median log Mvir of hosts {np.log10(np.median(U['M'][kU])):.2f}"); r = lambda q: nS / (table(U, kU, q)[0].sum(1)[0] * V); er = 1 / np.sqrt(np.maximum(nS, 1)); P(f"  check (d) numbers per volume, Simba over UM: all orphans kept {f_(r('one'))}, main q {f_(r('main'))}, half {f_(r('half'))}, none {f_(nS / (nn * V))} (+- {f_(er)} counts alone)")
        z = lambda k: np.sqrt([S_ for S_ in [np.mean(U['s2'][k & (U['x'] >= a) & (U['x'] < b)]) for a, b in zip(RB[:-1], RB[1:])]]); P(f"  UM s: orphans as they are {f_(z(kU & U['o']))}, others {f_(z(kU & ~U['o']))}; mean RAT on orphans {f_([np.sqrt(np.mean(U['f'][kU & U['o'] & (U['x'] >= a) & (U['x'] < b)] ** 2)) for a, b in zip(RB[:-1], RB[1:])])}")
        for q in QN:
            tU, _ = table(U, kU, q); SU = tU.sum(1); eu = jk(tU, .7)[1]; E = np.hypot(e, eu); t, ch, A, cc = fit(y, E, SU, full=True); js = np.array([fit(jS[i], E, SU) for i in range(27)]); ju = np.array([fit(y, E, SU - tU[:, i]) for i in range(27)]); J = lambda x: float(np.sqrt(26 / 27 * ((x - x.mean()) ** 2).sum())); eS, eU = J(js), J(ju); th = cc < cc.min() + 1; t1, *_ = fit(y, E, SU, slice(1, 4), True); m = lns(SU, t); E4 = np.exp(y - m)
            # known truth: rooms of Simba's size
            rg = np.random.default_rng(20261222); L = 147.0588 * .678; tr = []; Yk = []
            keep = ~U["o"] | (rg.random(len(U["o"])) < qd(U["d"], q)); f1 = np.where(U["o"], 1 + .6 * (U["f"] - 1), 1.) ** 2
            for i in range(27):
                c0 = np.array([i // 9, i // 3 % 3, i % 3]) * 250 / 3; ins = (((U["X"] - c0) % 250) < L).all(1) & kU & keep; b = np.searchsorted(RB, U["x"][ins], "right") - 1; n = np.bincount(b, minlength=4); yy = .5 * np.log(np.bincount(b, (U["s2"] * f1)[ins], 4) / n); Yk.append(yy); tr.append(fit(yy, E, SU))
            tr = np.array(tr); eK = float(tr.std(ddof=1)); lim = int(((tr <= -.5) | (tr >= 2)).sum()); err = max(float(np.hypot(eS, eU)), eK)
            out[f"{c}|{q}"] = dict(t=float(t), err=err, eS=eS, eU=eU, eK=eK, known=float(tr.mean()), chi2=float(ch), f=float(np.exp(A)), tcut=float(t1), at_limit=lim, ratio4=float(E4[3]), s=np.exp(y).tolist(), es=(np.exp(y) * e).tolist(), um=np.exp(m).tolist())
            P(f"  q {q:4s}: t {t:+.2f} +- {err:.2f} (27 rooms of Simba {eS:.2f}, UM {eU:.2f}, known-truth scatter {eK:.2f}; chi-square + 1 gives {TT[th].min():+.2f} to {TT[th].max():+.2f}); chi-square {ch:.1f}, factor {np.exp(A):.3f}; first bin out {t1:+.2f}")
            P(f"           UM's s at t 0 {f_(np.exp(lns(SU, 0)))}, at best t {f_(np.exp(m))}, at t 1 {f_(np.exp(lns(SU, 1.)))}; Simba over UM at best t {f_(E4)}")
            P(f"           check (b): planted 0.60, back {tr.mean():+.2f} on average, {lim} of 27 rooms at a limit -> {'PASS' if abs(tr.mean() - .6) < .15 else 'FAIL'}; error of s in the rooms {f_(np.std(Yk, 0, ddof=1), 3)} against Simba's own {f_(e, 3)}")
            ok = abs(np.log(E4[3])) < max(3 * E[3], .07); P(f"           check (c): outer bin Simba over UM {E4[3]:.3f} +- {E[3]:.3f} -> {'PASS' if ok else 'FAIL'}")
    P(""); MC = [10.6, 10.9, 11.2, 11.7]; dl = []
    for a, b in zip(MC[:-1], MC[1:]): m = lambda T: np.nanmean(T["dl"][(T["lm"] >= a) & (T["lm"] < b)]); n = lambda T: ((T["lm"] >= a) & (T["lm"] < b)).sum(); dl.append(m(CS) - m(CU)); P(f"shape of the pull, centrals of log star mass {a} to {b}: ln Vc(80) - ln Vc(300): Simba {m(CS):+.3f} ({n(CS)}), UM {m(CU):+.3f} ({n(CU)}), difference {dl[-1]:+.3f}")
    out["shape"] = float(np.mean(dl)); P(f"Simba centrals without a readable halo mass, left out: {np.isnan(CS['dl']).sum()} of {len(CS['dl'])}"); P(f"mean difference {np.mean(dl):+.3f}, taken off in source C")
    pe, ae = out["P|main"]["err"], out["A|main"]["err"]; mc = "P" if pe <= .35 else "A"; dif = abs(out["P|main"]["t"] - out["A|main"]["t"]) / np.hypot(pe, ae); out["main"] = mc; P(f"main class: {mc} (error of P {pe:.2f}, line 0.35); P and A differ by {dif:.1f} errors; NO POWER: {pe > .6 and ae > .6}")
    json.dump(out, open(HERE + "/lhl1b_s.json", "w"), indent=0); open(HERE + "/lhl1b_s.out", "w").write("\n".join(LG) + "\n")
if __name__ == "__main__": np.seterr(all="ignore"); main()
