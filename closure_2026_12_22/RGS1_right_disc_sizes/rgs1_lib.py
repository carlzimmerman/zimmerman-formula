"""RGS1 shared: the forecasts of SYN14, SYN15, SYN16, CLF1 and CLF2 for any disc size R_d = TH50/k and measurement window 3 k R_d, and one fit for all. Each lane's stored pulls and own code are read, never written. Rules FROZEN_CRITERIA.md.
build(lane, foot, old) -> {case: [(h, F, s, D, keep), ...]}: forecast w1 (mean over the draws), spread, single draws, discs kept. old = True: k 0.941 as the lanes had it, noise by angular size. Information only; footings never pooled."""
import os, sys, math, re
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); SY = os.path.join(ROOT, "closure_2026_12_21", "SYN_joins_and_outside_equations"); S14, S15, S16 = (os.path.join(SY, x) for x in ("SYN14_real_discs", "SYN15_law_alone_bends", "SYN16_edge_and_shield")); C1 = os.path.join(ROOT, "closure_2026_12_22", "CLF1_does_the_clock_fall"); C2 = os.path.join(ROOT, "closure_2026_12_22", "CLF2_how_stiff_is_the_clock"); SDA = os.path.join(ROOT, "closure_2026_12_22", "SDA1_straight_discs_aqual"); SC = os.environ.get("RGS1_SCRATCH", "."); HS = (0.1, 0.2, 0.3); KOLD = 0.941
KAP = {h: float(re.search(rf"blur sigma 0\.14, height {h}: half-light semi-major axis ([0-9.]+)", open(os.path.join(SDA, "sda1_size.out")).read()).group(1)) for h in HS}
SH = (0.003, 0.01, 0.02, 0.04, 0.08, 0.15, 0.3, 1.0); THIN = (0.7, 0.5, 0.35, 0.2, 0.1); LAMS = (0.0, 0.5, 0.7, 0.8, 0.9, 0.95, 1.0)
class Lane:
    def __init__(s, foot, sz=1.0, ms=1.0, pl=1.0):
        src = open(S15 + "/syn15_fit.py").read().split('\nif mode == "mock":')[0].replace('open(os.path.join(HERE, f"syn15_fit_{mode}_{foot}.out"), "w")', 'open(os.devnull, "w")').replace("def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)", "def P(*a): pass"); av = sys.argv; sys.argv = ["x", "all", foot]; G = {"__name__": "g", "__file__": S15 + "/syn15_fit.py"}; exec(compile(src, "fit15", "exec"), G); sys.argv = av
        s.G, s.g, s.foot, s.FI, s.a0 = G, G["g"], foot, ("canonical", "alt").index(foot), G["A0"]; s.np = np = G["np"]; s.dA, s.RUN, s.ob, s.Mb, s.cnt, s.close, s.N, s.I, s.med, s.CS, s.T15, s.QG = (G[k] for k in ("dA", "RUN", "ob", "Mb", "cnt", "close", "N", "I", "med", "CubicSpline", "T", "QG")); s.w, s.e = G["data"]("r"); s.wi, s.ei = G["data"]("i"); s.oki = s.N["ok_i"][s.I]; s.n = len(s.w); s.bins0 = s.g["bins"].copy()
        s.TH = G["Rd"] * KOLD; s.sz, s.ms, s.pl = sz, ms, pl; s.M200, s.R200, s.rs = (s.g[k] for k in ("M200", "R200", "rs")); s.GMk = 6.6743e-11 * 1.98892e30 / 3.0856775814913673e19 ** 2; s._b = None; s._l = None; sys.path.insert(0, S15)
        from syn15_ring import sd; s.sd = sd; s.NB = sd.NB
    def Rd(s, k): return s.TH / k * s.sz                                     # kpc
    def q(s, k): return s.GMk * s.Mb * s.ms / s.Rd(k) ** 2 / s.a0
    def law3(s, k): y = s.q(k) * (1 - 4 * math.exp(-3)) / 9; return 0.5 * (y + s.np.sqrt(y ** 2 + 4 * y)) * s.a0
    def wv(s, k):
        """ring heights -> w1, window 3 k R_d"""
        np = s.np; LX = 3 * k; xx = np.linspace(-LX, LX, 201); yy = np.linspace(-14, 14, 1401); R = np.sqrt(xx[:, None] ** 2 + yy ** 2); wl = np.exp(-R); Ix = wl.sum(1); wl /= Ix[:, None]; w_ = np.sqrt(Ix / Ix.max()); X = np.stack([np.ones_like(xx), xx, np.sqrt(np.abs(xx))], 1) * w_[:, None]; return 0.5 * LX ** -0.5 / 3.75 * ((np.linalg.pinv(X)[2] * w_) @ np.einsum("jxy,xy->xj", s.sd.basis(R), wl))
    def bow(s, h, k):
        """AQUAL type, law alone: w1 per m/s^2 of outside pull, every disc"""
        np, NB = s.np, s.NB; W = s.wv(k); t = s.T15[f"{h}"]; o = []
        for r in t: m, E, S = r[2:2 + NB], r[2 + NB:2 + 2 * NB], r[2 + 2 * NB:].reshape(NB, NB); S = 0.5 * (S + S.T); S = S - np.diag(S.sum(1)); o.append(float(W @ np.linalg.pinv(S, rcond=1e-9) @ (E - m)))
        s.oo = np.array(o); return -np.exp(s.CS(np.log(s.QG), np.log(-s.oo))(np.log(np.clip(s.q(k), s.QG[0], s.QG[-1])))) / s.a0 * s.ob
    def top(s, k, sh=1.0):
        """largest pull the cold halo (paper's, times sh) can hold the disc with, m/s^2 (SYN14's)"""
        np, x, m, M = s.np, s.g["x"], s.g["m"], s.Mb * s.ms; return np.array([np.max(np.interp(x * a, x * a, m) / np.interp(R, x * a, m) * Mh * sh / ((x * a) ** 2 + (1.7 * d) ** 2)) for a, R, Mh, d in zip(s.rs, s.R200, s.M200, s.Rd(k))]) * s.g["G_"] * 1e6 / 3.0857e19 * (1 + M / (s.M200 * sh))
    def b14(s):
        if s._b is None: sys.path[:0] = [S14, os.path.join(SY, "SYN12_unequal_fall_warps")]; s._b = s.G["load"]("syn14_bend", 'if __name__ == "__main__":', {"__name__": "b", "__file__": S14 + "/syn14_bend.py"}); s._ops = s._b["ops"]
        return s._b
    def halo(s, k, g, md, sh=1.0, h=None):
        """w1 per m/s^2 of a pull on ordinary matter only, disc in a cold halo (SYN14's program); h given: SYN15's rings and push instead (law of the AQUAL type)"""
        np, b = s.np, s.b14(); b["WV"] = s.wv(k); b["ops"] = s._ops; q, Rd, M = s.q(k), s.Rd(k), s.Mb * s.ms
        if h is not None:
            NB, t2 = s.NB, s.T15[f"{h}"]; tab = np.concatenate([t2[:, 2:2 + 2 * NB], t2[:, 2 + 2 * NB:] / s.QG[:, None], 0 * t2[:, 2 + 2 * NB:]], 1); lQ = np.log(s.QG)
            def ops(q_): x = min(max(math.log(q_), lQ[0]), lQ[-1]); i = min(int(np.searchsorted(lQ, x, "right")) - 1, len(lQ) - 2); u = (x - lQ[i]) / (lQ[i + 1] - lQ[i]); return (1 - u) * tab[i] + u * tab[i + 1]
            b["ops"] = ops
        return np.array([b["bend"](q[i], M[i], Rd[i], s.M200[i] * sh, s.R200[i], s.rs[i], g, "rigid" if md == "rigid" else "live")[0] for i in range(s.n)]) * s.ob
    def live2(s, k, g, sh=1.0):
        """second program's live halo over its rigid one, disc by disc"""
        np = s.np
        if s._l is None: os.environ["SYN14R_OUT"] = SC + "/old"; sys.path.insert(0, S14 + "/repeat"); av = sys.argv; sys.argv = ["x", s.foot]; import live as L; sys.argv = av; s._l = L, dict(np.load(SC + "/old/stiff.npz")), L.M200.copy(), L.Mbar.copy()
        L, Q, M0, B0 = s._l; P = L.project(1.0, L=3 * k)[0]; L.Rd[:] = s.Rd(k) * 1e-3; L.M200[:] = M0 * sh; L.Mbar[:] = B0 * s.ms; o = np.array([L.bends(i, g, s.foot, Q, P, False)[:2] for i in range(s.n)]); return o[:, 1] / o[:, 0]
    def pack(s, a, keep): np = s.np; a = np.nan_to_num(a) * s.pl; return a.mean(1), a.std(1), a, keep
    def sizes(s, old): return [(h, KOLD if old else KAP[h]) for h in HS]
    # ---- the lanes
    def syn14(s, old, shares=(1.0,), n_=(8, 10), ln2=True):
        np = s.np; o = {}
        for h, k in ([(0.2, KOLD)] if old else s.sizes(False)):
            for sh in shares:
                held = s.med[8] * s.pl < 0.5 * s.top(k, sh)
                for g in (0.5, 1.0):
                    v = {"rigid": s.halo(k, g, "rigid", sh), "live": s.halo(k, g, "live", sh)}
                    if ln2: v["live2"] = v["rigid"] * s.live2(k, g, sh)
                    for md, u in v.items():
                        for n in n_: a = s.dA(s.RUN[n], n)[:, :, 0]; o.setdefault(f"n {n} slope {g} {md}" + (f" share {sh}" if sh != 1 else ""), []).append((h, *s.pack(a * u[:, None], held & np.isfinite(u))))
        return o
    def syn15(s, old):
        o = {}
        for h, k in s.sizes(old):
            B, l3 = s.bow(h, k), s.law3(k)
            for n in (0, 8, 10): o.setdefault(f"AQUAL n {n}", []).append((h, *s.pack(s.dA(s.RUN[n], n)[:, :, 0] * B[:, None], s.med[n] * s.pl < 0.2 * l3)))
        return o
    def syn15h(s, old, shares=SH, kinds=((0.5, "rigid"), (0.5, "live"), (1.0, "live"))):
        np = s.np; o = {}
        for h, k in ([(0.2, KOLD)] if old else s.sizes(False)):
            B, l3 = s.bow(h, k), s.law3(k)
            for sh in shares:
                tp = s.top(k, sh)
                for g, md in kinds:
                    v = s.halo(k, g, md, sh, h)
                    for n in (0, 8): u = np.where(s.med[n] < 0.5 * tp, v, B); o.setdefault(f"slope {g} {md} share {sh} n {n}", []).append((h, *s.pack(s.dA(s.RUN[n], n)[:, :, 0] * u[:, None], s.med[n] < 0.2 * l3)))
        return o
    def syn16(s, old):
        np = s.np; Z = np.load(S16 + "/pull.npz"); o = {}
        for h, k in s.sizes(old):
            B, l3 = s.bow(h, k), s.law3(k)
            for r, rd in enumerate(("own", "either", "group")):
                a = Z["dA"][:, :, r, s.FI].astype(float); g = np.linalg.norm(a, axis=2); c = Z["nc"][:, :, r] > 0; gc = np.array([np.median(x[y]) if y.any() else 0 for x, y in zip(g, c)])
                for cut, keep in (("frozen", np.median(g, 1) < 0.2 * l3), ("fair", gc < 0.2 * l3)): o.setdefault(f"{rd} {cut}", []).append((h, *s.pack(a[:, :, 0] * B[:, None], keep)))
        return o
    def syn16b(s, old):
        """shielded discs, thickness 0.2; table T [q, R_s, part, window] of rgs1_rings.py"""
        from scipy.interpolate import RegularGridInterpolator as RI
        np = s.np; Z = np.load(SC + "/shield.npz"); h, k = 0.2, KOLD if old else KAP[0.2]; T = Z["T"][:, :, :, 0 if old else 1]; lq, lr = np.log(Z["QG"]), np.log(Z["RS"]); f0, f1 = (RI((lq, lr), T[:, :, j], bounds_error=False, fill_value=None) for j in (0, 1)); q = s.q(k); o = {}; R3 = 52.7 * (s.Mb / 1e10) ** (1 / 3)
        for n in (0, 8):
            a = s.dA(s.RUN[n], n); g = np.maximum(np.linalg.norm(a, axis=2) / s.a0, 1e-7); keep = s.med[n] < 0.2 * s.law3(k); x = np.clip(np.log(q), lq[0], lq[-1])[:, None] * np.ones_like(g)
            for nm, R in [(f"s {z}", z * np.sqrt(q[:, None] / g)) for z in (0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 5)] + [("half R_3", 0.5 * (R3 / s.Rd(k))[:, None] * np.ones_like(g)), ("R_3", (R3 / s.Rd(k))[:, None] * np.ones_like(g))]:
                p = np.stack([x, np.clip(np.log(R), lr[0], lr[-1])], -1)
                for un, u in (("full", 1.0), ("slow", g / (1 + g))): o[f"n {n} {nm} {un}"] = [(h, *s.pack(a[:, :, 0] * (f0(p) + u * f1(p)) / s.a0 * s.ob[:, None], keep))]
        return o
    def clf1b(s, old):
        np = s.np; U = (np.load(S16 + "/pull.npz")["nc"][:, :, :3] == 0).all((1, 2)); o = {}
        for h, k in s.sizes(old):
            B, l3 = s.bow(h, k), s.law3(k)
            for n in (0, 8, 10): o.setdefault(f"B n {n}", []).append((h, *s.pack(s.dA(s.RUN[n], n)[:, :, 0] * B[:, None], U & (s.med[n] < 0.2 * l3))))
        return o
    def _cuts(s, a, c, l3, B, extra=False):
        np = s.np; g = np.linalg.norm(a, axis=2); lim = 0.2 * l3; md = lambda y: np.array([np.median(p[q]) if q.any() else 0 for p, q in zip(g, y)]); good = g < lim[:, None]; ng = good.sum(1); k1 = md(c) < lim
        if extra: k1 = k1 & (md(g > 0) < lim)
        for x, (m, k) in {"i": (np.ones_like(good), k1), "ii": (good, ng >= 0.5 * g.shape[1])}.items(): f = a[:, :, 0] * B[:, None]; n = np.maximum(m.sum(1), 1); av = (f * m).sum(1) / n; sd = np.sqrt((np.where(m, f - av[:, None], 0) ** 2).sum(1) / n); yield x, (av, sd, np.where(m, f, av[:, None]), k)
    def clf1c(s, old):
        np = s.np; Z = np.load(C1 + "/edges.npz"); o = {}
        for h, k in s.sizes(old):
            B, l3 = s.bow(h, k), s.law3(k)
            for j, K in enumerate(Z["KS"]):
                for x, t in s._cuts(Z["dA"][:, :, j, s.FI].astype(float), Z["nc"][:, :, j] > 0, l3, B): o.setdefault(f"C k {K:g} cut {x}", []).append((h, *t))
        return o
    def clf1d(s, old):
        np = s.np; T = np.load(SC + "/family.npz"); o = {}
        for ih, (h, k) in enumerate(s.sizes(old)):
            lq = np.log(np.clip(s.q(k), T["QG"][0], T["QG"][-1])); l3 = s.law3(k)
            for il, l in enumerate(T["LAMS"]):
                b = -np.exp(s.CS(np.log(T["QG"]), np.log(-T["b"][il, ih, :, 0 if old else 1]))(lq)) * s.ob
                for n in (0, 8, 10): v = s.dA(s.RUN[n], n); g = np.linalg.norm(v, axis=2) / s.a0; o.setdefault(f"D lam {l:g} n {n}", []).append((h, *s.pack(v[:, :, 0] / s.a0 * ((1 - l) + l * g / (1 + g)) * b[:, None], s.med[n] < 0.2 * l3)))
        return o
    def clf2(s, old):
        np = s.np; Z = np.load(C1 + "/edges.npz"); T = np.load(SC + "/old/tail.npz"); jk = int(np.argmin(np.abs(T["KV"] - 1))); jc = int(np.argmin(np.abs(Z["KS"] - 1))); near = Z["dA"][:, :, jc, s.FI].astype(float); c = Z["nc"][:, :, jc] > 0; o = {}
        for h, k in s.sizes(old):
            B, l3 = s.bow(h, k), s.law3(k)
            for im, m in enumerate(T["MU"]):
                for x, t in s._cuts(near + T["tail"][:, :, jk, im, s.FI].astype(float), c, l3, B, True): o.setdefault(f"mu_K {m:g} cut {x}", []).append((h, *t))
        return o
    # ---- the fit
    def rank(s, F, keep):
        """noise classes by strength of the forecast: lower 75 per cent, to 95, to 99, top 1 per cent of the discs kept"""
        np = s.np; r = np.zeros(s.n, int); j = np.where(keep & np.isfinite(s.w))[0]; j = j[np.argsort(np.abs(F[j]), kind="stable")]; r[j] = np.searchsorted([0.75, 0.95, 0.99], np.arange(len(j)) / len(j), side="right"); return r
    def quick(s, F, sd, keep, w):
        """SYN14's likelihood, bounds, two starts and curvature error, with the gradient written out (for the mocks; compared with its own fit in rgs1_quick.out)"""
        np = s.np; from scipy.optimize import minimize
        k = keep & np.isfinite(w) & np.isfinite(s.e) & np.isfinite(F); bn = s.rank(F, keep)[k]; w, e2, F, s2 = w[k], s.e[k] ** 2, F[k], sd[k] ** 2; LO = s.g["LO"]; best = None
        def nl(p):
            A, b, x = p[0], p[1] * 1e-4, 1 / (1 + math.exp(-p[2])); S = np.exp(2 * p[3]); c2 = np.exp(2 * p[4:8])[bn]; v = c2 + e2 + A * A * s2; vo = S + e2; ro = w - b; r = ro - A * F; l1 = math.log(1 - x) - 0.5 * (r * r / v + np.log(2 * np.pi * v)); l2 = math.log(x) - 0.5 * (ro * ro / vo + np.log(2 * np.pi * vo)); l = np.logaddexp(l1, l2); a = np.exp(l1 - l); o = 1 - a; dv = a * 0.5 * (r * r / v - 1) / v; do = o * 0.5 * (ro * ro / vo - 1) / vo
            return -l.sum(), -np.concatenate([[(a * r * F / v + dv * 2 * A * s2).sum(), 1e-4 * (a * r / v + o * ro / vo).sum(), (o * (1 - x) - a * x).sum(), (do * 2 * S).sum()], np.bincount(bn, dv * 2 * c2, 4)])
        for A_ in (0.0, 1.0):
            q = minimize(nl, np.array([A_, 0, -2.5, math.log(4e-3)] + [math.log(7e-4)] * 4), jac=True, method="L-BFGS-B", bounds=LO, options=dict(ftol=1e-10)); best = q if best is None or q.fun < best.fun - 1e-6 else best
        p = best.x.copy(); g = lambda A: -nl(np.concatenate([[A], p[1:]]))[0]; h = 0.02; L0 = g(p[0])
        for _ in range(12):
            d = 2 * L0 - g(p[0] + h) - g(p[0] - h); er = h / math.sqrt(max(d, 1e-9)); done = 0.6 < er / h < 1.6; h = min(max(er, 1e-5), 50)
            if done: break
        return p[0], er
    def fit(s, F, sd, keep, flips=0, rng=None, w=None, e=None, old=False): s.g["bins"] = s.bins0 if old else s.rank(F, keep); return s.g["fit"](s.w if w is None else w, s.e if e is None else e, F, sd, keep, flips, rng)
LANES = {"syn14": "syn14", "syn15": "syn15", "syn15h": "syn15h", "syn16": "syn16", "syn16b": "syn16b", "clf1b": "clf1b", "clf1c": "clf1c", "clf1d": "clf1d", "clf2": "clf2"}
