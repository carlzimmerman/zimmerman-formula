"""WBM20 step 9: hidden stars from the census of resolved companions, put into WBM18's sum. Made-up skies only; no real motion is read here.
For every star of every pair a set of companions with orbits (wbm20_hide.library), weighted by the census's population, by the chance that Gaia's cuts leave them in our lists, and by KEEP, the share of tight ones (3 to 100 au) that is left (K0 below).
argv: lib SET SEED | kick SET VARIANT FOOT | known FOOT PLANTED NSKY SEED [READ]     SET old solved new (as in WBM18)
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
from pathlib import Path
HERE = Path(__file__).resolve().parent; sys.path[:0] = [str(HERE.parent / "WBM18_a_reading_without_orbit_shapes"), str(HERE)]
from wbm18_known import *
import wbm20_hide as HD
HERE = Path(__file__).resolve().parent                              # WBM18's tools bring their own folder's name along
O20 = REPO / "_external_data" / "wbm20"; SETS = ("old", "solved", "new"); RS = {"old": 32, "new": 40, "solved": 64}; SIGC, SIGF = .08, .35
P0 = np.load(O20 / "fit.npz")["p"].copy(); P0[2] = .05          # run with separation: 0.10 +- 0.03 at 100 to 300 au, -0.04 +- 0.05 at 50 to 200 au (wbm20_rate.out); its error SIGC stays free in the fit
sh = lambda **k: np.array([P0[i] + k.get(n, 0) for i, n in enumerate(HD.NAMES)])
K0 = .25                                                        # share of tight companions left: motion changes about 0.1, visit-by-visit bends 0.07 to 0.54, fast pairs 0.2 to 0.4 (wbm20_left_*.out, wbm20_checks.out)
VAR = {"main": dict(p=P0, keep=K0), "few": dict(p=P0, keep=.10), "many": dict(p=P0, keep=.40), "all": dict(p=P0, keep=1.), "short": dict(p=sh(mu=-.34, sd=.2), keep=K0), "long": dict(p=sh(mu=.34, sd=-.2), keep=K0), "record": dict(p=np.r_[.3, .4, .05, 5.03, 2.28, 0, 0, P0[7:]], keep=K0), "heavy": dict(p=P0, keep=K0, qlo=.3), "light": dict(p=P0, keep=K0, qhi=.4), "loose": dict(p=P0, keep=K0, stab=.35), "firm": dict(p=P0, keep=K0, stab=.1), "c-": dict(p=sh(c=-.1), keep=K0), "c+": dict(p=sh(c=.1), keep=K0)}


def make_lib(name, seed=1):
    D = sample(name); n, R = len(D["s"]), RS[name]; g = np.random.default_rng([20, 9, seed, len(name)]); M = np.stack([D["M1"], D["M2"]], 1); d = np.repeat(D["d"][:, None], 2, 1); MG = HD.RC1.MG_of_mass(M); G = MG + 5 * np.log10(d / 10); t = lambda x: np.repeat(np.asarray(x, float).reshape(n, 2), R, 1).ravel()
    L = HD.library(t(d), t(np.repeat(D["s"][:, None], 2, 1)), t(MG), t(G), g); K = L["mu"] * 4.74047e-3 * t(d)[:, None]; m = t(M) / np.repeat(D["M"], 2 * R); o = dict(kx=K[:, 0], ky=K[:, 1], upm=1 + (L["up"] - 1) * m, **{k: L[k] for k in ("lP", "q", "a", "rho", "dG", "G2", "w2", "m")}); np.savez(O20 / ("lib_%s_%d.npz" % (name, seed)), **{k: v.reshape(n, 2 * R).astype(np.float32) for k, v in o.items()}); print("library", name, n, "pairs", flush=True)


class Pop:
    """hidden stars of one set in one variant: W candidates' weights, F chance that a pair of the list (before the cut on speed) has one"""
    def __init__(self, D, name, var="main", seed=1):
        V = VAR[var]; z = np.load(O20 / ("lib_%s_%d.npz" % (name, seed))); L = {k: z[k] for k in z.files}; L["s"] = D["s"][:, None]; R = L["a"].shape[1] // 2; HD.STAB, st = V.get("stab", .2), HD.STAB; w = HD.rate(L, V["p"]) / R; HD.STAB = st; w = w * (L["q"] > V.get("qlo", 0)) * (L["q"] < V.get("qhi", 2)); ps, _ = HD.passes(L, V["p"], 1.01); k = ps * np.where((L["a"] > 3) & (L["a"] < 100), V["keep"], 1); h = w * k; self.F = np.clip(h.sum(1) / np.maximum(1 - (w - h).sum(1), .2), 0, .9); self.C = np.cumsum(h, 1).astype(np.float32); self.K = (L["kx"], L["ky"]); self.up = L["upm"]; self.h, self.a = h.astype(np.float32), L["a"]

    def pick(self, i, rng): c = self.C[i]; j = np.minimum((c < (rng.random(len(i)) * c[:, -1])[:, None]).sum(1), c.shape[1] - 1); t = rng.uniform(0, 2 * np.pi, len(i)); x, y = self.K[0][i, j], self.K[1][i, j]; return np.stack([x * np.cos(t) - y * np.sin(t), x * np.sin(t) + y * np.cos(t)], 1), self.up[i, j]


def sky20(D, foot, truth, rng, pop, fs=1., shape="measured", size=SIZE, k2=1.17, scale=1., mslope=0., scat=.05):
    """WBM18's made-up sky with the census's hidden stars; fs = all: every pair has one. A pair refused by the catalogue's cuts is drawn anew with everything in it. Gives the motions and, for the first draw, which pairs passed"""
    n = len(D["s"]); out = np.full((n, 2), np.nan); todo = np.arange(n); L = D["L"]; first = None; idx = D["idx"]
    for _ in range(60):
        if not len(todo): break
        i = todo; m = len(i); law = rng.random(m) < truth; Mt = D["M"][i] * (scale + mslope * np.log(D["M"][i] / 1.4)) * (1 + scat * rng.standard_normal(m)); hid = np.arange(m) if fs == "all" else np.flatnonzero(rng.random(m) < fs * pop.F[idx[i]]); kv, up = pop.pick(idx[i[hid]], rng); Mt[hid] *= up
        st = D["s"][i] * (1 + D["eps"][i] * rng.standard_normal(m)); rM = np.sqrt(P.G * Mt * P.MSUN / W.A0[foot]) / P.KAU; r2, t2 = np.empty(m), np.empty(m)
        for tr, nm in ((False, "newton"), (True, foot)):
            g = np.flatnonzero(law == tr)
            if len(g): r2[g], t2[g] = lib(nm).draw(st[g] / rM[g], rM[g], rng, shape, size)
        vc = np.sqrt(P.G * Mt * P.MSUN / (st * P.KAU)) / 1e3; v = (np.sqrt(r2) * vc * rng.choice((-1, 1), m))[:, None] * D["u"][i] + (np.sqrt(t2) * vc * rng.choice((-1, 1), m))[:, None] * D["uo"][i]; v[hid] += kv
        z1, z2 = rng.standard_normal(m), rng.standard_normal(m); kd = D["kd"][i]; v = v + np.sqrt(k2) * kd[:, None] * np.stack([L[0][i] * z1, L[1][i] * z1 + L[2][i] * z2], 1); raw = v + D["pers"][i]; mu = raw / kd[:, None]; dm = np.hypot(*mu.T); sg = np.sqrt(D["ca"][i] * mu[:, 0] ** 2 + D["cd"][i] * mu[:, 1] ** 2) / dm; ok = dm < D["fin"][i] + 2 * sg
        if np.any(D.get("wide", False)): vt = dm * W.K * D["d0"][i] / 1e3 / D["vc0"][i]; ok &= (D["S"][i] ** 2 + D["fr2"][i] * (vt ** 2 - D["vt0"][i] ** 2) <= (.1 * np.maximum(1, vt / 2)) ** 2) | ~D["wide"][i]
        first = ok if first is None else first; out[i[ok]] = v[ok]; todo = i[~ok]
    return out, first


def smooth(D, E):
    v0, s0 = np.log(E["vc"]).mean(), np.log(E["s"]).mean(); w = 0 < np.mean(E.get("wide", 0)) < 1; a, b = lambda D: np.log(D["vc"]) - v0, lambda D: np.log(D["s"]) - s0
    X = lambda D: np.stack([np.ones(len(D["s"])), a(D), b(D), a(D) ** 2, b(D) ** 2, a(D) * b(D), np.log(D["d"] / 200)] + ([D["wide"] * 1.] if w else []), 1); return X(E), X(D)


def kick20(D, N, foot, truth, pop, reps=24, seed=2):
    """as WBM18's kick, for the census's hidden stars; and the chance that a pair with one passes the catalogue's cuts"""
    q = (np.arange(len(D["s"])) % max(1, len(D["s"]) // 15000)) == 0; E = cut(D, q); n = q.sum(); num, tot = np.zeros((3, n)), np.zeros((3, n)); tail, ps = np.zeros(n), np.zeros(n); B, NL = boost(E, foot); base = NL * (1 + truth * B)
    for i in range(reps):
        v, ok = sky20(E, foot, truth, np.random.default_rng([20, 11, seed, i]), pop, "all"); y, u = y_of(E, v, N); ps += ok; tail += (u >= UL) & (u < UT)
        for j, uc in enumerate(UCS): lo = u < uc; num[j] += lo; tot[j] += np.where(lo, y, 0)
    XE, XD = smooth(D, E); H, S = [], []; ls = lambda y: XD @ np.linalg.lstsq(XE, y, rcond=None)[0]
    for j in range(3): g = num[j] > 0; w = np.sqrt(num[j][g])[:, None]; H.append(XD @ np.linalg.lstsq(XE[g] * w, (tot[j][g] / num[j][g] - base[g])[:, None] * w, rcond=None)[0][:, 0]); S.append(np.clip(ls(num[j] / reps), .3, 1))
    F = np.exp(np.clip(XD @ poisson(XE, pop.F[E["idx"]], 1.), -20, 0)); pv = np.clip(ls(ps / reps), .2, 1); return dict(h=np.array(H), st=np.array(S), t=np.exp(np.clip(XD @ poisson(XE, tail, reps), -20, 0)), F=F * pv / (1 - F + F * pv))


def indexed(name): D = sample(name); D["idx"] = np.arange(len(D["s"])); return D


def tables(name, var, foot, make=False):
    Z = []; N = counts(); D = pop = None
    for tr in (0, 1):
        f = O20 / ("kick_%s_%s_%s%d.npz" % (name, var, foot, tr))
        if not f.exists():
            if D is None: D = indexed(name); pop = Pop(D, name, var)
            np.savez(f, **kick20(D, N, foot, tr, pop))
        Z.append(np.load(f))
    return {k: np.array([z[k] for z in Z]) for k in ("h", "st", "t", "F")}


def together(names, foot, var, shape="measured", size="main"):
    """what the fit needs for several sets in one: groups 0 old near, 1 old far, 2 solved, 3 new"""
    Ds, T, B, NL = {}, [], [], []
    for nm in names: D = indexed(nm); D["grp"] = D["grp"] if nm == "old" else np.full(len(D["s"]), {"solved": 2, "new": 3}[nm]); Ds[nm] = D; T.append(tables(nm, var, foot)); b, l = boost(D, foot, shape, size); B.append(b); NL.append(l)
    J = {k: np.concatenate([D[k] for D in Ds.values()]) for k in ("M", "s", "d", "gN", "err", "grp")}; J["L"] = tuple(np.concatenate([D["L"][i] for D in Ds.values()]) for i in range(3)); return Ds, J, {k: np.concatenate([t[k] for t in T], -1) for k in T[0]}, np.concatenate(B), np.concatenate(NL)


def fit20(D, y, u, B, T, NL, use=None, uc=UC, free_m=True, sigc=SIGC, sigf=SIGF, full=False):
    """WBM18's fit with the census's hidden stars: share of pairs = fs F (s/2 kAU)^c; c = 0 +- sigc from the census, sharpened by the fast pairs; fs of each group from the count of fast pairs (error: the count, and sigf for the mix of orbits), sharpened by the sum"""
    j = UCS.index(uc); lm = np.log(D["M"] / 1.4); ls = np.log(D["s"] / 2); o = np.isfinite(y) & np.isfinite(u); o = o if use is None else o & use; G = np.unique(D["grp"][o]); ng = len(G); gi = np.searchsorted(G, np.clip(D["grp"], G[0], G[-1])); p = np.r_[.4, 0., 0., np.ones(ng), np.ones(ng)]; on = np.r_[True, free_m, True, np.ones(2 * ng, bool)]; c0, ec = 0., sigc; f0, ef = np.ones(ng), np.full(ng, .5); seen = np.zeros(ng)
    for it in range(9):
        A = np.clip(p[3:3 + ng][gi], .7, 1.6); Fi = np.clip(mix(T["F"], p[0]), 1e-4, .9); ta = np.maximum(mix(T["t"], p[0]), 1e-9) * Fi
        if it in (0, 2, 4, 6):
            x = u / np.sqrt(A); t = o & (x >= UL) & (x < UT); cs = np.linspace(-.6, .6, 97); L = -.5 * (cs / sigc) ** 2
            for h in range(ng): q = o & (gi == h); L = L + np.array([np.sum(c * ls[q & t]) - (q & t).sum() * np.log(np.sum(ta[q] * np.exp(c * ls[q]))) for c in cs])
            w = np.exp(L - L.max()); w /= w.sum(); c0 = (w * cs).sum(); ec = np.sqrt((w * (cs - c0) ** 2).sum())
            for h in range(ng): q = o & (gi == h); seen[h] = (q & t).sum(); f0[h] = seen[h] / np.sum(ta[q] * np.exp(c0 * ls[q])); ef[h] = max(f0[h], .1) * np.sqrt(1 / max(seen[h], 1) + sigf ** 2)
        q = o & (u < uc * np.sqrt(A)); lam = A[q] * (1 + p[1] * lm[q]); base = NL[q] * (1 + p[0] * B[q]); ex = Fi[q] * np.exp(np.clip(p[2], -.6, .6) * ls[q]); f = p[3 + ng:][gi[q]]; st = np.clip(mix(T["st"][:, j], p[0]), .3, 1)[q]; hh = mix(T["h"][:, j], p[0])[q] * st * ex / (1 - np.clip(f * ex, 0, .8) * (1 - st)); one = np.eye(ng)[gi[q]]; sd = np.sqrt((lam * base) ** 2 * .95 + 1.6 * np.abs(f) * np.abs(hh) + 1e-6)
        J = np.concatenate([np.stack([lam * NL[q] * B[q], A[q] * lm[q] * base, f * hh * ls[q]], 1), one * ((1 + p[1] * lm[q]) * base)[:, None], one * hh[:, None]], 1); r = y[q] - lam * base - f * hh; W_ = J / sd[:, None]; K = W_.T @ W_; g = W_.T @ (r / sd); K[2, 2] += ec ** -2; g[2] += (c0 - p[2]) / ec ** 2; k = np.arange(ng) + 3 + ng; K[k, k] += ef ** -2; g[k] += (f0 - p[k]) / ef ** 2
        C = np.linalg.pinv(K[np.ix_(on, on)]); d = np.zeros(len(p)); d[on] = C @ g[on]; p = p + d
    e = np.zeros(len(p)); e[on] = np.sqrt(np.diag(C)); return (p, e, dict(c0=c0, ec=ec, f0=f0, ef=ef, seen=seen), q, r / sd) if full else (p, e)


def known(foot, planted, n, s0, read="main", names=SETS, **kw):
    t0 = time.time(); N = counts(); Ds, J, T, B, NL = together(names, foot, read); pops = {k: Pop(D, k, planted, seed=1) for k, D in Ds.items()}
    for tr in (0, 1):
        Q = []
        for i in range(n):
            Y = [y_of(D, sky20(D, foot, tr, np.random.default_rng([20, 31, s0 + i, tr, len(k)]), pops[k], **kw)[0], N) for k, D in Ds.items()]; y, u = (np.concatenate(x) for x in zip(*Y)); Q.append(np.r_[fit20(J, y, u, B, T, NL)])
        Q = np.array(Q); m = Q.shape[1] // 2; ng = (m - 3) // 2; b = Q[:, 0]; print("%-9s %-3s planted %-7s read %-6s truth %d: beta %.3f +- %.3f (scatter %.3f, stated %.3f) | m %.3f c %.3f | A" % ("+".join(names) if len(names) < 3 else "all", foot, planted + "".join(" %s=%s" % (k, v) for k, v in kw.items()), read, tr, b.mean(), b.std(ddof=1) / n ** .5, b.std(ddof=1), Q[:, m].mean(), Q[:, 1].mean(), Q[:, 2].mean()), Q[:, 3:3 + ng].mean(0).round(3), "fs", Q[:, 3 + ng:m].mean(0).round(2), "+-", Q[:, 3 + ng:m].std(0, ddof=1).round(2), "| %.0f s" % (time.time() - t0), flush=True); np.savez(O20 / ("known_%s_%s_%s_%s_%d_%d.npz" % ("-".join(names), foot, planted + "".join("_%s%s" % x for x in kw.items()), read, tr, s0)), Q=Q)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "lib": make_lib(a[1], int(a[2]))
    elif a[0] == "kick": T = tables(a[1], a[2], a[3]); D = sample(a[1]); w = D["gN"] / W.A0[a[3]] < 1; print("%-6s %-7s %-3s" % tuple(a[1:4]), "| share of pairs with one: weak %.3f rest %.3f" % (T["F"][0][w].mean(), T["F"][0][~w].mean()), "| adds (Newton, law) weak", T["h"][:, 1][:, w].mean(1).round(3), "rest", T["h"][:, 1][:, ~w].mean(1).round(3), "| stays", T["st"][:, 1][:, w].mean(1).round(3), "| fast", T["t"][:, w].mean(1).round(4), T["t"][:, ~w].mean(1).round(4), flush=True)
    elif a[0] == "known": kw = dict(x.split("=") for x in a[6:]); known(a[1], a[2], int(a[3]), int(a[4]), a[5] if len(a) > 5 else "main", **{k: (v if k == "shape" else float(v)) for k, v in kw.items()})
