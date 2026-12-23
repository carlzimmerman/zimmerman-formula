"""BRK1 blind: companions split by star mass round lone hosts, on the sky and in the simulation; the simulation reweighted for braking (each own companion) and for lighter halos (each host)."""
from bb_common import *
from bb_family import WORLDS, A0, family
from bb_model import KG
from scipy.interpolate import PchipInterpolator, RegularGridInterpolator
SM = L.SM; HG = np.round(np.arange(-.50, .1001, .05), 2); NB, NBOX, ND = 200, 200, 3; SB = np.arange(10.6, 11.7001, .05); FAC = L.AR / L.ARG
FG = np.array([0, .04, .08, .13, .2, .28, .38, .5, .67, .85, 1., 1.2, 1.5, 1.9, 2.4, 3.1, 4., 5.5]); NOB = ("none", "stars", "stars x10")
mc, xc = (MUE[1:] + MUE[:-1]) / 2, (XE[1:] + XE[:-1]) / 2


def logs(N0, K=None):
    """ln number at any halo braking, between the computed ones; N0: world, host mass, mass ratio, distance"""
    y = np.log(N0[:len(KG)] + .01 * N0[0] + 1e-6); return PchipInterpolator(np.sqrt(KG), y, axis=0)(np.sqrt(K))


def lnw(var, A):
    """ln N(world) / N(ordinary) for f in FG and the three worlds without braking. var 'smooth': the main orbits, their Monte Carlo noise smoothed by a fourth-order curve in sqrt(K) per bin"""
    N = family("main" if var == "smooth" else var)[0]
    if var == "smooth":
        y = np.log(N[:len(KG)] + .01 * N[0] + 1e-6); V = np.vander(np.sqrt(KG), 5); N = np.r_[np.maximum(np.exp((V @ np.linalg.lstsq(V, y.reshape(len(KG), -1), rcond=None)[0]).reshape(y.shape)) - .01 * N[0] - 1e-6, 0), N[len(KG):]]
    ref = logs(N, A); e = .01 * N[0] + 1e-6
    return np.array([np.clip(logs(N, min(f * A, KG[-1])) - ref, -6, 6) for f in FG] + [np.log(N[len(KG)] + e) - ref, np.log(N[0] + e) - ref, np.log(N[len(KG) + 1] + e) - ref])


def skyhosts(s, hw=True, red=None):
    H = sky(s); k = np.flatnonzero(H["iso"] if red is None else H["iso"] & (H["red"] == red)); return H, k, (H["wh"][k] if hw else np.ones(len(k)))


def skymix(s, hw=True, red=None):
    H, k, w = skyhosts(s, hw, red); return np.histogram(H["lm"][k], SB, weights=w)[0]


def bluesh(s, hw=True):
    H, k, w = skyhosts(s, hw); b = np.digitize(H["lm"][k], L.BB) - 1; return np.array([(w * ~H["red"][k])[b == i].sum() / w[b == i].sum() for i in range(len(L.BB) - 1)])


def skycounts(s, hw=True, red=None):
    """companions by star mass on the sky: per host, class x companion bin x ring, (1 + NB) draws. The first function here that looks at companions' masses on the sky."""
    H, k, w = skyhosts(s, hw, red); q = (np.abs(H["dv"]) < 1500) & (H["lmj"] >= CB[0]) & (H["lmj"] < CB[-1]); cb = np.digitize(H["lmj"][q], CB) - 1; rg = L.ringof(H["R"][q]); g = rg >= 0; n = len(H["h"])
    K = np.bincount(H["I"][q][g] * 30 + cb[g] * 6 + rg[g], H["w"][q][g], n * 30).reshape(n, 5, 6)[k]; K = K[..., :5] - K[..., 5:] * FAC; c = np.digitize(H["lm"][k], L.MB) - 1
    M = np.vstack([np.ones(len(k)), np.random.default_rng([77, SM.index(s)]).poisson(1., (NB, n))[:, k]]) * w; out = np.zeros((NB + 1, 3, 5, 5))
    for i in range(3): u = c == i; out[:, i] = np.tensordot(M[:, u], K[u], (1, 0)) / M[:, u].sum(1)[:, None, None]
    return out


def collect(S, area=2720., hw=True, own=None, nd=ND):
    """lone hosts of the simulation (all draws and lines of sight together) and their companions"""
    from numpy import concatenate as cat
    R = {}; W = world(); host = S["host"]; up = S["up"]; ide = S["id"]; cen = S["cen"]
    for s in SM:
        ho, pa = [], []; n0 = 0
        for n in range(nd):
            lm, low = L.remap(S["lm"], S["V"], L.number(W, s, area)); ms = np.random.default_rng([5, n]).random(len(lm)) < L.MEAS
            for o, P in zip(L.simsample(S, lm, s, seed=n), S["P"]):
                g = o["g"]; b = L.bluest(S, o, bluesh(s, hw), None, n); idx = np.full(len(host), -1); idx[o["u"]] = np.arange(len(g)) + n0; n0 += len(g); ho.append((o["lm"], np.log10(S["Mv"][g]), cen[g], S["cell"][g], b))
                I, J = P["I"], P["J"]; q = np.flatnonzero((idx[I] >= 0) & ms[J] & (np.abs(P["dv"]) < 1500)); q = q[(lm[J[q]] >= max(L.LC[s], CB[0])) & (lm[J[q]] < CB[-1])]; rg = L.ringof(P["R"][q]); q, rg = q[rg >= 0], rg[rg >= 0]; I, J = I[q], J[q]; hg = host[I]
                mine = cen[hg] & (up[J] == ide[hg]); mj = S["Mc"][J] if "Mc" in S else S["Mv"][J]
                pa.append((idx[I], (np.digitize(lm[J], CB) - 1) * 6 + rg, S["orph"][J], mine, np.log10(mj / S["Mv"][hg]).astype("f4"), (P["r3"][q] / S["Rv"][hg]).astype("f4"), lm[J].astype("f4")))
        R[s] = dict(zip(("lm", "M", "cen", "cell", "blue"), map(cat, zip(*ho)))); R[s].update(dict(zip(("i", "bin", "orph", "own", "lmu", "x", "lmj"), map(cat, zip(*pa)))))
    return R


def tilt(H, mix, sel=None):
    """weights of hosts for halos lighter by h at equal star mass: exp(-t x (halo mass less its mean at that star mass)), t set so that the class mean moves by h; star masses as on the sky in 0.05 dex. [h, host]; also hosts that carry the count, and the move reached"""
    lm, M = H["lm"], H["M"]; k = H["cen"]; r = M - np.polyval(np.polyfit(lm[k] - 11, M[k], 2), lm - 11); b = np.clip(np.digitize(lm, SB) - 1, 0, len(SB) - 2); c = np.digitize(lm, L.MB) - 1; on = np.ones(len(lm)) if sel is None else sel.astype(float); out = np.zeros((len(HG), len(lm))); ne, mv = np.zeros((2, len(HG), 3))
    def w(t, i): q = on * (c == i) * np.exp(np.clip(-t * r, -50, 50)); d = np.bincount(b, q, len(mix)); return q * np.where(d > 0, mix / np.maximum(d, 1e-300), 0)[b]
    for i in range(3):
        u = w(0., i); m0 = (u * M).sum() / u.sum()
        for ih, h in enumerate(HG):
            lo, hi = -12., 25.
            for _ in range(40): t = (lo + hi) / 2; v = w(t, i); lo, hi = (t, hi) if (v * M).sum() / v.sum() > m0 + h else (lo, t)
            out[ih] += v; ne[ih, i] = v.sum() ** 2 / (v ** 2).sum(); mv[ih, i] = (v * M).sum() / v.sum() - m0
    return out, ne, mv


def table(R, LW, hw=True, red=None, worlds=None, relabel=None):
    """model: [world, h, (tracked, orphans), sample, class, companion bin, ring, part of the box] sums, and hosts' weight [h, sample, class, part]"""
    nW = len(LW); T = np.zeros((nW, len(HG), 2, 3, 3, 5, 6, 27)); D = np.zeros((len(HG), 3, 3, 27)); info = {}
    f = RegularGridInterpolator((GRID_M, mc, xc), np.moveaxis(LW, 0, -1), bounds_error=False, fill_value=None)
    for si, s in enumerate(SM):
        H = R[s]; sel = None if red is None else H["blue"] == (not red); wh, ne, mv = tilt(H, skymix(s, hw, red), sel); info[s] = (ne, mv); c = np.digitize(H["lm"], L.MB) - 1
        for ih in range(len(HG)): D[ih, si] = np.bincount(c * 27 + H["cell"], wh[ih], 81).reshape(3, 27)
        i = H["i"]; Mh = H["M"][i]; k = np.flatnonzero(H["own"]); p = np.c_[np.clip(Mh[k], GRID_M[0], GRID_M[-1]), np.clip(H["lmu"][k], mc[0], mc[-1]), np.clip(H["x"][k], xc[0], xc[-1])]; w = np.ones((nW, len(i)), "f4"); v = f(p.astype(float)); assert np.isfinite(v).all(); w[:, k] = np.exp(v).T
        ix = np.ravel_multi_index((H["orph"].astype(int), c[i], H["bin"], H["cell"][i]), (2, 3, 30, 27)); o = np.argsort(ix, kind="stable"); ix, i, w = ix[o], i[o], w[:, o]
        for ih in range(len(HG)):
            hw_ = wh[ih][i]
            for a in range(nW): T[a, ih, :, si] = np.bincount(ix, hw_ * w[a], 2 * 3 * 30 * 27).reshape(2, 3, 5, 6, 27) / L.MEAS
    return T, D, info


def finish(T, D):
    """net companions per host: real box and relative box errors from redraws of its 27 parts at f = 1, h = 0"""
    N = T[..., :5, :] - T[..., 5:, :] * FAC[:, None]; Y = N.sum(-1) / D.sum(-1)[None, :, None, :, :, None, None]; g = np.random.default_rng(9); cm = np.array([np.bincount(g.integers(0, 27, 27), minlength=27) for _ in range(NBOX)]).astype(float)
    i1, h0 = int(np.flatnonzero(FG == 1.)[0]), int(np.flatnonzero(HG == 0)[0]); B = (N[i1, h0].sum(0) @ cm.T) / (D[h0] @ cm.T)[:, :, None, None]
    return Y, np.moveaxis(B, -1, 0)                                                                # Y [world, h, orph, sample, class, bin, ring]; B [draw, sample, class, bin, ring] with all orphans
