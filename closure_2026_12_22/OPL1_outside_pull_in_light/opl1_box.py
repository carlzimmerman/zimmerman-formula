"""OPL1 step 0: could a split of lone galaxies by the pull of their surroundings tell a law with an outside pull from ordinary halos? Simulated universe only (UniverseMachine on Bolshoi-Planck, MGP1's base table); no sky data. Law world: every galaxy bends light as 1.3 star masses under F(g_N + e) - F(e), e = the Newtonian pull of all other ordinary matter at its place. Halo world: all halos in projection. Both split by an ESTIMATE of e made as a survey would make it. python3 -B opl1_box.py -> opl1_box.out, _external_data/opl1/box.npz. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, time; os.environ["OPENBLAS_NUM_THREADS"] = "1"; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.join(HERE, ".."); X_ = os.path.join(UP, "..", "_external_data"); W = os.path.join(X_, "opl1"); os.environ["MGP1_SCRATCH"] = os.path.join(X_, "sup1"); T0 = time.time(); OUT = []
for p in ("SUP1_do_two_pull_like_two", "SUP2_pairs_on_new_sky", "MGP1_many_galaxy_pairs"): sys.path.insert(0, os.path.join(UP, p))
import numpy as np; from scipy.spatial import cKDTree; from concurrent.futures import ProcessPoolExecutor; import mgp1_lib as G; from sup1_catalog import flat; from sup2_outside import dsig_e, ring, XS, A0, Gk, KMS2; FT = ("canonical", "alt"); B, K2, HZ = G.BOX, G.K2, G.HZ; ED = np.array([100, 160, 250, 400, 630, 1000.]); RC = np.sqrt(ED[1:] * ED[:-1])
def P(s): print(s, flush=True); OUT.append(s)
GT = np.array([0, .005, .01, .015, .02, .03, .04, .05, .07, .1, .15, .25]); LT = np.array([10.5, 10.8, 11.1, 11.4]); ND = 10
def tab(a):
    ft, l = a; rng = np.random.default_rng(1); u = rng.normal(size=(ND, 3)); u /= np.linalg.norm(u, axis=1)[:, None]; o = 0
    for v in u: o = o + np.array([ring(d) for d in dsig_e(XS, [(0, 0, 0)], [1.3 * 10 ** l], A0[ft], 1000., [v * (g * g / (1 + g) * A0[ft] / KMS2 + 1e-12) for g in GT])]) / ND
    return o
def signfw(x): x = np.maximum(x, 1e-4); y = np.where(np.abs(x - 1) < 1e-4, 1.0001, x); s = np.sqrt(np.abs(y * y - 1)); return (1 - np.where(y < 1, np.arccosh(1 / np.minimum(y, 1)), np.arccos(1 / np.maximum(y, 1))) / s) / (y * y - 1)
LR = np.geomspace(4, 1300, 48); PH = (np.arange(20) + .5) * np.pi / 20
def nfw(a):
    M, Rv, s = a; c = 9 * (M / 1e12) ** -.1; rs = Rv / c; A = M / (2 * np.pi * rs ** 2 * (np.log1p(c) - c / (1 + c))); out = np.zeros((len(M), 5))
    for q in range(0, len(M), 4000):
        k = slice(q, q + 4000); r = np.sqrt(LR[None, :, None] ** 2 + s[k, None, None] ** 2 - 2 * LR[None, :, None] * s[k, None, None] * np.cos(PH)); S = signfw(r / rs[k, None, None]).mean(2) * A[k, None]; f = S * LR ** 2; dl = np.diff(np.log(LR)); C = np.concatenate([S[:, :1] * LR[0] ** 2 / 2, S[:, :1] * LR[0] ** 2 / 2 + np.cumsum(.5 * (f[:, 1:] + f[:, :-1]) * dl, 1)], 1); D = 2 * C / LR ** 2 - S
        for i, x in enumerate(RC): j = np.searchsorted(LR, x) - 1; w = np.log(x / LR[j]) / np.log(LR[j + 1] / LR[j]); out[k, i] = (1 - w) * D[:, j] + w * D[:, j + 1]
    return out / 1e6
def pull(X, m, at, n=256, soft=1.):
    """Newtonian pull (km/s)^2/kpc of masses m at X (box units, periodic, mean taken out) on places at; smoothed over soft box units"""
    r = np.zeros((n,) * 3); c = X / B * n; i = np.floor(c).astype(int); f = c - i
    for a in (0, 1):
        for b in (0, 1):
            for d in (0, 1): np.add.at(r, tuple(((i + (a, b, d)) % n).T), m * np.abs(1 - a - f[:, 0]) * np.abs(1 - b - f[:, 1]) * np.abs(1 - d - f[:, 2]))
    k = 2 * np.pi * np.fft.fftfreq(n, B / n); kz = 2 * np.pi * np.fft.rfftfreq(n, B / n); K = np.meshgrid(k, k, kz, indexing="ij"); k2 = sum(q * q for q in K); k2[0, 0, 0] = 1; h = np.fft.rfftn(r) / (B / n) ** 3 * np.exp(-k2 * soft ** 2 / 2); h[0, 0, 0] = 0; o = []
    c = at / B * n; i = np.floor(c).astype(int); f = c - i
    for q in K:
        F = np.fft.irfftn(-1j * q * (-4 * np.pi * h / k2) * -1 * -1, s=(n,) * 3); v = 0
        for a in (0, 1):
            for b in (0, 1):
                for d in (0, 1): v = v + F[tuple(((i + (a, b, d)) % n).T)] * np.abs(1 - a - f[:, 0]) * np.abs(1 - b - f[:, 1]) * np.abs(1 - d - f[:, 2])
        o.append(v)
    return Gk * np.array(o).T / K2 ** 2
if __name__ == "__main__":
    g = G.simbase(); lm = g["lm"].astype(float); X3 = g["P"].astype(float) % B; M, Rv = g["M"].astype(float), g["Rv"].astype(float); cen = g["cen"]; n = len(lm)
    # known answer for the pull: one mass, 20 units away
    t = pull(np.array([[50., 60, 70]]), np.array([1e13]), np.array([[70., 60, 70], [50, 50, 70]])); d = np.array([20., 10]) * K2; P(f"pull of one mass, program over G m / r^2 at 20 and 10 units (mean density taken out): {-t[0, 0] / (Gk * 1e13 / d[0] ** 2):.3f}, {t[1, 1] / (Gk * 1e13 / d[1] ** 2):.3f}")
    gas = np.where(cen & (M > 1e13), .08 * M * (M / 1e14) ** .2, 0); mb = 1.3 * 10 ** lm; e0 = pull(X3, mb, X3); e1 = pull(X3, mb + gas, X3); rho = M * cen; e2 = pull(X3, .16 * rho, X3)      # stars and cold gas; with cluster gas; all baryons following the halos
    law = lambda e, a0: (lambda x: x / 2 + np.sqrt(x * x / 4 + x))(np.sqrt((e ** 2).sum(1)) * KMS2 / a0)
    for nm, e in (("stars and cold gas", e0), ("with hot gas of groups and clusters", e1), ("16 per cent of all halo mass", e2)): v = law(e, A0["canonical"]); P(f"true outside pull at all galaxies, {nm}: quarters {np.round(np.quantile(v, [.25, .5, .75]), 4)} a0")
    with ProcessPoolExecutor(6) as ex: tb = dict(zip([(f, l) for f in FT for l in LT], ex.map(tab, [(f, l) for f in FT for l in LT])))
    P(f"tables {time.time() - T0:.0f} s"); rng = np.random.default_rng(3); R = {k: [] for k in ("i", "ax", "est", "estn", "lm", "halo")}
    for ax in range(3):
        e = [0, 1, 2]; e.remove(ax); X = X3[:, e]; vz = (X3[:, ax] + g["V"][:, ax] / (HZ * K2) + rng.normal(0, 11, n) / (HZ * K2)) % B; kz = HZ; Lz = B * kz * 1.; Q = np.c_[X, np.minimum(vz * kz, Lz * (1 - 1e-9))]; ms = rng.random(n) < .804; big = np.flatnonzero(ms & (lm >= 10.5) & (lm < 11.4)); S = np.flatnonzero(lm >= 10.1); wrap = lambda x: x - B * np.round(x / B)
        a, m = flat(cKDTree(Q[S], boxsize=[B, B, Lz]).query_ball_point(Q[big], 1000 / K2 * 1.42, workers=4)); gg, h = big[a], S[m]; dist = np.hypot(*wrap(X[h] - X[gg]).T) * K2; dv = np.abs(wrap(vz[h] - vz[gg])) * HZ * K2; un = ~ms[h] & (dist < 300) & (lm[h] > lm[gg] - .2); bad = np.zeros(n, bool); bad[gg[un]] = True; k = (gg != h) & ms[h] & (dist < 1000) & (dv < 1000) & (lm[h] > lm[gg] - .4); c = np.bincount(gg[k], minlength=n); L = big[(c[big] == 0) & ~bad[big]]
        Y = np.zeros((n, 3)); Y[:, e] = X; Y[:, ax] = vz; s = np.flatnonzero(ms & (lm > 10.3)); a, m = flat(cKDTree(Y[s] % B, boxsize=B).query_ball_point(Y[L] % B, 25., workers=4)); d = wrap(Y[s[m]] - Y[L[a]]); r2 = (d ** 2).sum(1); q = r2 > 1.; f = 10 ** lm[s[m]] / np.maximum(r2, 1) ** 1.5 * q; est = np.sqrt(sum(np.bincount(a, f * d[:, i], len(L)) ** 2 for i in range(3))); cnt = np.bincount(a, (r2 < 25) & q, len(L)); R["i"].append(L); R["ax"].append(np.full(len(L), ax)); R["est"].append(est); R["estn"].append(cnt); R["lm"].append(lm[L])
        H = np.flatnonzero(cen & (M > 10 ** 11.3)); a, m = flat(cKDTree(X[H], boxsize=B).query_ball_point(X[L], 2000 / K2, workers=4)); zz = np.abs(wrap(X3[H[m], ax] - X3[L[a], ax])) < 25; a, m = a[zz], H[m[zz]]; of = np.hypot(*wrap(X[m] - X[L[a]]).T) * K2; ch = np.array_split(np.arange(len(m)), 60)
        with ProcessPoolExecutor(6) as ex: v = np.concatenate(list(ex.map(nfw, [(M[m[c_]], Rv[m[c_]], of[c_]) for c_ in ch])))
        R["halo"].append(np.array([np.bincount(a, v[:, i], len(L)) for i in range(5)]).T); P(f"line of sight {ax}: {len(L):,} lone galaxies ({time.time() - T0:.0f} s)")
    R = {k: np.concatenate(v) for k, v in R.items()}; np.savez(os.path.join(W, "box.npz"), e0=e0[R["i"]], e1=e1[R["i"]], e2=e2[R["i"]], **R)
    T = R; q = np.zeros(len(T["lm"]), int); bn = np.floor((T["lm"] - 10.5) / .1).astype(int)
    for est in ("est", "estn"):
        for b in np.unique(bn): k = np.flatnonzero(bn == b); q[k[np.argsort(np.argsort(T[est][k] + 1e-9 * rng.random(len(k))))]] = 0; o = np.argsort(np.argsort(T[est][k] + 1e-9 * rng.random(len(k)))); q[k] = np.minimum(3 * o // len(k), 2)
        P(f"--- thirds by {'pull of the surroundings, estimated as a survey would' if est == 'est' else 'number of neighbours within 5 units'}, same star masses in each"); hl = np.array([T["halo"][q == t].mean(0) for t in range(3)]); P(f"halo world, rings, weakest to strongest third:\n{np.round(hl, 2)}")
        for ft in FT:
            for nm, e in (("e0", e0), ("e1", e1), ("e2", e2)):
                ge = law(e[T["i"]], A0[ft]); sig = np.zeros((len(ge), 5)); lw = np.clip((T["lm"] - 10.5) / .3, 0, 2.999); j = lw.astype(int); fr = lw - j
                for r in range(5): Z = np.array([[np.interp(ge, GT, tb[(ft, l)][:, r])] for l in LT])[:, 0]; sig[:, r] = Z[j, np.arange(len(ge))] * (1 - fr) + Z[j + 1, np.arange(len(ge))] * fr
                P(f"law world, {ft}, {nm}: true pull by third {np.round([np.median(ge[q == t]) for t in range(3)], 4)} a0; rings:\n{np.round([sig[q == t].mean(0) for t in range(3)], 2)}")
    P(f"{time.time() - T0:.0f} s"); open(os.path.join(HERE, "opl1_box.out"), "w").write("\n".join(OUT) + "\n")
