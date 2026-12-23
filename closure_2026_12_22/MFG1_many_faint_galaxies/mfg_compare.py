#!/usr/bin/env python3
"""MFG1: do the projected distances of the clusters fit a world?
  python3 -B mfg_compare.py --power [FOOT]            made-up samples from each world, no real distance is read
  python3 -B mfg_compare.py mfg_sample.json [FOOT]    the real sample (needs mfg_sample.py --open)
  add --mutate to give the brightest cluster of each galaxy the place of the faintest and so on (the words must change)
Pools: mfg_pool.py, folder $MFG_CACHE. Rules: FROZEN_CRITERIA.md. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D0 = os.environ.get("MFG_CACHE", "/tmp"); W = "LHS"; RIN = 0.15; CEN = 0.10; CS = (0, .1, .2, .3, .4)
EDGE = np.linspace(np.log(0.003), np.log(100), 141); MID = 0.5 * (EDGE[1:] + EDGE[:-1]); RB = np.exp(MID); NB = len(MID); DL = EDGE[1] - EDGE[0]
def cover(R, half):
    """part of the circle of radius R (arcsec) inside a square field of half-width half; never below 0.03 out to 1.9 half-widths, because fields are not always centred"""
    x = np.clip(half / np.maximum(R, 1e-9), 0, 1); c = np.where(R <= half, 1.0, 1 - 4 / np.pi * np.arccos(x)); return np.where(R < 1.9 * half, np.maximum(c, 0.03), 0.0)
CAL = json.load(open(os.path.join(HERE, "mfg_calibration.json"))); RUN = dict(L=0.77, H=1.07, S=1.50)     # friction factors the grids were run with; a later change of factor is read off at another mass
_H = {}
def pool(w, foot, var):
    """projected distribution (per bin in ln R) for every node of the grid"""
    k = (w, foot, var)
    if k not in _H:
        z = np.load(os.path.join(D0, f"pool_{w}_{foot}_{'base' if var == 'merged' else var}.npz")); R = z["R"]; sh = R.shape[:-1]; R = R.reshape(-1, R.shape[-1]); H = np.empty((len(R), NB), dtype=np.float32); e = np.exp(EDGE)
        core = np.broadcast_to(0.05 * 10 ** z["LR"][None, :, None, None], sh).ravel()                                   # "merged": clusters that end within 0.05 radii have become one nucleus and are taken out
        for i in range(len(R)):
            q = np.clip(e[None] / np.maximum(R[i][:, None], 1e-3), 0, 1); c = 1 - np.sqrt(1 - q * q)
            if var == "merged": c = c * (R[i][:, None] > core[i])
            c = c.mean(0); H[i] = np.diff(c); H[i, 0] += c[0]                                                            # clusters nearer than the first edge (3 pc) belong to the first bin
        H = H.reshape(*sh, NB); have = np.isfinite(z["R"][:, :, 0, 0, 0]); ok = np.argwhere(have)
        for i, j in np.argwhere(~have):                                                        # galaxies far from every sample galaxy were not run: the nearest one, in units of its radius
            a, b = ok[np.argmin(((ok - (i, j)) ** 2).sum(1))]; n = int(round((z["LR"][j] - z["LR"][b]) * np.log(10) / DL)); H[i, j] = np.roll(H[a, b], n, axis=-1)
        _H[k] = H, z["LM"], z["LR"], z["SS"], np.log10(z["MC"])
    return _H[k]
_K = {}
def rice(sig):
    """centring error: probability of bin b2 for a cluster truly in bin b1, for an error sig in kpc along each axis"""
    k = round(np.log(sig) / DL)
    if k not in _K:
        rng = np.random.default_rng(5); n = rng.normal(size=(2, 4000)) * np.exp(k * DL); out = np.empty((NB, NB), dtype=np.float32)
        for b in range(NB): d = np.log(np.hypot(RB[b] + n[0], n[1])); out[b] = np.histogram(d, EDGE)[0] / 4000 + 1e-7
        _K[k] = out / out.sum(1, keepdims=True)
    return _K[k]
class Test:
    def __init__(s, sample, foot, var="base", keep=None, dM=0.0, dR=0.0, dm=0.0, rin=RIN, cs=CS, vmax=-6.0, worlds=W):
        G = sample["galaxies"]; s.cl = [c for c in sample["clusters"] if c["V"] <= vmax and (keep is None or keep(c, G[c["gal"]]))]; s.foot, s.cs = foot, cs; s.n = len(s.cl); s.gal = np.array([c["gal"] for c in s.cl]); s.V = np.array([c["V"] for c in s.cl]); s.Re = np.array([G[c["gal"]]["Re"] * 10 ** dR for c in s.cl]); s.lm = np.log10([c["m"] for c in s.cl]) + dm
        asec = np.array([206.265 / G[c["gal"]]["D"] for c in s.cl]); half = np.array([c.get("half", 101.0 if c["src"] == "G" else 75.0) for c in s.cl]); s.win = np.array([cover(RB * a, h) for a, h in zip(asec, half)]); s.outside = RB[None] >= rin * s.Re[:, None]; s.T, s.full = {}, {}; u = RB[None] ** 2 * s.win * s.outside; u /= u.sum(1, keepdims=True)
        s.canc = s.V > -7.5
        fl = np.log10(float(var[2:])) if var[:2] == "ln" else 0.0                              # friction goes as cluster mass (but for a logarithm): friction x f is read off at mass x f
        for w in worlds:
            H, LM, LR, SS, LC = pool(w, foot, "base" if fl else var); s.SS = SS; fc = np.log10(CAL[w]["C"] / RUN[w]); T = np.empty((s.n, len(SS), NB))
            for j, c in enumerate(s.cl):
                g = G[c["gal"]]; a = np.exp(-0.5 * ((LM - g["logM"] - dM) / np.hypot(g["eM"], 0.15)) ** 2); b = np.exp(-0.5 * ((LR - np.log10(g["Re"]) - dR) / np.hypot(g["eR"], 0.08)) ** 2); q = np.clip((s.lm[j] + fl + fc - LC[0]) / (LC[1] - LC[0]), 0, len(LC) - 1.001); i = int(q); fr = q - i
                h = H[:, :, :, i] * (1 - fr) + H[:, :, :, i + 1] * fr; T[j] = np.einsum("a,b,abst->st", a / a.sum(), b / b.sum(), h) @ rice(CEN * s.Re[j]) + 1e-6
            s.full[w] = T * s.win[:, None]; t = T * (s.win * s.outside)[:, None]; s.q = getattr(s, "q", {}); s.q[w] = t.sum(2) / (s.full[w].sum(2) + (np.clip(1 - T.sum(2), 0, 1) if var == "merged" else 0)); t = t / t.sum(2, keepdims=True)
            cj = np.array(cs)[None, None, :, None] * s.canc[:, None, None, None]; s.T[w] = np.log(np.maximum((1 - cj) * t[:, :, None] + cj * u[:, None, None], 1e-12)).reshape(s.n, -1, NB).astype(np.float32)
        s.x = np.log(RB[None] / s.Re[:, None]); s.rb = np.digitize(np.exp(s.x), (0.5, 1, 2)); s.mb = np.digitize(s.lm, (np.log10(1.5e5), np.log10(4e5)))
    def ll(s, w, idx, use=None):
        """-2 ln L for every (start size, stray share); idx: (samples, clusters) bins, -1 for a cluster not used"""
        t = np.zeros((len(idx), s.T[w].shape[1]));
        for j in range(s.n):
            ok = idx[:, j] >= 0; t[ok] -= 2 * s.T[w][j][:, idx[ok, j]].T
        return t
    def draw(s, w, k, n, rng, use):
        idx = np.full((n, s.n), -1)
        for j in np.flatnonzero(use): p = np.exp(s.T[w][j, k]); c = np.cumsum(p); idx[:, j] = np.searchsorted(c / c[-1], rng.random(n))
        return np.minimum(idx, NB - 1)
    def count(s, idx):
        O = np.zeros((len(idx), 3, 4))
        for j in range(s.n): ok = idx[:, j] >= 0; np.add.at(O, (np.flatnonzero(ok), s.mb[j], s.rb[j][idx[ok, j]]), 1)
        return O
    def expect(s, w, use):
        """expected counts for every (start size, stray share)"""
        E = np.zeros((s.T[w].shape[1], 3, 4))
        for j in np.flatnonzero(use):
            p = np.exp(s.T[w][j])
            for b in range(4): E[:, s.mb[j], b] += p[:, s.rb[j] == b].sum(1)
        return E
    def grade(s, w, idx, use, rng, nsim=2000):
        L = s.ll(w, idx[None]); k = int(L[0].argmin()); E = s.expect(w, use); X = lambda O, k: ((O - E[k]) ** 2 / (E[k] + 0.3)).sum((1, 2)); D = s.draw(w, k, nsim, rng, use); kk = s.ll(w, D).argmin(1); sim = X(s.count(D), kk); obs = X(s.count(idx[None]), np.array([k]))[0]
        return dict(k=k, s=float(s.SS[k // len(s.cs)]), c=s.cs[k % len(s.cs)], L=float(L[0, k]), p=float((sim >= obs).mean()), X=float(obs), O=s.count(idx[None])[0], E=E[k])
    def bins(s): return np.array([np.clip(np.searchsorted(EDGE, np.log(max(c["R"], 0.0031))) - 1, 0, NB - 1) for c in s.cl])
word = lambda p: "HOLDS" if p >= 0.05 else "STRAINED" if p >= 0.0027 else "FAILS"
def pair(d): return "CANNOT TELL" if abs(d) < 6 else "PREFERRED"
def power(foot, sample):
    t = Test(sample, foot); rng = np.random.default_rng(3); use = np.ones(t.n, bool); nc = len(t.cs); print(f"\n{foot}: {t.n} clusters in {len(set(t.gal))} galaxies; clusters with a stray share allowed: {t.canc.sum()}")
    for w in W:
        print("  median projected distance over Re, light | middle | heavy clusters, by start size:", w, "; ".join(f"s {x:g}: " + " ".join("%.2f" % np.median([np.exp(np.interp(0.5, np.cumsum(t.full[w][j, i]) / t.full[w][j, i].sum(), t.x[j])) for j in np.flatnonzero(t.mb == b)]) for b in range(3)) for i, x in enumerate(t.SS)))
        print("     share of clusters that should be outside 0.15 Re:", " ".join("%.2f" % x for x in t.q[w].mean(0)))
    for w in W:
        for i in (1, 2, 3, 4):
            D = t.draw(w, i * nc + 1, 400, rng, use); L = {v: t.ll(v, D).min(1) for v in W}; print(f"  truth {w} with starts s = {t.SS[i]:g}, stray share 0.1: " + "; ".join(f"against {v}: median lead {np.median(L[v] - L[w]):+.1f}, right {np.mean(L[v] - L[w] >= 6):.2f}, wrong {np.mean(L[v] - L[w] <= -6):.3f}" for v in W if v != w))
            g = {v: np.mean([t.grade(v, D[a], use, rng, 200)["p"] < 0.0027 for a in range(12)]) for v in W}; print("       FAILS in this share of 12 made-up samples: " + ", ".join(f"{v} {g[v]:.2f}" for v in W))
def born(t, w, g=0.2):
    """information: heavy clusters born closer in, start size s (m / 2e5)^-g for every cluster"""
    x = np.log(t.SS); nc = len(t.cs); T = np.empty_like(t.T[w])
    for j in range(t.n):
        for i in range(len(x)): q = np.clip(np.interp(x[i] - g * np.log(10) * (t.lm[j] - np.log10(2e5)), x, np.arange(len(x))), 0, len(x) - 1.001); a = int(q); f = q - a; T[j, i * nc:(i + 1) * nc] = np.log((1 - f) * np.exp(t.T[w][j, a * nc:(a + 1) * nc]) + f * np.exp(t.T[w][j, (a + 1) * nc:(a + 2) * nc]))
    return T
def mixture(P, n=300):
    """any mixture of start sizes: best weights by the usual iteration. P: (clusters, starts) likelihoods; returns -2 ln L and weights"""
    v = np.full(P.shape[1], 1 / P.shape[1])
    for _ in range(n): r = P * v; v = (r / r.sum(1, keepdims=True)).mean(0)
    return -2 * np.log(P @ v).sum(), v
def mixed(t, w, idx, rng, nsim=300):
    """world word with any mixture of starts (share of strays as in the grid)"""
    nc = len(t.cs); ns = len(t.SS); J = np.arange(t.n); lk = lambda ix: np.exp(t.T[w][J, :, ix]).reshape(t.n, ns, nc)
    def fit(ix): p = lk(ix); r = [mixture(p[:, :, c]) for c in range(nc)]; c = int(np.argmin([a[0] for a in r])); return r[c][0], c, r[c][1]
    L, c, v = fit(idx); E = np.zeros((3, 4)); D = np.empty((nsim, t.n), int)
    def exp_(c, v):
        p = np.einsum("jsb,s->jb", np.exp(t.T[w]).reshape(t.n, ns, nc, NB)[:, :, c], v); E = np.zeros((3, 4))
        for j in range(t.n): np.add.at(E, (t.mb[j], t.rb[j]), p[j])
        return E, p
    E, p = exp_(c, v); X = lambda ix, E: ((t.count(ix[None])[0] - E) ** 2 / (E + 0.3)).sum(); obs = X(idx, E); cs = np.cumsum(p, 1); D = np.array([[np.searchsorted(cs[j] / cs[j, -1], u) for j, u in enumerate(rng.random(t.n))] for _ in range(nsim)]).clip(0, NB - 1); sim = []
    for d in D: _, c2, v2 = fit(d); sim.append(X(d, exp_(c2, v2)[0]))
    return L, float((np.array(sim) >= obs).mean()), v, t.cs[c]
def middle(t, w, g, idx, seen, gseen, rng, nsim=4000):
    """galaxies that must show something in the middle, against what is seen there. L too: the long runs take clusters in to about 0.02 to 0.1 radii, where they meet (DEPARTURES D3)"""
    k = g["k"]; i, c = k // len(t.cs), t.cs[k % len(t.cs)]; q = np.clip(t.q[w][:, i], 1e-3, 1); J = np.arange(t.n); mix = np.exp(t.T[w][J, k, idx]); pure = np.exp(t.T[w][J, i * len(t.cs), idx]); real = np.where(t.canc, np.clip((1 - c) * pure / mix, 0, 1), 1.0); N = (rng.geometric(q, (nsim, t.n)) - 1) * (rng.random((nsim, t.n)) < real); gal = sorted(set(t.gal)); M = np.array([[(N[:, t.gal == a] > 0).any(1)] for a in gal])[:, 0].sum(0); tot = N.sum(1)
    p = float((M <= gseen).mean()); pc = float((tot <= seen).mean()); return dict(p=p, p_if_separate=pc, clusters=float(np.median(tot)), galaxies=float(np.median(M)), word="FINE" if p >= 0.05 else "STRAINED IN THE MIDDLE" if p >= 0.0027 else "NEEDS MORE IN THE MIDDLE THAN IS SEEN")
def verdict(sample, foot, mutate=False, show=True, seed=11, **kw):
    t = Test(sample, foot, **kw); b0 = t.bins()
    if mutate:                                                                                # the places of a galaxy's clusters handed out in the reverse order of brightness
        for a in set(t.gal): j = np.flatnonzero(t.gal == a); o = j[np.argsort(t.V[j])]; b0[o] = b0[o[::-1]]
    R = np.array([c["R"] for c in t.cl]); use = R >= RIN * t.Re; idx = np.where(use, np.maximum(b0, [np.flatnonzero(x)[0] for x in t.outside]), -1); lost = use & (t.win[np.arange(t.n), b0] <= 0); idx[lost] = -1; use &= ~lost; rng = np.random.default_rng(seed); names = np.array(sorted(set(t.gal))); G = {w: t.grade(w, idx, use, rng) for w in W}
    A = sample.get("all", sample["clusters"]); mid = [c for c in A if c["V"] <= -6 and c["R"] < RIN * sample["galaxies"][c["gal"]]["Re"] * 10 ** kw.get("dR", 0) and c["gal"] in names]; sub = Test.__new__(Test); sub.__dict__ = dict(t.__dict__); ju = np.flatnonzero(use); sub.n = len(ju); sub.gal = t.gal[ju]; sub.canc = t.canc[ju]; sub.cl = [t.cl[j] for j in ju]; sub.q = {w: t.q[w][ju] for w in W}; sub.T = {w: t.T[w][ju] for w in W}; sub.rb, sub.mb, sub.lm = t.rb[ju], t.mb[ju], t.lm[ju]; ix = idx[ju]
    M = {w: middle(sub, w, G[w], ix, len(mid), len({c["gal"] for c in mid}), rng) for w in W}; out = dict(n=int(use.sum()), lost=int(lost.sum()), world={w: word(G[w]["p"]) for w in W}, mid={w: M[w]["word"] for w in W}, pair={}, detail=G, middle=M, seen=[len(mid), len({c["gal"] for c in mid})]); per = {w: -2 * sub.T[w][np.arange(sub.n), :, ix] for w in W}; pick = [np.flatnonzero(sub.gal == a) for a in sorted(set(sub.gal))]
    boots = [np.concatenate([pick[i] for i in rng.integers(0, len(pick), len(pick))]) for _ in range(1000)]; B = {w: np.array([per[w][x].sum(0).min() for x in boots]) for w in W}
    for a, b in (("L", "H"), ("L", "S"), ("H", "S")): d = G[b]["L"] - G[a]["L"]; sh = float(np.mean((B[b] - B[a]) * np.sign(d) > 0)); out["pair"][a + b] = (("CANNOT TELL" if abs(d) < 6 else (a if d > 0 else b) + (" PREFERRED" if sh >= 0.95 else " LEANS")), round(float(d), 1), round(sh, 3))
    if show:
        print(f"  {out['n']} clusters outside 0.15 Re ({out['lost']} outside the assumed field, not used); in the middle {out['seen'][0]} clusters in {out['seen'][1]} galaxies")
        for w in W: g = G[w]; print(f"  {w}: {out['world'][w]:8s} p {g['p']:.4f}, start size {g['s']:g}, stray share {g['c']:g}, -2 ln L {g['L']:.1f}; middle: {M[w]['word']} (p {M[w]['p']:.4f}; needs {M[w]['clusters']:.0f} clusters, {M[w]['galaxies']:.0f} galaxies)"); print("       expected light " + " ".join("%.1f" % x for x in g["E"][0]) + " | middle " + " ".join("%.1f" % x for x in g["E"][1]) + " | heavy " + " ".join("%.1f" % x for x in g["E"][2]))
        print("     counted light " + " ".join("%d" % x for x in G["L"]["O"][0]) + " | middle " + " ".join("%d" % x for x in G["L"]["O"][1]) + " | heavy " + " ".join("%d" % x for x in G["L"]["O"][2]) + "   (0.15 to 0.5, to 1, to 2, above 2 effective radii)"); print("  pairs:", "; ".join(f"{k[0]} against {k[1]}: {v[0]} ({v[1]:+.1f}, same sign in {v[2]:.3f} of redraws)" for k, v in out["pair"].items()))
    return out, sub, ix
VARS = [("friction x 0.67", dict(var="ln0.67")), ("friction x 1.5", dict(var="ln1.5")), ("hydrogen added", dict(var="gas")), ("Sersic 0.6", dict(var="n0.6")), ("Sersic 1.1", dict(var="n1.1")), ("stellar masses x 2", dict(dM=0.3)), ("stellar masses / 2", dict(dM=-0.3)), ("radii x 1.25", dict(dR=0.097)), ("radii / 1.25", dict(dR=-0.097)), ("sunken clusters merged and taken out", dict(var="merged")), ("no strays", dict(cs=(0,))), ("M_V -7 or brighter", dict(vmax=-7.0)), ("lonely galaxies", dict(keep=lambda c, g: g["th"] < 1)), ("only Georgiev", dict(keep=lambda c, g: c["src"] == "G")), ("without UGCA 86", dict(keep=lambda c, g: "UGCA086" not in c["gal"].replace(" ", "")))]
if __name__ == "__main__":
    feet = [a for a in sys.argv[1:] if a in ("canonical", "alt")] or ["canonical", "alt"]
    if "--power" in sys.argv:
        sample = json.load(open(os.path.join(HERE, "mfg_sample_blind.json")))
        for foot in feet: power(foot, sample)
    else:
        sample = json.load(open(os.path.join(HERE, sys.argv[1]))); mut = "--mutate" in sys.argv; res = {}
        for foot in feet:
            print(f"\n=== {foot}{' (places handed out in reverse order of brightness)' if mut else ''}"); base, t, ix = verdict(sample, foot, mut); ids = [c["id"] for c in t.cl]; res[foot] = {k: v for k, v in base.items() if k not in ("detail",)}
            if mut: continue
            rng = np.random.default_rng(7); flat = lambda o: [o["world"][w] for w in W] + [o["mid"][w] for w in W] + [v[0] for v in o["pair"].values()]; f0 = flat(base); lab = ["L", "H", "S", "middle L", "middle H", "middle S", "L-H", "L-S", "H-S"]; changed = {}
            for nm, kw in VARS:
                try: o, _, _ = verdict(sample, foot, show=False, **kw)
                except FileNotFoundError: print(f"  {nm}: grid missing"); continue
                f = flat(o); diff = [f"{l}: {b}" for l, a, b in zip(lab, f0, f) if a != b]; [changed.setdefault(l, []).append(nm) for l, a, b in zip(lab, f0, f) if a != b]
                print(f"  {nm} ({o['n']} clusters): p " + ", ".join(f"{w} {o['detail'][w]['p']:.4f} (s {o['detail'][w]['s']:g})" for w in W) + "; middle p " + ", ".join(f"{o['middle'][w]['p']:.4f}" for w in W) + "; leads " + ", ".join(f"{k} {v[1]:+.1f}" for k, v in o["pair"].items()) + ("; CHANGES " + "; ".join(diff) if diff else "; same words"), flush=True)
            X = {w: mixed(t, w, ix, rng) for w in W}; wd = {w: word(X[w][1]) for w in W}; print("  any mixture of starts: " + "; ".join(f"{w} {wd[w]} (p {X[w][1]:.3f}, weights {' '.join('%.2f' % v for v in X[w][2])}, strays {X[w][3]:g})" for w in W) + "; leads " + ", ".join(f"{a}{b} {X[b][0] - X[a][0]:+.1f}" for a, b in ("LH", "LS", "HS")))
            for i, w in enumerate(W):
                if wd[w] != f0[i]: changed.setdefault(w, []).append("any mixture of starts")
            for a, b in ("LH", "LS", "HS"):
                d = X[b][0] - X[a][0]; old = base["pair"][a + b]
                if (abs(d) < 6) != (old[0] == "CANNOT TELL") or (abs(d) >= 6 and np.sign(d) != np.sign(old[1])): changed.setdefault(f"{a}-{b}", []).append("any mixture of starts")
            for l in lab: print(f"  {l}: {f0[lab.index(l)]}{' [FRAGILE: ' + ', '.join(changed[l]) + ']' if l in changed else ' [steady]'}")
            for fac in (1.7, 2.4, 4.0):                                                          # information: form B's own action as lane FRB1 reads it, a movable halo's wake 1.7 to 4 times as strong on elongated orbits
                tt = Test(sample, foot, var=f"ln{fac}", worlds="H"); LL = (-2 * tt.T["H"][np.flatnonzero(np.isin([c["id"] for c in tt.cl], ids)), :, ix]).sum(0); gb = LL.min(); print(f"  information, a halo's wake {fac} times as strong (form B's action, FRB1): -2 ln L {gb:.1f} at start size {tt.SS[LL.argmin() // len(tt.cs)]:g}, against L {base['detail']['L']['L']:.1f} and H {base['detail']['H']['L']:.1f}")
            T0 = t.T; t.T = {w: born(t, w) for w in W}; L = {w: (-2 * t.T[w][np.arange(t.n), :, ix]).sum(0).min() for w in W}; t.T = T0; print("  information, heavy clusters born closer in (starts shrink as mass^-0.2): change of -2 ln L " + ", ".join(f"{w} {L[w] - base['detail'][w]['L']:+.1f}" for w in W) + "; leads " + ", ".join(f"{a}{b} {L[b] - L[a]:+.1f}" for a, b in ("LH", "LS", "HS"))); res[foot]["changed"] = changed
        json.dump(res, open(os.path.join(HERE, "mfg_words_MUTATE.json" if mut else "mfg_words.json"), "w"), indent=1, default=float)
