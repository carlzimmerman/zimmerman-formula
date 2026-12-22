"""Grading by the frozen criteria, section 4. Needs BSP_CACHE with the grids.

bsp_grade.py power canonical|alt               made-up samples only (known answer A7 and planted error P3)
bsp_grade.py grade canonical|alt FILE.json     FILE: {cluster id: projected distance / half-light radius of the sample file}
Information only: adopts nothing. kappa = 1/2, 5.41 and L* are FITTED.
"""
import json
import os
import sys
import time
import bsp_model as B
import bsp_sample as Q
import bsp_grid as GR
import numpy as np

W = B.WORLDS
CG = np.arange(0, 0.401, 0.05)
IN, NB = Q.IN, len(Q.XC)
MB = np.digitize(Q.MASS, [1.5e5, 4e5])
DB = np.digitize(Q.XC, [0.15, 0.5, 1.0, 2.0])      # 0 = inside 0.15
CUT = np.array([(DB == k) for k in range(1, 5)], float)
PAIRS = (("L", "H"), ("L", "S"), ("H", "S"))
MIX = [np.eye(6)[i] for i in range(6)] + [w * np.eye(6)[i] + (1 - w) * np.eye(6)[j] for i in range(6) for j in range(i + 1, 6) for w in (0.2, 0.4, 0.6, 0.8)]


class Model:
    """Conditional chances per bin beyond 0.15 for every start model, stray share and cluster."""

    def __init__(self, P, stray, rows=None, cg=CG, mix=False):
        self.rows = np.arange(len(Q.CL)) if rows is None else rows
        P, stray = P[:, :, self.rows], stray[self.rows]
        if mix:
            P = np.einsum("ms,wscb->wmcb", np.array(MIX), P)
        self.names = [" + ".join(f"{q:.1f} x {s:g}" for q, s in zip(m, B.S_GRID) if q > 0) for m in MIX] if mix else [f"{s:g}" for s in B.S_GRID]
        self.cg = cg
        c = cg[:, None] * Q.FAINT[self.rows][None, :]
        self.full = (1 - c)[None, None, :, :, None] * P[:, :, None] + c[None, None, :, :, None] * stray      # world, start, c, cluster, bin
        self.pout = self.full[..., IN:].sum(-1)
        self.lp = np.log(np.maximum(self.full / self.pout[..., None], 1e-12))
        self.st = c[None, None, :, :, None] * stray / np.maximum(self.full, 1e-300)
        self.ig, self.mb = Q.IG[self.rows], MB[self.rows]

    def fit(self, w, b, on):
        """Best -2 ln L of world w for each row of made-up or real bins b (n, cluster); on marks clusters beyond 0.15."""
        n = b.shape[0]
        S, C = self.lp.shape[1:3]
        tot = np.zeros((S, C, n))
        for j in range(b.shape[1]):
            tot += self.lp[w][:, :, j, :][:, :, b[:, j]] * on[:, j]
        flat = tot.reshape(S * C, n)
        k = flat.argmax(0)
        return -2 * flat[k, np.arange(n)], k // C, k % C

    def expect(self, w, s, c, on):
        p = np.exp(self.lp[w, s, c])[..., IN:] @ CUT[:, IN:].T        # (n, cluster, 4)
        return np.stack([((p if p.ndim == 3 else p[None]) * (on * (self.mb == k))[..., None]).sum(1) for k in range(3)], 1)

    def chi2(self, w, s, c, b, on):
        e = self.expect(w, s, c, on)
        d = DB[b]
        o = np.stack([np.stack([(on * (self.mb == k) * (d == q)).sum(1) for q in range(1, 5)], -1) for k in range(3)], 1)
        return ((o - e) ** 2 / np.maximum(e, 0.1)).sum((1, 2)), o, e

    def draw(self, rng, w, s, c, n, on=None):
        """Made-up bins; with on given only clusters beyond 0.15 are drawn, else the whole sample."""
        p = self.full[w, s, c].copy()
        if on is not None:
            p[:, :IN] = 0
        cum = np.cumsum(p, -1)
        cum /= cum[:, -1:]
        u = rng.random((n, p.shape[0]))
        return np.stack([np.searchsorted(cum[j], u[:, j]) for j in range(p.shape[0])], 1).clip(0, NB - 1)


def word(p):
    return "HOLDS" if p >= 0.05 else ("STRAINED" if p >= 0.0027 else "FAILS")


def grade(M, b, n=1000, seed=5, middle=True):
    rng = np.random.default_rng(seed)
    on = (b >= IN).astype(float)[None]
    b1 = b[None]
    res, best = {}, {}
    for w, wd in enumerate(W):
        l, s, c = M.fit(w, b1, on)
        s, c = int(s[0]), int(c[0])
        x2, o, e = M.chi2(w, np.array([s]), np.array([c]), b1, on)
        mb = M.draw(rng, w, s, c, n, on)
        oo = np.repeat(on, n, 0)
        _, ms, mc = M.fit(w, mb, oo)
        mx = M.chi2(w, ms, mc, mb, oo)[0]
        p = float(np.mean(mx >= x2[0]))
        res[wd] = {"start": M.names[s], "stray": float(M.cg[c]), "m2lnL": float(l[0]), "chi2": float(x2[0]), "p": p, "word": word(p), "counts": o[0].astype(int).tolist(),
                   "expected": np.round(e[0], 1).tolist()}
        best[wd] = (s, c)
        if middle:
            q = M.pout[w, s, c]
            ps = M.st[w, s, c][np.arange(len(b)), b]
            sel = on[0] > 0
            k = (rng.geometric(np.clip(q[sel], 1e-6, 1), (4000, sel.sum())) - 1) * (rng.random((4000, sel.sum())) > ps[sel])
            if wd == "L":
                need, seen = k.sum(1), int((~sel).sum())
            else:
                gi = M.ig[sel]
                need = sum((k[:, gi == g].sum(1) > 0).astype(int) for g in np.unique(gi))
                seen = len(np.unique(M.ig[~sel]))
            pm = float(np.mean(need <= seen))
            res[wd].update(need=[float(z) for z in np.percentile(need, [16, 50, 84])], seen=seen, pmid=pm,
                           middle="FINE" if pm >= 0.05 else ("STRAINED IN THE MIDDLE" if pm >= 0.0027 else "NEEDS MORE IN THE MIDDLE THAN IS SEEN"))
    # redraws of whole galaxies, each world fitted again
    gs = np.unique(M.ig)
    cnt = rng.multinomial(len(gs), np.ones(len(gs)) / len(gs), n)
    bl = {}
    for w, wd in enumerate(W):
        ll = np.stack([M.lp[w][:, :, j, b[j]] * on[0, j] for j in range(len(b))], -1)
        lg = np.stack([ll[..., M.ig == g].sum(-1) for g in gs], -1)
        bl[wd] = -2 * (lg.reshape(-1, len(gs)) @ cnt.T).max(0)
    for a, c in PAIRS:
        D = res[c]["m2lnL"] - res[a]["m2lnL"]
        same = float(np.mean(np.sign(bl[c] - bl[a]) == np.sign(D)))
        lead = a if D > 0 else c
        res[a + c] = {"D": D, "same": same, "word": "CANNOT TELL" if abs(D) < 6 else (lead + (" PREFERRED" if same >= 0.95 else " LEANS"))}
    return res


def words(r):
    out = [r[w]["word"] for w in W] + [r[a + c]["word"] for a, c in PAIRS]
    return out + [r[w]["middle"] for w in W if "middle" in r[w]]


def power(foot, grid):
    P, st, _, _ = Q.tables(grid)
    M = Model(P, st)
    rng = np.random.default_rng(8)
    n = 300
    print("made-up samples of 86 clusters, stray share 0.1; D > 0 is for the world the sample was made from")
    shuf = Q.MASS[np.random.default_rng(3).permutation(len(Q.MASS))]
    P2, st2, _, _ = Q.tables(grid, mass=shuf)
    M2 = Model(P2, st2)
    ok = True
    tally = {}
    for lab, MM in (("right masses", M), ("PLANTED: masses shuffled", M2)):
        for w, wd in enumerate(W):
            for s in (1, 2, 3):
                b = M.draw(rng, w, s, 2, n)
                on = (b >= IN).astype(float)
                f = [MM.fit(v, b, on) for v in range(3)]
                x2 = MM.chi2(w, f[w][1], f[w][2], b, on)[0]
                txt = []
                for v, vd in enumerate(W):
                    if v == w:
                        continue
                    D = f[v][0] - f[w][0]
                    tally.setdefault((lab, wd, vd), []).append((np.mean(D > 0), np.mean(D >= 6), np.mean(D <= -6), np.median(D)))
                    txt.append(f"against {vd}: median D {np.median(D):+5.1f}, right side {np.mean(D > 0):.2f}, D>=6 {np.mean(D >= 6):.2f}, wrong by 6 {np.mean(D <= -6):.3f}")
                print(f"{lab:26s} {wd} start {B.S_GRID[s]:g}: outside 0.15 {on.sum(1).mean():.0f} | " + " | ".join(txt)
                      + f" | mean chi2 {x2.mean():.1f} | start found within one step {np.mean(abs(f[w][1] - s) <= 1):.2f}", flush=True)
    for a, c in PAIRS:
        x, y = np.mean(tally[("right masses", a, c)], 0), np.mean(tally[("right masses", c, a)], 0)
        x2, y2 = np.mean(tally[("PLANTED: masses shuffled", a, c)], 0), np.mean(tally[("PLANTED: masses shuffled", c, a)], 0)
        told = (x[1] + y[1]) / 2
        ok &= min(x[0], y[0]) > 0.5
        print(f"{a} and {c}: right side {x[0]:.2f} / {y[0]:.2f}; told apart by 6 or more {told:.2f} {'LOW POWER' if told < 0.5 else ''}; "
              f"with shuffled masses {(x2[1] + y2[1]) / 2:.2f} (right side {x2[0]:.2f} / {y2[0]:.2f})")
    print("A7", "PASS" if ok else "FAIL", "the right world has the best fit more often than either wrong one")


def show(tag, r):
    w = words(r)
    print(f"{tag:26s} " + " ".join(f"{x}: s {r[x]['start']} c {r[x]['stray']:.2f} p {r[x]['p']:.3f} {r[x]['word']}" for x in W) + " | "
          + " ".join(f"D({a}{c}) {r[a + c]['D']:+.1f} [{r[a + c]['same']:.2f}] {r[a + c]['word']}" for a, c in PAIRS) + " | "
          + "; ".join(f"{x} middle p {r[x]['pmid']:.3f} {r[x]['middle']}" for x in W), flush=True)
    return w


def bins(x):
    return np.clip(np.searchsorted(Q.XO, x, side="right") - 1, 0, NB - 1)


def run_grade(foot, path):
    raw = json.load(open(path))
    x = np.array([float(raw[c["id"]]) for c in Q.CL])
    base = Q.load(foot)
    b = bins(x)
    print(f"Information only: adopts nothing. Footing {foot}. Seen inside 0.15: {(x < 0.15).sum()} of {len(x)} clusters")
    P, st, _, _ = Q.tables(base)
    r = grade(Model(P, st), b)
    for w in W:
        print(w, json.dumps(r[w]))
    main = show("MAIN", r)
    frag = [set() for _ in main]
    lab = [w for w in W] + [a + " against " + c for a, c in PAIRS] + [w + " middle" for w in W]

    def var(tag, M, bb=None, count=True, n=1000):
        v = show(tag, grade(M, b if bb is None else bb, n=n))
        for i, (p, q) in enumerate(zip(main, v)):
            if count and p != q:
                frag[i].add(tag)

    full = lambda g=base, **k: Q.tables(g, **k)[:2]
    var("friction x 0.67", Model(*full(it=0)))
    var("friction x 1.5", Model(*full(it=2)))
    var("hydrogen added", Model(*full(hydrogen=True)))
    var("stars x 2", Model(*full(dM=np.log10(2))))
    var("stars / 2", Model(*full(dM=-np.log10(2))))
    var("radii x 1.25", Model(*full(fR=1.25)), bins(x / 1.25))
    var("radii / 1.25", Model(*full(fR=0.8)), bins(x / 0.8))
    for tag, n, stall, count in (("Sersic 0.6", 0.6, "main", True), ("Sersic 1.1", 1.1, "main", True), ("stalling full (mine)", 0.8, "full", False),
                                 ("no stalling (mine)", 0.8, "none", False)):
        if os.path.exists(GR.name(foot, n, stall)):
            var(tag, Model(*full(Q.load(foot, n, stall))), None, count)
        else:
            print(tag, "NOT RUN")
    var("no strays", Model(P, st, cg=np.array([0.0])))
    th = np.array([Q.GAL[c["gal"]]["th"] for c in Q.CL])
    src = np.array([c["src"] for c in Q.CL])
    gal = np.array([c["gal"] for c in Q.CL])
    for tag, sel in (("M_V -7 or brighter", Q.MV <= -7), ("lonely galaxies", th < 1), ("Georgiev only", src == "G"), ("without UGCA 86", gal != "UGCA086")):
        k = np.where(sel)[0]
        var(tag, Model(P, st, rows=k), b[k])
    var("mixed starts", Model(P, st, mix=True, cg=np.arange(0, 0.41, 0.1)), n=300)
    var("born closer in (info)", Model(*full(born=True)), None, False)
    print("\nWORDS, footing", foot)
    for l, m, f in zip(lab, main, frag):
        print(f"  {l:14s} {m}" + (f"  FRAGILE: {', '.join(sorted(f))}" if f else "  steady"))


if __name__ == "__main__":
    t0 = time.time()
    if sys.argv[1] == "power":
        power(sys.argv[2], Q.load(sys.argv[2]))
    else:
        run_grade(sys.argv[2], sys.argv[3])
    print(f"{time.time() - t0:.0f} s")
