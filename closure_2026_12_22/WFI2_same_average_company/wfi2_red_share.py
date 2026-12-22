"""WFI2, post hoc, information only: where do RED galaxies' companions sit? Sky against two simulations, by distance; and an independent count on the sky with ALL targets, measured or not, so that missed neighbours cannot matter. kappa = 1/2, 5.41 and L* are FITTED."""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(os.path.dirname(HERE), "WFI3_second_yardstick"))
import wfi2_lib as L, wfi2_a4 as A, wfi3 as W
import numpy as np
from scipy.spatial import cKDTree
SM, NB = L.SM, L.NB; ED = np.array([30, 60, 100, 150, 250, 500.]); AR = np.diff(ED ** 2); OUT = []
def say(t): print(t, flush=True); OUT.append(t)
def prof(T, P, s, sc, w, lab, nb=60, seed=0):
    """background-free companions per host in the annuli, red and blue hosts of the three classes: [draw, colour, class, annulus]; the first draw is the real one"""
    lmj = L.remap(T["lmjs"], sc[s]) if sc is not None else T["lmj"]; N = len(T["lms"] if sc is not None else T["lm"]); new = np.full(N, -1); new[P["host"]] = np.arange(P["N"]); k = np.flatnonzero((lmj > L.LC[s]) & (new[T["I"]] >= 0)); h, R = new[T["I"][k]], T["R"][k]; wk = np.ones(len(k)) if w is None else w[k]
    a = np.searchsorted(ED, R, "right") - 1; ring = R > 700; ok = (a >= 0) & (a < 5); C = np.zeros((P["N"], 5)); np.add.at(C, (h[ok], a[ok]), wk[ok]); F = np.bincount(h[ring], wk[ring], P["N"]) / (1000. ** 2 - 700. ** 2); C -= F[:, None] * AR; return boot(C, P["ib"], lab, nb, seed)
def boot(C, ib, lab, nb, seed):
    g = np.random.default_rng(seed); out = np.zeros((nb + 1, 2, NB, 5))
    for c, S in enumerate((~lab, lab)):
        for i in range(NB):
            k = np.flatnonzero(S & (ib == i)); X = C[k]; out[0, c, i] = X.mean(0)
            for d in range(nb): out[d + 1, c, i] = X[g.integers(0, len(k), len(k))].mean(0)
    return out
def share(p, cum=3): return np.log(p[..., :cum].sum(-1) / p.sum(-1))
def alltargets(T, P, s, nb=60):
    """all targets near each host; star mass put at the host's distance; no speed used; ring at 700 to 1000 kpc taken off"""
    ra, de, z, lm, q, fl, gr, ap = L.cat(); ms = (fl == 0) | (fl == -1); u = np.c_[np.cos(np.radians(de)) * np.cos(np.radians(ra)), np.cos(np.radians(de)) * np.sin(np.radians(ra)), np.sin(np.radians(de))]; H = np.flatnonzero(ms & (z > .02) & (z < .20) & (lm >= 10.15) & (lm < 11.85))[P["host"]]; DA = L.dist(z) / (1 + z); DL = np.log10(np.maximum(L.dist(z) * (1 + z), 1e-3)); tr = cKDTree(u); C = np.zeros((len(H), 5)); G = np.zeros(len(H)); D = np.zeros((len(H), 5)); far = np.zeros(len(H))
    for a in range(0, len(H), 3000):
        x = tr.query_ball_point(u[H[a:a + 3000]], 1. / DA[H[a:a + 3000]], workers=6); n = np.array([len(v) for v in x]); i = np.repeat(np.arange(a, a + len(n)), n); j = np.concatenate([np.array(v, int) for v in x]); k = j != H[i]; i, j = i[k], j[k]; R = np.sqrt(((u[i * 0 + H[i]] - u[j]) ** 2).sum(1)) * DA[H[i]] * 1e3; m = lm[j] + 2 * (DL[H[i]] - DL[j]) > L.LC[s]; i, j, R = i[m], j[m], R[m]; b = np.searchsorted(ED, R, "right") - 1; ok = (b >= 0) & (b < 5); np.add.at(C, (i[ok], b[ok]), 1.); G += np.bincount(i[R > 700], minlength=len(H))
    return boot(C - (G / (1000. ** 2 - 700. ** 2))[:, None] * AR, P["ib"], P["blue"], nb, 3)
if __name__ == "__main__":
    os.chdir(HERE); t0 = time.time(); np.seterr(all="ignore"); T = L.cached("data", L.data); w = L.cached("a4w", A.weights)["w"]; MK, sc = L.cached("mock", L.mock); gr = L.cached("a4g", A.growth); U, S = L.cached("w3um", W.um), W.nolight(L.cached("w3simba", W.simba)); f = lambda v: " ".join(f"{x:+.2f}" for x in v)
    say("annuli in kpc: 30-60, 60-100, 100-150, 150-250, 250-500; red hosts, three star-mass classes (10.6-10.9, 10.9-11.2, 11.2-11.7)")
    for s in SM:
        P = A.prep(T, s, {}, None, w); sh = np.array([P["blue"][P["ir"] == i].mean() for i in range(L.NR)]); sky = prof(T, P, s, None, w, P["blue"]); raw = prof(T, P, s, None, None, P["blue"], 2); al = alltargets(T, P, s)
        def sim(parts, sc_, n, rk):
            v = []
            for M in parts: Q = A.prep(M, s, {}, sc_, None if n is None else np.full(len(M["I"]), L.MEAS), gr if rk is None else M["rk"]); v.append(prof(M, Q, s, sc_, None if n is None else np.full(len(M["I"]), L.MEAS), A.colours(Q, .5, 0, 0, 5, sh) if parts is not S[0] else W.top(Q["ss"], Q, sh), 60, 1))
            return np.mean(v, 0)
        um, ut, si = sim(MK, sc, None, None), sim(U[0], U[1], 1, 1), sim(S[0], S[1], 1, 1); e = lambda a, b: np.sqrt(np.nanvar(a[1:], 0) + np.nanvar(b[1:], 0)); say(f"== {s}")
        for c, nm in enumerate(("RED ", "BLUE")):
            for lab, p in (("sky, weighted", sky), ("sky, all targets", al), ("UniverseMachine, full", um), ("UniverseMachine, trimmed", ut), ("Simba, trimmed", si)): q = share(p)[:, c]; say(f"  {nm} ln share inside 150 of 500 kpc, {lab:25s}: {f(q[0])}  +- " + " ".join(f"{x:.2f}" for x in np.nanstd(q[1:], 0)))
        a = lambda p, c: np.log(p[:, c])
        for i in range(NB):
            d = a(sky, 0)[0, i] - a(um, 0)[0, i]; x = np.sqrt(np.nanvar(a(sky, 0)[1:, i], 0) + np.nanvar(a(um, 0)[1:, i], 0)); t = a(al, 0)[0, i] - a(sky, 0)[0, i]; y = np.nanstd(a(al, 0)[1:, i], 0); m = a(si, 0)[0, i] - a(ut, 0)[0, i]; z = np.nanstd(a(si, 0)[1:, i], 0); r = a(sky, 0)[0, i] - a(raw, 0)[0, i]; say(f"  red class {i + 1}, by annulus: ln sky / UniverseMachine {f(d)} (+- {f(x)}); all targets / weighted {f(t)} (+- {f(y)}); Simba / UniverseMachine {f(m)} (+- {f(z)}); weight applied {f(r)}")
    say(f"{time.time() - t0:.0f} s; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED"); open("wfi2_red_share.out", "w").write("\n".join(OUT) + "\n")
