"""LGR2 library: LGR1's groups that grow out of lumps, with one thing replaced, the law of meetings: GWP14's (FROZEN_CRITERIA.md 5c227e0e34, section 2). LGR1's files are imported and never written.
Information only; adopts nothing; kappa = 1/2, 5.41 FITTED; footings never pooled."""
import os, sys, json, math, time; sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0, ROOT + "/closure_2026_12_23/LGR1_groups_from_galaxies")
import lgr1 as M, lgr1_lib as O1
OLD, OLDRUNS = O1.BIG, O1.RUNS; BIG = ROOT + "/_external_data/lgr2"; RUNS = BIG + "/runs"; os.makedirs(RUNS, exist_ok=True)
FT, KD, RAD, L3, Q4 = O1.FT, O1.KD, O1.RAD, O1.L3, O1.Q4; miss, agree, side = O1.miss, M.agree, M.side
END = "LGR2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 FITTED; footings never pooled"
GWP13 = dict(k=200., wb=800., q=1., give=1., fell=0., split=False)       # LGR1's voting law, for known answer (d)
class Law(O1.Law):
    """k cm^2/g at w0 km/s; q: share of the motion against each other lost at a touch; wb km/s: every calm one free, no speed changed. fell: charge meets only where the cold density is over this many times the mean.
    split: a round in which a point's odds pass a quarter is cut into as many as keep them under it. give > 0: GWP13's kick (known answer d only). half: a touch slows one only (sabotage)"""
    def __init__(s, k=500., wb=900., q=.15, seed=1, fell=5.55, give=0., split=True, half=False):
        super().__init__(k=k, wb=wb, seed=seed, give=give, half=half, fell=fell); s.q, s.split = q, split; s.n.update(drew=0, cut=1)
    def meet(s, x, v, calm, m, at, rho, nb, dt, depth):
        P = s.kx * rho * dt; c = np.maximum(np.ceil(P / .25), 1).astype(int) if s.split else np.ones(len(P), int); br = []; s.n["cut"] = max(s.n["cut"], int(c.max()) if len(c) else 1)
        for r in range(int(c.max()) if len(c) else 0):
            e = np.flatnonzero((c > r) & calm[at]) if r else np.arange(len(at))
            if len(e): br.append(s.once(x, v, calm, at[e], P[e] / c[e], nb[e], depth))
        return np.unique(np.concatenate(br)) if br else np.zeros(0, int)
    def once(s, x, v, calm, at, P, nb, depth):
        """each calm point draws at most one other; a pair of calm ones can be drawn from either side, so half of those draws are dropped"""
        n = s.n; n["odds"] += float(P.sum()); n["most"] = max(n["most"], float(P.max())); u = s.g.random(len(at)); k = np.flatnonzero(u < P); n["drew"] += len(k); i = at[k]; j = nb[k, s.g.integers(0, nb.shape[1], len(k))]
        ok = calm[i] & ~(calm[j] & (s.g.random(len(k)) < .5)); i, j = i[ok], j[ok]; broken = []
        while len(i):                                                                           # one after the other where a point has more than one meeting
            o = s.g.permutation(len(i)); i, j = i[o], j[o]; w = np.arange(len(i)); a = np.full(len(x), len(i)); np.minimum.at(a, i, w); np.minimum.at(a, j, w); now = (a[i] == w) & (a[j] == w); I, J = i[now], j[now]; i, j = i[~now], j[~now]; h = calm[I]; I, J = I[h], J[h]
            if not len(I): continue
            d = v[I] - v[J]; w = np.sqrt((d * d).sum(1)); hard = w >= s.wb; soft = ~hard & calm[J]; n["passed"] += int((~hard & ~soft).sum()); p0 = v[I] + v[J]
            if soft.any():
                A, B = I[soft], J[soft]; g = .5 * s.q * d[soft]; v[A] -= g                         # each gives half of the share q: w' = (1 - q) w, the pair's own motion stays
                if not s.half: v[B] += g
                n["soft"] += len(A); n["warm"] += float((w[soft] ** 2).sum()) * s.q * (2 - s.q) / 4
            if hard.any():
                A, B = I[hard], J[hard]; e = np.concatenate([A, B]); cc = calm[e]
                if s.give > 0:                                                                  # GWP13's kick, word for word
                    y = np.zeros(len(e)); y[cc] = depth(e[cc]); y1, y2 = y[:len(A)], y[len(A):]; c = .5 * (v[A] + v[B]); z = s.g.normal(size=(len(A), 3)); z /= np.sqrt((z * z).sum(1))[:, None]; wn = np.sqrt(w[hard] ** 2 + 4 * s.give * (y1 + y2)); v[A] = c + .5 * wn[:, None] * z; v[B] = c - .5 * wn[:, None] * z
                n["broke"] += len(A); n["ny"] += int(cc.sum()); calm[A] = calm[B] = False; broken.append(e[cc])
            n["dp"] = max(n["dp"], float(np.abs(v[I] + v[J] - p0).max()))
        return np.concatenate(broken) if broken else np.zeros(0, int)
# ---------------------------------------------------------------- LGR1's go() on this law and these folders
M.RUNS, M.Law = RUNS, Law; _blocks = M.blocks
def blocks(kind, s, n, wide):
    """LGR1's fine part if it is stored, else made here"""
    M.BIG = OLD if os.path.exists("%s/fine_%s_s%s_n%d_w%d.npz" % (OLD, kind, s, n, wide)) else BIG; return _blocks(kind, s, n, wide)
M.blocks = blocks; go, path, dense = M.go, M.path, M.dense
old = lambda kind, foot, s, tag="": json.load(open("%s/%s_%s_s%s%s.json" % (OLDRUNS, kind, foot, s, tag)))
def nopush(kind, foot, s, tag=""):
    """LGR1's stored run without a push, read against this footing's law"""
    o = old(kind, "canonical", s, "_nopush" + tag)
    if foot == "canonical": return o
    c, b = np.array([z["c"] for z in o["last"]]), np.array([z["o"] for z in o["last"]]); R2 = O1.A0[foot] * RAD ** 2; q = O1.G * c / R2 / O1.KL(O1.G * b / R2); return dict(o, q=q.mean(0).tolist(), qlast=q[len(q) // 2:].mean(0).tolist())
