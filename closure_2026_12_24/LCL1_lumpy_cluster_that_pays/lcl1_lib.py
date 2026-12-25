"""LCL1 library: TCL4's clusters that grow out of lumps, with LGR2's law of meetings (GWP14's) and, in part two, a price for leaving one's halo (FROZEN_CRITERIA.md 6bc93a939c, sections 2 to 4).
TCL3's, TCL4's, LGR1's and LGR2's files are imported and never written. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, time, inspect; sys.dont_write_bytecode = True
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); BIG = ROOT + "/_external_data/lcl1"; RUNS = BIG + "/runs"; os.makedirs(RUNS, exist_ok=True)
sys.path.insert(0, HERE + "/../LGR2_groups_under_the_final_law"); import lgr2_lib as U
O1, L3, Q4 = U.O1, U.L3, U.Q4; import tcl4_grid as T4
G, F, FT, KD, RAD, A0 = L3.G, L3.F, Q4.FT, Q4.KD, Q4.RAD, L3.A0; STARTS = dict(xcop=(12, 14), clash=(12, 13)); CELL = 56.
END = "LCL1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
class Law(U.Law):
    """alpha: c(N) = alpha (G a0 N)^(1/2). line: at rest is slower than this share of the flat speed. reading "B": what has come to rest belongs; "A": all calm charge in a halo where the push acts. take 0: the price is asked and not taken (sabotage). nfix: N held fixed (boxes)"""
    def __init__(s, foot="canonical", alpha=0., line=1 / 6, reading="B", take=1., nfix=0., **k):
        super().__init__(**k); s.ga0, s.alpha, s.line, s.reading, s.take, s.nfix = G * A0[foot], alpha, line, reading, take, nfix; s.mark = s.cnt = None; s.pm = 0.; s.next = 1
        s.n.update(held=0, bits=0, own=0, paid=0., asked=0., ownN=0., byN=[0] * 8, Nmax=0., halos=0, rays=0, secs=0.)
    def keep(s, k):
        """ordinary points have joined the heavy body and are gone from the list"""
        if s.mark is not None: s.mark = s.mark[k]
    def N(s, i): return np.where(s.mark[i] > 0, s.nfix or s.pm * s.cnt[s.mark[i]], 0.)
    def halos(s, x, mean, pm, least=20):
        """friends of friends: list position -> halo (-1: none), the tree, the link"""
        ll = .2 * (pm / mean) ** (1 / 3); T = cKDTree(x); p = T.query_pairs(ll, output_type="ndarray"); g = connected_components(coo_matrix((np.ones(len(p), np.int8), (p[:, 0], p[:, 1])), shape=(len(x),) * 2), directed=False)[1]; n = np.bincount(g); new = np.full(len(n), -1); big = np.flatnonzero(n >= least); new[big] = np.arange(len(big)); return new[g], T, ll, len(big)
    def belong(s, x, v, mt, calm, cold, one, hp, body, mean, pm):
        """section 3 of the page, once a common step"""
        if not s.alpha: return
        t0 = time.time(); s.pm = pm
        if s.mark is None: s.mark = np.zeros(len(x), np.int64)
        s.mark[~calm] = 0; k = np.flatnonzero(one); g, T, ll, nh = s.halos(x[k], mean, pm)
        if nh:
            q = np.flatnonzero(g >= 0); d, nb = T.query(x[k[q]], 33, workers=3); o = np.lexsort((d[:, -1], g[q])); first = o[np.r_[True, np.diff(g[q][o]) > 0]]; vm = v[k][nb[first]].mean(1)      # the middle: the place whose 32 nearest are closest
            od = np.flatnonzero(~cold); D, j = T.query(x[od], distance_upper_bound=ll, workers=3); ok = np.isfinite(D); h = g[j[ok]]; M = np.bincount(h[h >= 0], mt[od[ok]][h >= 0], minlength=nh)
            if body is not None and body.M > 0:
                D, j = T.query(body.x, distance_upper_bound=max(ll, 200.))
                if np.isfinite(D) and g[j] >= 0: M[g[j]] += body.M
            i = k[q]; push = (hp[i] ** 2).sum(1) > 0; w2 = ((v[i] - vm[g[q]]) ** 2).sum(1); rest = calm[i] & push & ((w2 < s.line ** 2 * np.sqrt(s.ga0 * M[g[q]])) | (s.reading == "A")); s.name(i, g[q], rest, nh)
        s.cnt = np.bincount(s.mark, minlength=s.next + 1); s.cnt[0] = 0; s.n["Nmax"] = max(s.n["Nmax"], float(s.cnt.max() * pm)); s.n["halos"] = int((s.cnt > 0).sum()); s.n["secs"] += time.time() - t0
    def name(s, i, h, rest, nh):
        """a halo's mark is the one most of its charge at rest already has; claimed by two, it stays where more charge bears it; charge at rest takes its halo's mark"""
        mine = np.zeros(nh, np.int64); a = rest & (s.mark[i] > 0)
        if a.any():
            u, c = np.unique(np.c_[h[a], s.mark[i][a]], axis=0, return_counts=True); o = np.lexsort((-c, u[:, 0])); u = u[o]; f = np.r_[True, np.diff(u[:, 0]) > 0]; mine[u[f, 0]] = u[f, 1]
            b = s.mark[i] > 0; u, c = np.unique(np.c_[h[b], s.mark[i][b]], axis=0, return_counts=True); bears = {(p, q): n for (p, q), n in zip(map(tuple, u), c)}; best = {}
            for p in np.flatnonzero(mine):
                q = mine[p]; n = bears.get((p, q), 0)
                if q in best and best[q][0] >= n: mine[p] = 0
                else:
                    if q in best: mine[best[q][1]] = 0
                    best[q] = (n, p)
        need = np.unique(h[rest]); need = need[mine[need] == 0]; mine[need] = s.next + np.arange(len(need)); s.next += len(need); s.mark[i[rest]] = mine[h[rest]]
    def once(s, x, v, calm, at, P, nb, depth):
        """LGR2's round of meetings; with alpha > 0 a breaking has to be paid for"""
        if not s.alpha: return super().once(x, v, calm, at, P, nb, depth)
        n = s.n; n["odds"] += float(P.sum()); n["most"] = max(n["most"], float(P.max())); u = s.g.random(len(at)); k = np.flatnonzero(u < P); n["drew"] += len(k); i = at[k]; j = nb[k, s.g.integers(0, nb.shape[1], len(k))]
        ok = calm[i] & ~(calm[j] & (s.g.random(len(k)) < .5)); i, j = i[ok], j[ok]; broken = []
        while len(i):
            o = s.g.permutation(len(i)); i, j = i[o], j[o]; w = np.arange(len(i)); a = np.full(len(x), len(i)); np.minimum.at(a, i, w); np.minimum.at(a, j, w); now = (a[i] == w) & (a[j] == w); I, J = i[now], j[now]; i, j = i[~now], j[~now]; h = calm[I]; I, J = I[h], J[h]
            if not len(I): continue
            d = v[I] - v[J]; w = np.sqrt((d * d).sum(1)); hard = w >= s.wb; p0 = v[I] + v[J]; NI, NJ = s.N(I), np.where(calm[J], s.N(J), 0.); le = np.zeros(len(I)); own = np.flatnonzero(hard & (NI + NJ > 0))
            if len(own):
                e = np.r_[I[own], J[own][calm[J[own]]]]; y = depth(e); n["rays"] += len(e); y1 = y[:len(own)]; y2 = np.zeros(len(own)); y2[calm[J[own]]] = y[len(own):]; le[own] = s.alpha * (np.sqrt(s.ga0 * NI[own]) + np.sqrt(s.ga0 * NJ[own])) - y1 - y2; no = hard & (.25 * w * w < le); n["held"] += int(no.sum()); hard &= ~no
            soft = ~hard & calm[J]; n["passed"] += int((~hard & ~soft).sum())
            if soft.any():
                A, B = I[soft], J[soft]; g = .5 * s.q * d[soft]; v[A] -= g; v[B] += g; n["soft"] += len(A); n["warm"] += float((w[soft] ** 2).sum()) * s.q * (2 - s.q) / 4
            if hard.any():
                A, B = I[hard], J[hard]; up = np.maximum(le[hard], 0.); n["paid"] += float(up.sum()); W = w[hard]; g = (.5 * (1 - np.sqrt(np.maximum(W * W - 4 * up * s.take, 0.)) / W))[:, None] * d[hard]; v[A] -= g; v[B] += g
                e = np.r_[A, B]; e = e[calm[e]]; Ne = s.N(e); m_ = Ne > 0; n["broke"] += len(A); n["bits"] += len(e); n["own"] += int(m_.sum()); n["ownN"] += float(Ne.sum())
                for q in np.clip(np.floor(2 * (np.log10(Ne[m_]) - 11)).astype(int) + 1, 0, 7): n["byN"][q] += 1        # under 1e11, then half decades up to 1e14 and over
                np.subtract.at(s.cnt, s.mark[e], 1); s.cnt[0] = 0; s.mark[e] = 0; calm[A] = calm[B] = False; broken.append(e)
            n["dp"] = max(n["dp"], float(np.abs(v[I] + v[J] - p0).max()))
        return np.concatenate(broken) if broken else np.zeros(0, int)
# ---------------------------------------------------------------- TCL3's run with LGR1's law of meetings, LGR2's addendum A and the marks
MORE = [("mee.plan(x, calm, one, mc, top, RCOLD / aoft(t) ** 3)\n", "mee.plan(x, calm, one, mc, top, RCOLD / aoft(t) ** 3); law.belong(x, v, mt, calm, cold, one, hp, b if seeded else None, RCOLD / aoft(t) ** 3, mc)\n"),
    ("hp, corr, done = hp[k], corr[k], done[k]; new = True", "hp, corr, done = hp[k], corr[k], done[k]; law.keep(k) if law else None; new = True")]
def make(rad=RAD, cell=CELL):
    s = inspect.getsource(L3.run)
    for a, b in O1.CHANGES + U.MEND + MORE: assert s.count(a) == 1, (a, s.count(a)); s = s.replace(a, b)
    ns = dict(vars(L3)); ns.update(RAD=rad, Meetings=O1.Meetings, ray=O1.ray, bodies=lambda x: U.bodies(x, cell), __name__="lcl1_run"); exec(compile(s, "lcl1_run", "exec"), ns); return ns["run"]
run3 = make()
def run(S, kind, foot, law=None, eps=10., **kw): return run3(S, kind, foot, tau=0, pushon=law is not None, eps=eps, law=law, **kw)
# ---------------------------------------------------------------- runs
path = lambda k, f, s, tag: "%s/%s_%s_s%d_%s" % (RUNS, k, f, s, tag)
def finepart(k, s, w, tag, f):
    """w 0: TCL4's; after that the last one and all blocks whose matter ended within 3 Mpc of the core of the try that did not count, and their neighbours (TCL4's D1)"""
    return T4.finepart(k, s, 0) if w == 0 else np.load("%s_fine%d.npz" % (path(k, f, s, tag), w))["q"]
def go(k, f, s, tag, law):
    p = path(k, f, s, tag) + ".json"
    if os.path.exists(p): return json.load(open(p))
    for w in range(5):
        if w and not os.path.exists("%s_fine%d.npz" % (p[:-5], w)): raise SystemExit("no fine part")
        q = finepart(k, s, w, tag, f); S, ib = Q4.start(k, s, q); print("%s, fine part %d: %d places" % (os.path.basename(p)[:-5], w, S[4]["places"]), flush=True); L = Law(foot=f, **law); o = run(S, k, f, L, log=lambda z: print(z, flush=True)); c = T4.core(o)
        if c["heavy"] < .02: break
        print("  heavy share %.3f, line 0.02: does not count" % c["heavy"], flush=True); xc = o["_x"][o["_c"]]; q2 = q.copy().ravel(); q2[ib[((xc - np.array(c["place"])) ** 2).sum(1) < 9e6]] = True; q2 = q2.reshape(q.shape)
        for ax in range(3): q2 = q2 | np.roll(q2, 1, ax) | np.roll(q2, -1, ax)
        np.savez_compressed("%s_fine%d.npz" % (p[:-5], w + 1), q=q2)
    else: raise SystemExit("no clean core in five tries: " + p)
    xc, mc_ = o["_x"][o["_c"]], o["_m"][o["_c"]]; W = L3.within(xc, xc, mc_, 100.); j = int(W.argmax())
    np.savez_compressed(p[:-5] + "_end.npz", x=o["_x"].astype(np.float32), v=o["_v"].astype(np.float32), m=o["_m"].astype(np.float32), cold=o["_c"], calm=o["_calm"], mark=L.mark if L.mark is not None else np.zeros(0), body=np.r_[o["_b"][0], o["_b"][1], o["_b"][2]])
    r = {a: b for a, b in o.items() if a[0] != "_"}; r.update(seed=s, tag=tag, law=law, wide=w, core=c, start=S[4], heaviest=[float(W[j]), float(np.linalg.norm(xc[j] - o["_b"][0]))]); json.dump(r, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
    z = Q4.read(dict(r), f); print("  done: ln K/K_law at 100 kpc round the densest place %+.2f, round the body %+.2f; core %d points, heavy %.3f; heaviest place %.2e; M200 %.2e, body %.2f; %.0f s" % (Q4.ln(z["qd"].mean()), Q4.ln(z["qt"][:, 1].mean()), c["points"], c["heavy"], W[j], r["M200"], r["body"], r["sec"]), flush=True); return r
