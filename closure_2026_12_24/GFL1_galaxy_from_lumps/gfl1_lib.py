"""GFL1 library: a lone galaxy that forms out of lumps falling together, in three dimensions, under GWP14's law of meetings. FROZEN_CRITERIA.md, section 2.
Sums over all points on the graphics chip are TCL3's (tcl3_lib.Points), the starts TCL4's (tcl4_lib.start), both imported and unchanged. Run, ordinary matter and meetings are written here.
Units kpc, km/s, Msun; time in kpc/(km/s) = 0.977792 Gyr. Information only; adopts nothing; kappa = 1/2, 5.41 FITTED; footings never pooled."""
import os, sys, math, json, time; sys.dont_write_bytecode = True
for v_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v_, "1")
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); BIG = ROOT + "/_external_data/gfl1"; RUNS = BIG + "/runs"; os.makedirs(RUNS, exist_ok=True)
for p_ in ("TCL2_growing_cluster", "TCL3_lumpy_cluster", "TCL4_lumpy_cluster_again", "HEQ4_threshold_halo_forms"): sys.path.insert(0, ROOT + "/closure_2026_12_22/" + p_)
import tcl3_lib as L3, tcl4_lib as Q4, heq4_lib as Q
END = "GFL1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 FITTED; footings never pooled"
T, G, TU, F, A0, FT = L3.T, L3.G, L3.TU, L3.F, L3.A0, ("canonical", "alt"); CM2G = 2.0891e-10; MB, X0, Y0, ETA = 1e11, 20., .08, .003
aoft, tofa, Hof = L3.aoft, L3.tofa, L3.Hof; EDGE = {(f, M): Q.edge(M, f, Y0) for f in FT for M in (1e10, 1e11)}
RR = lambda M=MB: np.array(sorted([r * (M / 1e11) ** .5 for r in (5., 7., 10., 12.5, 15., 20., 25., 30., 40., 50., 60., 100., 120., 200.)] + [EDGE[f, M] * k for f in FT for k in (.5, 1.)]))
gb = lambda M, r: Q.gb(M, r)
lawpull = lambda f, M, r: A0[f] * Q.law(Q.gb(M, r) / A0[f])
def miss(f, r, c, M=MB):
    """log10 of the pull over the law's; c: cold mass inside r"""
    return np.log10((Q.gb(M, r) + G * np.asarray(c) / r ** 2) / lawpull(f, M, r))
def kind(X, M=MB):
    """TCL4's start wants a body: its ordinary mass is the region's share, X M / 5.41"""
    k = "gfl_%g_%g" % (X, M); T.BODY[k] = dict(z=0., Mt=X * M / F, r=[1, 2000], m=[.5, 1.]); return k
box = lambda X, M=MB: 81. * (X * M / F / T.BODY["xcop"]["Mt"]) ** (1 / 3)
# ---------------------------------------------------------------- the law of meetings
class Law:
    """GWP14: K cm^2/g at 200 km/s, share q lost at a touch, w_b km/s. fell: charge meets only where the cold density is over fell times the mean. half: a touch moves one of the two only (for the sabotage). cap: meetings a point may have in one round"""
    def __init__(s, K=500., q=.15, wb=900., seed=1, fell=5.55, half=False, cap=400, hs=0.):
        s.kx, s.q, s.wb, s.g, s.fell, s.half, s.cap, s.hs = K * CM2G * 200., q, wb, np.random.default_rng(seed), fell, half, cap, hs; s.n = dict(want=0., got=0, touch=0, broke=0, passed=0, warm=0., most=0., dp=0., charges=0)
    def density(s, x, m, at, k=32):
        """density of the k nearest others round each place of the list, and who they are; where these lie closer than the softening hs, the density inside hs (DEPARTURES D1)"""
        t = cKDTree(x); d, j = t.query(x[at], k + 1); d = np.maximum(d[:, -1], 1e-6); r = (k - 1) * m / (4 / 3 * math.pi * d ** 3); c = np.flatnonzero(d < s.hs)
        if len(c): r[c] = (t.query_ball_point(x[at[c]], s.hs, return_length=True) - 1) * m / (4 / 3 * math.pi * s.hs ** 3)
        return r, j[:, 1:]
    def meet(s, v, calm, at, P, nb):
        """the meetings of the calm points `at` with P expected in this round, partners among nb. More than a quarter: the round is split, each point into its own number of parts, so that none is lost"""
        n = np.clip(np.ceil(P / .25), 1, s.cap).astype(int); s.n["most"] = max(s.n["most"], float(P.max(initial=0))); s.n["want"] += float((P * (1 - .5 * calm[nb].mean(1))).sum()); hit = False
        for r in range(int(n.max(initial=0))):
            w_ = np.flatnonzero(n > r); w_ = w_[calm[at[w_]]] if r else w_; k = w_[s.g.random(len(w_)) < P[w_] / n[w_]]; i = at[k]; j = nb[k, s.g.integers(0, nb.shape[1], len(k))]; ok = calm[i] & ~(calm[j] & (s.g.random(len(k)) < .5)); i, j = i[ok], j[ok]; s.n["got"] += len(i)
            who, ij = np.unique(np.r_[i, j], return_inverse=True); i, j = ij[:len(i)], ij[len(i):]
            while len(i):
                o = s.g.permutation(len(i)); i, j = i[o], j[o]; q = np.arange(len(i)); a = np.full(len(who), len(i)); np.minimum.at(a, i, q); np.minimum.at(a, j, q); now = (a[i] == q) & (a[j] == q); I, J = who[i[now]], who[j[now]]; i, j = i[~now], j[~now]
                if not calm[I].all(): h = calm[I]; I, J = I[h], J[h]
                d = v[I] - v[J]; w = np.sqrt((d * d).sum(1)); hard = w >= s.wb; t = ~hard & calm[J]; s.n["passed"] += int((~hard & ~t).sum())
                if t.any():
                    A, B, e = I[t], J[t], .5 * s.q * d[t]; p0 = v[A] + v[B]; v[A] -= e
                    if not s.half: v[B] += e
                    s.n["dp"] = max(s.n["dp"], float(np.abs(v[A] + v[B] - p0).max())); s.n["touch"] += len(A); s.n["warm"] += float((w[t] ** 2).sum()) * s.q * (2 - s.q) / 4
                if hard.any(): e = np.r_[I[hard], J[hard]]; s.n["broke"] += int(hard.sum()); s.n["charges"] += int(calm[np.unique(e)].sum()); calm[e] = False; hit = True
        return hit
class Meetings:
    """each calm fine point meets at its own pace, 1 to 16 rounds a common step; density and partners afresh at each round"""
    def __init__(s, law, m, one): s.law, s.m, s.who = law, m, np.flatnonzero(one)
    def plan(s, x, calm, top, mean):
        c = np.flatnonzero(calm[s.who]); r, _ = s.law.density(x[s.who], s.m, c); s.all = np.zeros(len(x)); s.all[s.who[c]] = r; ok = r > s.law.fell * mean; s.at, s.rho = s.who[c[ok]], r[ok]; s.lv = np.clip(np.ceil(np.log2(np.maximum(s.law.kx * s.rho * top / .25, 1e-9))), 0, 4).astype(int)
    def due(s, n, x, v, calm, top):
        low = 4 - ((n & -n).bit_length() - 1); e = np.flatnonzero((s.lv >= low) & calm[s.at])
        if not len(e): return False
        at, lv = s.at[e], s.lv[e]; near = np.zeros(len(x), bool); near[s.at[s.rho >= s.rho[e].min() / 30]] = True; f = s.who[~calm[s.who]]
        if len(f): lo, hi = x[at].min(0) - 20, x[at].max(0) + 20; near[f[((x[f] > lo) & (x[f] < hi)).all(1)]] = True
        w = np.flatnonzero(near)
        if len(w) < 40: return False
        back = np.full(len(x), -1); back[w] = np.arange(len(w)); rho, nb = s.law.density(x[w], s.m, back[at]); return s.law.meet(v, calm, at, s.law.kx * rho * top / 2. ** lv, w[nb])
def groups(x, h=8.):
    """connected bodies: points in cells of h kpc that touch"""
    from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components
    u, b = np.unique(np.floor(x / h).astype(np.int64), axis=0, return_inverse=True); p = cKDTree(u.astype(float)).query_pairs(1.8, output_type="ndarray"); return connected_components(coo_matrix((np.ones(len(p)), (p[:, 0], p[:, 1])), shape=(len(u),) * 2), directed=False)[1][np.ravel(b)]
# ---------------------------------------------------------------- the run
def run(S, foot, law=None, push=None, eps=1.5, M=MB, X=X0, tc=3., dt=1.5, eb=.5, jt=0., still=0., snaps=(3, 2, 1.5, 1, .7, .5, .35, .2, .1), seed=1, log=None, dtm=.05, acc=.05, cst=.3, calm0=True, span=2., zi=30., mend=True):
    """S: x, v, mass of place (cold and ordinary), fine. Ordinary matter as in GWP14: it rides with the cold charge until the galaxy gathers (cosine ramp round tc Gyr, dt long); then M of it is a Hernquist ball with GWP14's half-mass radius at the galaxy's middle, which moves freely, and the rest is spread evenly.
    still: Gyr of a body at rest without expansion, ordinary matter in place from the start (known answers). jt: sideways speed given at the first turn, in units of the round speed there (GWP14's rule, for round starts only)"""
    x, v, m, fine = np.array(S[0], float), np.array(S[1], float), np.asarray(S[2], float) * (1. if still else L3.FC), np.asarray(S[3], bool); push = law is not None if push is None else push; n = len(x); ef = np.where(fine, 1., 2.); fine = fine if fine.any() else ~fine; calm = np.full(n, bool(calm0)); a0, D00, lam = A0[foot], Y0 / (1 + Y0), 0. if still else T.H0 ** 2 * T.OL; ah = Q.ah(M); xR = (3 * X * M * (1 + 1 / F) / (4 * math.pi * T.RM)) ** (1 / 3); rob = T.RM / (1 + F); rng = np.random.default_rng(seed + 77)
    t = 0. if still else tofa(1 / (1 + zi)); t1 = still / TU if still else tofa(1.); ramp = lambda t: 1. if still or t * TU > tc + dt / 2 else 0. if t * TU < tc - dt / 2 else .5 * (1 - math.cos(math.pi * (t * TU - tc + dt / 2) / dt)); tb = (tc - dt / 2) / TU; R_ = RR(M); LM, LB = 9, 5; NS = 2 ** LM
    Z = L3.Points(m, calm, ef); bx, bv, seeded = np.zeros(3), np.zeros(3), bool(still); mee = Meetings(law, float(m[fine].min()), fine) if law else None; rho = np.zeros(n); turned = np.zeros(n, bool); w0 = time.time(); out, hist, shot, ev = [], [], {}, [0, 0]; hp, corr, net = np.zeros((n, 3)), np.zeros((n, 3)), []
    def env(t):
        if still: return 1., D00, 0., 0., eps, 1.
        a = aoft(t); return a, D00 * Hof(a) / T.H0, 4 * math.pi / 3 * T.RCOLD / a ** 3, 4 * math.pi / 3 * T.RM / a ** 3, min(eps, eps * 3 * a), ramp(t)
    def spread(y, a, w):
        """pull of the ordinary matter that is not in the galaxy: even, less what the galaxy took from its region"""
        if still or w == 0: return 0.
        r = np.sqrt((y * y).sum(1)); return w * G * (M / np.maximum(r, a * xR) ** 3 - 4 * math.pi / 3 * rob / a ** 3)[:, None] * y
    def ball(d): q = np.sqrt((d * d).sum(1) + eb * eb); return -G * d / (q * (q + ah) ** 2)[:, None]
    def force(i, t):
        a, D, bc, _, e, w = env(t); Z.place(x, bx); xi = x[i]; A, _ = Z.sums(xi - bx, ef[i] ** 2, e); ev[0] += len(i); ev[1] += 1; ac = G * (1. if still else 1 + (1 - w) / F) * A[:, :3] + lam * xi + spread(xi, a, w); lim = np.full(len(i), 1e9)
        if w > 0: ac += w * M * ball(xi - bx)
        if push:
            c = calm[i]; ge = G * A[c, 3:] + G * bc * xi[c]; q = np.sqrt((ge * ge).sum(1)) + 1e-30; E = L3.push(q / a0, D, ETA); h_ = -(a0 * E / q)[:, None] * ge; hp[i] = 0.; hp[i[c]] = h_; ac[c] += h_ - corr[i[c]]; lim[c] = cst / np.sqrt(np.minimum((1 + E) ** 2, 1 / ETA) * 4 * math.pi * G * np.maximum(rho[i][c], 1e-3))
        return ac, lim
    def selfpush():
        """the push of a body on itself adds up to nothing in the field equation, not in the stand-in: each connected body of pushed charge loses its mean push, found once a common step (DEPARTURES D3)"""
        new = np.zeros((n, 3)); k = np.flatnonzero((hp * hp).sum(1) > 0)
        if len(k):
            g = groups(x[k]); W = np.bincount(g, m[k]); H = np.stack([np.bincount(g, m[k] * hp[k, j]) / W for j in range(3)], 1); j = int(W.argmax()); net.append((t * TU, float(np.sqrt((H[j] ** 2).sum())), float(np.bincount(g, m[k] * np.sqrt((hp[k] ** 2).sum(1)))[j] / W[j])))
            if mend: new[k] = H[g]
        return new
    def bodypull(t): a, _, _, _, _, w = env(t); return -((1. if still else 1 + (1 - w) / F) * m) @ ball(x - bx) + lam * bx + (spread(bx[None], a, w)[0] if not still and w > 0 else 0.)
    def pec(i, ac, lim, t): _, _, _, bm, e, _ = env(t); y = ac + (G * bm - lam) * x[i]; return np.minimum(lim, acc ** .5 * np.sqrt(e * ef[i] / (np.sqrt((y * y).sum(1)) + 1e-30)))
    lev = lambda w: np.clip(np.ceil(np.log2(np.maximum(w, 1e-9))), 0, LM).astype(np.int8)
    def read(t):
        r = np.sqrt(((x - bx) ** 2).sum(1)); return dict(t=t * TU, c=[float(m[r < q].sum()) for q in R_], calm=[float(m[calm & (r < q)].sum() / max(m[r < q].sum(), 1.)) for q in R_], heavy=float(m[~fine & (r < 200)].sum() / max(m[r < 200].sum(), 1.)))
    ends = [t1 - k * .05 / TU for k in range(int(round(span / .05)), -1, -1)]; more = [k * .5 / TU for k in range(1, 40)]; sn = [tofa(1 / (1 + z)) for z in snaps] if not still else []; marks = sorted(q for q in set(ends + [q for q in more + sn if q < ends[0] - 1e-3] + ([] if still else [tb])) if q > t + 1e-9); every = np.arange(n); ab = np.zeros(3); tops = 0
    if mee: law.hs = eps; mee.plan(x, calm, .05, 0.); rho = mee.all
    a, lim = force(every, t); ab = bodypull(t) if seeded else ab
    while marks:
        ax, _, _, _, _, _ = env(t); H = 0. if still else Hof(ax); top = min(dtm / TU, .02 / H if H else 1e9); k = max(1, math.ceil((marks[0] - t) / top - 1e-9)); top = (marks[0] - t) / k; h = top / NS; hb = top / 2 ** LB; tops += 1
        if mee: mee.plan(x, calm, top, 0. if still else T.RCOLD / ax ** 3); rho = mee.all
        if push: c_ = selfpush(); a += corr - c_; corr[:] = c_
        lv = lev(top / pec(every, a, lim, t)); dl = top / 2. ** lv; v += (.5 * dl)[:, None] * a; s = last = 0; tt = t; bv = bv + .5 * hb * ab
        while s < NS:
            j = 2 ** (LM - max(int(lv.max()), LB)); s += j; x += (j * h) * v; t = tt + s * h if s < NS else tt + top; low = LM - ((s & -s).bit_length() - 1)
            if seeded: bx = bx + (j * h) * bv
            e = np.flatnonzero(lv >= low)
            if len(e):
                ae, le = force(e, t); de = dl[e]; ve = v[e] + (.5 * de)[:, None] * ae
                if jt:
                    r = np.sqrt((x[e] ** 2).sum(1)); u = x[e] / r[:, None]; k = np.flatnonzero(~turned[e] & ((ve * u).sum(1) <= 0))
                    if len(k): z = rng.normal(size=(len(k), 3)); z -= (z * u[k]).sum(1)[:, None] * u[k]; z /= np.sqrt((z * z).sum(1))[:, None]; ve[k] += (jt * np.sqrt(r[k] * np.maximum(-((ae[k] - lam * x[e[k]]) * u[k]).sum(1), 0.)))[:, None] * z; turned[e[k]] = True
                if s < NS: l = lv[e]; wn = lev(top / pec(e, ae, le, t)); up = (wn < l) & (l - 1 >= low); l = np.where(wn > l, wn, np.where(up, l - 1, l)).astype(np.int8); lv[e] = l; de = top / 2. ** l; dl[e] = de; ve += (.5 * de)[:, None] * ae
                v[e] = ve; a[e] = ae
            if mee:
                hit = False
                for n_ in range(last // (NS // 16) + 1, s // (NS // 16) + 1): hit |= mee.due(n_, x, v, calm, top)
                if hit: Z = L3.Points(m, calm, ef)
                last = s
            if seeded and LB >= low: ab = bodypull(t); bv = bv + (.5 if s == NS else 1.) * hb * ab
        if marks and t >= marks[0] - 1e-9:
            q = marks.pop(0)
            if not still and any(abs(q - y) < 1e-9 for y in sn): shot["%.2f" % (1 / aoft(t) - 1)] = x[fine].astype(np.float32)
            if not seeded and q >= tb - 1e-9: ic = np.flatnonzero(fine); w = L3.within(x[ic], x[ic], m[ic], 30.); bx = x[ic[int(w.argmax())]].copy(); bv = v[ic][((x[ic] - bx) ** 2).sum(1) < 900].mean(0); seeded = True; ab = bodypull(t)
            if seeded: (out if q >= ends[0] - 1e-9 else hist).append(read(t))
            if log and (len(hist) + len(out)) % 8 == 1: log("  t %.2f Gyr: steps %d, calls %d, sums %.0f, deepest %d, calm %.3f, %.0f s" % (t * TU, tops, ev[1], ev[0] / n, lv.max(), calm[fine].mean(), time.time() - w0))
    half = out[len(out) // 2:]; c = np.mean([o["c"] for o in half], 0)
    return dict(foot=foot, push=bool(push), M=M, X=X, r=R_.tolist(), c=c.tolist(), calm=np.mean([o["calm"] for o in half], 0).tolist(), heavy=max(o["heavy"] for o in half), hist=hist, last=out, meetings=dict(law.n) if law else None, net=net[::10], sec=time.time() - w0, calls=ev[1], sums=ev[0] / n, places=n, point=float(m[fine].min()), body=[bx.tolist(), bv.tolist()], _x=x, _v=v, _m=m, _calm=calm, _fine=fine, _shot=shot)
