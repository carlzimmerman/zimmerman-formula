"""LGR1 library: a group of galaxies that grows out of lumps, in three dimensions, under GWP13's law of meetings. FROZEN_CRITERIA.md (185107a711), section 2.
Forces, push, steps and the hot gas are TCL3's (tcl3_lib.run), with the lines in CHANGES replaced, each found exactly once: only calm points push and are pushed, and charges meet.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, inspect; sys.dont_write_bytecode = True
import numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); BIG = ROOT + "/_external_data/lgr1"; RUNS = BIG + "/runs"; os.makedirs(RUNS, exist_ok=True)
for p in ("TCL2_growing_cluster", "TCL3_lumpy_cluster", "TCL4_lumpy_cluster_again", "GWP1_push_that_gives_way"): sys.path.insert(0, HERE + "/../../closure_2026_12_22/" + p)
import tcl3_lib as L3, tcl4_lib as Q4
END = "LGR1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
T, G, TU, F, A0, KL, FT = L3.T, L3.G, L3.TU, L3.F, L3.A0, L3.KL, ("canonical", "alt"); RAD = np.array([50., 100., 150., 200., 300., 500., 700., 1000.])
CM2G = 2.0891e-10                                                   # kpc^2/Msun
def _groups():
    a = sys.argv; sys.argv = ["x"]
    try: import gwp_groups as W
    finally: sys.argv = a
    return W
GW = _groups(); BODY = L3.BODY; KD = ("group1", "group2"); ST = dict(group1=1, group2=2)
for k in KD: BODY[k] = GW.body(ST[k])
def miss(f, q, kind, low=1.):
    """GWP1's miss over the 20 groups, dex, plus: too light. low: their measured masses times this"""
    return GW.miss(f, np.asarray(q), ST[kind]) + math.log10(low)
box = lambda kind: 81. * (BODY[kind]["Mt"] / BODY["xcop"]["Mt"]) ** (1 / 3)
# ---------------------------------------------------------------- the law of meetings
class Law:
    """k cm^2/g at w0 km/s, wb km/s. give: share of the push's energy a breaking hands over; half: a soft meeting stops one only (both for the sabotages). fell: charge meets only where the cold density is more than this many times the mean (0: everywhere, the voting law)"""
    def __init__(s, k=200., wb=800., seed=1, w0=200., give=1., half=False, fell=0.):
        s.kx, s.wb, s.g, s.give, s.half, s.fell = k * CM2G * w0, wb, np.random.default_rng(seed), give, half, fell; s.n = dict(soft=0, broke=0, passed=0, warm=0., handed=0., odds=0., most=0., dp=0., ysum=0., ny=0)
    def density(s, x, m, at, k=32):
        """density of the k nearest others round each place of the list, and who they are"""
        t = cKDTree(x); d, j = t.query(x[at], k + 1, workers=3); return (k - 1) * m / (4 / 3 * math.pi * np.maximum(d[:, -1], 1e-6) ** 3), j[:, 1:]
    def meet(s, x, v, calm, m, at, rho, nb, dt, depth):
        """one round of meetings for the calm points in `at`. dt in kpc/(km/s) or one number per point. depth(i): y at points i. Changes v and calm; says who broke"""
        P = s.kx * rho * dt; s.n["odds"] += float(P.sum()); s.n["most"] = max(s.n["most"], float(P.max()) if len(P) else 0.); u = s.g.random(len(at)); k = np.flatnonzero(u < P); i = at[k]; j = nb[k, s.g.integers(0, nb.shape[1], len(k))]
        ok = calm[i] & ~(calm[j] & (s.g.random(len(k)) < .5)); i, j = i[ok], j[ok]; broken = []     # a pair of calm ones can be drawn from either side
        while len(i):
            o = s.g.permutation(len(i)); i, j = i[o], j[o]; seen = np.full(len(x), -1); q = np.arange(len(i)); seen[j[::-1]] = q[::-1]; a = np.full(len(x), len(i)); np.minimum.at(a, i, q); np.minimum.at(a, j, q); now = (a[i] == q) & (a[j] == q); I, J = i[now], j[now]; i, j = i[~now], j[~now]
            h = calm[I]; I, J = I[h], J[h]                                                       # who broke in an earlier round does not meet again
            if not len(I): continue
            d = v[I] - v[J]; w = np.sqrt((d * d).sum(1)); c = .5 * (v[I] + v[J]); hard = w >= s.wb; soft = ~hard & calm[J]; s.n["passed"] += int((~hard & ~soft).sum()); p0 = (v[I] + v[J])[hard | soft]
            if soft.any():
                if s.half: v[I[soft]] = c[soft]
                else: v[I[soft]] = c[soft]; v[J[soft]] = c[soft]
                s.n["soft"] += int(soft.sum()); s.n["warm"] += float((w[soft] ** 2).sum()) / 4
            if hard.any():
                A, B = I[hard], J[hard]; e = np.concatenate([A, B]); y = np.zeros(len(e)); cc = calm[e]; y[cc] = depth(e[cc]); y1, y2 = y[:len(A)], y[len(A):]; z = s.g.normal(size=(len(A), 3)); z /= np.sqrt((z * z).sum(1))[:, None]; wn = np.sqrt(w[hard] ** 2 + 4 * s.give * (y1 + y2)); v[A] = c[hard] + .5 * wn[:, None] * z; v[B] = c[hard] - .5 * wn[:, None] * z
                got = float((wn ** 2 - w[hard] ** 2).sum()) / 4; s.n["handed"] += got; s.n["ysum"] += float((y1 + y2).sum()); s.n["ny"] += int(cc.sum()); s.n["broke"] += len(A); calm[A] = calm[B] = False; broken.append(e[cc])
            if len(p0): s.n["dp"] = max(s.n["dp"], float(np.abs((v[I] + v[J])[hard | soft] - p0).max()))
        return np.concatenate(broken) if broken else np.zeros(0, int)
class Meetings:
    """when who may meet: each calm point at its own pace, so that its odds per round stay under a quarter; densities are taken afresh at each round"""
    def __init__(s, law): s.law = law; s.lv = None; s.rate = None
    def plan(s, x, calm, one, m, top, mean=0.):
        """once a common step: density and pace of every calm point"""
        s.who = np.flatnonzero(one); c = np.flatnonzero(calm[s.who]); r, _ = s.law.density(x[s.who], m, c); r = np.where(r > s.law.fell * mean, r, 0.); s.at = s.who[c]; s.rho = r; s.lv = np.clip(np.ceil(np.log2(np.maximum(s.law.kx * r * top / .25, 1e-9))), 0, 6).astype(int); s.at, s.lv, s.rho = s.at[s.law.kx * r * top > 1e-4], s.lv[s.law.kx * r * top > 1e-4], r[s.law.kx * r * top > 1e-4]
    def due(s, n, x, v, calm, m, top, depth):
        """n: number of this 1/64 of the common step, 1 to 64"""
        low = 6 - ((n & -n).bit_length() - 1); e = np.flatnonzero((s.lv >= low) & calm[s.at])
        if not len(e): return np.zeros(0, int)
        at, lv = s.at[e], s.lv[e]; far = s.rho[e].min() / 30; near = np.zeros(len(x), bool); near[s.at[s.rho >= far]] = True; near[s.free(x, calm, at)] = True; w = np.flatnonzero(near)
        if len(w) < 40: return np.zeros(0, int)
        back = np.full(len(x), -1); back[w] = np.arange(len(w)); rho, nb = s.law.density(x[w], m, back[at]); return s.law.meet(x, v, calm, m, at, rho, w[nb], top / 2. ** lv, depth)
    def free(s, x, calm, at):
        """free charge in the box round those whose turn it is"""
        k = s.who[~calm[s.who]]
        if not len(k): return k
        lo, hi = x[at].min(0) - 100, x[at].max(0) + 100; return k[((x[k] > lo) & (x[k] < hi)).all(1)]
def ray(Z, xi, c0, bc, D0, a0, e, eta=.003, n=160):
    """depth y of the push at places xi: the sum of a0 E along a straight line outward against g_c, to where the push ends (first place without a push), (km/s)^2"""
    if not len(xi): return np.zeros(0)
    g = lambda p: G * Z.sums(p - c0, np.ones(len(p)), e)[0][:, 3:] + G * bc * p; g0 = g(xi); u = -g0 / (np.sqrt((g0 * g0).sum(1)) + 1e-30)[:, None]; s = np.r_[0., np.geomspace(1.5, 4000., n - 1)]; p = (xi[:, None, :] + s[None, :, None] * u[:, None, :]).reshape(-1, 3); a = g(p); q = np.sqrt((a * a).sum(1)) + 1e-30
    f = (a0 * L3.push(q / a0, D0, eta) / q * -(a * np.repeat(u, n, 0)).sum(1)).reshape(len(xi), n); off = np.cumsum(f == 0, 1) > 0; f = np.where(off, 0., f); return np.maximum((.5 * (f[:, 1:] + f[:, :-1]) * np.diff(s)).sum(1), 0.)
# ---------------------------------------------------------------- TCL3's run with the law in it
CHANGES = [("log=None, body=None, fixed=False):", "log=None, body=None, fixed=False, law=None, snap=None):"),
    ("ef = np.where(np.r_[fine, fine], 1., 2.)\n", "ef = np.where(np.r_[fine, fine], 1., 2.); calm = None\n"),
    ("    b = body or Body(B);", "    calm = cold.copy(); one = cold & (mt < 1.5 * mt[cold].min()); mc = float(mt[cold].min()); mee = Meetings(law) if law else None\n    b = body or Body(B);"),
    ("Z = Points(mt, cold, ef); LM, LB = 9, 4;", "Z = Points(mt, calm, ef); LM, LB = 9, 4;"),
    ("xi, ci, e2 = x[i], cold[i], ef[i] ** 2;", "xi, ci, e2 = x[i], calm[i], ef[i] ** 2;"),
    ("nonlocal x, v, mt, cold, ef, a, Z", "nonlocal x, v, mt, cold, ef, a, Z, calm, one"),
    ("x, v, mt, cold, ef, a = x[k], v[k], mt[k], cold[k], ef[k], a[k]; new = True", "x, v, mt, cold, ef, a, calm, one = x[k], v[k], mt[k], cold[k], ef[k], a[k], calm[k], one[k]; new = True"),
    ("if new: Z = Points(mt, cold, ef)", "if new: Z = Points(mt, calm, ef)"),
    ("return dict(t=t * TU, c=c.tolist(),", "return dict(t=t * TU, calm=[float(mt[calm & (r < R)].sum() / max(mt[cold & (r < R)].sum(), 1.)) for R in RAD], c=c.tolist(),"),
    ("s = 0; tt = t; tops += 1\n", "s = 0; tt = t; tops += 1; last = 0\n        if mee: mee.plan(x, calm, one, mc, top, RCOLD / aoft(t) ** 3)\n"),
    ("            if move and LB >= low: ab = bodypull(t)", """            if mee:
                for n_ in range(last // (NS // 64) + 1, s // (NS // 64) + 1):
                    H_, D_, bc_, _, e_ = env(t); Z.place(x, b.x if seeded else np.zeros(3)); br = mee.due(n_, x, v, calm, mc, top, lambda i_: ray(Z, x[i_], b.x if seeded else np.zeros(3), bc_, D_, a0, e_, eta))
                    if len(br): Z = Points(mt, calm, ef)
                last = s
            if move and LB >= low: ab = bodypull(t)"""),
    ("            q = marks.pop(0)\n", "            q = marks.pop(0)\n            if snap is not None and abs(1 / aoft(t) - 2) < .02: snap.append((x[cold].copy(), mt[cold].copy(), 1 / aoft(t) - 1))\n"),
    ("_x=x, _v=v, _m=mt, _c=cold, _b=", "calm=np.mean([z['calm'] for z in out], 0).tolist(), meetings=dict(law.n) if law else None, _calm=calm, _x=x, _v=v, _m=mt, _c=cold, _b=")]
def _make():
    s = inspect.getsource(L3.run)
    for a, b in CHANGES: assert s.count(a) == 1, (a, s.count(a)); s = s.replace(a, b)
    ns = dict(vars(L3)); ns.update(RAD=RAD, Meetings=Meetings, ray=ray, __name__="lgr1_run"); exec(compile(s, "lgr1_run", "exec"), ns); return ns["run"]
run3 = _make()
def run(S, kind, foot, law=None, eps=5., **kw): return run3(S, kind, foot, tau=0, pushon=law is not None if "pushon" not in kw else kw.pop("pushon"), eps=eps, law=law, **kw)
def lumps(x, m, z, n_=0.2, least=3e11):
    """friends of friends of the cold points at redshift z; m: their masses. Lumps of `least` Msun (cold and ordinary together) or more: lists of members"""
    k = np.flatnonzero(m < 1.5 * m.min()); rho = T.RCOLD * (1 + z) ** 3; ll = n_ * (m[k].min() / rho) ** (1 / 3); p = cKDTree(x[k]).query_pairs(ll, output_type="ndarray")
    from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components
    c = connected_components(coo_matrix((np.ones(len(p)), (p[:, 0], p[:, 1])), shape=(len(k),) * 2), directed=False)[1]; M = np.bincount(c, m[k]) * (1 + F) / F; return [(float(M[a]), k[c == a]) for a in np.argsort(-M) if M[a] >= least]
