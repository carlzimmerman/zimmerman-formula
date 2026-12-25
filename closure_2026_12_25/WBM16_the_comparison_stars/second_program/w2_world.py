"""WBM16 second program: who is who (field, teachers, gone pairs, our pairs), and all fitted stars with their noise factors."""
from w2_lib import *
from w2_fit import stars

WBM15 = lambda: np.load(os.path.join(EXT, "wbm15_second/visits_padded.npz"))["ids"]


def world():
    """dict: field, fk (0 none, 1 acceleration, 2/3 orbit in positions, 4 speeds or eclipses, 5 smaller lists), fw; tid, tk (teachers among the controls); gid, gk, gv (gone pairs); pairs (index into U_main) with both stars read"""
    W = who(); P = {k[7:]: v for k, v in load(os.path.join(EXT, "wbm_shared/pairs.npz")).items() if k.startswith("U_main|")}; ids = WBM15()
    a, b = P["source_id1"], P["source_id2"]
    if OWN:                                # part 1 on WBM15's own stars: all on no list
        ids = ids[~np.isin(ids, np.r_[W["field"], W["ctrl"]])]; w = dict(field=ids, fk=np.zeros(len(ids), int), fw=np.ones(len(ids)), tid=ids[:0], tk=np.zeros(0, int))
    elif REAL:
        assert not np.isin(W["gid"], W["field"]).any(); t = W["teach"] & ~np.isin(W["ctrl"], W["field"]); w = dict(field=W["field"], fk=W["fk"], fw=W["fw"], tid=W["ctrl"][t], tk=W["ck"][t])
    else:                                            # WBM15's stars stand in; strong bends (as the older program saw them) are put on lists more often
        ids = ids[~np.isin(ids, np.r_[W["field"], W["ctrl"]])]; g = np.random.default_rng(99); D = load(os.path.join(EXT, "wbm15_second/stars.npz"))["D"]; D = D_old(ids); p = np.where(D > 30, .6, np.where(D > 13.8, .1, .01)); k = np.where(g.random(len(ids)) < p, g.choice([1, 3, 4], len(ids), p=[.3, .5, .2]), 0)
        w = dict(field=ids, fk=k, fw=g.choice([.5, 1., 2.], len(ids))); s = np.r_[g.permutation(np.flatnonzero(D > 13.8))[:80], g.permutation(np.flatnonzero(D < 13.8))[:200]]; w["tid"] = ids[s]; w["tk"] = np.where(D[s] > 13.8, g.choice([1, 1, 3, 4], len(s)), g.choice([1, 3, 3, 3, 4], len(s), p=[.06, .27, .27, .2, .2]))
    q = np.isin(a, ids) & np.isin(b, ids); w.update(gid=W["gid"], gk=W["gk"], gv=W["gv"], pairs=np.flatnonzero(q), P=P); return w


def D_old(ids):
    """D of the older second program (it kept its stars in order of visits)"""
    v = np.load(os.path.join(EXT, "wbm15_second/visits_padded.npz")); A = {k: v[k] for k in ("ids", "t", "ok")}; d = (np.diff(A["t"], axis=1) * 365.25 * 1440 < 1) & A["ok"][:, 1:] & A["ok"][:, :-1]; two = np.zeros_like(A["ok"]); two[:, 1:] |= d; two[:, :-1] |= d; o = np.argsort((A["ok"] & ~two).sum(1), kind="stable")
    old = A["ids"][o]; D = load(os.path.join(EXT, "wbm15_second/stars.npz"))["D"]; s = np.argsort(old); return D[s][np.searchsorted(old[s], ids)]


def fitted():
    """all stars of step 2 in one table (order of S.ids), per variant; flat left-overs"""
    S = stars(); T = {}; n = len(S.ids)
    for i in range(3):
        Z = load(os.path.join(OUT, "fit_%d.npz" % i)); k = S.find(Z.pop("ids")); m = np.zeros(n, bool); m[k] = True; f = m[S.row]
        for a, v in Z.items():
            if a.endswith("|r") or a.endswith("|use"): T.setdefault(a, np.zeros(len(f), v.dtype))[f] = v
            else: T.setdefault(a, np.zeros((n,) + v.shape[1:], v.dtype))[k] = v
    return S, T


class Sample:
    """field, teachers and pair stars with D over their noise factors. Bins and factors: field stars on no list; pair stars keep their own (WBM15's stars)."""
    def __init__(self):
        self.S, self.T = fitted(); self.w = w = world(); S, T = self.S, self.T; C = catalogue(S.ids); self.G, self.C = C["phot_g_mean_mag"], C; enough = lambda r: (r >= 0) & (S.cnt[r] >= 20); self.f = S.find(w["field"]); self.have = enough(self.f)
        self.fk, self.fw = w["fk"][self.have], w["fw"][self.have]; self.f = self.f[self.have]; self.nol = self.f[self.fk == 0]; self.t = S.find(w["tid"]); q = enough(self.t); self.tk = w["tk"][q]; self.t = self.t[q]
        i, j = S.find(w["P"]["source_id1"][w["pairs"]]), S.find(w["P"]["source_id2"][w["pairs"]]); self.i, self.j = i, j; self.p = np.unique(np.r_[i, j]); self.edF, self.edP = edges(self.G[self.nol]), edges(self.G[self.p]); isp = np.zeros(len(S.ids), bool)
        if REAL: isp[self.p] = True; late = np.isin(S.ids, np.setdiff1d(np.r_[w["P"]["source_id1"], w["P"]["source_id2"]], WBM15())); isp |= late        # in the dry run everything uses the field's
        self.isp = isp; self.bF, self.bP = tenth(self.G, self.edF), tenth(self.G, self.edP); self.k = {}; self.kh = {}
        for v in VARS:
            D = T[v + "|D"]; self.k[v] = kF, kP = middles(D[self.nol], self.bF[self.nol]), middles(D[self.p], self.bP[self.p]); T[v + "|Dn"] = D / np.where(isp, kP[self.bP], kF[self.bF])
            h = [np.r_[T[v + "|D0"][r][T[v + "|ok0"][r]], T[v + "|D1"][r][T[v + "|ok1"][r]]] for r in (self.nol, self.p)]; bb = [np.r_[b[r][T[v + "|ok0"][r]], b[r][T[v + "|ok1"][r]]] for r, b in ((self.nol, self.bF), (self.p, self.bP))]; self.kh[v] = kF, kP = middles(h[0], bb[0]), middles(h[1], bb[1])
            for a in ("D0", "D1"): T[v + "|" + a + "n"] = T[v + "|" + a] / np.where(isp, kP[self.bP], kF[self.bF])
        T["base|firmn"] = T["base|firm"] / np.where(isp, self.k["base"][1][self.bP], self.k["base"][0][self.bF])
        # usual variance of one CCD position by brightness; misfit of the straight path in these units (what a bend adds to RUWE squared)
        o = T["base|one"]; mid = np.array([np.median(o[self.nol][self.bF[self.nol] == a]) for a in range(10)]); gm = np.array([np.median(self.G[self.nol][self.bF[self.nol] == a]) for a in range(10)]); self.one = np.exp(np.interp(self.G, gm, np.log(mid))); self.x = T["base|fall"] / T["base|siv"] / self.one
