"""
SRF2 core: speed-free like-for-like features, the three entries (E1 log shift, E2 a0 shift, E3 deep-regime
deformation), the faithful grade (SR_LAW A1-A3b, A5, A7; VFR1's E2-fixed A6; VFR1's PD1 per-galaxy Upsilon refit for
A4, per-point mode), and a numpy expression-tree GP.

Criteria: FROZEN_CRITERIA.md (committed alone first).  No network.  Footings never pooled.
"""
import os, sys, math, json, re, contextlib, io, hashlib
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
SRL = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_09_WAVE5", "SR_LAW")
PD1 = os.path.join(REPO, "closure_2026_11_09", "PD1_phantom_is_dust", "pd1.py")
sys.path.insert(0, SRL)
import srdata as S          # noqa: E402
import sr_law_eval as E     # noqa: E402
K = S.K

FEATS_ALL = ["lmb", "lms", "fg", "lrh", "lsig", "lsigs", "lgk", "lq"]
FOOTS = ("canonical", "alt")
A0 = {"canonical": S.A0C, "alt": S.A0A}
LINE = -0.10
G10A_LINE = 0.0660


# ------------------------------------------------------------------ law and entries
def nu_law(y):
    return 0.5 + np.sqrt(0.25 + 1.0 / np.maximum(y, 1e-14))


def y_of_nu(nu):
    nu = np.maximum(nu, 1.0 + 1e-12)
    return 1.0 / (nu * (nu - 1.0))


def entry_nu(nu, y, F, e, clip=(-3.0, 0.0)):
    """corrected boost nu' with 1 <= nu' <= nu (every entry only weakens the phantom)"""
    F = np.clip(F, *clip)
    if e == 1:
        return np.clip(nu * 10.0 ** F, 1.0, nu)
    if e == 2:
        return np.minimum(nu_law(y * 10.0 ** (-F)), nu)
    if e == 3:
        return 1.0 + (nu - 1.0) * (1.0 + 1.0 / np.maximum(y, 1e-14)) ** F
    raise ValueError(e)


def dshift(nu, y, F, e, clip=(-3.0, 0.0)):
    """D' - D = log10 nu - log10 nu'  (>= 0)"""
    return np.log10(nu) - np.log10(entry_nu(nu, y, F, e, clip))


# ------------------------------------------------------------------ data
def wang_rhi_kpc(mhi_msun):
    return 0.5 * 10 ** (0.506 * np.log10(mhi_msun) - 3.293)


def feats_of(Ms, Mg, rh, MHI):
    Mb = Ms + Mg
    G, MSUN, KPC = K.G, K.MSUN, K.KPC
    return dict(
        lmb=math.log10(Mb / 1e8), lms=math.log10(max(Ms, 1.0) / 1e8), fg=Mg / Mb, lrh=math.log10(rh),
        lsig=math.log10(Mb / (2 * math.pi * rh ** 2) / 1e7),
        lsigs=math.log10(max(Ms, 1.0) / (2 * math.pi * rh ** 2) / 1e7),
        lgk=math.log10(G * Mb * MSUN / (3 * rh * KPC) ** 2 / 1e-10),
        lq=math.log10(rh / float(wang_rhi_kpc(MHI))))


class Data:
    """everything one footing-pair of runs needs; built once, then forked into workers"""

    def __init__(self, mut=False):
        self.mut = mut
        self.HUD, self.SP = S.load_table()
        hraw = {r["name"]: r for r in K.load_huds()}
        sraw = {r["name"]: r for r in K.load_sparc(require_lowq=False)}
        self.sraw = sraw
        self._capture(mut)
        names_sp = list(self.CAPS["canonical"].keys())
        assert names_sp == list(self.CAPS["alt"].keys())
        self.names_sp = names_sp
        rows = []
        self.raw = []                                   # (M_star, M_gas, r_h, M_HI) per galaxy, for the R2 jitter
        for x in self.HUD:
            r = hraw[x["name"]]
            rows.append(feats_of(r["Mstar"], r["Mgas"], r["rh"], 10 ** r["logMHI"]))
            self.raw.append((r["Mstar"], r["Mgas"], r["rh"], 10 ** r["logMHI"]))
        self.nofeat = []
        for nm in names_sp:
            r = sraw.get(nm)
            if r is None or r["Reff"] <= 0 or r["MHI"] <= 0 or r["L36"] <= 0:
                self.nofeat.append(nm)
                rows.append(None)
                continue
            rows.append(feats_of(0.5 * r["L36"] * 1e9, 1.33 * r["MHI"] * 1e9, r["Reff"], r["MHI"] * 1e9))
            self.raw.append((0.5 * r["L36"] * 1e9, 1.33 * r["MHI"] * 1e9, r["Reff"], r["MHI"] * 1e9))
        self.has = np.array([r is not None for r in rows])
        med = {f: float(np.median([r[f] for r in rows if r is not None])) for f in FEATS_ALL}
        self.Xall = np.array([[(r or med)[f] for f in FEATS_ALL] for r in rows], float)   # 105 + 175
        self.nH = len(self.HUD)
        pos = {nm: i for i, nm in enumerate(names_sp)}
        self.sr_idx = np.array([self.nH + pos[x["name"]] for x in self.SP])               # 153 rows -> galaxy
        self.isfaint = np.array([x["subset"]["faint"] for x in self.SP])
        self.subs = {s: np.array([x["subset"][s] for x in self.SP]) for s in S.SUBS}
        self.mask = np.load(os.path.join(SRL, "mask_r1.npy"))                               # HUD + SP rows
        self.trH, self.trS = self.mask[:self.nH], self.mask[self.nH:]
        self.row = {}
        for f in FOOTS:
            Dk, nk = ("D", "nu") if f == "canonical" else ("Dalt", "nualt")
            if mut:
                # whole chain with a0 x 10: HUD D from D_N and the mutated nu; SPARC rows rebuilt with K
                a0m = A0[f] * 10.0
                Dh = np.array([x["DN"] - math.log10(float(K.nu(x["y"] * A0["canonical"] / a0m))) for x in self.HUD])
                nuh = np.array([float(K.nu(x["y"] * A0["canonical"] / a0m)) for x in self.HUD])
                tmp = [K.sparc_row_pred(sraw[x["name"]], a0m) for x in self.SP]
                Ds = np.array([t[0] for t in tmp]); nus = np.array([t[2] for t in tmp])
            else:
                Dh = np.array([x[Dk] for x in self.HUD]); nuh = np.array([x[nk] for x in self.HUD])
                Ds = np.array([x[Dk] for x in self.SP]); nus = np.array([x[nk] for x in self.SP])
            self.row[f] = dict(Dh=Dh, nuh=nuh, yh=y_of_nu(nuh), Ds=Ds, nus=nus, ys=y_of_nu(nus),
                               rms0=float(np.sqrt(np.mean(Ds ** 2))))
        self._prep_pd1()

    # -------------------------------------------------- PD1 capture, verbatim from VFR1 / the audit
    def _capture(self, mut):
        src = open(PD1).read()
        prefix = src[:src.index("# ---------------- gates")]
        a, b = prefix.index("GALS = Q8.load_sparc();"), prefix.index("lU, lN =")
        prefix = prefix[:a] + "GALS = Q8.load_sparc()\n" + prefix[b:]
        PD = {"__file__": PD1, "__name__": "pd1_p2_srf2"}
        cwd = os.getcwd(); os.chdir(REPO)
        with contextlib.redirect_stdout(io.StringIO()):
            exec(compile(prefix, PD1, "exec"), PD)
        text = src[src.index("def sparc("):src.index("def cl_points(")]
        exec(compile(text, PD1, "exec"), PD)
        old = ("ge = np.where(inside, glaw(g, a0), gout) + (np.array([G * m_left(r_, left, rms) / r_ ** 2 for r_ in Rm])"
               "[:, None] if left > 0 else 0.0)")
        new = ("core = np.where(inside, glaw(g, a0), gout); lf = (np.array([G * m_left(r_, left, rms) / r_ ** 2 for r_ "
               "in Rm])[:, None] if left > 0 else 0.0); ge = core + lf; CAPTURE(q, g + lf * 10 ** Tf, core * 10 ** Tf - g)")
        assert text.count(old) == 1
        CAPS = {"canonical": {}, "alt": {}}
        CUR = {"f": None}
        PD["CAPTURE"] = lambda q, n, x: CAPS[CUR["f"]].__setitem__(q["name"], (q, n, x))
        exec(compile(text.replace(old, new).replace("def sparc(", "def capture_sparc("), PD1, "exec"), PD)
        META = json.load(open(PD1[:-3] + ".json"))
        self.REF = {}
        for f in FOOTS:
            CUR["f"] = f
            tab = META[f]["share_tables"]["z0.0"]
            a0 = PD["A0"][f] * (10.0 if mut else 1.0)
            with contextlib.redirect_stdout(io.StringIO()):
                self.REF[f] = PD["capture_sparc"](f, a0, tab)["all"]["rms"]
        os.chdir(cwd)
        self.CAPS = CAPS
        self.UPS = np.asarray(PD["Q8"].UPS)

    def _prep_pd1(self):
        self.P = {}
        for f in FOOTS:
            L = []
            for nm in self.names_sp:
                q, n, ph = self.CAPS[f][nm]
                lr = np.log10(q["GO"])[:, None] - np.log10(np.maximum(n + ph, 1e-300))
                W = np.where(q["OK"], q["W"][:, None], 0.)
                r0 = np.where(q["OK"], lr, 0)
                bare = q["GB"]
                z = (bare + ph) / np.maximum(bare, 1e-300)
                valid = z > 1
                nu = np.where(valid, z, 2.0)
                L.append(dict(n=n, ph=ph, W=W, OK=q["OK"], r0=r0, valid=valid, nu=nu, y=y_of_nu(nu),
                              lt=np.log10(np.maximum(n + ph, 1e-300)),
                              EN=W.sum(0), E0=(W * r0 * r0).sum(0)))
            self.P[f] = L

    def pd1_grade(self, foot, Fsp, e, clip=(-3.0, 0.0), per_galaxy=False):
        """per-point mode: refit each galaxy's Upsilon with the correction applied; Fsp over the 175 (0 = none)"""
        new, wn, ups = [], [], []
        for i, g in enumerate(self.P[foot]):
            f = float(Fsp[i])
            if f == 0.0 or not np.isfinite(f):
                kn = int(np.argmin(g["E0"] / np.maximum(g["EN"], 1e-300)))
                new.append(g["E0"][kn]); wn.append(g["EN"][kn]); ups.append(self.UPS[kn]); continue
            nup = entry_nu(g["nu"], g["y"], f, e, clip)
            Sx = np.where(g["valid"], (nup - 1.0) / (g["nu"] - 1.0), 1.0)
            up = g["lt"] - np.log10(np.maximum(g["n"] + Sx * g["ph"], 1e-300))
            sh = np.where(g["OK"], up, 0)
            s2 = (g["W"] * sh ** 2).sum(0); cr = (2 * g["W"] * g["r0"] * sh).sum(0)
            with np.errstate(divide="ignore", invalid="ignore"):
                kn = int(np.argmin((g["E0"] + s2 + cr) / np.maximum(g["EN"], 1e-300)))
            new.append(g["E0"][kn] + s2[kn] + cr[kn]); wn.append(g["EN"][kn]); ups.append(self.UPS[kn])
        rms = float(np.sqrt(sum(new) / sum(wn)))
        um = float(np.median(ups))
        if per_galaxy:
            return rms, um, np.array(ups, float)
        return rms, um


# ------------------------------------------------------------------ expression trees
BIN = {"+": np.add, "-": np.subtract, "*": np.multiply, "/": np.divide, "min": np.minimum, "max": np.maximum}
UN = {"exp": lambda a: np.exp(np.clip(a, -50, 50)), "log": lambda a: np.log(np.abs(a)), "sq": np.square,
      "tanh": np.tanh}
OPSETS = {"O1": (["+", "-", "*", "/"], []), "O2": (["+", "-", "*", "/"], ["exp", "log", "sq"]),
          "O3": (["+", "-", "*", "/", "min", "max"], ["tanh"])}


def ev(t, X):
    k = t[0]
    if k == "x":
        return X[:, t[1]]
    if k == "c":
        return np.full(X.shape[0], t[1])
    if k in UN:
        return UN[k](ev(t[1], X))
    return BIN[k](ev(t[1], X), ev(t[2], X))


def size(t):
    if t[0] in ("x", "c"):
        return 1
    return 1 + sum(size(c) for c in t[1:])


def nconst(t):
    if t[0] == "c":
        return 1
    if t[0] == "x":
        return 0
    return sum(nconst(c) for c in t[1:])


def used(t, acc=None):
    acc = set() if acc is None else acc
    if t[0] == "x":
        acc.add(t[1])
    elif t[0] != "c":
        for c in t[1:]:
            used(c, acc)
    return acc


def show(t, names):
    k = t[0]
    if k == "x":
        return names[t[1]]
    if k == "c":
        return "%.6g" % t[1]
    if k in UN:
        return "%s(%s)" % ("log|.|" if k == "log" and False else k, show(t[1], names))
    if k in ("min", "max"):
        return "%s(%s, %s)" % (k, show(t[1], names), show(t[2], names))
    return "(%s %s %s)" % (show(t[1], names), k, show(t[2], names))


def key(t):
    return hashlib.blake2b(repr(t).encode(), digest_size=8).hexdigest()


def nodes(t, path=()):
    yield path, t
    if t[0] not in ("x", "c"):
        for i, c in enumerate(t[1:], 1):
            yield from nodes(c, path + (i,))


def get(t, p):
    for i in p:
        t = t[i]
    return t


def put(t, p, s):
    if not p:
        return s
    l = list(t)
    l[p[0]] = put(t[p[0]], p[1:], s)
    return tuple(l)


class GP:
    def __init__(self, nfeat, opset, cap, rng):
        self.nf, self.cap, self.rng = nfeat, cap, rng
        self.bins, self.uns = OPSETS[opset]

    def leaf(self):
        r = self.rng
        if r.random() < 0.6:
            return ("x", int(r.integers(self.nf)))
        return ("c", float(np.round(r.normal(0, 1.5), 3)))

    def grow(self, depth):
        r = self.rng
        if depth <= 0 or r.random() < 0.3:
            return self.leaf()
        if self.uns and r.random() < 0.25:
            return (self.uns[int(r.integers(len(self.uns)))], self.grow(depth - 1))
        op = self.bins[int(r.integers(len(self.bins)))]
        return (op, self.grow(depth - 1), self.grow(depth - 1))

    def rand(self):
        for _ in range(20):
            t = self.grow(int(self.rng.integers(1, 5)))
            if size(t) <= self.cap:
                return t
        return self.leaf()

    def mutate(self, t, other=None):
        r = self.rng
        for _ in range(8):
            ps = list(nodes(t))
            p, sub = ps[int(r.integers(len(ps)))]
            u = r.random()
            if other is not None and u < 0.3:                         # crossover
                qs = list(nodes(other))
                s = qs[int(r.integers(len(qs)))][1]
            elif u < 0.5:                                             # subtree
                s = self.grow(int(r.integers(0, 4)))
            elif u < 0.7:                                             # point
                k = sub[0]
                if k == "x":
                    s = ("x", int(r.integers(self.nf)))
                elif k == "c":
                    s = ("c", float(np.round(sub[1] * (1 + 0.3 * r.normal()) + 0.1 * r.normal(), 4)))
                elif k in UN and self.uns:
                    s = (self.uns[int(r.integers(len(self.uns)))], sub[1])
                elif k in BIN:
                    s = (self.bins[int(r.integers(len(self.bins)))], sub[1], sub[2])
                else:
                    s = sub
            elif u < 0.85:                                            # hoist
                qs = list(nodes(sub))
                s = qs[int(r.integers(len(qs)))][1]
            else:                                                     # wrap
                if self.uns and r.random() < 0.4:
                    s = (self.uns[int(r.integers(len(self.uns)))], sub)
                else:
                    s = (self.bins[int(r.integers(len(self.bins)))], sub, self.leaf())
            nt = put(t, p, s)
            if size(nt) <= self.cap:
                return nt
        return t

    def jitter(self, t):
        r = self.rng
        ps = [p for p, s in nodes(t) if s[0] == "c"]
        if not ps:
            return t
        for p in ps:
            if r.random() < 0.7:
                v = get(t, p)[1]
                t = put(t, p, ("c", float(v * (1 + 0.2 * r.normal()) + 0.05 * r.normal())))
        return t


# ------------------------------------------------------------------ evaluation
def F_gal(t, X):
    with np.errstate(all="ignore"):
        F = ev(t, X)
    F = np.broadcast_to(np.asarray(F, float), (X.shape[0],))
    if not np.all(np.isfinite(F)):
        return None
    return F


def widths_fixed(fn, X):
    """VFR1's widths_fixed (erratum E2 fixed): (width, varies) per feature column"""
    res = []
    q = np.percentile(X, [25, 50, 75], axis=0); rng = np.percentile(X, [1, 99], axis=0)
    for j in range(X.shape[1]):
        best, varies = None, False
        for k in range(3):
            XX = np.tile(q[k].copy(), (400, 1)); grid = np.linspace(rng[0, j], rng[1, j], 400); XX[:, j] = grid
            with np.errstate(all="ignore"):
                yy = np.asarray(fn(XX), float)
            yy = np.broadcast_to(yy, grid.shape)
            yy = np.where(np.isfinite(yy), yy, np.nan)
            if not np.isfinite(yy).any():
                continue
            lo, hi = np.nanmin(yy), np.nanmax(yy); r = hi - lo
            if r > 1e-9 * max(1.0, abs(hi)):
                varies = True
                idx = np.where((yy >= lo + 0.1 * r) & (yy <= lo + 0.9 * r))[0]
                w = float(grid[idx[-1]] - grid[idx[0]]) if len(idx) > 1 else 0.0
            else:
                w = 0.0
            best = w if best is None else max(best, w)
        res.append((float(best or 0.0), varies))
    return res


def a6_min(fn, X, feats):
    W = widths_fixed(fn, X)
    ws = []
    for j, (w, v) in enumerate(W):
        if not v:
            continue
        if feats[j] == "fg":
            fm = float(np.median(np.linspace(*np.percentile(X[:, j], [1, 99]), 400)))
            w = w / (fm * np.log(10.0))
        ws.append(w)
    return (min(ws) if ws else 0.0), len(ws)


class Problem:
    """one footing, one entry, one feature set (column ids into Data.Xall), optional permutation (nulls)"""

    def __init__(self, D, foot, e, cols, perm=None, plant=None):
        self.D, self.foot, self.e = D, foot, e
        self.cols = list(cols)
        self.feats = [FEATS_ALL[c] for c in cols]
        X = D.Xall[:, self.cols]
        if perm is None:
            self.X = X
        elif np.ndim(perm) == 1:                       # N1: whole feature vectors moved between galaxies
            self.X = X[perm]
        else:                                          # N2: each column permuted on its own
            self.X = np.column_stack([X[perm[:, j], j] for j in range(X.shape[1])])
        self.Xrows = np.vstack([self.X[:D.nH], self.X[D.sr_idx]])      # the 258 SR rows (A6 grid)
        R = D.row[foot]
        self.R = dict(R)
        if plant is not None:
            self.R["Dh"], self.R["Ds"] = plant
        self.bands = {s: S.band(s, foot) for s in ("all", "i60", "faint", "gasrich")}

    def rows_after(self, F):
        D, R = self.D, self.R
        sh_h = dshift(R["nuh"], R["yh"], F[:D.nH], self.e)
        sh_s = dshift(R["nus"], R["ys"], F[D.sr_idx], self.e)
        return R["Dh"] + sh_h, R["Ds"] + sh_s, sh_h, sh_s

    def surrogate(self, t, plant_fit=False):
        return self.surrogate_fn(lambda XX: ev(t, XX), size(t), plant_fit)

    def surrogate_fn(self, fn, sz, plant_fit=False):
        with np.errstate(all="ignore"):
            F = np.broadcast_to(np.asarray(fn(self.X), float), (self.X.shape[0],))
        if not np.all(np.isfinite(F)):
            return np.inf
        F = np.clip(F, -3, 0)
        Dh, Ds, _, _ = self.rows_after(F)
        if plant_fit:
            return float(np.mean(np.abs(np.concatenate([Dh, Ds])))) + 0.002 * sz
        L = max(0.0, LINE - float(np.median(Dh)))
        L += 3.0 * max(0.0, float(np.sqrt(np.mean(Ds ** 2))) - self.R["rms0"])
        for s in ("all", "faint", "i60", "gasrich"):
            m = float(np.median(Ds[self.D.subs[s]]))
            lo, hi = self.bands[s]
            L += max(0.0, lo - m) + max(0.0, m - hi)
        L += 0.003 * sz
        if L < 0.12:
            w, nu_ = a6_min(fn, self.Xrows, self.feats)
            L += 0.5 * max(0.0, 0.20 - w)
        return L

    def grade(self, t):
        """the full section-4 grade with the raw statistics the ladder needs"""
        return self.grade_fn(lambda XX: ev(t, XX), show(t, self.feats), size(t), nconst(t))

    def grade_fn(self, fn, expr, sz, nc):
        D = self.D
        with np.errstate(all="ignore"):
            F = np.broadcast_to(np.asarray(fn(self.X), float), (self.X.shape[0],))
        if not np.all(np.isfinite(F)):
            return dict(error="non-finite", expr=expr)
        F = np.clip(F, -3, 0)
        Dh, Ds, sh_h, sh_s = self.rows_after(F)
        teH, teF = ~D.trH, (~D.trS) & D.isfaint
        auc = E.auc(sh_h[teH], sh_s[teF])
        sep = float(np.median(sh_h) - np.median(sh_s[D.isfaint]))
        med = {s: float(np.median(Ds[D.subs[s]])) for s in S.SUBS}
        Fsp = F[D.nH:].copy()
        Fsp[~D.has[D.nH:]] = 0.0
        rms, um = D.pd1_grade(self.foot, Fsp, self.e)
        w, nused = a6_min(fn, self.Xrows, self.feats)
        out = dict(expr=expr, size=sz, nconst=nc, auc=auc, sep=sep,
                   hud_after=float(np.median(Dh)), med=med, rms=rms, ups=um, wmin=w, nused=nused,
                   F_hud_med=float(np.median(F[:D.nH])), F_sp_med=float(np.median(F[D.sr_idx])))
        out["ladder"] = {str(k): ladder(out, self.bands, k) for k in (1, 1.5, 2, 3)}
        out["SURVIVES"] = out["ladder"]["1"]["all"]
        out["fails"] = [c for c, v in out["ladder"]["1"].items() if c != "all" and not v]
        return out


def ladder(g, bands, k):
    def inb(m, b):
        c, h = 0.5 * (b[0] + b[1]), 0.5 * (b[1] - b[0]) * k
        return c - h <= m <= c + h
    r = dict(
        A1=g["auc"] >= 0.5 + 0.30 / k,
        A2=g["sep"] >= 0.50 / k,
        A3=inb(g["med"]["faint"], bands["faint"]),
        A3b=all(inb(g["med"][s], bands[s]) for s in ("all", "i60", "faint", "gasrich")),
        A4=(g["rms"] <= G10A_LINE * k) and (0.65 - 0.15 * k <= g["ups"] <= 0.65 + 0.15 * k),
        A5=g["nconst"] <= int(4 * k),
        A6=g["wmin"] >= 0.20 / k,
        A7=g["hud_after"] >= LINE * k,
    )
    r["all"] = all(r.values())
    return r


# ------------------------------------------------------------------ one GP run
def run_gp(P, opset, cap, seed, pop=240, gens=45, plant_fit=False, track=None):
    rng = np.random.default_rng(seed)
    gp = GP(len(P.cols), opset, cap, rng)
    cache = {}

    def fit(t):
        k_ = key(t)
        if k_ not in cache:
            cache[k_] = (P.surrogate(t, plant_fit), t)
        return cache[k_][0]

    popl = [gp.rand() for _ in range(pop)]
    for _ in range(gens):
        sc = np.array([fit(t) for t in popl])
        order = np.argsort(sc)
        elite = [popl[i] for i in order[:max(4, pop // 20)]]
        # constant hill-climb on the elite
        for i, t in enumerate(elite[:8]):
            for _ in range(4):
                tj = gp.jitter(t)
                if fit(tj) < fit(t):
                    t = tj
            elite[i] = t
        nxt = list(elite)
        while len(nxt) < pop:
            a = min(rng.choice(len(popl), 5, replace=False), key=lambda i: sc[i])
            b = min(rng.choice(len(popl), 5, replace=False), key=lambda i: sc[i])
            nxt.append(gp.mutate(popl[a], popl[b] if rng.random() < 0.5 else None))
        popl = nxt
    # per-size best over everything evaluated
    best = {}
    for k_, (s_, t) in cache.items():
        if not np.isfinite(s_):
            continue
        z = size(t)
        if z not in best or s_ < best[z][0]:
            best[z] = (s_, t)
    return best, cache
