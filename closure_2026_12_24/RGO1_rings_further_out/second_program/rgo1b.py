"""RGO1, second program. Written from FROZEN_CRITERIA.md and the ring store alone.

Question: at equal ordinary pull, do rings further out turn slower than the law?

  miss = own level of each disc + one smooth curve in pull for all
         + mass term + d x log10(ring over disc length)

Way of fitting (its own, not steps of pull with a big covariance table):
  ring by ring; the level of each disc is projected out exactly; each disc has a
  random slope with radius, which stops a disc with many rings from ruling the fit;
  the curve in pull is a cubic spline with many knots and a smoothness penalty
  (about 8 free numbers); discs far beyond chance are turned down by Student-t
  weights; errors come from drawing whole discs again.

Order of work:
  python3 -W ignore -B rgo1b.py lines   made-up skies only; writes rgo1b_lines.json
  python3 -W ignore -B rgo1b.py read    real speeds, needs rgo1b_lines.json
  python3 -W ignore -B rgo1b.py after   attacks, after the word
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_k] = "1"
import sys, json, time
import numpy as np
from scipy.interpolate import BSpline
from scipy.sparse import block_diag

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
STORE = os.path.join(ROOT, "_external_data", "rgo1_rings.npz")
LINES = os.path.join(HERE, "rgo1b_lines.json")
A0 = {"canonical": 2888.3, "alt": 3490.5}          # (km/s)^2 / kpc
SH = {"canonical": "shc", "alt": "sha"}
PLANT = {"canonical": -0.161, "alt": -0.165}
NSKY, NBOOT, NU, EDF, FLOOR = 100, 400, 4.0, 8.0, 0.02
LN10 = np.log(10.0)

Z = dict(np.load(STORE))
ID = Z["id"].astype(int)
ND = len(Z["Rd"])
FRESH = Z["src"] > 0
MTOT = np.log10(10 ** Z["ms"] + 10 ** Z["mg"])
_m = np.clip(MTOT, 8.5, 11.5)
XG = Z["mg"] - Z["ms"] - (-0.15402049609730972 * _m ** 2 + 2.630216849699691 * _m
                          - 10.999933387684958)


def law_v2(b, r, a0):
    return 0.5 * (b + np.sqrt(b * b + 4 * a0 * r * b))


def bary(st, gs):
    return np.maximum(st + gs, 1.0)


# ---------------------------------------------------------------- choosing rings
def choose(p, Rd, discs=None, rcut=1.0, beams=1.0, drop_last=False):
    r = Z["r"]
    ok = (Z["inc"][ID] >= 30) & (Z["inter"][ID] == 0) & (Z["V"] > 0)
    ok &= (r >= rcut * Rd[ID]) & (~FRESH[ID] | (r >= beams * Z["beam"][ID]))
    ok &= (p >= -2) & (p <= 0.6) & np.isfinite(p)
    if discs is not None:
        ok &= discs[ID]
    if drop_last:
        ok &= r < Z["last"][ID] * 0.9999
    step = np.floor((p + 2) / 0.2)
    keep = np.zeros(ND, bool)
    for d in np.unique(ID[ok]):
        keep[d] = len(np.unique(step[ok & (ID == d)])) >= 2
    return ok & keep[ID]


# ---------------------------------------------------------------- the fit
def spline(p, nseg=14, lo=-2.0, hi=0.6, k=3):
    h = (hi - lo) / nseg
    t = lo + h * np.arange(-k, nseg + k + 1)
    B = BSpline.design_matrix(np.clip(p, lo, hi - 1e-9), t, k).toarray()
    D = np.diff(np.eye(B.shape[1]), n=2, axis=0)
    return B, D.T @ D


class Fit:
    """Holds one choice of rings; solves for many skies or redraws at once.
    Columns: spline, mass x (-p), x = log10(r/Rd), then any extra columns."""

    def __init__(self, sel, p, x, vlaw, tau, extra=None, mass=MTOT, nomass=False,
                 mode="slope", edf=EDF):
        self.sel = sel
        idx = np.flatnonzero(sel)
        d = ID[idx]
        self.discs, start = np.unique(d, return_index=True)
        self.start = start
        self.nd = len(self.discs)
        n = np.diff(np.append(start, len(idx)))
        B, P = spline(p[idx])
        cols = [B]
        if not nomass:
            cols.append(((mass[ID] - 10.3) * -p)[idx, None])
        self.kx = sum(c.shape[1] for c in cols)
        cols.append(x[idx, None])
        for e in (extra or []):
            cols.append(e[idx, None])
        X = np.hstack(cols)
        self.K = X.shape[1]
        ns = B.shape[1]
        lr = np.log10(Z["r"][idx])
        ev = np.minimum(Z["eV"][idx] / vlaw[idx] / LN10, 0.25)
        var = ev ** 2 + FLOOR ** 2
        blocks, self.m = [], np.zeros(self.nd)
        for i in range(self.nd):
            s = slice(start[i], start[i] + n[i])
            l = lr[s] - lr[s].mean()
            neff = np.clip(np.ptp(l) / 0.1, 1.5, n[i])
            if mode == "slope":
                C = np.diag(var[s] * n[i] / neff) + tau ** 2 * np.outer(l, l)
            elif mode == "ring":                            # every ring on its own error
                C = np.diag(var[s])
                neff = n[i]
            else:                                           # "equal": every disc the same weight
                C = np.eye(n[i]) * 0.05 ** 2 * n[i] / 3.0
                neff = min(3.0, n[i])
            Ci = np.linalg.inv(C)
            u = Ci.sum(1)
            blocks.append(Ci - np.outer(u, u) / u.sum())
            self.m[i] = max(neff - 1, 1.0)
        self.M = block_diag(blocks, format="csr")
        MX = self.M @ X
        self.MX = MX
        self.A = np.add.reduceat(X[:, :, None] * MX[:, None, :], start, axis=0)
        self.R = np.zeros((self.K, self.K))
        A = self.A.sum(0)[:ns, :ns]
        lo, hi = -6.0, 10.0
        for _ in range(45):
            mid = 0.5 * (lo + hi)
            H = A + 10 ** mid * P + 1e-7 * np.trace(A) / ns * np.eye(ns)
            if np.trace(np.linalg.solve(H, A)) > edf:
                lo = mid
            else:
                hi = mid
        self.R[:ns, :ns] = 10 ** mid * P
        self.R += 1e-9 * np.trace(self.A.sum(0)) / self.K * np.eye(self.K)
        self.R[:ns, :ns] += 1e-7 * np.trace(A) / ns * np.eye(ns)

    def stats(self, y):
        """y: rings x skies (all rings of the store)."""
        y = y[self.sel]
        y = y[:, None] if y.ndim == 1 else y
        My = self.M @ y
        yy = np.add.reduceat(y * My, self.start, axis=0)
        b = np.stack([np.add.reduceat(self.MX * y[:, [s]], self.start, axis=0)
                      for s in range(y.shape[1])], axis=2)
        return b, yy

    def solve(self, b, yy, count=None, it=12):
        """Student-t weights by disc, all skies (or redraws) at once."""
        S = yy.shape[1] if count is None else count.shape[1]
        w = np.ones((self.nd, S))
        c = 1.0 if count is None else count
        A2 = self.A.reshape(self.nd, -1)
        for _ in range(it):
            cw = w * c
            H = (cw.T @ A2).reshape(S, self.K, self.K) + self.R
            if b.shape[2] == 1:
                g = cw.T @ b[:, :, 0]
            else:
                g = np.einsum("ds,dks->sk", cw, b)
            be = np.linalg.solve(H, g[:, :, None])[:, :, 0]
            Ab = np.einsum("dkl,sl->dsk", self.A, be)
            quad = np.einsum("dsk,sk->ds", Ab, be)
            lin = (b[:, :, 0] @ be.T) if b.shape[2] == 1 else np.einsum("dks,sk->ds", b, be)
            chi = np.maximum(yy - 2 * lin + quad, 0)
            w = (NU + self.m[:, None]) / (NU + chi)
        self.w, self.chi, self.be = w, chi, be
        return be

    def d(self, y):
        return self.solve(*self.stats(y))[:, self.kx]

    def full(self, y, seed=5):
        """Point values and errors of x and the extra columns, whole discs redrawn."""
        b, yy = self.stats(y)
        be = self.solve(b, yy)[0, self.kx:]
        self.w0, self.chi0, self.be0 = self.w[:, 0], self.chi[:, 0], self.be[0]
        rng = np.random.default_rng(seed)
        cnt = rng.multinomial(self.nd, np.full(self.nd, 1 / self.nd), size=NBOOT).T
        bb = self.solve(b, yy, count=cnt.astype(float))[:, self.kx:]
        lo, hi = np.percentile(bb, [15.87, 84.13], axis=0)
        return be, 0.5 * (hi - lo)


# ---------------------------------------------------------------- made-up skies
G = 4.30091e-6


def halo_mass(ms, which):
    lm = np.linspace(9.5, 14.0, 500)
    if which == "moster":
        q = 10 ** (lm - 11.590)
        s = lm + np.log10(2 * 0.0351 / (q ** -1.376 + q ** 0.608))
    else:
        f = lambda x: (-np.log10(10 ** (-1.412 * x) + 1)
                       + 3.508 * np.log10(1 + np.exp(x)) ** 0.316 / (1 + np.exp(10.0 ** -x)))
        s = -1.777 + 11.514 + f(lm - 11.514) - f(0.0)
    return np.interp(ms, s, lm)


def halo_v2(lM, lc, r):
    M = 10 ** lM
    c = 10 ** lc
    H = 0.07
    R200 = (G * M / (100 * H * H)) ** (1 / 3.0)
    y = r * c / R200
    mu = lambda t: np.log1p(t) - t / (1 + t)
    return G * M / r * mu(y) / mu(c)


def law_beside(b, r, a0, ge):
    """The law with a steady pull of neighbours ge (in a0), one-line form."""
    gn = b / r / a0
    mu = lambda t: t / (1 + t)
    lo, hi = np.zeros_like(gn), gn + np.sqrt(gn) + 1.0
    for _ in range(50):
        g = 0.5 * (lo + hi)
        big = g * mu(g + ge) + ge * (mu(g + ge) - mu(ge)) > gn
        hi = np.where(big, g, hi)
        lo = np.where(big, lo, g)
    return 0.5 * (lo + hi) * a0 * r


def skies(foot, st, gs, Rd, truths, seed, nsky=NSKY, blur=True, warp=0.03):
    """Made-up miss (rings x skies) for each truth, judged with the LISTED masses."""
    a0 = A0[foot]
    r = Z["r"]
    rng = np.random.default_rng(seed)
    nr = len(r)
    N = lambda n: rng.standard_normal((n, nsky))
    sp = ~FRESH
    x = np.log10(r / Rd[ID])
    es = N(ND) * np.where(sp, 0.10, 0.15)[:, None]          # star mass
    eg = N(ND) * 0.05                                        # gas mass
    el = N(ND) * np.where(sp, 0.04, 0.08)[:, None]          # star size
    eD = np.clip(1 + N(ND) * Z["eD"][:, None], 0.4, 1.8)     # distance
    dr = N(ND) * 0.07                                        # star weight drifting outward
    # local slope of the stars' V^2 with radius, for the size error
    lr, ls = np.log(r), np.log(np.maximum(st, 1e-6))
    L = np.zeros(nr)
    for i in np.unique(ID[np.isfinite(st)]):
        q = np.flatnonzero(ID == i)
        L[q] = np.gradient(ls[q], lr[q]) if len(q) > 1 else 0
    L = np.clip(np.nan_to_num(L), -1.2, 2.0)
    s2 = np.nan_to_num(st)[:, None] * 10 ** (es[ID] - el[ID] * (1 + L[:, None])
                                             + dr[ID] * x[:, None])
    g2 = gs[:, None] * 10 ** eg[ID]
    D = eD[ID]                                              # masses as D^2, radii as D
    bt = np.maximum(s2 + g2, 1.0) * D
    rt = r[:, None] * D
    # everything that changes the seen speed
    inc, ei = np.radians(Z["inc"]), np.radians(Z["ei"])
    it = np.clip(inc[:, None] + N(ND) * ei[:, None], np.radians(10), np.pi / 2)
    obs = np.log10(np.sin(it) / np.sin(inc)[:, None])[ID]
    obs = obs + N(ND)[ID] * warp * (r / Z["last"][ID])[:, None]
    if blur:
        amp = np.abs(N(ND)) * 0.04 * FRESH[:, None]
        obs = obs - amp[ID] * np.minimum(Z["beam"][ID] / r, 1.0)[:, None] ** 2
    wig = N(nr)                                             # own wiggles, 0.02 dex, 0.15 dex long
    rho = np.zeros(nr)
    same = np.r_[False, ID[1:] == ID[:-1]]
    rho[same] = np.exp(-np.diff(np.log10(r), prepend=0)[same] / 0.15)
    for j in range(1, nr):
        if rho[j]:
            wig[j] = rho[j] * wig[j - 1] + np.sqrt(1 - rho[j] ** 2) * wig[j]
    obs = obs + 0.02 * wig
    obs = obs + N(nr) * np.minimum(Z["eV"] / Z["V"] / LN10, 0.25)[:, None]
    listed = np.log10(law_v2(bary(np.nan_to_num(st), gs), r, a0))[:, None] / 2
    law = np.log10(law_v2(bt, rt, a0)) / 2
    pt = np.log10(bt / rt / a0)
    k0, ks = rng.uniform(-1.6, -0.4, nsky), rng.uniform(-0.1, 0.1, nsky)
    zM, zC = N(ND), N(ND)
    out = {}
    for t in truths:
        if t == "formula":
            v = law
        elif t == "full equation":
            v = law + Z[SH[foot]][:, None]
        elif t == "neighbours":
            v = np.log10(law_beside(bt, rt, a0, 0.05)) / 2
        elif t == "kinked":
            v = law + ks * np.minimum(pt - k0, 0)
        elif t == "planted":
            v = law + PLANT[foot] * x[:, None]
        else:
            lM = halo_mass(Z["ms"][:, None] + es + 2 * np.log10(eD) + 0.15 * zM, t)
            lM = np.clip(lM, 9.8, 13.0)
            lc = 0.905 - 0.101 * (lM - 12 + np.log10(0.7)) + 0.11 * zC
            v = np.log10(bt + halo_v2(lM[ID], lc[ID], rt)) / 2
        out[t] = (v + obs - listed).astype(np.float64)
    return out


LAWS = ["formula", "full equation", "neighbours", "kinked"]
HALOS = ["moster", "behroozi"]
NEW = Z["new"] == 1


# ---------------------------------------------------------------- the rows
def cut_rows():
    """Rows that change which rings or discs count: each has its own lines."""
    inc = Z["inc"]
    return {
        "main": {},
        "rings within 1.5 beams out": dict(beams=1.5),
        "last ring out": dict(drop_last=True),
        "star discs measured on images only": dict(image=True),
        "SPARC alone": dict(discs=~FRESH),
        "Apertif and WALLABY alone": dict(discs=FRESH),
        "tilt 45 to 75": dict(discs=(inc >= 45) & (inc <= 75)),
        "above 10^9.5 (stars and gas)": dict(discs=MTOT > 9.5),
        "beyond two disc lengths": dict(rcut=2.0),
    }


def weigh_rows(foot):
    """Rows that reweigh stars or gas, or change the law's form: lines of 'main'."""
    x = np.log10(Z["r"] / Z["Rd"][ID])
    return {
        "full field equation": dict(shift=Z[SH[foot]]),
        "stars lighter outward, 0.1 per factor ten": dict(sf=10 ** (-0.1 * x)),
        "gas 0.15 dex heavier": dict(gf=10 ** 0.15),
        "stars 0.15 dex heavier": dict(sf=10 ** 0.15),
    }


def build(foot, tau, group="all", image=False, discs=None, sf=1.0, gf=1.0, shift=0.0,
          extra=None, mass=MTOT, mode="slope", edf=EDF, **cut):
    a0 = A0[foot]
    st = (Z["sti"] if image else Z["st"]) * sf
    gs = Z["gs"] * gf
    Rd = np.where(np.isfinite(Z["Rdi"]), Z["Rdi"], Z["Rd"]) if image else Z["Rd"]
    g = np.ones(ND, bool) if discs is None else discs.copy()
    if image:
        g &= np.isfinite(Z["Rdi"])
        fin = np.isfinite(Z["sti"])
    else:
        fin = np.ones(len(ID), bool)
    if group == "new":
        g &= NEW
    if group == "old":
        g &= ~NEW
    b = np.where(fin, bary(np.nan_to_num(st), gs), np.nan)
    p = np.log10(b / Z["r"] / a0)
    sel = choose(np.where(fin, p, -9), Rd, discs=g, **cut) & fin
    if len(np.unique(ID[sel])) < 15:
        return None                                     # too few discs to fit
    x = np.log10(Z["r"] / Rd[ID])
    vl = np.sqrt(law_v2(b, Z["r"], a0))
    ex = extra(p, x) if extra else None
    F = Fit(sel, np.nan_to_num(p), x, vl, tau, extra=ex, mass=mass, mode=mode, edf=edf)
    F.lvl = np.log10(vl) + shift
    F.p, F.x = p, x
    return F


def line_table(F, sk):
    ms = {t: F.d(sk[t]) for t in sk}
    law = min((ms[t].mean() - 2.33 * ms[t].std(ddof=1), t) for t in LAWS)
    pl = ms["planted"]
    out = dict(discs=F.nd, new=int(NEW[F.discs].sum()), rings=int(F.sel.sum()),
               law_line=law[0], kindest=law[1],
               repeat_line=pl.mean() + 1.96 * pl.std(ddof=1),
               pass_planted=float((pl <= law[0]).mean()),
               pass_law=float(max((ms[t] <= law[0]).mean() for t in LAWS)),
               means={t: [float(ms[t].mean()), float(ms[t].std(ddof=1))] for t in ms})
    h = [np.percentile(ms[t], [2.5, 97.5]) for t in HALOS]
    out["halo_range"] = [float(min(a[0] for a in h)), float(max(a[1] for a in h))]
    out["votes"] = out["pass_planted"] >= 0.8
    return out


def do_lines():
    t0 = time.time()
    # the one free setting (random slope) is set on made-up skies with the law true
    tune = {}
    sk = skies("canonical", Z["st"], Z["gs"], Z["Rd"], ["formula"], seed=11, nsky=60)
    for tau in (0.03, 0.06, 0.10, 0.15):
        tune[tau] = [float(build("canonical", tau, g).d(sk["formula"]).std(ddof=1))
                     for g in ("all", "new")]
    tau = min(tune, key=lambda t: tune[t][0] / tune[0.06][0] + tune[t][1] / tune[0.06][1])
    res = dict(tau=tau, tune={str(k): v for k, v in tune.items()}, nsky=NSKY, rows={})
    print("spread of d with the law true, by random slope (all, new):", tune, "-> taken", tau)
    for foot in A0:
        sk = skies(foot, Z["st"], Z["gs"], Z["Rd"], LAWS + ["planted"] + HALOS, seed=101)
        Rdi = np.where(np.isfinite(Z["Rdi"]), Z["Rdi"], Z["Rd"])
        ski = skies(foot, Z["sti"], Z["gs"], Rdi, LAWS + ["planted"] + HALOS, seed=202)
        for group in ("all", "new"):
            for name, kw in cut_rows().items():
                F = build(foot, tau, group, **kw)
                if F is None:
                    print("%-9s %-3s %-36s fewer than 15 discs: no row" % (foot, group, name))
                    continue
                t = line_table(F, ski if kw.get("image") else sk)
                res["rows"]["|".join((foot, group, name))] = t
                print("%-9s %-3s %-36s discs %3d (new %2d) rings %4d  law line %+.3f (%s) "
                      "repeat line %+.3f  halos %+.3f to %+.3f  planted pass %.2f law pass %.2f %s"
                      % (foot, group, name, t["discs"], t["new"], t["rings"], t["law_line"],
                         t["kindest"], t["repeat_line"], *t["halo_range"], t["pass_planted"],
                         t["pass_law"], "" if t["votes"] else "NO VOTE"), flush=True)
                if name == "main":
                    print("     mean, spread:", "; ".join("%s %+.3f %.3f" % (k, *v)
                                                          for k, v in t["means"].items()))
    json.dump(res, open(LINES, "w"), indent=1)
    print("lines saved before any real speed was fitted; %.0f s" % (time.time() - t0))


def seen(F):
    y = np.zeros(len(ID))
    y[F.sel] = np.log10(Z["V"][F.sel]) - F.lvl[F.sel]
    return y


def word(d, t):
    lo_law, lo_rep = d <= t["law_line"], d <= t["repeat_line"]
    return {(1, 1): "REPEATS", (1, 0): "REPEATS, WEAKER", (0, 0): "DOES NOT REPEAT",
            (0, 1): "CANNOT TELL"}[(int(lo_law), int(lo_rep))]


def do_read():
    res = json.load(open(LINES))
    tau, rows = res["tau"], res["rows"]
    lost, lostnew, words, size, table = {}, {}, {}, {}, {}
    for foot in A0:
        print("\n==== %s (a0 = %.1f)" % (foot, A0[foot]))
        for group in ("new", "all"):
            main = rows["|".join((foot, group, "main"))]
            bad = []
            for name, kw in list(cut_rows().items()) + list(weigh_rows(foot).items()):
                own = "|".join((foot, group, name)) in rows
                if name in cut_rows() and not own:
                    print("%-3s   %-42s fewer than 15 discs: no row" % (group, name))
                    continue
                t = rows["|".join((foot, group, name))] if own else main
                F = build(foot, tau, group, **kw)
                (d,), (e,) = F.full(seen(F))
                away = d > t["law_line"]
                if name == "main":
                    w = word(d, t)
                    h = t["halo_range"]
                    s = ("STEEPER THAN HALOS MAKE IT" if d < h[0] else
                         "LESS THAN HALOS MAKE IT" if d > h[1] else "AS HALOS MAKE IT")
                    if group == "new":
                        words[foot] = w
                    else:
                        size[foot] = s
                    print("%-3s MAIN  d = %+.3f +- %.3f, %d discs (%d new), %d rings; law line %+.3f, "
                          "repeat line %+.3f, halos %+.3f to %+.3f: %s; %s"
                          % (group, d, e, F.nd, NEW[F.discs].sum(), F.sel.sum(), t["law_line"],
                             t["repeat_line"], *h, w, s))
                    print("      median chi2 over its expected count, by disc: %.2f; discs at half "
                          "weight or less: %d" % (np.median(F.chi0 / F.m), (F.w0 < 0.5).sum()))
                else:
                    if away and t["votes"]:
                        bad.append(name)
                    print("%-3s   %-42s d = %+.3f +- %.3f  %3d discs  line %+.3f%s  %s%s"
                          % (group, name, d, e, F.nd, t["law_line"], "" if own else " (main)",
                             "TAKES IT AWAY" if away else "stays",
                             "" if t["votes"] else "  [no vote]"), flush=True)
                table["|".join((foot, group, name))] = [float(d), float(e), int(F.nd)]
            (lost if group == "all" else lostnew)[foot] = bad
            for lab, ex in (("gas share x log10(r/Rd)", lambda p, x: [XG[ID] * x]),
                            ("gas share x (-p)", lambda p, x: [-XG[ID] * p])):
                F = build(foot, tau, group, extra=ex)
                c, e = F.full(seen(F))
                print("%-3s   both in the fit: d = %+.3f +- %.3f, %s = %+.3f +- %.3f"
                      % (group, c[0], e[0], lab, c[1], e[1]))
                table["|".join((foot, group, lab))] = [float(v) for v in (*c, *e)]
        F = build(foot, tau, "all", extra=lambda p, x: [NEW[ID] * x])
        c, e = F.full(seen(F))
        print("new less old discs, one fit: %+.3f +- %.3f (old d = %+.3f +- %.3f)"
              % (c[1], e[1], c[0], e[0]))
        F = build(foot, tau, "old")
        (d,), (e,) = F.full(seen(F))
        print("old discs alone: d = %+.3f +- %.3f, %d discs" % (d, e, F.nd))
    if "DOES NOT REPEAT" in words.values() or max(map(len, lost.values())) >= 3:
        lane = "NOT SHOWN"
    elif "CANNOT TELL" in words.values():
        lane = "CANNOT TELL"
    elif max(map(len, lost.values())) or max(map(len, lostnew.values())) >= 2:
        lane = "HOLDS, FRAGILE"
    else:
        lane = "HOLDS"
    print("\nnew discs alone:", words)
    print("size, all discs:", size)
    print("voting suspects that take it away, all discs:", lost)
    print("voting rows of the new discs above their law line:", lostnew)
    print("LANE WORD BY THIS PROGRAM:", lane)
    json.dump(dict(words=words, size=size, lost=lost, lostnew=lostnew, lane=lane, table=table),
              open(os.path.join(HERE, "rgo1b.json"), "w"), indent=1)


# ---------------------------------------------------------------- after the word
def do_after():
    tau = json.load(open(LINES))["tau"]
    R = Z["r"]
    for foot in A0:
        print("\n==== after the word, %s" % foot)
        sk = skies(foot, Z["st"], Z["gs"], Z["Rd"], LAWS + ["planted"], seed=303, nsky=80)

        def show(lab, F, y=None, col=0, lines=True):
            y = seen(F) if y is None else y
            c, e = F.full(y)
            t = ""
            if lines:
                ms = {k: F.solve(*F.stats(sk[k]))[:, F.kx + col] for k in sk}
                law = min(ms[k].mean() - 2.33 * ms[k].std(ddof=1) for k in LAWS)
                rep = ms["planted"].mean() + 1.96 * ms["planted"].std(ddof=1)
                t = "  law line %+.3f repeat line %+.3f" % (law, rep)
                t += "  " + word(c[col], dict(law_line=law, repeat_line=rep))
            print("  %-62s d = %+.3f +- %.3f  %3d discs%s" % (lab, c[col], e[col], F.nd, t), flush=True)
            return F

        print(" 1. is the new discs' answer made by the way the curve is drawn or by the weights?")
        two = lambda p, x: [NEW[ID] * x]
        swap = lambda p, x: [(~NEW)[ID] * x]
        show("new discs, curve and mass term shared with the old", build(foot, tau, "all", extra=swap))
        show("new discs, stiffer curve (4 free numbers)", build(foot, tau, "new", edf=4.0))
        show("new discs, looser curve (12 free numbers)", build(foot, tau, "new", edf=12.0))
        show("new discs, every ring on its own error", build(foot, tau, "new", mode="ring"))
        show("new discs, every disc the same weight", build(foot, tau, "new", mode="equal"))
        show("all discs, every ring on its own error", build(foot, tau, "all", mode="ring"))
        show("all discs, every disc the same weight", build(foot, tau, "all", mode="equal"))
        show("old discs, every disc the same weight", build(foot, tau, "old", mode="equal"))

        print(" 2. which discs carry the new answer?")
        F = build(foot, tau, "new")
        y = seen(F)
        d0 = F.d(y)[0]
        b, yy = F.stats(y)
        loo = F.solve(b, yy, count=1.0 - np.eye(F.nd))[:, F.kx] - d0
        o = np.argsort(loo)
        nm = lambda k: "%s (%+.3f)" % (Z["name"][F.discs[k]], loo[k])
        print("  leaving one out moves d most:", ", ".join(nm(k) for k in list(o[:4]) + list(o[-4:])))
        for k in (3, 5, 10):
            c = np.ones((F.nd, 1))
            c[o[:k]] = 0
            one = F.solve(b, yy, count=c)[0, F.kx]
            c[o[-k:]] = 0
            print("  the %d discs that raise d most left out: d = %+.3f; the %d that lower it most left out too: %+.3f"
                  % (k, one, k, F.solve(b, yy, count=c)[0, F.kx]))
        show("new discs, tilt 30 to 75 (edge-on discs out)", build(foot, tau, "new", discs=Z["inc"] <= 75))
        show("new discs, tilt above 75 only", build(foot, tau, "new", discs=Z["inc"] > 75))

        print(" 3. is d one number for all kinds of disc?")
        for lab, g in (("below 10^9.5", MTOT <= 9.5), ("10^9.5 to 10^10.3", (MTOT > 9.5) & (MTOT <= 10.3)),
                       ("above 10^10.3", MTOT > 10.3)):
            for grp in ("all", "old", "new"):
                F = build(foot, tau, grp, discs=g)
                if F is not None and F.nd >= 20:
                    show("%s discs %s" % (grp, lab), F)
        F = build(foot, tau, "all", extra=lambda p, x: [(MTOT[ID] - 10.3) * x])
        c, e = F.full(seen(F))
        print("  all discs, d allowed to change with mass: d(10^10.3) = %+.3f +- %.3f, change per factor ten "
              "in mass %+.3f +- %.3f" % (c[0], e[0], c[1], e[1]))
        F = build(foot, tau, "all", extra=lambda p, x: [(MTOT[ID] - 10.3) * x, NEW[ID] * x])
        c, e = F.full(seen(F))
        print("  the same with new less old beside it: new less old %+.3f +- %.3f, change with mass %+.3f +- %.3f"
              % (c[2], e[2], c[1], e[1]))

        print(" 4. what else could make a false outward pattern?")
        sig = Z["ms"] - 2 * np.log10(Z["Rd"])
        sig = (sig - np.median(sig))[ID]
        m = MTOT[ID] - 10.3
        for grp in ("all", "new"):
            show(grp + " discs, curve may tilt with star density and with mass squared",
                 build(foot, tau, grp, extra=lambda p, x: [-sig * p, -m * m * p]))
            show(grp + " discs, curve may bend with mass and star density",
                 build(foot, tau, grp, extra=lambda p, x: [-sig * p, sig * p * p, m * p * p]))
            F = build(foot, tau, grp)
            y = np.zeros(len(ID))
            v2 = Z["V"] ** 2 + 8.0 ** 2 * R / (2 * Z["Rd"][ID])
            y[F.sel] = 0.5 * np.log10(v2[F.sel]) - F.lvl[F.sel]
            show(grp + " discs, push of 8 km/s gas motions put back", F, y, lines=False)
            F = build(foot, tau, grp)
            x = np.log10(R / Z["Rd"][ID])
            y = seen(F)
            y[F.sel] += (0.03 * (R / Z["last"][ID]))[F.sel]
            show(grp + " discs, every warp slows the last ring by 0.03 dex", F, y, lines=False)
            print("      for scale: a pure 0.03 dex slowing alone gives d = %+.3f"
                  % F.d(-0.03 * (R / Z["last"][ID]))[0])

        print(" 5. are the made-up skies as noisy as the real discs?")
        for grp in ("all", "new", "old"):
            F = build(foot, tau, grp)
            _, e = F.full(seen(F))
            fb = [F.full(sk["formula"][:, j])[1][0] for j in range(12)]
            q = e[0] / np.mean(fb)
            ms = {k: F.d(sk[k]) for k in sk}
            law = min(ms[k].mean() - 2.33 * q * ms[k].std(ddof=1) for k in LAWS)
            rep = ms["planted"].mean() + 1.96 * q * ms["planted"].std(ddof=1)
            print("  %s: error of d from redraws, real %.3f, made-up %.3f, ratio %.2f; lines widened by it: "
                  "law %+.3f, repeat %+.3f: %s"
                  % (grp, e[0], np.mean(fb), q, law, rep, word(F.d(seen(F))[0], dict(law_line=law, repeat_line=rep))))
        print(" 6. the row 'above 10^9.5' read as star mass instead of stars and gas")
        for grp in ("all", "new"):
            show(grp + " discs, stars above 10^9.5", build(foot, tau, grp, discs=Z["ms"] > 9.5))


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else ""
    if what == "lines":
        do_lines()
    elif what == "read":
        do_read()
    elif what == "after":
        do_after()
    else:
        print(__doc__)
