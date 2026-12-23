#!/usr/bin/env python3
"""GSP2, blind second program: tables, match, fit, errors, words. Rules: ../FROZEN_CRITERIA.md and ../ADDENDUM_A1.md; open choices: PLAN.md
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, glob, csv, json, math
sys.dont_write_bytecode = True
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_k, "1")
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
UP = os.path.join(REPO, "closure_2026_12_22")
for _d in ("GSH1_gas_share_of_equal_discs", "DSC2_line_width_ladder", "DSC1_disc_ladder_fair_halos", "APF1_apertif_fresh_outer_speeds"):
    sys.path.insert(0, os.path.join(UP, _d))
import numpy as np
import pandas as pd
import gsh1 as S
import apf1_light as LI
from scipy.spatial import cKDTree

L10 = np.log10
SEED = 23122026
KMS = 299792.458
A0 = S.P.A0
FEET = ("canonical", "alt")
ES = [0.12]                                    # random error of star masses, dex; only attack.py ever changes it
FITS = {"B0": ("x",), "B1": ("x", "s"), "B2": ("x", "s", "d"), "A2": ("x", "s", "d", "c")}
WANT = ("B0", "B1", "B2", "A", "A2")          # A is the age slope of the fit B2, A2 the age slope of the fit with colour
CACHE = os.path.join(HERE, "table.npz")


def rng_for(*k):
    return np.random.default_rng([SEED] + [int(a) for a in k])


# ---------------------------------------------------------------- match
def unit(ra, de):
    ra, de = np.radians(ra), np.radians(de)
    return np.stack([np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)], 1)


def fibres():
    f = sorted(glob.glob(os.path.join(REPO, "_external_data", "gsp2", "sdss_ra*.csv")))
    assert len(f) == 24
    return pd.concat([pd.read_csv(a, comment="#") for a in f], ignore_index=True)


def match(ra, de, cz, F=None, sep=3.0, dv=500.0):
    """row of the nearest fibre within sep arcsec and dv km/s, or -1; ties (below 0.05 arcsec) go to the higher signal to noise"""
    F = fibres() if F is None else F
    ok = np.isfinite(ra) & np.isfinite(de) & np.isfinite(cz)
    tree = cKDTree(unit(F.ra.values, F.dec.values))
    P = unit(np.where(ok, ra, 0), np.where(ok, de, -89.0))
    vel, sn = F.z.values * KMS, F.sn_median.values
    out = np.full(len(ra), -1)
    near = tree.query_ball_point(P, 2 * math.sin(math.radians(sep / 3600) / 2))
    for i, n in enumerate(near):
        n = np.array([j for j in n if abs(vel[j] - cz[i]) <= dv], int)
        if ok[i] and len(n):
            s = np.linalg.norm(tree.data[n] - P[i], axis=1) * 206264.8
            m = n[s < s.min() + 0.05]
            out[i] = m[np.argmax(sn[m])]
    return out


def build():
    """what the rules need for every row of the two raw tables, kept beside this program"""
    F = fibres()
    T = dict(np.load(S.B.OUT))
    rows = list(csv.DictReader(open(LI.SGA)))
    sra, sde, sa50, sba = (np.array([LI.f(r[k]) for r in rows]) for k in ("ra", "dec", "r_sma50", "ba"))
    q = T["sga"].astype(int)
    print("atlas rows agree with the FASHI table (axis ratio, half-light axis):", np.nanmax(abs(sba[q] - T["sba"])), np.nanmax(abs(np.where(sa50[q] > 0, sa50[q], np.nan) - T["a50"])))
    j = match(sra[q], sde[q], T["cz"], F)
    out = dict(f_fib=j, f_ra=sra[q], f_de=sde[q])
    X = S.X.T0
    ja = match(X["ra"], X["dec"], X["cz"], F)
    good = np.isfinite(sra) & np.isfinite(sde)
    ix = np.flatnonzero(good)
    tr = cKDTree(unit(sra[good], sde[good]))
    gr = np.full(len(X["ra"]), np.nan)
    for i, n in enumerate(tr.query_ball_point(unit(X["ra"], X["dec"]), math.radians(3 / 60))):
        n = [ix[a] for a in n if abs(sba[ix[a]] - X["sba"][i]) < 1e-9 and abs(sa50[ix[a]] - X["a50"][i]) < 1e-9]
        if n:
            gr[i] = LI.light(rows[n[0]])["gr"]
    out.update(a_fib=ja, a_gr=gr)
    for k in ("ra", "dec", "z", "sn_median", "d4000_n", "d4000_n_err", "lick_hd_a", "lick_hd_a_err"):
        for p, m in (("f", j), ("a", ja)):
            out[p + "_" + k] = np.where(m >= 0, F[k].values[np.maximum(m, 0)], np.nan)
    np.savez_compressed(CACHE, **out)
    print("matched rows of the raw tables: FASHI", int((j >= 0).sum()), "of", len(j), "; ALFALFA", int((ja >= 0).sum()), "of", len(ja))


# ---------------------------------------------------------------- samples
def half_mass(ms, mg, Re):
    """radius with half of stars and gas inside, two thin exponential discs"""
    hs = Re / 1.678
    hg = 0.55 * 10 ** (0.506 * (mg - S.HE) - 3.293) / 2 / 1.678
    a, b = 10 ** ms, 10 ** mg
    lo, hi = np.full(len(ms), -2.0), np.full(len(ms), 3.0)
    inside = lambda r, h: 1 - (1 + r / h) * np.exp(-r / h)
    for _ in range(45):
        m = 0.5 * (lo + hi)
        r = 10 ** m
        low = (a * inside(r, hs) + b * inside(r, hg)) < 0.5 * (a + b)
        lo, hi = np.where(low, m, lo), np.where(low, hi, m)
    return 0.5 * (lo + hi)


def load(which, row=None):
    """one sample with everything beside it; `keep` marks the discs with a spectrum that pass the cuts"""
    C = np.load(CACHE)
    kw = {}
    if row in ("r3", "r4", "r5"):
        kw["lean"] = False
    if row == "r11" and which == "fashi":
        kw["zlight"] = True
    if which == "fashi":
        t = S.sample(**kw)
        T = dict(np.load(S.B.OUT))
        m0 = np.load(S.ZC) + 2 * L10(T["D"]) if kw.get("zlight") else T["msS"]
        key = {}
        for n in np.flatnonzero(np.isfinite(m0)):
            key.setdefault((round(float(m0[n]), 8), round(float(T["mhi"][n] + S.HE), 8), round(float(T["D"][n]), 5)), []).append(n)
        got = [key[(round(float(a), 8), round(float(b), 8), round(float(c), 5))] for a, b, c in zip(t["ms"], t["mg"], t["D"])]
        assert max(len(g) for g in got) == 1
        j = np.array([g[0] for g in got])
        p, col, gra, tilt = "f_", T["gr"][j], T["gr"][j], S.B2.tilt(T["sba"][j])
        okc = np.isfinite(col)
        D = T["D"][j]
        cz = T["cz"][j]
    else:
        t = S.sample(alfalfa=True, **kw)
        T = S.X.T0
        key = {}
        for n in np.flatnonzero(np.isfinite(T["msS"])):
            key.setdefault((round(float(T["msS"][n]), 8), round(float(T["mhi"][n] + S.HE), 8)), []).append(n)
        got = [key[(round(float(a), 8), round(float(b), 8))] for a, b in zip(t["ms"], t["mg"])]
        assert max(len(g) for g in got) == 1
        j = np.array([g[0] for g in got])
        p, col, gra, tilt = "a_", T["gi"][j], C["a_gr"][j], t["inc"]
        okc = np.isfinite(col) & (col > -0.3) & (col < 2)
        D = T["D"][j]
        cz = T["cz"][j]
    assert len(set(j)) == len(j)
    Re = T["a50"][j] * D * 1e3 / 206264.8
    d, ed, sn = C[p + "d4000_n"][j], C[p + "d4000_n_err"][j], C[p + "sn_median"][j]
    hd, ehd = -C[p + "lick_hd_a"][j], C[p + "lick_hd_a_err"][j]
    fib = C[p + "fib"][j]
    k = (fib >= 0) & (d >= 0.8) & (d <= 2.5) & (ed <= 0.05) & (sn >= 5) & (Re > 0.3) & (Re < 40) & okc
    t.update(D=D, cz=cz, Re=Re, s=L10(np.where(Re > 0, Re, 1.0)), c=np.where(okc, col, 0.6), gra=np.where(np.isfinite(gra), gra, 0.6), tilt=tilt, d=np.where(k, d, 1.3), ed=np.where(k, ed, 0.03), sn=sn, fib=fib)
    if row == "r1":
        k &= (ehd > 0) & (abs(hd - (-2.5)) <= 12.5)
        t.update(d=np.where(k, hd, 0.0), ed=np.where(k, ehd, 1.0))
    if row == "r6":
        k &= D > 80
    if row == "r9":
        k &= (tilt >= 45) & (tilt <= 60)
    if row == "r10":
        k &= sn >= 15
    t["keep"], t["usehm"], t["cut"] = k, row == "r2", {"r7": (10.25, 99), "r8": (0, 10.25)}.get(row, (0, 99))
    if row in ("r4", "r5"):
        t["ms"] = t["ms"] + (0.4 if row == "r4" else 0.8) * (t["gra"] - 0.6)
        t["mb"] = L10(10 ** t["ms"] + 10 ** t["mg"])
        t["x"] = share(t["ms"], t["mg"], t["mb"])
        t["v"] = t["v"] + S.J["lean"] * t["x"]
        if which == "alfalfa":
            t["v"] = t["v"] + 0.0
        t = cutrows(t, (t["mb"] >= 9) & (t["mb"] < 11.5))
    return finish(t)


def share(ms, mg, mb):
    return mg - ms - S.mid(np.clip(mb, 8.5, 11.5))


def cutrows(t, q):
    n = len(q)
    return {a: (b[q] if isinstance(b, np.ndarray) and len(b) == n else b) for a, b in t.items()}


def finish(t):
    """density slopes from the full sample, the size the fit uses, the discs used"""
    t["sl"] = S.slopes(t["ms"], t["mg"])
    t["use"] = t["keep"] & (t["mb"] >= t["cut"][0]) & (t["mb"] < t["cut"][1])
    t["z_"] = half_mass(t["ms"], t["mg"], np.maximum(t["Re"], 0.05)) if t["usehm"] else t["s"]
    return t


# ---------------------------------------------------------------- fit
class Design:
    """levels for the mass steps, mass, and named columns; robust fits for many sets of redraws at once"""

    def __init__(self, mb, cols, step=0.25, need=20):
        j = np.floor((mb - 9.0) / step + 1e-9).astype(int)
        j -= j.min()
        n = np.bincount(j)
        self.q = n[j] >= need
        u, j = np.unique(j[self.q], return_inverse=True)
        self.n, self.nl = int(self.q.sum()), len(u)
        self.X, self.P = {}, {}
        base = np.concatenate([np.eye(self.nl)[j], (mb[self.q] - 10.2)[:, None]], 1)
        for f, names in cols.items():
            Z = np.stack([a[self.q] for a in names], 1)
            self.mu = Z.mean(0)
            self.X[f] = np.concatenate([base, Z - self.mu], 1)

    def one(self, f, y, W=None, turns=40):
        """slopes of the named columns; y over all discs; W = redraw index lists (R, n) or None"""
        X, y = self.X[f], y[self.q]
        n, p = X.shape
        if f not in self.P:                                           # products of columns, only those that are not zero throughout
            iu, ju = np.triu_indices(p)
            pr = X[:, iu] * X[:, ju]
            k = np.any(pr != 0, 0)
            self.P[f] = (iu[k], ju[k], pr[:, k])
        iu, ju, pr = self.P[f]
        if W is None:
            cnt, idx, w = np.ones((1, n)), np.arange(n)[None], np.ones((1, n))
        else:
            idx = W
            cnt = np.stack([np.bincount(a, minlength=n) for a in W]).astype(float)
            r = abs(y - X @ self.solve(f, y, X, p, iu, ju, pr, np.ones((1, n)), np.arange(n)[None], np.ones((1, n)), 40)[0])
            w = cnt * np.minimum(1, 1.5 * 1.4826 * np.median(r) / np.maximum(r, 1e-9))      # start from the whole sample's answer
        b = self.solve(f, y, X, p, iu, ju, pr, cnt, idx, w, turns)
        out = b[:, self.nl + 1:]
        return out[0] if W is None else out

    def solve(self, f, y, X, p, iu, ju, pr, cnt, idx, w, turns):
        old = None
        yX = y[:, None] * X
        for _ in range(turns):
            H = np.zeros((len(cnt), p, p))
            h = w @ pr
            H[:, iu, ju] = h
            H[:, ju, iu] = h
            b = np.linalg.solve(H + 1e-9 * np.eye(p), (w @ yX)[:, :, None])[:, :, 0]
            r = abs(y - b @ X.T)
            sc = 1.4826 * np.median(np.take_along_axis(r, idx, 1), axis=1)
            w = cnt * np.minimum(1, 1.5 * sc[:, None] / np.maximum(r, 1e-9))
            if old is not None and abs(b - old).max() < 1e-6:
                break
            old = b
        return b


def cols_of(t, q):
    a = dict(x=t["x"][q], s=t["z_"][q], d=t["d"][q], c=t["c"][q])
    return {f: [a[k] for k in n] for f, n in FITS.items()}


def five(D, y, W=None):
    """B0, B1, B2, A, A2 and, behind them, size and colour slopes and the gas slope with colour"""
    r = {f: D.one(f, y, W) for f in FITS}
    g = lambda f, i: r[f][..., i]
    return np.stack([g("B0", 0), g("B1", 0), g("B2", 0), g("B2", 2), g("A2", 2), g("B2", 1), g("A2", 3), g("A2", 0)], -1)


def fore(t, model, a0, e=None, **k):
    return S.fore(t, model, a0, ES[0] if e is None else e, **k)


# ---------------------------------------------------------------- made-up samples
def fake(t, model, a0, rng, drive=None, heavier=0.0, more=0.0, noise=0.08, es=None):
    """truth = the listed discs; speeds from the model at the true masses, plus drive(t); then the errors of what is seen"""
    es = ES[0] if es is None else es
    n = len(t["ms"])
    ms = t["ms"] + heavier * (t["gra"] - 0.6)
    o = np.zeros(n)
    v = S.fore(dict(t, ms=ms, eg=o, sl=(o, o)), model, a0, 0.0)
    if drive is not None:
        v = v + drive(t)
    v = v + rng.normal(size=n) * noise
    u = dict(t)
    u["ms"] = t["ms"] + es * rng.normal(size=n)
    u["mg"] = t["mg"] + t["eg"] * rng.normal(size=n)
    u["r"] = t["r"] * 10 ** (0.506 * (u["mg"] - t["mg"]))
    u["d"] = t["d"] + np.hypot(t["ed"], more) * rng.normal(size=n)
    u["v"], u["xw"] = v, (v - math.log10(150)) / t["p1"]
    u["mb"] = L10(10 ** u["ms"] + 10 ** u["mg"])
    u["x"] = share(u["ms"], u["mg"], u["mb"])
    return finish(cutrows(u, (u["mb"] >= 9) & (u["mb"] < 11.5)))


def raw_slopes(t, model, a0):
    q = t["use"]
    return five(Design(t["mb"][q], cols_of(t, q)), (t["v"] - fore(t, model, a0))[q])


def drawn_in(t, es=None):
    """the listed discs with the width that the errors add taken out of star and gas masses, so that blurring gives the listed width back"""
    es = ES[0] if es is None else es
    u = dict(t)
    for k, o, e in (("ms", "mg", np.full(len(t["ms"]), es)), ("mg", "ms", t["eg"])):
        new = t[k].copy()
        for g, names in ((t["keep"], (o, "s", "c", "d")), (~t["keep"], (o, "s", "c"))):
            Z = np.stack([t[a][g] for a in names], 1)
            Z = np.clip((Z - np.median(Z, 0)) / Z.std(0), -4, 4)
            n = Z.shape[1]
            A = np.concatenate([np.ones((len(Z), 1)), Z, *[Z[:, [i]] * Z[:, [j]] for i in range(n) for j in range(i, n)], Z[:, [0]] ** 3], 1)
            y, w = t[k][g], np.ones(g.sum())
            for _ in range(15):
                b = np.linalg.solve((A.T * w) @ A + 1e-8 * np.eye(A.shape[1]), (A.T * w) @ y)
                r = y - A @ b
                sc = 1.4826 * np.median(abs(r))
                w = np.minimum(1, 2 * sc / np.maximum(abs(r), 1e-9))
            new[g] = A @ b + r * np.sqrt(np.clip(1 - (e[g] / sc) ** 2, 0.05, 1))
        u["w_" + k] = sc
        u[k + "_"] = new
    u["r"] = t["r"] * 10 ** (0.506 * (u["mg_"] - t["mg"]))
    u["ms"], u["mg"] = u.pop("ms_"), u.pop("mg_")
    u["mb"] = L10(10 ** u["ms"] + 10 ** u["mg"])
    u["x"] = share(u["ms"], u["mg"], u["mb"])
    return u


def false_trend(t, model, a0, rng, M=20):
    t = drawn_in(t)
    a = np.array([raw_slopes(fake(t, model, a0, rng), model, a0) for _ in range(M)])
    return a.mean(0), a.std(0, ddof=1) / math.sqrt(M)


# ---------------------------------------------------------------- errors and words
def judge(t, model, a0, false, rng, R=200):
    q = t["use"]
    D = Design(t["mb"][q], cols_of(t, q))
    f0 = fore(t, model, a0)
    y0 = (t["v"] - f0)[q]
    b0 = five(D, y0)
    n = D.n
    W = rng.integers(0, n, (R, n))
    B = five(D, y0, W) - false
    parts = {}
    for k, v in S.SYS.items():
        parts[k] = five(D, (t["v"] - fore(t, model, a0, **{k: v}))[q]) - b0
    if model != "law":
        parts["dm"] = five(D, (t["v"] - fore(t, model, a0, dm=0.10))[q]) - b0
        parts["dc"] = five(D, (t["v"] - fore(t, model, a0, dc=0.05))[q]) - b0
    parts["star error"] = 0.5 * (five(D, (t["v"] - fore(t, model, a0, 0.16))[q]) - five(D, (t["v"] - fore(t, model, a0, 0.08))[q]))
    parts["width slope"] = five(D, y0 + S.J["cov"][1][1] ** 0.5 * t["xw"][q]) - b0
    parts["rule's lean"] = five(D, y0 + S.J["elean"] * t["x"][q]) - b0
    # ages at one mass and colour: star masses heavier by 0.10 dex per standard deviation
    mb, d, c = t["mb"][q], t["d"][q], t["c"][q]
    st = np.floor((mb - 9) / 0.25 + 1e-9).astype(int)
    Z = np.concatenate([np.eye(st.max() + 1)[st], mb[:, None] - 10.2, c[:, None] - 0.6], 1)
    left = d - Z @ np.linalg.lstsq(Z, d, rcond=None)[0]
    lift = np.zeros(len(t["ms"]))
    lift[q] = left / left.std()
    age = {h: five(D, (t["v"] - fore(t, model, a0, s=h * lift))[q]) - b0 for h in (0.10, 0.05)}
    ch = B.std(0)
    old = np.sqrt(ch ** 2 + sum(p ** 2 for p in parts.values()))
    full, half = (np.sqrt(old ** 2 + age[h] ** 2) for h in (0.10, 0.05))
    b = b0 - false
    T = (B[:, 1] - B[:, 2]) / B[:, 1]
    o = dict(n=n, b=b, raw=b0, false=np.asarray(false), chance=ch, noage=old, full=full, half=half, T=float((b[1] - b[2]) / b[1]), T_lo=float(np.percentile(T, 2.5)), T_hi=float(np.percentile(T, 97.5)), parts={**parts, "ages at one colour": age[0.10]}, left=float(left.std()))
    o["gate"] = "ok" if (b[0] <= -0.03 and abs(b[0]) >= 3 * ch[0]) else "NO TREND HERE"
    o["vote"] = o["gate"] == "ok" and n >= 800
    o["first"], o["second"] = words(o)
    return o


def words(o):
    b, A, A2 = o["b"], o["b"][3], o["b"][4]
    ea, eb2, ea2 = o["noage"][3], o["full"][2], o["full"][4]
    if A > 3 * ea and o["T_lo"] >= 0.5 and abs(b[2]) <= 2 * eb2:
        w = "PASSENGER OF AGE"
    elif A > 3 * ea and o["T_lo"] >= 0.1:
        w = "AGE TAKES A PART"
    elif abs(A) <= 2 * ea and o["T_hi"] < 0.25:
        w = "AGE DOES NOT CARRY IT"
    else:
        w = "CANNOT TELL"
    w2 = "AGE SPEAKS BEYOND STAR MASSES" if A2 > 3 * ea2 else "STAR MASSES COULD DO IT" if abs(A2) <= 2 * ea2 else "UNDECIDED"
    return w, w2


def guard(o, ok):
    """ok = dict of the sample's controls: 2 and 3 guard the first word, 4 the second"""
    a, b = o["first"], o["second"]
    if not (ok["2"] and ok["3"]):
        a = "CANNOT TELL"
    if not ok["4"] and b == "AGE SPEAKS BEYOND STAR MASSES":
        b = "UNDECIDED"
    return a, b


def lane(w):
    """w = list of (first, second) of the samples with a vote"""
    if not w:
        return "NO VOTE", "NO VOTE"
    f, s = [a for a, _ in w], [b for _, b in w]
    yes = {"PASSENGER OF AGE", "AGE TAKES A PART"}
    if len(set(f)) == 1:
        a = f[0]
    elif set(f) <= yes:
        a = "AGE TAKES A PART"
    elif set(f) & yes and "AGE DOES NOT CARRY IT" in f and len(f) == 2:
        a = "CONTESTED"
    else:
        a = "CANNOT TELL"
    return a, s[0] if len(set(s)) == 1 else "UNDECIDED"


# ---------------------------------------------------------------- printing
class Say:
    def __init__(self):
        self.L = []

    def __call__(self, s=""):
        print(s, flush=True)
        self.L.append(s)

    def save(self, name, R=None):
        end = "\nInformation only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed.\n"
        open(os.path.join(HERE, name + ".out"), "w").write("\n".join(self.L) + end)
        if R is not None:
            json.dump(R, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=lambda v: v.tolist() if hasattr(v, "tolist") else str(v))


def line(o):
    s = f"n {o['n']:4d} " + " ".join(f"{w} {o['b'][i]:+.3f}+-{(o['noage'] if w == 'A' else o['full'])[i]:.3f}" for i, w in enumerate(WANT))
    return s + f" | T {o['T']:+.2f} ({o['T_lo']:+.2f} to {o['T_hi']:+.2f}) | {o['first']}; {o['second']}" + ("" if o["vote"] else f" [NO VOTE: {o['gate'] if o['gate'] != 'ok' else 'fewer than 800'}]")


if __name__ == "__main__":
    build()
