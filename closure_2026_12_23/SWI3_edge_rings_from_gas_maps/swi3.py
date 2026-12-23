#!/usr/bin/env python3
"""SWI3: are the edge speeds of gas-rich discs in SWI2 read too slow? The edge is measured again on public gas maps, with an outer disc that may bend.
python3 -B swi3.py look                          maps, grids and fit quality; no edge speed is printed
python3 -B swi3.py fake PART PLANT WARP [KIND]   made-up maps through the same fit; PLANT = true lean, dex of edge speed per factor ten in gas share
python3 -B swi3.py power                         what the word can say, from the saved made-up runs
python3 -B swi3.py run PART | word               the real maps; refuses unless FROZEN_CRITERIA.md is committed
Edge number d: log of the edge speed on the map less the curve used in SWI2, after both are set equal inside half the last radius.
Information only. Adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, glob, math, subprocess, warnings
sys.dont_write_bytecode = True
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "SWI2_star_discs_from_images"))
import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter
from scipy.optimize import least_squares

DATA = os.path.join(HERE, "..", "..", "_external_data", "swi3")
C = 299792.458
F0 = 1420.40575e6
D2R = np.pi / 180
TAIL = "Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."
DEEP = ("NGC1003", "NGC2403", "NGC3198", "NGC4559", "NGC5055", "NGC5585")                     # HALOGAS
THIN = ("NGC2841", "NGC2903", "NGC2976", "NGC3521", "NGC6946", "NGC7331", "NGC7793")          # THINGS
BOTH = ("NGC2403", "NGC3198", "NGC5055")
SOFT = dict(tilt=8.0, turn=10.0, inc=5.0)       # how far the outer disc bends and the inclination strays, degrees


def ours(every=False):
    """the galaxies of SWI2 with a map: gas share x, mass, rings in arcsec, speeds used there, inclination"""
    p = os.path.join(DATA, "ours.json")
    if not os.path.exists(p):
        import swi2 as W
        o, mt = [], W.P.meta()
        for w in W.SM:
            for g in W.base(w):
                if g["src"] == "WALLABY" or (w == "sparc" and g["n"] in DEEP + THIN):
                    o.append(dict(n=g["n"], src=g["src"], x=float(g["x"]), mb=float(g["mb"]), D=float(g["D"]), r=list(map(float, np.array(g["r"]) / (g["D"] * W.ARC))), V=list(map(float, g["V"])), eV=list(map(float, g["eV"])), inc=float(mt[g["n"]]["inc"]) if w == "sparc" else None))
        json.dump(o, open(p, "w"))
    o = json.load(open(p))
    for g in o:
        g.update({k: np.array(g[k]) for k in ("r", "V", "eV")})
    return [g for g in o if every or g["src"] == "SPARC" or g["r"][-1] >= 2.5 * 30]       # WALLABY's beam is 30 arcsec: below 2.5 beams the edge cannot be told from the inside


def read(f0, f1):
    a, b = fits.open(f0)[0], fits.open(f1)[0]
    return np.squeeze(a.data).astype(float), np.squeeze(b.data).astype(float), b.header


def field(g, other=False):
    """velocity map on a grid of 25 steps to the last ring or a fifth of the beam: x to the east, y to the north (arcsec), gas, speed, beam"""
    if g["src"] == "WALLABY":
        t = "WALLABY_" + g["n"].split()[1]
        L = sorted(glob.glob(os.path.join(DATA, "wallaby", t + "*_mom1.fits")))
        f1 = L[-1]
        m, v, h = read(f1.replace("mom1", "mom0"), f1)
        v = C * (F0 / v - 1)
        beam, cut = 30.0, 0.0
        a = open(sorted(glob.glob(os.path.join(DATA, "wallaby", t + "*AvgMod.txt")))[-1]).read()
        g["inc"] = float(a.split("Inc_model (degrees)")[1].split()[0])
    else:
        deep = (g["n"] in DEEP) != (other and g["n"] in BOTH)
        if deep:
            f1 = os.path.join(DATA, "halogas", g["n"] + "-LR_mom1m.fits")
            m, v, h = read(f1.replace("mom1m", "mom0m"), f1)
            beam = math.sqrt(h["BMAJ"] * h["BMIN"]) * 3600
        else:
            f1 = os.path.join(DATA, "things", "NGC_%d_NA_MOM1.fits" % int(g["n"][3:]))
            m, v, h = read(f1.replace("MOM1", "MOM0"), f1)
            v, beam = v / 1e3, 11.0
    px = abs(h["CDELT2"]) * 3600
    ny, nx = v.shape
    ok = np.isfinite(v) & np.isfinite(m) & (m > 0)
    w = np.where(ok, m, 0.0)
    X, Y = -np.sign(-h["CDELT1"]) * np.arange(nx) * px, np.arange(ny) * px
    X = -np.arange(nx) * px
    cx, cy = (w.sum(0) * X).sum() / w.sum(), (w.sum(1) * Y).sum() / w.sum()
    k = max(1, int(round(max(g["r"][-1] / 25, beam / 5) / px)))
    ax, ay = nx // k * k, ny // k * k
    B = lambda q: q[:ay, :ax].reshape(ay // k, k, ax // k, k).sum((1, 3))
    s, sv, n = B(w), B(np.where(ok, w * np.nan_to_num(v), 0.0)), B(ok.astype(float))
    x, y = X[:ax].reshape(-1, k).mean(1) - cx, Y[:ay].reshape(-1, k).mean(1) - cy
    R = 1.6 * g["r"][-1] + beam
    ix, iy = np.abs(x) < R, np.abs(y) < R
    s, sv, n = s[np.ix_(iy, ix)], sv[np.ix_(iy, ix)], n[np.ix_(iy, ix)]
    x, y = np.meshgrid(x[ix], y[iy])
    return dict(x=x, y=y, m=s / k ** 2, v=np.where(s > 0, sv / np.maximum(s, 1e-30), 0.0), ok=n >= 0.5 * k * k, sig=beam / 2.3548 / (k * px), step=k * px, beam=beam)


def ramp(r, re, p=1.0):
    return np.clip((r / re - 0.5) / 0.5, 0, 1.3) ** p


def rings(q, x, y, re):
    """radius in the plane of the (bending) disc, and the angle's cosine; q: x0 y0 inc pa tilt turn, degrees"""
    X, Y = x - q[0], y - q[1]
    r = np.hypot(X, Y)
    for _ in range(12):
        t = ramp(r, re)
        i, p = np.clip(q[2] + q[4] * t, 2, 89) * D2R, (q[3] + q[5] * t) * D2R
        a, b = X * np.sin(p) + Y * np.cos(p), (-X * np.cos(p) + Y * np.sin(p)) / np.cos(i)
        r = 0.5 * r + 0.5 * np.hypot(a, b)
    return r, a / np.maximum(np.hypot(a, b), 1e-6), i


def curve(g, r, c0, c1, p=1.0):
    rr, V = np.r_[0.0, g["r"]], np.r_[0.0 if g["r"][0] > 0 else g["V"][0], g["V"]]
    return np.interp(r, rr, V) * 10 ** (c0 + c1 * ramp(r, g["r"][-1], p))


def model(q, g, f, p=1.0, side=0.0):
    """q: x0 y0 inc pa tilt turn vsys c0 c1; the map's own gas is the weight inside the beam"""
    r, co, i = rings(q, f["x"], f["y"], g["r"][-1])
    v = curve(g, r, q[7], q[8], p) * co * np.sin(i)
    if side:
        v = v * (1 + side * co)
    w = f["m"] * f["ok"]
    return q[6] + gaussian_filter(w * v, f["sig"], mode="constant") / np.maximum(gaussian_filter(w, f["sig"], mode="constant"), 1e-30), r


def fit(g, f, bend=True, **k):
    """the best of three starts: flat, and a bend of 12 degrees towards face-on or, below 70 degrees, edge-on (steep discs have more than one resting place)"""
    a = one(g, f, bend=False, **k)
    if not bend:
        return a
    T = [one(g, f, start=np.r_[a["q"][:4], t, 0, a["q"][6:]], **k) for t in ((0, -12, 12) if a["q"][2] < 70 else (0, -12))]
    return min(T, key=lambda b: b["cost"])


def one(g, f, bend=True, soft=SOFT, p=1.0, half=0, start=None):
    """least squares with doubtful pixels held down. half = 1 or -1: only the side that runs away, or comes near, counts"""
    re = g["r"][-1]
    ok = f["ok"] & (f["m"] > 0)
    x, y, v, m = f["x"][ok], f["y"][ok], f["v"][ok], f["m"][ok]
    k = np.hypot(x, y) < re
    M = np.stack([np.ones(k.sum()), x[k], y[k]], 1)
    s = np.linalg.lstsq(M, v[k], rcond=None)[0]
    for _ in range(5):
        u = v[k] - M @ s
        w = np.minimum(1, 30 / np.maximum(abs(u), 1e-9))
        s = np.linalg.lstsq(M * w[:, None], v[k] * w, rcond=None)[0]
    pa = math.degrees(math.atan2(s[1], s[2]))
    er = np.hypot(6.0, 6.0 * np.median(m) / m)
    z = np.array([re * 0.1, re * 0.1, 5.0, 10.0, 5.0, 5.0, 10.0, 0.05, 0.05])
    q0 = np.array([0, 0, min(g["inc"], 84), pa, 0, 0, s[0], 0, 0], float) if start is None else np.array(start, float)
    on = np.array([1, 1, 1, 1, bend, bend, 1, 1, 1], bool)
    n = f["step"] ** 2 / (1.133 * max(f["beam"], 1.5 * f["step"]) ** 2)

    def full(a):
        q = q0.copy()
        q[on] += a * z[on]
        return q

    def res(a):
        q = full(a)
        V, r = model(q, g, f, p)
        r, u = r[ok], (V[ok] - v) / er
        t = np.clip((1.08 - r / re) / 0.08, 0, 1)
        if half:
            t = t * np.clip(0.5 + half * (V[ok] - q[6]) / 10, 0, 1)
        u = u * t
        u = np.sign(u) * np.sqrt(2 * (np.sqrt(1 + u * u / 4) - 1) * 4)
        return np.r_[u * math.sqrt(min(n, 1)), (q[2] - g["inc"]) / soft["inc"], q[4] / soft["tilt"], q[5] / soft["turn"], q[7] / 0.1, q[8] / 0.3]

    best = least_squares(res, np.zeros(on.sum()), method="trf", x_scale=1.0, diff_step=1e-3, max_nfev=25, ftol=1e-4, xtol=1e-4)
    q = full(best.x)
    V, r = model(q, g, f, p)
    k = ok & (r < re)
    e = np.full(9, np.nan)
    try:
        e[on] = np.sqrt(np.diag(np.linalg.inv(best.jac.T @ best.jac))) * z[on]
    except np.linalg.LinAlgError:
        pass
    o = k & (r > 0.8 * re)
    if k.sum() < 10:                                         # the fit has left the map
        return dict(q=q, e=e, cost=math.inf, rms=math.nan, out=0, cover=0.0)
    return dict(q=q, e=e, cost=float(best.cost), rms=float(np.sqrt(np.average((f["v"] - V)[k] ** 2, weights=np.minimum(f["m"][k], np.median(f["m"][k]))))), out=int(o.sum()), cover=float(o.sum() * f["step"] ** 2 / (np.pi * re ** 2 * 0.36 * math.cos(q[2] * D2R))))


def made(g, f, q, rng, d, kind="plain"):
    """a made-up map of the same galaxy: same gas, true tilt and bend q, true edge speed d dex above the used curve, and the used curve wrong by its own errors.
    Speeds wander by 5 km/s in patches of a tenth of the disc, the two sides differ, and noise grows where gas is thin"""
    t = dict(g, V=g["V"] * 10 ** np.clip(rng.normal(size=len(g["V"])) * np.minimum(g["eV"] / g["V"], 0.2) / math.log(10), -0.15, 0.15))
    p = 4.0 if kind == "last" else 1.0
    Q = np.array(q, float)
    Q[7], Q[8] = 0, d
    V, r = model(Q, t, f, p, side=0.04 * rng.normal())
    wander = gaussian_filter(rng.normal(size=V.shape), g["r"][-1] / 10 / f["step"])
    noise = gaussian_filter(rng.normal(size=V.shape), max(f["sig"], 0.5))
    m = np.maximum(f["m"], 1e-30)
    V = V + 5 * wander / wander.std() + noise / noise.std() * np.minimum(3 * np.median(f["m"][f["ok"]]) / m, 25)
    return dict(f, v=np.where(f["ok"], V, 0.0))


def lean(d, G, w=None, mass=True):
    """robust slope of d on gas share, with a level for each source of maps and one slope with mass"""
    x, mb, s = np.array([g["x"] for g in G]), np.array([g["mb"] for g in G]), np.array([g["src"] == "WALLABY" for g in G], float)
    X = np.stack([x, np.ones(len(x))] + ([s] if 0 < s.sum() < len(s) else []) + ([mb - 10] if mass else []), 1)
    w0 = np.ones(len(d)) if w is None else w
    q = w0.copy()
    for _ in range(40):
        b = np.linalg.lstsq(X * np.sqrt(q)[:, None], d * np.sqrt(q), rcond=None)[0]
        u = d - X @ b
        c = 1.4826 * np.median(abs(u[w0 > 0]))
        q = w0 * np.minimum(1, 1.5 * c / np.maximum(abs(u), 1e-9))
    return float(b[0])


def trust(G):
    """how well each galaxy's edge number comes back on made-up maps without a planted lean: scatter about zero, robust; from the saved runs"""
    R = np.concatenate([np.array(json.load(open(p))["rows"])[..., 0] for p in sorted(glob.glob(os.path.join(DATA, "fake_speed_0_*.json")))])
    assert R.shape[1] == len(G)
    return 1.4826 * np.median(abs(R - np.median(R, 0)), 0), len(R)


def grade(G, d, sc, pick=None):
    """the lean from the edge numbers; weights fall with each galaxy's scatter on made-up maps, with a floor"""
    d = np.array(d, float)
    k = np.isfinite(d) & (np.ones(len(d), bool) if pick is None else pick)
    return lean(d[k], [g for g, j in zip(G, k) if j], FLOOR ** 2 / (sc[k] ** 2 + FLOOR ** 2))


def F_PA(g, f, q):
    """the made-up disc lies as the real one does on the sky (its gas map is kept), so take the direction of the real velocity map"""
    if "pa" not in f:
        ok = f["ok"]
        M = np.stack([np.ones(ok.sum()), f["x"][ok], f["y"][ok]], 1)
        s = np.linalg.lstsq(M, f["v"][ok], rcond=None)[0]
        f["pa"] = math.degrees(math.atan2(s[1], s[2]))
    q = list(q)
    q[3] = f["pa"]
    return q


NEED = dict(canonical=(0.013, 0.024, 0.045), alt=(0.018, 0.030, 0.051))       # SWI2: edge speeds of gas-rich discs too slow by this per factor ten turn its word into STRAINED, into CANNOT TELL (blind program), take the whole trend away (first program)
FLOOR = 0.015
VOTE = (2, 7, 8, 9, 10, 11)                                                  # rows that keep every galaxy and mean the same thing; the others are shown only
WORDS = ("THE EDGES READ TRUE", "MISREAD EDGES ARE NOT THE WHOLE TREND", "THE EDGES READ TOO SLOW", "CANNOT TELL")
ROWS = {1: "flat discs, no bend allowed", 2: "bends twice as free", 3: "edge fault only in the last ring (steep ramp)", 4: "SPARC alone", 5: "WALLABY alone", 6: "tilts 40 to 72 degrees", 7: "no slope with mass", 8: "THINGS in place of HALOGAS where both exist", 9: "side that runs away", 10: "side that comes near", 11: "every galaxy alike", 12: "at least 4 beams to the last ring"}
KW = {1: dict(bend=False), 2: dict(soft=dict(tilt=16.0, turn=20.0, inc=5.0)), 3: dict(p=4.0), 9: dict(half=1), 10: dict(half=-1)}


def saved(kind, plant):
    P = sorted(glob.glob(os.path.join(DATA, "fake_%s_%g_*.json" % (kind, plant))))
    return np.concatenate([np.array(json.load(open(p))["rows"])[..., 0] for p in P]) if P else None


def back(G, sc, pick=None):
    """on made-up maps: false lean, share of a planted lean that comes back (same draws with and without it), scatter of one sample's lean"""
    L = {(k, a): np.array([grade(G, d, sc, pick) for d in saved(k, a)]) for k, a in (("speed", 0), ("speed", 0.05), ("bend", 0), ("bend", 0.05), ("last", 0.05))}
    n = len(L["speed", 0.05])
    c = lambda a, b: (float(np.mean(a - b) / 0.05), float(np.std(a - b) / 0.05 / math.sqrt(len(a) - 1)))
    return dict(false=float(L["speed", 0].mean()), one=float(L["speed", 0].std(ddof=1)), runs=len(L["speed", 0]), speed=c(L["speed", 0.05], L["speed", 0][:n]), bend=c(L["bend", 0.05], L["bend", 0]), last=c(L["last", 0.05], L["speed", 0][:n]))


def say(L, e, ft):
    if L + 2 * e < NEED[ft][1]:
        return "THE EDGES READ TRUE"
    if L > 2 * e and L >= NEED[ft][0]:
        return "THE EDGES READ TOO SLOW"
    if L + 2 * e < NEED[ft][2]:
        return "MISREAD EDGES ARE NOT THE WHOLE TREND"
    return "CANNOT TELL"


def frozen():
    q = lambda *a: subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True).stdout.strip()
    assert q("log", "-1", "--format=%h", "--", "FROZEN_CRITERIA.md") and not q("status", "--porcelain", "--", "FROZEN_CRITERIA.md"), "the criteria are not committed: nothing is run"


if __name__ == "__main__":
    A = sys.argv[1:]
    G = ours()
    if A[0] == "fake":
        # PART plant kind n: made-up maps, seeds from 100 PART. kind: speed (the edge speed itself is off), bend (the used curve missed a bend: speed times sine of the tilt is as used), last (only the last ring is off)
        part, plant, kind, n = int(A[1]), float(A[2]), A[3], int(A[4])
        F = [field(g) for g in G]
        o = []
        for k in range(n):
            rng = np.random.default_rng(100 * part + k)
            row = []
            for g, f in zip(G, F):
                d = plant * g["x"]
                i0 = min(g["inc"], 84) + 3 * rng.normal()
                tilt, turn = (6 * rng.normal(), 8 * rng.normal())
                if kind == "bend":
                    tilt = math.degrees(math.asin(min(0.9998, math.sin(i0 * D2R) * 10 ** -d))) - i0
                q = [0, 0, i0, 360 * rng.random(), np.clip(tilt, -30, 88 - i0), turn, 0, 0, 0]
                a = fit(g, made(g, f, F_PA(g, f, q), rng, d, kind))
                row.append((float(a["q"][8]), float(a["e"][8])))
            o.append(row)
            print(k, "lean, all galaxies alike %+.4f" % grade(G, np.array(row)[:, 0], np.zeros(len(G))), flush=True)
        json.dump(dict(plant=plant, kind=kind, rows=o), open(os.path.join(DATA, "fake_%s_%g_%d.json" % (kind, plant, part)), "w"))
    if A[0] == "look":
        print(len(G), "galaxies;", {s: sum(g["src"] == s for g in G) for s in ("SPARC", "WALLABY")}, "; spread of gas share %.2f" % np.std([g["x"] for g in G]))
        for g in G[int(A[1])::int(A[2])] if len(A) > 2 else G:
            f = field(g)
            a = fit(g, f)
            b = fit(g, f, bend=False)
            print("%-24s inc %2.0f fit %2.0f, last ring %4.0f\" = %4.1f beams, grid %s of %.0f\", rms %4.1f km/s of %3.0f (flat disc %4.1f), pixels in the outer fifth %4d covering %.2f, formal error of the edge number %.3f" % (g["n"], g["inc"], a["q"][2], g["r"][-1], g["r"][-1] / f["beam"], f["x"].shape, f["step"], a["rms"], g["V"][-1], b["rms"], a["out"], a["cover"], a["e"][8]), flush=True)
        print(TAIL)
    if A[0] == "power":
        sc, n = trust(G)
        print("scatter of one galaxy's edge number on made-up maps, dex:", " ".join("%s %.3f" % (g["n"].split()[-1], v) for g, v in zip(G, sc)))
        for lab, pick in (("all", None), ("SPARC", np.array([g["src"] == "SPARC" for g in G])), ("WALLABY", np.array([g["src"] != "SPARC" for g in G]))):
            b = back(G, sc, pick)
            print("%-7s false lean %+.4f, one sample scatters by %.4f (%d runs); share that comes back: edge speed off %.2f +- %.2f, a missed bend %.2f +- %.2f, last ring only %.2f +- %.2f" % (lab, b["false"], b["one"], b["runs"], *b["speed"], *b["bend"], *b["last"]))
        b = back(G, sc)
        x = np.array([g["x"] for g in G])
        w = FLOOR ** 2 / (sc ** 2 + FLOOR ** 2)
        for more in (0.0, 0.03):
            add = more * math.sqrt((w ** 2 * (x - np.average(x, weights=w)) ** 2).sum()) / (w * (x - np.average(x, weights=w)) ** 2).sum()
            e = math.hypot(b["one"], add) / b["speed"][0]
            print("if the published curves scatter by %.2f dex more than their errors say: error of the lean %.4f" % (more, e))
            z = np.random.default_rng(1).normal(size=20000) * e
            for ft in NEED:
                print("   [%s]" % ft, "; ".join("true lean %.3f: %s" % (t, ", ".join("%s %.0f%%" % (q, 100 * np.mean([say(t + v, e, ft) == q for v in z[:4000]])) for q in WORDS)) for t in (0.0,) + NEED[ft][1:]))
        print(TAIL)
    if A[0] == "run":
        frozen()
        o = {}
        for g in G[int(A[1])::int(A[2])]:
            f = field(g)
            o[g["n"]] = {}
            for k in [0] + [k for k in KW] + ([8] if g["n"] in BOTH else []):
                a = fit(g, field(g, other=True) if k == 8 else f, **KW.get(k, {}))
                o[g["n"]][k] = dict(d=float(a["q"][8]), tilt=float(a["q"][4]), turn=float(a["q"][5]), inc=float(a["q"][2]), rms=a["rms"], cover=a["cover"])
        json.dump(o, open(os.path.join(HERE, "swi3_run_%s.json" % A[1]), "w"), indent=0)
        print(len(o), "galaxies measured")
    if A[0] == "word":
        frozen()
        R = {}
        for p in glob.glob(os.path.join(HERE, "swi3_run_*.json")):
            R.update(json.load(open(p)))
        assert len(R) == len(G)
        sc, n = trust(G)
        d = {k: np.array([R[g["n"]].get(str(k), R[g["n"]]["0"])["d"] for g in G]) for k in [0, 8] + list(KW)}
        sp = np.array([g["src"] == "SPARC" for g in G])
        bm = np.array([99 if g["src"] == "SPARC" else g["r"][-1] / 30 for g in G])
        inc = np.array([R[g["n"]]["0"]["inc"] for g in G])
        pick = {4: sp, 5: ~sp, 6: (inc > 40) & (inc < 72), 12: bm >= 4}

        def one_row(k):
            v, q, c = d.get(k, d[0]), pick.get(k, np.ones(len(G), bool)), np.zeros(len(G)) if k == 11 else sc
            b = back(G, c, q)
            H = [g for g, j in zip(G, q) if j]
            w0 = FLOOR ** 2 / (c[q] ** 2 + FLOOR ** 2)
            f = lambda m=None: lean(v[q], H, w0 if m is None else w0 * m, mass=k != 7)
            rng = np.random.default_rng(5)
            t = [f(np.bincount(rng.integers(0, len(H), len(H)), minlength=len(H)).astype(float)) for _ in range(300)]
            s_ = b["speed"][0]
            return (f() - b["false"]) / s_, math.hypot(max(1.4826 * np.median(abs(np.array(t) - np.median(t))), b["one"]), b["one"] / math.sqrt(b["runs"])) / s_, len(H)

        if A[-1] == "mutate":
            rng = np.random.default_rng(9)
            x = [g["x"] for g in G]
            L = []
            for _ in range(200):
                for g, v in zip(G, rng.permutation(x)):
                    g["x"] = v
                L.append(grade(G, d[0] + 0.05 * np.array(x), sc))
            print("MUTATE: 0.05 dex per factor ten planted into the real edge numbers and gas shares then shuffled: lean %+.4f on the mean, scatter %.4f (unshuffled it would be near 0.05)" % (np.mean(L), np.std(L)))
            sys.exit(1 if abs(np.mean(L)) < 0.012 else 0)
        L, e, n = one_row(0)
        print("lean of the edge number with gas share, dex per factor ten (above zero: SWI2's edges of gas-rich discs were read too slow): %+.4f +- %.4f, %d galaxies; middle edge number %+.3f, spread %.3f" % (L, e, n, np.median(d[0]), 1.4826 * np.median(abs(d[0] - np.median(d[0])))))
        W2 = {"canonical": ((-0.045, 0.011), (-0.047, 0.012)), "alt": ((-0.051, 0.012), (-0.053, 0.011))}
        T = {k: one_row(k) for k in ROWS}
        for ft in NEED:
            w = say(L, e, ft)
            bad = [k for k in VOTE if say(*T[k][:2], ft) != w]
            print("WORD [%s]: %s%s; upper end (2 errors) %+.3f against %.3f and %.3f" % (ft, w, ", FRAGILE (%s)" % ", ".join("r%d" % k for k in bad) if bad else "", L + 2 * e, *NEED[ft][1:]))
            for b, eb in W2[ft]:
                print("   SWI2's slope %+.3f +- %.3f, if this lean held for all its discs and its error were joined: %+.3f +- %.3f (%.1f errors)" % (b, eb, b + L, math.hypot(e, eb), (b + L) / math.hypot(e, eb)))
        for k in ROWS:
            print("  r%-2d %-52s lean %+.4f +- %.4f, n %2d | %s" % (k, ROWS[k], *T[k], " / ".join(say(*T[k][:2], ft) for ft in NEED)))
        a = abs(d[9] - d[10]) / 2
        print("two sides of the same disc differ at the edge by +- %.3f dex (middle); this against gas share %+.3f" % (np.median(a), lean(a, G)))
        for g, i in zip(G, range(len(G))):
            q = R[g["n"]]["0"]
            print("    %-24s gas share %+.2f  edge number %+.3f (made-up scatter %.3f), bend %+5.1f turn %+5.1f, flat disc %+.3f, sides %+.3f %+.3f, rms %4.1f km/s, cover %.2f" % (g["n"], g["x"], q["d"], sc[i], q["tilt"], q["turn"], d[1][i], d[9][i], d[10][i], q["rms"], q["cover"]))
        print(TAIL)
