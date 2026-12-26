"""SMD1, second program (blind twin). Written from FROZEN_CRITERIA.md and the tables alone, without the first program or its numbers.
Does the miss at the last ring (log measured speed less log speed of the law) fall with gas over stars?
  smd1b.py check        units, disc solver, made-up skies with planted slopes and with shuffled gas shares (no real speed is read)
  smd1b.py v2           own squared speeds beside the table's columns (no real speed is read)
  smd1b.py read Q1|Q2|J canonical|alt      the one reading and its counted ways, in stretches of about a minute
  smd1b.py report       all stored readings
  smd1b.py extra Q1|Q2  three quick lines after the fact, not counted
  smd1b.py doubt canonical|alt      after the fact: how firm Q1's error and word are
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import csv, json, os, re, sys, time, zlib
import numpy as np
from scipy.special import i0e, i1e, k0e, k1e
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE); REPO = os.path.dirname(os.path.dirname(LANE))
WAL = os.path.join(os.path.dirname(REPO), "_external_data", "wallaby_dr2", "wallaby_dr2_kinematic_catalogue.csv")
LN = np.log(10.); trap = getattr(np, "trapezoid", None) or np.trapz
KPC, MSUN, GSI = 3.0856775814914e19, 1.98841e30, 6.6743e-11
G = GSI * MSUN / KPC / 1e6                                       # kpc (km/s)^2 per sun
A0 = {k: a * KPC / 1e6 for k, a in (("canonical", 9.3603e-11), ("alt", 1.1312e-10))}      # (km/s)^2 per kpc
LAG, WIDER, E_GAS = -0.045, 1.15, 0.06
GROUPS = ["W", "S", "LKT", "A", "SPARC", "old Apertif", "old WALLABY"]

# ---------- the law and the discs' own pull
def law(v2, r, a0):
    gn = np.maximum(v2, 1e-3) / r
    return .5 * np.log10(r * (gn / 2 + np.sqrt(gn ** 2 / 4 + a0 * gn)))

def freeman(M, h, r):
    y = r / (2 * h)
    return 2 * G * M / h * y ** 2 * (i0e(y) * k0e(y) - i1e(y) * k1e(y))

def thin_disc(sig, r, far):
    """v^2 of a razor-thin disc by Mestel shells; sig(R) in suns per kpc^2, zero beyond far."""
    a = np.linspace(0, r * (1 + 2e-3), 1501)
    u = np.linspace(0, 1, 4001) ** 1.5 * far
    J = np.array([trap(sig(np.sqrt(x * x + u * u)), u) for x in a])
    dJ = np.gradient(J, a); th = (np.arange(2000) + .5) * np.pi / 4000
    return float(-4 * G * np.sum(r * np.sin(th) * np.interp(r * np.sin(th), a, dJ)) * np.pi / 4000)

def hi_profile(Mhi):
    """Smooth hydrogen profile of the listed mass: 1 sun per pc^2 at the radius of the mass-size relation (Wang and others 2016)."""
    R = 10 ** (.506 * np.log10(Mhi) - 3.293) / 2; h = .2 * R; x = np.linspace(0, 12 * R, 6001)
    def shape(b): return lambda q: (np.exp(5.) + b) / (np.exp(np.minimum(q / h, 600)) + b)
    f = lambda b: trap(2 * np.pi * x * shape(b)(x), x) * 1e6 - Mhi
    lo, hi = -.9, 1e4
    for _ in range(80):
        mid = .5 * (lo + hi)
        if f(mid) > 0: lo = mid
        else: hi = mid
    s = shape(.5 * (lo + hi)); m = Mhi / (f(.5 * (lo + hi)) + Mhi)
    return (lambda q: 1e6 * m * s(q)), 12 * R

def numbers(s): return np.array([float(q) for q in re.split(r"[,\s]+", s.strip("[] ")) if q])

def wallaby():
    out = {}
    for x in csv.DictReader(open(WAL)): out[x["name"]] = x        # the last row counts
    return out

def wallaby_gas(row, D, Mg, r, scaled=True):
    k = D * 1e3 / 206264.806; R, S = numbers(row["Rad_SD"]) * k, np.maximum(numbers(row["SD_FO_model"]), 0)
    n = max(3, len(R) // 3); ok = S[-n:] > 0
    slope = np.polyfit(R[-n:][ok], np.log(S[-n:][ok]), 1)[0] if ok.sum() > 1 else -1.
    h = 1 / max(-slope, 1 / (.5 * R[-1]))                          # outer fall carried on past the last point
    def sig(q): return 1.33e6 * np.where(q <= R[-1], np.interp(q, R, S), S[-1] * np.exp(-(q - R[-1]) / h))
    far = R[-1] + 12 * h; x = np.linspace(0, far, 6001); M = trap(2 * np.pi * x * sig(x), x)
    return thin_disc(sig, r, far) * (Mg / M if scaled else 1.), np.log10(M / Mg)

def fresh(scaled=True):
    rows = list(csv.DictReader(open(os.path.join(LANE, "smd1_discs.csv")))); cat = wallaby(); O = []
    for x in rows:
        f = {k: float(x[k]) for k in ("log_ms", "e_ms", "log_mg", "D", "eD", "inc", "ei", "Rd", "r_last", "beam", "v2_stars", "v2_gas", "shape_canonical", "shape_alt", "image_ba")}
        Mg = 10 ** f["log_mg"]; f["st"] = freeman(10 ** f["log_ms"], f["Rd"], f["r_last"]); f["short"] = np.nan
        if x["set"] == "W": f["gs"], f["short"] = wallaby_gas(cat[x["name"]], f["D"], Mg, f["r_last"], scaled)
        else: s, far = hi_profile(Mg / 1.33); f["gs"] = 1.33 * thin_disc(s, f["r_last"], far)
        f.update(name=x["name"], grp={"W": 0, "S": 1, "L": 2, "K": 2, "T": 2, "A": 3}[x["set"]], old=False); O.append(f)
    return O

def store():
    d = np.load(os.path.join(REPO, "_external_data", "rgo1_rings.npz"), allow_pickle=True); O = []
    for j, n in enumerate(d["name"]):
        if d["inter"][j]: continue
        q = np.where(d["id"] == j)[0]; q = q[np.argmax(d["r"][q])]; s = int(d["src"][j])
        O.append(dict(name=str(n), grp=4 + s, old=True, log_ms=d["ms"][j], log_mg=d["mg"][j], e_ms=(.11, .15, .15)[s], D=np.nan, eD=d["eD"][j], inc=d["inc"][j], ei=d["ei"][j],
                      Rd=d["Rd"][j], r_last=d["r"][q], beam=d["beam"][j], st=d["st"][q], gs=d["gs"][q], shape_canonical=d["shc"][q], shape_alt=d["sha"][q], image_ba=np.nan, q=int(q)))
    return O

def table(which, scaled=True):
    O = fresh(scaled) + (store() if which == "J" else [])
    d = {k: np.array([o.get(k, np.nan) for o in O]) for k in ("name", "grp", "old", "log_ms", "log_mg", "e_ms", "D", "eD", "inc", "ei", "Rd", "r_last", "beam", "st", "gs", "shape_canonical", "shape_alt", "image_ba", "q")}
    m = np.log10(10 ** d["log_ms"] + 10 ** d["log_mg"]); d["m"] = m
    ok = (m >= 8) & (d["inc"] >= 30) & (d["inc"] <= 85) & (d["old"] | (d["r_last"] >= 2 * d["Rd"]))
    if which != "Q2": ok &= m <= np.log10(5e9)
    return {k: v[ok] for k, v in d.items()}

def speeds(d):
    sp = {x["name"]: (float(x["V"]), float(x["eV"])) for x in csv.DictReader(open(os.path.join(REPO, "_external_data", "smd1", "speeds.csv")))}
    z = np.load(os.path.join(REPO, "_external_data", "rgo1_rings.npz"), allow_pickle=True); zV, zE = z["V"], z["eV"]
    v = np.array([(zV[int(q)], zE[int(q)]) if o else sp[n] for n, o, q in zip(d["name"], d["old"], d["q"])], float)
    return v[:, 0], np.where(np.isfinite(v[:, 1]) & (v[:, 1] > 0), v[:, 1], 3.)

# ---------- one robust line: Huber weights, each disc's listed errors, an own scatter found from the residuals
def own_scatter(res, s2, p):
    want = .6745 * np.sqrt(1 - p / res.shape[1]); lo, hi = np.zeros(len(res)), np.full(len(res), .6)
    for _ in range(14):
        mid = .5 * (lo + hi); big = np.median(abs(res) / np.sqrt(s2 + mid[:, None] ** 2), 1) > want
        lo, hi = np.where(big, mid, lo), np.where(big, hi, mid)
    return hi

def line(miss, m, x, grp, s2, equal=False):
    """miss, m, x, s2: skies by discs. Returns the slope with gas share and the plain robust scatter of what is left."""
    lev = np.unique(grp); S, N = miss.shape
    X = np.empty((S, N, len(lev) + 2)); X[:, :, :len(lev)] = (grp[:, None] == lev[None]).astype(float)
    X[:, :, -2] = m - np.median(m); X[:, :, -1] = x - np.median(x); p = X.shape[2]; hub = np.ones((S, N)); s = np.full(S, .05)
    if equal: s2 = np.zeros_like(s2)
    for it in range(16):
        w = hub / (s2 + s[:, None] ** 2); XT = X * w[:, :, None]
        c = np.linalg.solve(np.einsum("sni,snj->sij", XT, X) + 1e-9 * np.eye(p), np.einsum("sni,sn->si", XT, miss)[..., None])[..., 0]
        res = miss - np.einsum("sni,si->sn", X, c)
        if it in (0, 2, 5, 9): s = np.maximum(own_scatter(res, s2, p), 1e-3)
        t = abs(res) / np.sqrt(s2 + s[:, None] ** 2); hub = np.minimum(1, 1.5 / np.maximum(t, 1e-9))
    return c[:, -1], 1.4826 * np.median(abs(res - np.median(res, 1)[:, None]), 1), res, s

class Reading:
    def __init__(self, d, V, eV, foot, simple=False, equal=False, one=False, stars=0., seed=1):
        self.d, self.foot, self.equal = d, foot, equal; self.a0 = A0[foot]; self.sh = 0. if simple else d["shape_" + foot]
        self.ms, self.mg = d["log_ms"] + stars, d["log_mg"]; self.st, self.gs = d["st"] * 10 ** stars, d["gs"]; self.V, self.eV = V, eV
        self.grp = np.zeros(len(self.ms), int) if one else d["grp"]; self.rng = np.random.default_rng(seed); self.stars = stars
        self.L0 = law(self.st + self.gs, d["r_last"], self.a0) + self.sh
        i = d["inc"]; t = self.tilts(4000); self.stilt = .5 * np.subtract(*np.percentile(np.log10(np.sin(np.radians(t)) / np.sin(np.radians(i))), [84, 16], axis=0))
        self.seD = d["eD"] / LN
    def tilts(self, S):
        i, e = self.d["inc"], self.d["ei"]; t = i + e * self.rng.standard_normal((S, len(i)))
        for _ in range(60):
            bad = (t < 10) | (t > 90)
            if not bad.any(): break
            t = np.where(bad, i + e * self.rng.standard_normal(t.shape), t)
        return np.clip(t, 10, 90)
    def errors(self, ms, mg, L):
        """squared error of the miss, in dex, by each disc's listed errors (speed error against the law's speed, so that a slow disc is not weighed by its own miss)"""
        st, gs, r = self.st * 10 ** (ms - self.ms), self.gs * 10 ** (mg - self.mg), self.d["r_last"]
        ds = (law(st * 10 ** .02 + gs, r, self.a0) - law(st + gs, r, self.a0)) / .02; dg = (law(st + gs * 10 ** .02, r, self.a0) - law(st + gs, r, self.a0)) / .02
        return self.stilt ** 2 + (.5 * self.seD) ** 2 + (ds * self.d["e_ms"]) ** 2 + (dg * E_GAS) ** 2 + (self.eV / 10 ** L / LN) ** 2
    def fit(self, V, ms, mg, D=0.):
        r = self.d["r_last"]; L = law(self.st * 10 ** (ms - self.ms) + self.gs * 10 ** (mg - self.mg), r, self.a0) + self.sh + .5 * D
        M = np.log10(10 ** ms + 10 ** mg) + 2 * D
        return line(np.log10(V) - L, M, mg - ms, self.grp, self.errors(ms, mg, L), self.equal)
    def sky(self, S, slope, own):
        """what would be seen: true disc as listed, then every listed error on it"""
        n = lambda: self.rng.standard_normal((S, len(self.ms))); x = self.mg - self.ms
        lv = self.L0 + slope * (x - x.mean()) + own * n(); t = self.tilts(S)
        V = np.maximum(10 ** lv + self.eV * n(), 5.) * np.sin(np.radians(t)) / np.sin(np.radians(self.d["inc"]))
        return V, self.ms + self.d["e_ms"] * n(), self.mg + E_GAS * n(), self.seD * n()
    def read(self, S=1000):
        self.b, sc, self.res, _ = [q[0] for q in self.fit(self.V[None], self.ms[None], self.mg[None])]
        grid = np.array([0, .02, .04, .06, .08, .11, .15, .2]); s = [np.median(self.fit(*self.sky(200, 0., g))[1]) for g in grid]
        self.own = float(np.interp(sc, np.maximum.accumulate(s), grid)); out = {}
        for k, sl in (("law", 0.), ("lag", LAG)):
            q = self.fit(*self.sky(S, sl, self.own))[0]; out[k] = (q.mean(), WIDER * q.std())
        zl, zg = (self.b - out["law"][0]) / out["law"][1], (self.b - out["lag"][0]) / out["lag"][1]
        e = out["law"][1]
        return dict(n=len(self.ms), slope=float(self.b), error=float(e), slope_corrected=float(self.b - out["law"][0]), law_reads=[float(v) for v in out["law"]], lag_reads=[float(v) for v in out["lag"]],
                    from_law=float(zl), from_lag=float(zg), word=word(zl, zg), scatter=float(sc), own_scatter=self.own)

def word(zl, zg):
    if zl <= -2 and abs(zg) < 2: return "LAG SHOWS"
    if zg >= 2 and abs(zl) < 2: return "LAG ABSENT"
    if abs(zl) < 2 and abs(zg) < 2: return "CANNOT TELL"
    return "NEITHER"

def cut(d, V, eV, k): return {a: b[k] for a, b in d.items()}, V[k], eV[k]

def ways(d):
    n = np.ones(len(d["m"]), bool); q = d["image_ba"]; q2 = np.clip((q ** 2 - .04) / .96, 0, 1); it = np.degrees(np.arccos(np.sqrt(np.where(np.isfinite(q), q2, .5))))
    for g in np.unique(d["grp"]): yield "without " + GROUPS[g], d["grp"] != g, {}
    yield "tilt from 40", d["inc"] >= 40, {}
    yield "last ring from 3 disc lengths", d["r_last"] >= 3 * d["Rd"], {}
    yield "last ring from 3 beams", d["r_last"] >= 3 * d["beam"], {}
    yield "image and gas tilt within 15", ~np.isfinite(q) | (abs(it - d["inc"]) <= 15), {}
    yield "one level for all", n, dict(one=True)
    yield "every disc the same", n, dict(equal=True)
    yield "simple form", n, dict(simple=True)
    yield "stars 0.15 lighter", n, dict(stars=-.15)
    yield "stars 0.15 heavier", n, dict(stars=.15)

def seed(*a): return zlib.crc32("|".join(map(str, a)).encode())
def show(k, o, base=None): return "  %-32s %3d  slope %+.4f (law reads %+.4f, lag %+.4f) +- %.4f  from law %+.2f  from lag %+.2f  own scatter %.3f  %s%s" % (k, o["n"], o["slope"], o["law_reads"][0], o["lag_reads"][0], o["error"], o["from_law"], o["from_lag"], o["own_scatter"], o["word"], "  <- CHANGES" if base and o["word"] != base else "")

def check():
    r = np.array([.5, 2., 6., 15.]); s = lambda q: 1e9 / (2 * np.pi * 4) * np.exp(-q / 2.)
    print("thin disc solver against the exponential disc's closed form, ratio less one:", np.round([thin_disc(s, x, 60.) / freeman(1e9, 2., x) - 1 for x in r], 4))
    print("G %.5e kpc (km/s)^2 per sun; a0 %s (km/s)^2 per kpc; far point: v^4/(G M a0) - 1 = %.4f" % (G, {k: round(v, 1) for k, v in A0.items()}, 10 ** (4 * law(np.array([G * 1e9 / 3e3]), 3e3, A0["alt"])[0]) / (G * 1e9 * A0["alt"]) - 1))
    f, far = hi_profile(1e9); x = np.linspace(0, far, 6001); print("hydrogen profile of 1e9 suns holds %.4f of it, centre %.1f suns per pc^2" % (trap(2 * np.pi * x * f(x), x) / 1e9, f(0.) / 1e6))
    for w in ("Q1", "Q2", "J"):
        d = table(w); n = len(d["m"]); print(w, "discs", n, {GROUPS[g]: int((d["grp"] == g).sum()) for g in np.unique(d["grp"])})
        for foot in A0:
            R = Reading(d, None, np.full(n, 4.), foot, seed=seed(w, foot, "check")); own = .05; ref = {}
            for sl in (0., LAG, -.10, .05):
                b = R.fit(*R.sky(500, sl, own))[0]; ref[sl] = b; print("   %-9s planted %+.3f reads %+.4f +- %.4f (scatter of one sky)" % (foot, sl, b.mean(), b.std()))
            V, ms, mg, D = R.sky(500, LAG, own)
            # shuffled: the seen gas share of a disc is given to another of its group; mass and miss stay
            L = law(R.st * 10 ** (ms - R.ms) + R.gs * 10 ** (mg - R.mg), d["r_last"], R.a0) + R.sh + .5 * D; x = mg - ms; M = np.log10(10 ** ms + 10 ** mg) + 2 * D; xs = x.copy()
            for g in np.unique(d["grp"]):
                k = np.where(d["grp"] == g)[0]
                for j in range(len(x)): xs[j, k] = x[j, R.rng.permutation(k)]
            b = line(np.log10(V) - L, M, xs, d["grp"], R.errors(ms, mg, L))[0]; print("   %-9s lag planted, gas shares shuffled inside each group: reads %+.4f +- %.4f" % (foot, b.mean(), b.std()))
            e = {k: (ref[k].mean(), WIDER * ref[k].std()) for k in (0., LAG)}
            for k in (0., LAG):
                z = [word((q - e[0.][0]) / e[0.][1], (q - e[LAG][0]) / e[LAG][1]) for q in ref[k]]; print("   %-9s words if %s true:" % (foot, "law" if k == 0 else "lag"), {q: round(z.count(q) / len(z), 2) for q in ("LAG SHOWS", "LAG ABSENT", "CANNOT TELL", "NEITHER")})

def compare():
    for tag, sc in (("gas profile brought to the listed mass", True), ("gas profile as measured, times 1.33", False)):
        O = fresh(sc); R = list(csv.DictReader(open(os.path.join(LANE, "smd1_discs.csv")))); print(tag)
        for s in ("W", "SLKTA"):
            k = [j for j, x in enumerate(R) if x["set"] in s]; a = np.array([np.log10(O[j]["st"] / float(R[j]["v2_stars"])) for j in k]); b = np.array([np.log10(max(O[j]["gs"], 1e-3) / float(R[j]["v2_gas"])) for j in k])
            for n, q in (("stars", a), ("gas", b)): print("  %-6s %-5s mine over the table's: median %+.4f dex, robust scatter %.4f, extremes %+.3f %+.3f" % (s, n, np.median(q), 1.4826 * np.median(abs(q - np.median(q))), q.min(), q.max()), "| far off:", [R[j]["name"] for j, v in zip(k, q) if abs(v - np.median(q)) > .15][:12])
            if s == "W": print("         gas in the profile less listed gas, dex: median %.3f, 10 to 90 per cent %.3f to %.3f" % ((np.median([O[j]["short"] for j in k]),) + tuple(np.percentile([O[j]["short"] for j in k], [10, 90]))))

def read(which, foot, budget=65.):
    """resumable: does what is not yet in smd1b.json, for about a minute, and says when all is there"""
    t0 = time.time(); key = "%s_%s" % (which, foot); d = table(which); V, eV = speeds(d); have = got().get(key, {}); W, more = have.get("ways", {}), have.get("shown_only", {})
    if "word" not in have: have.update(Reading(d, V, eV, foot, seed=seed(which, foot)).read(1500))
    for k, keep, kw in ways(d):
        if k not in W and time.time() - t0 < budget: W[k] = Reading(*cut(d, V, eV, keep), foot, seed=seed(which, foot, k), **kw).read(500)
    for k, keep in (("below 1e9 (not counted)", d["m"] < 9), ("above 1e9 (not counted)", d["m"] >= 9)):
        if k not in more and which != "J" and time.time() - t0 < budget: more[k] = Reading(*cut(d, V, eV, keep), foot, seed=seed(which, foot, k)).read(500)
    ch = [k for k in W if W[k]["word"] != have["word"]]; have.update(ways=W, shown_only=more, changed_by=ch, fragile=bool(ch)); put(key, have)
    left = sum(k not in W for k, _, _ in ways(d)) + (0 if which == "J" else 2 - len(more)); print(key, "done" if not left else "%d lines left" % left, "%.0f s" % (time.time() - t0))

def report():
    o = got()
    for key in ("Q1_canonical", "Q1_alt", "Q2_canonical", "Q2_alt", "J_canonical", "J_alt"):
        if key not in o: continue
        h = o[key]; print(key); print(show("ALL COUNTED DISCS", h))
        for k, w in {**h["ways"], **h["shown_only"]}.items(): print(show(k, w, h["word"] if k in h["ways"] else None))
        print("  WORD: %s%s; ways that change it: %s" % (h["word"], ", FRAGILE" if h["fragile"] else ", not fragile", ", ".join(h["changed_by"]) or "none"))

def extra(which):
    """after the fact, not counted: three ways a lag could be made or hidden by the data"""
    d = table(which); V, eV = speeds(d); W = d["grp"] == 0
    push = np.sqrt(V ** 2 + 3 * 8. ** 2 * (d["grp"] <= 1))                    # gas motions of 8 km/s hold up part of the disc; W and S are listed without that
    d2 = table(which, scaled=False); d2["e_ms"] = np.where(d2["grp"] == 3, .25, d2["e_ms"])
    q2 = np.clip((d["image_ba"] ** 2 - .04) / .96, 0, 1); it = np.clip(np.degrees(np.arccos(np.sqrt(np.where(W, q2, .5)))), 30, 85); d3 = dict(d, inc=np.where(W, it, d["inc"]), ei=np.where(W, 7., d["ei"]))
    V3 = np.where(W, V * np.sin(np.radians(d["inc"])) / np.sin(np.radians(it)), V)
    for foot in A0:
        for k, (dd, vv) in (("X1 pressure support, W and S", (d, push)), ("X2 gas as measured, A star errors", (d2, V)), ("X3 WALLABY tilts from pictures", (d3, V3))):
            o = Reading(dd, vv, eV, foot, seed=seed(which, foot, k)).read(400); put("after_the_fact_%s_%s_%s" % (which, foot, k[:2]), o); print(which, foot, show(k, o), flush=True)

def doubt(foot):
    """after the fact: how firm Q1's error and word are. Other random numbers; and the real misses with the gas shares shuffled inside each group"""
    d = table("Q1"); V, eV = speeds(d); z = [Reading(d, V, eV, foot, seed=seed("doubt", foot, j)).read(1000) for j in range(6)]
    print("Q1 %s, six other sets of random numbers: from lag %s, words %s" % (foot, " ".join("%+.2f" % q["from_lag"] for q in z), {w: [q["word"] for q in z].count(w) for w in {q["word"] for q in z}}))
    R = Reading(d, V, eV, foot, seed=seed("doubt", foot)); x = R.mg - R.ms; n = 1000; b = z[0]["slope"]; xs = np.repeat(x[None], n, 0)
    for g in np.unique(d["grp"]):
        k = np.where(d["grp"] == g)[0]
        for j in range(n): xs[j, k] = x[R.rng.permutation(k)]
    up = lambda q: np.repeat(q[None], n, 0); q = line(up(np.log10(V) - R.L0), up(d["m"]), xs, d["grp"], np.repeat(R.errors(R.ms[None], R.mg[None], R.L0[None]), n, 0))[0]
    print("Q1 %s, real misses with shuffled gas shares: %+.4f +- %.4f; %.1f in 100 fall as low as the real slope" % (foot, q.mean(), q.std(), 100 * np.mean(q <= b)))

def got():
    p = os.path.join(HERE, "smd1b.json"); return json.load(open(p)) if os.path.exists(p) else {}

def put(k, v):
    o = got(); o[k] = v; json.dump(o, open(os.path.join(HERE, "smd1b.json"), "w"), indent=1)

if __name__ == "__main__":
    a = sys.argv[1]
    if a == "check": check()
    elif a == "v2": compare()
    elif a == "read": read(*sys.argv[2:4])
    elif a == "report": report()
    elif a == "extra": extra(sys.argv[2])
    elif a == "doubt": doubt(sys.argv[2])
