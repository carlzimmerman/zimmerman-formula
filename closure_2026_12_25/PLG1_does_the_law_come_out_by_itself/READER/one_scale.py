"""PLG1, a reader's own check, after the reading, no vote: which a0 do three samples of discs ask for, and which would halos weighed by light give them, once at the distances of the catalogues and once with every distance that rests on a Hubble constant moved to 67.4?
    nice -n 5 python3 -B -W ignore one_scale.py            tables 1 to 10, writes one_scale.out
    nice -n 5 python3 -B -W ignore one_scale.py more       tables 11 and 12, puts them behind the others in one_scale.out
Own code. Nothing is imported from plg1*.py or b_plg1*.py; they were read for definitions only.
a0 of a sample: the one that makes zero the median over discs of (mean over the disc's points of measured less forecast log pull); law g^2/(a0+g) = g_N. The wide samples: radio and DESI discs half each.
Halos of light: log M200 = A + B (log star mass on DESI's scale - 10.4), A and B as stored by the lane; ordinary halo, 200 times 136 Msun per cubic kpc, concentration of Dutton and Maccio 2014; bare and squeezed (Cautun et al. 2020, eq. 11) averaged in log pull.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "cold" means cold dark energy, never a particle."""
import os, sys, math, csv, json
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np, pandas as pd
from scipy.special import i0e, i1e, k0e, k1e
from scipy.stats import spearmanr
np.seterr(all="ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE); TOP = os.path.dirname(os.path.dirname(LANE)); EXT = os.path.join(TOP, "_external_data"); SPARC = os.path.join(TOP, "real_research", "data")
G = 4.30091e-6                              # kpc (km/s)^2 per Msun
UNIT = 1e6 / 3.0856775814913673e19          # one (km/s)^2 per kpc, in m/s^2
A0, A1 = 9.3603e-11, 1.1312e-10                # the law's own a0: canonical, alt
H_OLD = dict(sparc=73., apertif=75., wallaby=70., wide=70.); DRAWS = 200; OUT = []
def say(s=""): print(s, flush=True); OUT.append(s)

# ------------------------------------------------------------------ physics
def law(gn, la): return np.log10((gn + np.sqrt(gn * gn + 4 * 10 ** la / UNIT * gn)) / 2)          # log pull, both in (km/s)^2 per kpc
def disc_v2(r, m, h): y = r / (2 * h); return 2 * G * m / h * y * y * (i0e(y) * k0e(y) - i1e(y) * k1e(y))       # thin exponential disc
def halo_v2(lm, r, h=.7, rho=136.):
    m = 10 ** lm; c = 10 ** (.905 - .101 * (lm - 12 + math.log10(h))); rv = (3 * m / (800 * math.pi * rho)) ** (1 / 3); mu = lambda x: np.log1p(x) - x / (1 + x)
    return G * m * mu(c * r / rv) / mu(c) / r
def carried(x70, H, h):
    """halo of a disc whose star mass, on the wide samples' own scale (Hubble constant 70), is x70, in a world with Hubble constant H: the light was read with 70 too, so halo mass and radius go with 70/H and the mean density with H^2"""
    return h["A"] + h["B"] * (x70 - 10.4) + math.log10(70. / H), dict(h=H / 100, rho=136. * (H / 70.) ** 2)
def cold_pull(lm, r, own, **k):
    """log pull of the disc's own matter and its halo: middle, in log, of a bare and a squeezed halo"""
    v = halo_v2(lm, r, **k); s = v * (.45 + .38 * (5.41 * own / v + 1.16) ** .53); return (np.log10((own + v) / r) + np.log10((own + s) / r)) / 2

# ------------------------------------------------------------------ the three samples: r (kpc), own (speed^2 of the ordinary matter), V, disc number, own log star mass, part
def sparc():
    T, o = {}, []
    for line in open(os.path.join(SPARC, "SPARC_Lelli2016c.mrt")):
        t = line.split()
        if len(t) == 19 and t[0] not in T:
            try: T[t[0]] = dict(f=int(t[4]), inc=float(t[5]), L=float(t[7]) * 1e9, Q=int(t[17]), h=float(t[9]) / 1.678, hi=math.log10(float(t[13]) * 1e9))
            except ValueError: pass
    for n in sorted(T):
        g = T[n]; f = os.path.join(SPARC, "sparc_data", n + "_rotmod.dat"); own = math.log10(.5 * g["L"])
        if g["Q"] > 2 or g["inc"] < 30 or not 9.6 <= own - .284 <= 11.2 or not os.path.exists(f): continue
        d = np.loadtxt(f, ndmin=2); sq = lambda x: x * np.abs(x); b = sq(d[:, 3]) + .5 * sq(d[:, 4]) + .7 * sq(d[:, 5]); k = (d[:, 0] > 0) & (d[:, 1] > 0) & (d[:, 2] < .1 * d[:, 1]) & (b > 0)
        if k.any(): o.append(dict(r=d[k, 0], own=b[k], V=d[k, 1], x=own, h=g["h"], hi=g["hi"], part="flow" if g["f"] == 1 else "other", H="sparc" if g["f"] == 1 else None))
    return o
def others(cut=40., turn=False):
    z = np.load(os.path.join(EXT, "eqp1_rings.npz")); T = {int(q["index"]): q for q in csv.DictReader(open(os.path.join(LANE, "plg1_after_tilts.csv")))}; o = []
    for j in np.flatnonzero(z["kind"] == 1):
        k = (z["id"] == j) & (z["V"] > 0) & (z["st"] + z["gs"] > 1)
        if k.sum() < 3 or not 9.884 <= z["ms"][j] <= 11.484: continue
        t = T[int(j)]; s = t["survey"].lower()
        if cut is not None and float(t["tilt_image"]) < cut: continue
        w = math.sin(math.radians(float(t["tilt_used"]))) / math.sin(math.radians(max(25., float(t["tilt_image"])))) if turn else 1.
        o.append(dict(r=z["r"][k], own=(z["st"] + z["gs"])[k], V=z["V"][k] * w, x=float(z["ms"][j]), used=float(t["tilt_used"]), image=float(t["tilt_image"]), h=float(z["Rd"][j]), hi=float(z["mg"][j]) - math.log10(1.33), part=s, H=s))
    return o
def wide():
    S = pd.read_pickle(os.path.join(EXT, "lsp1", "spinners.pkl")); rad = (S.kind == "radio").values; hi = S.lmhi.fillna(9.).values
    r = np.where(rad, .55 * 10 ** (.506 * hi - 3.293), S.rk.fillna(5.).values); return dict(rad=rad, r=r, hi=hi, ms=S.lms.values, md=S.lmd.values, h=S.h.fillna(3.).values, mg=S.lmg.fillna(9.).values, lv=np.where(rad, S.lv, S.lvo))
def wide_own(W, dm=0.):
    m = 10 ** (W["ms"] + dm); return np.where(W["rad"], G * (1.12 * m + 1.28 * 1.33 * 10 ** W["hi"]) / W["r"], disc_v2(W["r"], m, W["h"]) + disc_v2(W["r"], 10 ** W["mg"], 2 * W["h"]))
WD = wide(); SP = sparc(); OT = others(); k = WD["ms"] > 9.3
MAP = np.mean([np.polyfit(WD["ms"][k & q] - 10.4, WD["md"][k & q], 1) for q in (WD["rad"], ~WD["rad"])], 0); desi = lambda x: np.polyval(MAP, x - 10.4)
LIGHT = {n: json.load(open(os.path.join(LANE, f)))["main"]["halo"] for n, f in (("three times the light", "plg1_real_both.json"), ("as frozen", "plg1_real.json"))}

# ------------------------------------------------------------------ reading a0
GRID = np.arange(-12.5, -8.5, .01)
class Curves:
    """discs with several points: one number per disc and a0"""
    def __init__(s, D, H=None, move=False):
        n = [len(q["r"]) for q in D]; s.i = np.repeat(np.arange(len(D)), n); s.n = np.array(n); f = np.array([1. if H is None or q["H"] is None else H_OLD[q["H"]] / H for q in D]); s.f = f
        r = np.concatenate([q["r"] for q in D]) * f[s.i]; own = np.concatenate([q["own"] for q in D]) * f[s.i]; V = np.concatenate([q["V"] for q in D]); s.r, s.own = r, own; s.x = np.array([q["x"] for q in D]) + 2 * np.log10(f); mean = lambda a: np.bincount(s.i, a) / s.n; s.mean = mean; s.win = {}
        s.law = np.stack([mean(law(own / r, a)) for a in GRID], 1); s.y = {"measured": mean(2 * np.log10(V) - np.log10(r))}
        for name, h in LIGHT.items():
            lm, k = carried(desi(s.x - 2 * math.log10(70. / H)), H, h) if move else (h["A"] + h["B"] * (desi(s.x) - 10.4), {}); s.y[name] = mean(cold_pull(lm[s.i], r, own, **k))
    def a0(s, key, idx=None):
        if idx is None: return float(np.interp(0., -np.median(s.y[key][:, None] - s.law, 0), GRID))
        if key not in s.win: c = int(np.argmin(np.abs(GRID - s.a0(key)))); w = slice(max(0, c - 66), c + 67, 3); s.win[key] = GRID[w], s.y[key][:, None] - s.law[:, w]          # redraws: 0.03 dex apart, 0.66 dex to either side
        g, t = s.win[key]; return float(np.interp(0., -np.median(t[idx], 0), g))
last = lambda D: [dict(q, **{k: q[k][[int(np.argmax(q["r"]))]] for k in ("r", "own", "V")}) for q in D]      # the last point of each curve alone
class Wide:
    """one ring per disc; median of the radio and median of the DESI discs count half each"""
    def __init__(s, H=None, dv=0., dm=0., move=False):
        f = 1. if H is None else H_OLD["wide"] / H; W = WD; own = wide_own(W, dm) * f; r = W["r"] * f; md = W["md"] + dm + 2 * math.log10(f); s.gn = own / r; s.K = [np.flatnonzero(W["rad"]), np.flatnonzero(~W["rad"])]; s.y = {"measured": 2 * (W["lv"] + dv) - np.log10(r)}
        for name, h in LIGHT.items():
            lm, k = carried(md - 2 * math.log10(f), H, h) if move else (h["A"] + h["B"] * (md - 10.4), {}); s.y[name] = cold_pull(lm, r, own, **k)
        s.at = {q: s.solve(q) for q in s.y}; s.tab = {}
    def solve(s, key):
        lo, hi = -13., -8.
        for _ in range(40):
            m = (lo + hi) / 2; lo, hi = (m, hi) if sum(np.median(s.y[key][j] - law(s.gn[j], m)) for j in s.K) > 0 else (lo, m)
        return (lo + hi) / 2
    def a0(s, key, idx=None):
        if idx is None: return s.at[key]
        g = s.at[key] + np.arange(-.12, .121, .03)
        if key not in s.tab: s.tab[key] = s.y[key][:, None] - law(s.gn[:, None], g[None])
        return float(np.interp(0., -sum(np.median(s.tab[key][j], 0) for j in idx), g))

def alike(D, half, H, rng, near=60, far=.4, inside=False, heavier=0.):
    """like for like: every disc of D read at ONE ring, placed as in the wide samples, against its `near` nearest discs there in star mass and in gas mass (radio half: ring at 1.1 HI radii from the gas mass) or in star mass and scale length (DESI half: ring at 1.94 scale lengths, the middle DESI disc). far = how unlike a look-alike may be, dex; inside = only rings inside the measured curve; heavier = dex put on the star masses of D for the choice of look-alikes and for the halo. Returns discs used, and per key: a0 of D, a0 of the look-alikes, step, error (discs drawn again together with their look-alikes)"""
    fw = 1. if H is None else H_OLD["wide"] / H; own = wide_own(WD) * fw; rw = WD["r"] * fw; J = np.flatnonzero(WD["rad"] if half == "radio" else ~WD["rad"]); lw = 2 * np.log10(fw); P2 = np.stack([WD["ms"][J] + lw, WD["hi"][J] + lw if half == "radio" else np.log10(WD["h"][J] * fw)], 1); E = []; N = []
    for q in D:
        f = 1. if H is None or q["H"] is None else H_OLD[q["H"]] / H; ring = (.55 * 10 ** (.506 * q["hi"] - 3.293) if half == "radio" else 1.94 * q["h"]) * f; r = q["r"] * f; o = np.argsort(r); r = r[o]
        if not r[0] * (1. if inside else .8) <= ring <= r[-1] * (1. if inside else 1.25): continue
        t = np.array([q["x"] + 2 * math.log10(f) + heavier, q["hi"] + 2 * math.log10(f) if half == "radio" else math.log10(q["h"] * f)]); d = np.hypot(*(P2 - t).T); j = np.argsort(d)[:near]
        if d[j].max() > far: continue
        ring = min(max(ring, r[0]), r[-1]); E.append((ring, np.interp(ring, r, q["own"][o] * f), np.interp(ring, r, q["V"][o]), t[0])); N.append(J[j])
    r, b, V, x = np.array(E).T; N = np.array(N); g = np.arange(-11.6, -8.79, .02); o = {}; idx = [rng.integers(0, len(r), len(r)) for _ in range(DRAWS)]
    for key in ["measured"] + list(LIGHT):
        h = LIGHT.get(key); y = 2 * np.log10(V) - np.log10(r) if h is None else cold_pull(h["A"] + h["B"] * (desi(x) - 10.4), r, b); yn = 2 * WD["lv"][N] - np.log10(rw[N]) if h is None else cold_pull(h["A"] + h["B"] * (WD["md"][N] + lw - 10.4), rw[N], own[N])
        full = lambda i, g: (np.interp(0, -np.median(y[i, None] - law((b / r)[i, None], g[None]), 0), g), np.interp(0, -np.median((yn[i][..., None] - law((own / rw)[N[i]][..., None], g[None, None])).reshape(-1, len(g)), 0), g)); u, v = full(np.arange(len(r)), g)
        gu, gv = u + np.arange(-.6, .61, .06), v + np.arange(-.12, .121, .04); a, c = y[:, None] - law((b / r)[:, None], gu[None]), yn[..., None] - law((own / rw)[N][..., None], gv[None, None]); e = np.array([(np.interp(0, -np.median(a[i], 0), gu), np.interp(0, -np.median(c[i].reshape(-1, len(gv)), 0), gv)) for i in idx]); o[key] = u, v, u - v, (e[:, 0] - e[:, 1]).std(ddof=1)
    return len(r), o

# ------------------------------------------------------------------ known answers
def checks():
    y = np.array([2.2]); a = disc_v2(y, 1., 1.)[0] / G; assert abs(a - .387) < .001; lm = 12.; rv = (3e12 / (800 * math.pi * 136)) ** (1 / 3); assert abs(halo_v2(lm, rv) / (G * 1e12 / rv) - 1) < 1e-9
    c = Curves(SP, 67.4); c.y["planted"] = c.mean(law(c.own / c.r, math.log10(1.2e-10))); w = Wide(67.4); w.y["planted"] = law(w.gn, math.log10(1.2e-10)); p, q = 10 ** c.a0("planted"), 10 ** w.solve("planted"); ok = max(abs(math.log10(p / 1.2e-10)), abs(math.log10(q / 1.2e-10))) < .002
    say(f"{'PASS' if ok else 'FAIL'} planted: speeds made by the law with 1.200e-10 are read as {p / 1e-10:.3f}e-10 (SPARC) and {q / 1e-10:.3f}e-10 (wide); disc and halo formulas return their textbook values"); assert ok

# ------------------------------------------------------------------ more: other choices for table 8, and the climb with mass inside each sample
def more():
    rng = np.random.default_rng(2026); KEY = ["measured"] + list(LIGHT); f = os.path.join(HERE, "one_scale.out"); old = open(f).read().split("\nTABLE 11")[0].rstrip("\n"); say("TABLE 11  part A of table 8 with other choices: the discs less their look-alikes among the radio discs, dex in a0 (measured; halos, three times)")
    for n, D in (("SPARC", SP), ("others", OT)):
        for t, k in (("as in table 8", {}), ("15 look-alikes", dict(near=15)), ("200 look-alikes", dict(near=200, far=.5)), ("30, none more than 0.15 dex away", dict(near=30, far=.15)), ("only rings inside the measured curve", dict(inside=True)), ("stars of these discs 0.1 dex heavier", dict(heavier=.1)), ("stars of these discs 0.1 dex lighter", dict(heavier=-.1))): m, o = alike(D, "radio", 67.4, rng, **k); say(f"   {n:8s} {t:40s} {m:2d} discs: {o['measured'][2]:+.3f} +- {o['measured'][3]:.3f}; {o['three times the light'][2]:+.3f}")
    say(); say("TABLE 12  climb of log a0 per factor ten in ordinary mass, last point of each curve, on 67.4; middle disc of three groups by mass (four for both together)"); R = {}
    mass = lambda D: np.array([math.log10(10 ** q["x"] + 1.33 * 10 ** q["hi"]) for q in D]) + 2 * np.array([0. if q["H"] is None else math.log10(H_OLD[q["H"]] / 67.4) for q in D])
    def climb(c, x, key, i, m): g = np.digitize(x[i], np.quantile(x[i], np.arange(1, m) / m)); return np.polyfit([np.median(x[i[g == j]]) for j in range(m)], [c.a0(key, i[g == j]) for j in range(m)], 1)[0]
    for n, D, m in (("SPARC", SP, 3), ("others", OT, 3), ("both together", SP + OT, 4)):
        c = Curves(last(D), 67.4); x = mass(D); a = np.arange(len(D)); v = {q: climb(c, x, q, a, m) for q in KEY}; b = np.array([[climb(c, x, q, i, m) for q in KEY[:2]] for i in (rng.integers(0, len(D), len(D)) for _ in range(DRAWS))]); R[n] = v["measured"], b[:, 0].std(ddof=1), v[KEY[1]] - v["measured"], (b[:, 1] - b[:, 0]).std(ddof=1); say(f"   {n:14s} {len(D):3d} discs: measured {v['measured']:+.2f} +- {R[n][1]:.2f}; halos, three times {v[KEY[1]]:+.2f}, as frozen {v[KEY[2]]:+.2f}; three times less measured {R[n][2]:+.2f} +- {R[n][3]:.2f}")
    w = lambda j: (sum(R[n][j] / R[n][j + 1] ** 2 for n in ("SPARC", "others")) / sum(1 / R[n][j + 1] ** 2 for n in ("SPARC", "others")), sum(1 / R[n][j + 1] ** 2 for n in ("SPARC", "others")) ** -.5); say(f"   inside the two samples, taken together (each keeps its own level): measured {w(0)[0]:+.2f} +- {w(0)[1]:.2f}; halos, three times, less measured {w(2)[0]:+.2f} +- {w(2)[1]:.2f}")
    say(); say("Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."); open(f, "w").write(old + "\n\n" + "\n".join(OUT) + "\n")

# ------------------------------------------------------------------ the run
def main():
    rng = np.random.default_rng(20261225); checks(); L = np.log10; KEY = ["measured"] + list(LIGHT); lab = {"cat": "at the catalogues' distances", "one": "all on a Hubble constant of 67.4"}; e10 = lambda a: 10 ** a / 1e-10
    say(f"samples: SPARC {len(SP)} galaxies, {sum(len(q['r']) for q in SP)} points, {sum(q['part'] == 'flow' for q in SP)} of them with a Hubble-flow distance; other measured discs {len(OT)} ({sum(q['part'] == 'apertif' for q in OT)} Apertif, {sum(q['part'] == 'wallaby' for q in OT)} WALLABY); wide {len(WD['r'])} ({WD['rad'].sum()} radio, {(~WD['rad']).sum()} DESI)")
    say(f"star mass on DESI's scale = {MAP[1]:.3f} + {MAP[0]:.3f} (own log star mass - 10.4)"); say()
    B = {}; A = {}                                   # A: value, B: redraws
    ix = {"SPARC": [rng.integers(0, len(SP), len(SP)) for _ in range(DRAWS)], "others": [rng.integers(0, len(OT), len(OT)) for _ in range(DRAWS)]}; R_, D_ = np.flatnonzero(WD["rad"]), np.flatnonzero(~WD["rad"]); ix["wide"] = [(rng.choice(R_, len(R_)), rng.choice(D_, len(D_))) for _ in range(DRAWS)]
    for w, H in (("cat", None), ("one", 67.4)):
        for n, c in (("SPARC", Curves(SP, H)), ("others", Curves(OT, H)), ("wide", Wide(H))):
            for q in KEY: A[w, n, q] = c.a0(q); B[w, n, q] = np.array([c.a0(q, i) for i in ix[n]])
    sd = lambda w, n, q: B[w, n, q].std(ddof=1)
    say("TABLE 1  a0 in 1e-10 m/s^2 (in brackets: error in dex, from 200 redraws of the discs)")
    say(f"{'':38s}" + "".join(f"{q:>26s}" for q in KEY))
    for w in lab:
        say(lab[w])
        for n in ("SPARC", "others", "wide"): say(f"   {n:35s}" + "".join(f"{e10(A[w, n, q]):17.3f} ({sd(w, n, q):.3f})" for q in KEY))
    say(); say("TABLE 2  halos less measured, dex (the same discs drawn for both)")
    for w in lab:
        for n in ("SPARC", "others", "wide"): say(f"   {lab[w]:34s} {n:8s}" + "".join(f"  {q}: {A[w, n, q] - A[w, n, 'measured']:+.3f} +- {(B[w, n, q] - B[w, n, 'measured']).std(ddof=1):.3f}" for q in LIGHT))
    say(); say("TABLE 3  steps in log a0, dex (redraw errors only)")
    for w in lab:
        for a, b in (("SPARC", "wide"), ("others", "wide"), ("SPARC", "others")):
            t = f"   {lab[w]:34s} {a:6s} to {b:6s}"
            for q in KEY: t += f"  {q}: {A[w, a, q] - A[w, b, q]:+.3f} +- {(B[w, a, q] - B[w, b, q]).std(ddof=1):.3f}"
            say(t)
    # ---- shared errors of the wide samples
    say(); say("TABLE 4  wide samples on 67.4 with a shared error: a0 moves by (dex)"); ref = Wide(67.4); sh = {}
    for t, k in (("speeds +0.02 dex", dict(dv=.02)), ("speeds -0.02 dex", dict(dv=-.02)), ("star masses +0.1 dex", dict(dm=.1)), ("star masses -0.1 dex", dict(dm=-.1))):
        c = Wide(67.4, **k); sh[t] = {q: c.a0(q) - ref.a0(q) for q in KEY}; say(f"   {t:22s}" + "".join(f"  {q}: {sh[t][q]:+.3f}" for q in KEY))
    SH = {}
    for h, j in (("radio", 0), ("DESI", 1)):
        v = {}
        for t, k in (("0", {}), ("speeds", dict(dv=.02)), ("star masses", dict(dm=.1))): c = Wide(67.4, **k); c.K = [c.K[j]]; v[t] = c.solve("measured")
        SH[h] = v["speeds"] - v["0"], v["star masses"] - v["0"]; say(f"   {h} half alone, measured: speeds +0.02 dex {SH[h][0]:+.3f}, star masses +0.1 dex {SH[h][1]:+.3f}")
    half = lambda a, q: (sh[f"{a[0]} +{a[1]} dex"][q] - sh[f"{a[0]} -{a[1]} dex"][q]) / 2; V_, M_ = ("speeds", "0.02"), ("star masses", "0.1"); dv, dm = {q: half(V_, q) for q in KEY}, {q: half(M_, q) for q in KEY}
    say(); say("TABLE 5  how many errors is a step worth, on 67.4 and at the catalogues' distances? shared errors of the wide samples only")
    for w in ("one", "cat"):
        for a in ("SPARC", "others"):
            s = A[w, a, "measured"] - A[w, "wide", "measured"]; e = (B[w, a, "measured"] - B[w, "wide", "measured"]).std(ddof=1); t = math.sqrt(e * e + dv["measured"] ** 2 + dm["measured"] ** 2); say(f"   {lab[w]:34s} {a:6s} to wide: {s:+.3f} dex; redraws alone {e:.3f} = {s / e:.1f} errors; with the shared errors {t:.3f} = {s / t:.1f} errors")
    # ---- one free number each: halos with one offset for all, the law with one a0 for all
    say(); say("TABLE 6  one free number each, three samples: halos of light with one common offset, the law with one common a0; chi-square on 2 (redraws and the wide samples' shared errors)")
    N = ("SPARC", "others", "wide"); fit = {}
    for w in lab:
        for q in KEY:
            y = np.array([A[w, n, "measured"] - (A[w, n, q] if q != "measured" else 0) for n in N]); C = np.diag([(B[w, n, "measured"] - (B[w, n, q] if q != "measured" else 0)).var(ddof=1) for n in N]); C[2, 2] += (dv["measured"] - (dv[q] if q != "measured" else 0)) ** 2 + (dm["measured"] - (dm[q] if q != "measured" else 0)) ** 2
            I = np.linalg.inv(C); m = (I @ y).sum() / I.sum(); x2 = float((y - m) @ I @ (y - m)); fit[w, q] = x2, math.exp(-x2 / 2), m, 1 / math.sqrt(I.sum()); say(f"   {lab[w]:34s} {'the law, one a0' if q == 'measured' else 'halos, ' + q:32s} chi-square {x2:5.2f}, chance {math.exp(-x2 / 2):.3f}; common {'a0 %.3fe-10' % e10(m) if q == 'measured' else 'offset %+.3f' % -m} +- {1 / math.sqrt(I.sum()):.3f} dex")
    # ---- last points, surveys apart, halves of the wide samples apart
    say(); say("TABLE 7  on 67.4, parts of the samples: a0 in 1e-10 (error in dex), and halos less measured in dex"); P = {}
    def part(t, c, ix_): P[t] = {q: (c.a0(q), np.array([c.a0(q, i) for i in ix_])) for q in KEY}; say(f"   {t:44s}" + "".join(f"{e10(P[t][q][0]):9.3f} ({P[t][q][1].std(ddof=1):.3f})" for q in KEY) + "".join(f"   {P[t][q][0] - P[t]['measured'][0]:+.3f} +- {(P[t][q][1] - P[t]['measured'][1]).std(ddof=1):.3f}" for q in LIGHT))
    dr = lambda n: [rng.integers(0, n, n) for _ in range(DRAWS)]; ap, wa = [q for q in OT if q["part"] == "apertif"], [q for q in OT if q["part"] == "wallaby"]
    say(f"   {'':44s}{'measured':>17s}{'three times':>17s}{'as frozen':>17s}   three times      as frozen")
    for t, D in (("SPARC, all points", SP), ("SPARC, last point of each curve", last(SP)), ("others, all points", OT), ("others, last point", last(OT)), ("Apertif, all points", ap), ("Apertif, last point", last(ap)), ("WALLABY, all points", wa), ("WALLABY, last point", last(wa))): part(t, Curves(D, 67.4), dr(len(D)))
    part("wide, all", ref, ix["wide"])
    for t, j in (("wide, radio discs (ring at 1.1 HI radii)", 0), ("wide, DESI discs (ring near 1.9 scale lengths)", 1)):
        c = Wide(67.4); c.K = [c.K[j]]; c.at = {q: c.solve(q) for q in c.y}; part(t, c, [(i[j],) for i in ix["wide"]])
    say("   steps, dex:")
    for a, b in (("SPARC, all points", "wide, all"), ("SPARC, last point of each curve", "wide, all"), ("others, all points", "wide, all"), ("others, last point", "wide, all"), ("WALLABY, all points", "Apertif, all points"), ("WALLABY, last point", "Apertif, last point"), ("wide, DESI discs (ring near 1.9 scale lengths)", "wide, radio discs (ring at 1.1 HI radii)")): say(f"      {a} less {b}: " + ";  ".join(f"{q} {P[a][q][0] - P[b][q][0]:+.3f} +- {(P[a][q][1] - P[b][q][1]).std(ddof=1):.3f}" for q in KEY))
    say(); say("TABLE 8  like for like, on 67.4. Each disc is read at one ring, placed as in that half of the wide samples, and set against its 60 nearest look-alikes there: same star mass and gas mass (radio), same star mass and scale length (DESI).")
    say("         The step from a sample to a half then has two parts: A = the discs less their look-alikes (halos of light must give about nothing, own matter and halo are the same) and B = the look-alikes less the whole half (what the kind of disc does)")
    for n, D in (("SPARC", SP), ("others", OT), ("Apertif", ap), ("WALLABY", wa)):
        for h, t in (("radio", "wide, radio discs (ring at 1.1 HI radii)"), ("DESI", "wide, DESI discs (ring near 1.9 scale lengths)")):
            m, o = alike(D, h, 67.4, rng); say(f"   {n:8s} against {h:5s} discs, {m:2d} discs")
            for q in KEY: u, v, d, e = o[q]; say(f"      {q:24s} a0 {e10(u):.3f}; look-alikes {e10(v):.3f}; whole half {e10(P[t][q][0]):.3f};  A {d:+.3f} +- {e:.3f};  B {v - P[t][q][0]:+.3f};  sum {u - P[t][q][0]:+.3f}")
            g = o["measured"][2] - o["three times the light"][2]; e = math.sqrt(o["measured"][3] ** 2 + SH[h][0] ** 2 + SH[h][1] ** 2); say(f"      part A, measured less halos {g:+.3f}: {g / o['measured'][3]:.1f} errors by chance, {g / e:.1f} with a shared error of 0.02 dex in speed and 0.1 dex in star mass on that half")
    # ---- what the move of the distances leaves open
    say(); say("TABLE 9  the same on 67.4 with one thing changed at a time (a0 in 1e-10: measured / three times / as frozen)"); W1 = Wide(67.4)
    row = lambda t, c: say(f"   {t:86s}" + " / ".join(f"{e10(c.a0(q)):.3f}" for q in KEY)); row("SPARC as above", Curves(SP, 67.4)); row("SPARC, all distances times 73/67.4, the 27 from stars, supernovae and a cluster too", Curves([dict(q, H="sparc") for q in SP], 67.4)); row("SPARC, Hubble-flow galaxies only", Curves([q for q in SP if q["part"] == "flow"], 67.4)); row("SPARC, the others only", Curves([q for q in SP if q["part"] != "flow"], 67.4))
    row("other measured discs as above", Curves(OT, 67.4)); [row(f"other measured discs, image tilted by at least {c} degrees, {len(others(c))} discs", Curves(others(c), 67.4)) for c in (0, 30, 35, 45, 50, 60)]; row("all 83 other measured discs, speeds turned to the image's tilt", Curves(others(None, True), 67.4)); row("wide as above", W1)
    for t, c in (("SPARC", Curves(SP, 67.4, move=True)), ("other measured discs", Curves(OT, 67.4, move=True)), ("wide", Wide(67.4, move=True))): row(t + ", the light's own line and halo density moved to 67.4 as well", c)
    c = Curves(OT, 67.4); d = c.y["measured"] - c.mean(law(c.own / c.r, L(A0))); u = np.array([(q["used"] - q["image"], q["image"]) for q in OT]); say(f"   within the {len(OT)} that are kept a disc is still the slower the more its tilt is set too high: rank correlation {spearmanr(u[:, 0], d)[0]:+.2f} (chance {spearmanr(u[:, 0], d)[1]:.0e}); and the faster the more its image is tilted: {spearmanr(u[:, 1], d)[0]:+.2f} (chance {spearmanr(u[:, 1], d)[1]:.0e})")
    say(); say("TABLE 10  the wide samples on 67.4 by own star mass (a0 in 1e-10): does a heavier disc ask for more?")
    for h, k in (("radio", WD["rad"]), ("DESI", ~WD["rad"])):
        for a, b in ((8.5, 9.3), (9.3, 9.7), (9.7, 10.1), (10.1, 10.5), (10.5, 11.3)):
            j = np.flatnonzero(k & (WD["ms"] >= a) & (WD["ms"] < b)); c = Wide(67.4); c.K = [j]; v = {q: c.solve(q) for q in KEY}; g = v["measured"] + np.arange(-.3, .31, .05); t = c.y["measured"][j, None] - law(c.gn[j, None], g[None]); e = np.std([np.interp(0, -np.median(t[rng.integers(0, len(j), len(j))], 0), g) for _ in range(DRAWS)]); say(f"   {h:5s} log star mass {a:4.1f} to {b:4.1f}, {len(j):4d} discs: measured {e10(v['measured']):.3f} ({e:.3f} dex); halos, three times {e10(v['three times the light']):.3f}, as frozen {e10(v['as frozen']):.3f}")
    say(f"   the law with its own a0, middle disc in log pull on 67.4 (measured less law; canonical, alt): " + "; ".join(f"{n} {np.median(c.y['measured'] - c.mean(law(c.own / c.r, L(A0)))):+.3f}, {np.median(c.y['measured'] - c.mean(law(c.own / c.r, L(A1)))):+.3f}" for n, c in (("SPARC", Curves(SP, 67.4)), ("others", Curves(OT, 67.4)))) + "; wide " + ", ".join(f"{np.mean([np.median(ref.y['measured'][j] - law(ref.gn[j], L(a))) for j in ref.K]):+.3f}" for a in (A0, A1)) + "; halos there " + ", ".join(f"{np.mean([np.median(ref.y['measured'][j] - ref.y[q][j]) for j in ref.K]):+.3f}" for q in LIGHT))
    say(); say("Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
    open(os.path.join(HERE, "one_scale.out"), "w").write("\n".join(OUT) + "\n")
if __name__ == "__main__": more() if "more" in sys.argv[1:] else main()
