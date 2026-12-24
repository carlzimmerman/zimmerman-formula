"""CIG1 common part: star masses in, a0 from light out. The light, its calibration, random points and redraws are WFI7's class Sky on WFI21's store (DECADE with the survey's own source distances, KiDS as in WFI7). Nothing here reads the tangential shear unless a caller asks for it (Light("real")).
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; "cold" means cold dark energy, never a particle."""
import os, sys, math; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(os.path.dirname(HERE)); EXT = os.path.join(TOP, "_external_data"); BIG = os.path.join(EXT, "cig1")
os.environ["WFI7_STORE"] = os.path.join(EXT, "wfi21", "store"); os.environ["WFI7_CAT"] = os.path.join(EXT, "wfi10", "ML", "bgs-groups-dr1-v1.0.fits")
sys.path.insert(0, os.path.join(TOP, "closure_2026_12_22", "WFI7_equal_mass_by_light"))
import numpy as np, wfi7_lib as W, wfi7_grade as G; from astropy.io import fits; from scipy.stats import chi2
np.seterr(all="ignore")
SHA = "8752fe4e5ce357472fb22e38bc2c8a235efabf311e3e593520ced786eded2cc9"; REAL = os.path.join(BIG, "cigale_ours.fits")
SKIES, COLS = ("kids", "new"), ("blue", "red"); SKN = {"kids": "KiDS", "new": "DECADE"}
MARKS = {"canonical 0.936": .93603, "alt 1.131": 1.1312, "SPARC 1.20": 1.20}; NR = W.IN; RINGS = np.arange(NR); CAL = 2 * math.log10(1.03); LINE = .12; NBT, NP = G.NBT, G.NP
STEP = .05; LA = np.arange(-60, 61) * STEP                 # grid of log10(a0 / 1e-10), three decades either way
NROW = 1 + 2 * NP + NBT                                    # as it is; without each patch of KiDS, of DECADE; bootstrap

# ---------------------------------------------------------------- ordinary matter (criteria, section 5); lm = log star mass
def cold(lm): M = 10. ** lm; return np.log10((11550 * M ** -.46 + .07) / (.75 - 38.2 * (M / 1.5e24) ** .22))         # log of gas over star mass
def hot(lm): return -5.414 + .47 * np.asarray(lm)
def matter(lm, col, gas=True, Q=1., spread=False, late=False):
    """log star mass as weighed, log of the matter at the point, log of (hot gas spread as 1/r^2 over the point) or None. The star mass is raised by Q first, the hot gas follows from the raised mass (amendment A1, 1); late: from the mass as catalogued"""
    if late and col == "red" and gas: return lm + np.log10(Q + 10 ** hot(lm)), None
    lm = lm + (math.log10(Q) if col == "red" else 0.)
    if not gas: return lm, None
    if col == "red" and spread: return lm, hot(lm)
    return lm + np.log10(1 + 10 ** (cold(lm) if col == "blue" else hot(lm))), None

# ---------------------------------------------------------------- the law's light round a mass: excess surface density / mass depends on mass / a0 alone
XG = np.arange(4., 18.001, STEP); FG = np.arange(-1.2, .8001, STEP); A1 = 1e-10 * 3.0857e19 / 1e6; RSP = 100.          # log10(M / Msun / (a0 / 1e-10)); log gas share; a0 1e-10 in km^2/s^2/kpc; kpc
def esd(x, R, rcut, curve="law", lf=None, n=1500):
    """excess surface density over the point's mass, 1/pc^2, at R (kpc), for log(M/a0) = x"""
    s = W.GK * 10. ** x / A1                               # G M / a0, kpc^2
    f = 0. if lf is None else 10. ** lf
    def rest(r):
        """(everything but the point) / point inside r: extra mass cut at rcut, and the spread gas"""
        q = np.minimum(r, rcut); b = 1 + f * np.minimum(q / RSP, 1.); y = s * b / q ** 2                                 # y = g_N / a0
        nu = (1 + np.sqrt(1 + 4 / y)) / 2 if curve == "law" else 1 / -np.expm1(-np.sqrt(y)); return b * (nu - 1) + f * np.minimum(r / RSP, 1.)
    o = np.empty(len(R))
    for i, a in enumerate(R):
        top = max(rcut, RSP if f else 0.); g = np.unique(np.r_[np.linspace(0, np.arccosh(max(top / a, 1.)), n), *(np.arccosh(b / a) for b in (rcut, RSP) if b > a)]); u = (g[1:] + g[:-1]) / 2; du = np.diff(g); r = a * np.cosh(u); d = 1e-4 * r; c = (rest(r + d) - rest(r - d)) / (2 * d) / (4 * np.pi * r * r)        # middle of each step, so the edges at rcut and 100 kpc fall between
        edge = (np.abs(r - rcut) < 2 * d) | (np.abs(r - RSP) < 2 * d)
        if edge.any(): c[edge] = np.interp(u[edge], u[~edge], c[~edge])
        S = 2 * (c * r * du).sum(); o[i] = (1 + rest(a) + (4 * np.pi * r * r * c * (1 - np.tanh(u)) * a * np.sinh(u) * du).sum()) / (np.pi * a * a) - S
    return o / 1e6
_T = {}
def table(rcut=1000., curve="law", spread=False):
    k = rcut, curve, spread
    if k not in _T:
        p = os.path.join(BIG, f"table_{curve}_{int(rcut)}_{int(spread)}.npy")
        if not os.path.exists(p):
            os.makedirs(BIG, exist_ok=True); R = W.RM[:2 * NR]; m = lambda y: y.reshape(NR, 2).mean(1); t = np.array([m(esd(x, R, rcut, curve)) for x in XG]) if not spread else np.array([[m(esd(x, R, rcut, curve, f, 700)) for x in XG] for f in FG]); np.save(p + ".tmp.npy", np.log(t)); os.replace(p + ".tmp.npy", p)
        _T[k] = np.load(p)
    return _T[k]
def light_of(st, pt, lf, la, r, T):
    """[lens, len(la)]: the model's excess surface density in ring r for each a0 (la) of a grid with step STEP, or for any one la"""
    la = np.atleast_1d(la); x = (pt - la[0] - XG[0]) / STEP; i = np.floor(x).astype(int); f = (x - i)[:, None]; j = i[:, None] - np.arange(len(la))[None]; j = np.clip(j, 0, len(XG) - 2)
    if lf is None: t = T[:, r]; return 10. ** pt[:, None] * np.exp((1 - f) * t[j] + f * t[j + 1])
    y = np.clip((lf - FG[0]) / STEP, 0, len(FG) - 1.001); a = y.astype(int)[:, None]; g = y[:, None] - a; t = T[:, :, r]; return 10. ** pt[:, None] * np.exp((1 - g) * ((1 - f) * t[a, j] + f * t[a, j + 1]) + g * ((1 - f) * t[a + 1, j] + f * t[a + 1, j + 1]))

# ---------------------------------------------------------------- light and lenses
_S = {}
def sky(nm, tag="2"):
    if (nm, tag) not in _S: _S[nm, tag] = G.Sky(nm, tag)
    return _S[nm, tag]
class Light:
    """real: the tangential shear, random points taken off. made: made-up light = model put in with each lens's own weights, on top of the cross shear (noise=True; sign: +-1 per lens) or bare"""
    def __init__(s, kind, put=None, noise=True, sign=None): s.kind, s.put, s.noise, s.sign = kind, put, noise, sign
    def y(s, S, nm, k, n):
        if s.kind == "real": return S.y(k, n)[:, :NR]
        if s.kind == "cross": return S.y(k, n, 1)[:, :NR]
        w = S.O[k, 2, :NR]; o = n @ (w * s.put[nm][k]) / (n @ w)
        if not s.noise: return o
        if s.sign is None: return o + S.y(k, n, 1)[:, :NR]
        return o + n @ (S.O[k, 1, :NR] * S.c[k, None] * s.sign[nm][k, None]) / (n @ w)
def model(mass, a0, gas=True, Q=1., red=None):
    """[sky] -> [lens, ring] light of the model. mass: [sky] -> log star masses; a0 in 1e-10 (one, or by colour)"""
    o = {}
    for nm in SKIES:
        rd = sky(nm).red if red is None else red[nm]; o[nm] = np.zeros((len(rd), NR))
        for c in COLS: k = np.flatnonzero((rd == (c == "red")) & np.isfinite(mass[nm])); st, pt = matter(mass[nm][k], c, gas, Q)[0], None; l = math.log10(a0[c] if isinstance(a0, dict) else a0); o[nm][k] = np.column_stack([light_of(None, st, pt, l, r, table())[:, 0] for r in RINGS])
    return o

# ---------------------------------------------------------------- the fit
def rows_of(q):
    """[sky] arrays with rows (as it is, 20 patches, bootstrap) -> joint rows, each sky's patches left out in turn"""
    n = len(q); o = []
    for i, a in enumerate(q): p = [a[1:NP + 1] if j == i else np.repeat(a[:1], NP, 0) for j in range(n)]; o.append(np.concatenate([a[:1], *p, a[NP + 1:]]))
    return o
def spread(a, n):
    """value, larger of jackknife and bootstrap error; n: number of skies"""
    v = 0.
    for i in range(n): j = a[1 + i * NP:1 + (i + 1) * NP]; v += (NP - 1) / NP * ((j - j.mean()) ** 2).sum()
    return float(a[0]), max(math.sqrt(v), float(np.std(a[1 + n * NP:])))
def best(Y, M, v, grid=LA):
    """least squares over rings (columns) for every row; Y [row, ring], M [row, ring, grid] -> best grid value per row, chi-square of row 0"""
    X = (((Y[:, :, None] - M) ** 2) / v[None, :, None]).sum(1); i0 = X.argmin(1); i = np.clip(i0, 1, len(grid) - 2); r = np.arange(len(Y)); t = np.linspace(-1, 1, 81); a, b, c = M[r, :, i - 1], M[r, :, i], M[r, :, i + 1]
    F = b[:, :, None] + (c - a)[:, :, None] * t / 2 + (a + c - 2 * b)[:, :, None] * t * t / 2; x = (((Y[:, :, None] - F) ** 2) / v[None, :, None]).sum(1); j = np.clip(x.argmin(1), 1, 79); p, q, s = x[r, j - 1], x[r, j], x[r, j + 1]; d = np.where(p + s - 2 * q > 0, .5 * (p - s) / (p + s - 2 * q), 0.); o = grid[i] + STEP * (t[j] + np.clip(d, -1, 1) * (t[1] - t[0]))
    e = (i0 == 0) | (i0 == len(grid) - 1); return np.where(e, grid[i0], o), float(x[0, j[0]] + 0.), int(e.sum())
def fit(light, mass, col, keep=None, skies=SKIES, tag=None, gas=True, Q=1., rcut=1000., curve="law", spreadgas=False, rings=RINGS, red=None, fixed=None, once=False, late=False):
    """one a0 for one colour. keep: [sky] -> bool; tag: [sky] -> which stored sums. fixed: log a0 held, and the number the star masses are multiplied by is fitted instead (check c). once: no redraws, value alone"""
    Ys, Ms, vs, n_ = [], [], [], {}; T = table(rcut, curve, spreadgas and col == "red" and gas); rings = np.asarray(rings)
    for nm in skies:
        S = sky(nm, (tag or {}).get(nm, "2")); rd = S.red if red is None else red[nm]; k = np.flatnonzero((rd == (col == "red")) & np.isfinite(mass[nm]) & (True if keep is None else keep[nm])); n_[nm] = len(k); n = np.ones((1, len(k))) if once else G.redraws(S, k, 1000 * SKIES.index(nm) + COLS.index(col)); w = S.O[k, 2, :NR]; Y = light.y(S, nm, k, n)[:, rings]; v = S.var(k)[:NR][rings]; st, pt, lf = (lambda a: (a[0], a[0], a[1]))(matter(mass[nm][k], col, gas, Q, spreadgas, late)); M = np.empty((len(n), len(rings), len(LA)))
        for q, r in enumerate(rings):
            m = light_of(st, pt, lf, LA, r, T) if fixed is None else light_of(st, pt, lf, fixed + LA, r, T) * 1.
            M[:, q] = n @ (w[:, r, None] * m) / (n @ w[:, r])[:, None]
        if fixed is not None:                              # N star masses at a0 is 1 star mass at a0 / N, times N
            M = M[:, :, ::-1] * 10. ** LA
        Ys.append(Y); Ms.append(M); vs.append(v)
    if once: Y, M = np.concatenate(Ys, 1), np.concatenate(Ms, 1)
    else: Y, M = np.concatenate(rows_of(Ys), 1), np.concatenate(rows_of(Ms), 1)
    v = np.concatenate(vs); A, x2, e = best(Y, M, v); la, s0 = (float(A[0]), 0.) if once else spread(A, len(skies)); nu = Y.shape[1] - 1
    return dict(A=A, la=la, stat=s0, s=math.hypot(s0, CAL), x2=x2, nu=nu, p=float(chi2.sf(x2, nu)), n=n_, edge=e, nsky=len(skies), Y=Y[0], v=v)

def amplitude(light, tmpl, keeps):
    """strength of the light against a template [sky] -> [lens, ring], for each group of lenses in keeps ([sky] -> bool): value and error"""
    o = []
    for g, kp in enumerate(keeps):
        Ys, Ts, vs = [], [], []
        for nm in SKIES: S = sky(nm); k = np.flatnonzero(kp[nm]); n = G.redraws(S, k, 5000 + 1000 * SKIES.index(nm) + g); w = S.O[k, 2, :NR]; Ys.append(light.y(S, nm, k, n)); Ts.append(n @ (w * tmpl[nm][k]) / (n @ w)); vs.append(S.var(k)[:NR])
        Y, T, v = np.concatenate(rows_of(Ys), 1), np.concatenate(rows_of(Ts), 1), np.concatenate(vs); o.append(spread((Y * T / v).sum(1) / (T * T / v).sum(1), 2))
    return o

# ---------------------------------------------------------------- words (criteria, section 7)
def word1(la, s): return {m: "CANNOT TELL" if s > LINE else (lambda d: "AGREES" if d <= 2 * s else "OFF" if d > 3 * s else "BETWEEN")(abs(la - math.log10(a))) for m, a in MARKS.items()}
def word2(D, s): return "ONE a0 FOR BOTH" if abs(D) <= 2 * s and s <= LINE else "RED NEEDS MORE" if D > 3 * s else "RED NEEDS LESS" if D < -3 * s else "CANNOT TELL"
def ask(b, r):
    """words for a blue and a red fit made on the same redraws"""
    D, sD = spread(r["A"] - b["A"], b["nsky"]); fb, fr = b["p"] < .01, r["p"] < .01
    return dict(b=b, r=r, D=D, sD=sD, w1={m: "DOES NOT FIT" for m in MARKS} if fb else word1(b["la"], b["s"]), w2="DOES NOT FIT" if fb or fr else word2(D, sD))

# ---------------------------------------------------------------- the masses (criteria, section 4)
def dl(z, H0, Om): x = np.linspace(0, 1, 401)[None] * np.asarray(z, float)[:, None]; return (1 + z) * W.TZ(1 / np.sqrt(Om * (1 + x) ** 3 + 1 - Om), x, axis=1) * W.C / H0
_zz = np.linspace(.001, 1., 400); _sh = 2 * np.log10(dl(_zz, 70., .3) / dl(_zz, 70.4, .272))
def shift(z): return np.interp(z, _zz, _sh)                # from WMAP7 (H0 70.4, matter 0.272) to H0 70, matter 0.3
_C = {}
def catalogue():
    if not _C: _C.update(W.cat()); _C["id"] = np.array(fits.getdata(os.environ["WFI7_CAT"], 1)["TARGETID"]).astype("i8")
    return _C
def match(path, real=True):
    """CIGALE masses for the rows of the group catalogue: lm (H0 70, matter 0.3; nan where none is kept), x2, ssfr; and how many fell to each rule"""
    with fits.open(path) as f:
        h = f[1].header
        if real and (h.get("STANDIN", True) or h.get("SRCSHA") != SHA): raise SystemExit("the file of masses is not the one made by cig1_fetch.py from the published catalogue")
        if not real and not h.get("STANDIN"): raise SystemExit("this mode runs on made-up masses only")
        t = {k: np.array(f[1].data[k]) for k in ("TARGETID", "Z", "CHI2", "LOGM", "LOGSFR", "FLAG_MASSPDF")}
    c = catalogue(); o = np.argsort(c["id"]); i = np.minimum(np.searchsorted(c["id"], t["TARGETID"], sorter=o), len(o) - 1); row = o[i]; g0 = c["id"][row] == t["TARGETID"]; g1 = g0 & (np.abs(t["Z"] - c["z"][row]) < .001); g2 = g1 & np.isfinite(t["LOGM"]) & (t["LOGM"] > 8); g3 = g2 & (t["FLAG_MASSPDF"] >= .2) & (t["FLAG_MASSPDF"] <= 5)
    u = np.flatnonzero(g3); x = np.where(np.isfinite(t["CHI2"][u]), t["CHI2"][u], np.inf); u = u[np.lexsort((x, row[u]))]; first = np.r_[True, np.diff(row[u]) > 0] if len(u) else np.zeros(0, bool); twice = int(len(u) - first.sum()); u = u[first]; n = len(c["id"]); lm, x2, ss = np.full(n, np.nan), np.full(n, np.nan), np.full(n, np.nan); r = row[u]; lm[r] = t["LOGM"][u] + shift(c["z"][r]); x2[r] = t["CHI2"][u]; ss[r] = (t["LOGSFR"] - t["LOGM"])[u]
    return dict(lm=lm, x2=x2, ssfr=ss, count=dict(rows=len(g0), in_catalogue=int(g0.sum()), same_redshift=int(g1.sum()), mass_above_8=int(g2.sum()), flag=int(g3.sum()), second_rows_dropped=twice, galaxies=len(r)))
def old(): return {nm: sky(nm).lm.astype(float) for nm in SKIES}
def alone_again(lm):
    """the lone rule with the new masses: galaxies without one keep the old mass plus the median offset of their colour (all matched galaxies with DESI's own redshift; amendment A1, 7). [sky] -> still lone"""
    c = dict(catalogue()); off = {}; use = np.isfinite(lm) & (c["fl"] == 0); m = c["lm"].copy()
    for q in (0, 1): g = c["q"] == q; off["red" if q else "blue"] = float(np.median((lm - c["lm"])[use & g])); m[g] += off["red" if q else "blue"]
    f = np.isfinite(lm); m[f] = lm[f]; c["lm"] = m; return {nm: W.lone(c, sky(nm).k) for nm in SKIES}, off
