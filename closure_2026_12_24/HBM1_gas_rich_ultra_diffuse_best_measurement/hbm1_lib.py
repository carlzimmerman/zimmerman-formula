"""HBM1 library (FROZEN_CRITERIA.md): line fits to raw spectra, population likelihood, sampler. No network."""
import os, sys, json, math, csv, io, contextlib, importlib.util
import numpy as np
from scipy import special
from scipy.linalg import toeplitz, cholesky, solve_triangular
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
R10 = os.path.join(REPO, "closure_2026_12_09", "RAW10_g10c_raw_hi"); ZD = os.path.join(REPO, "closure_2026_12_18", "ZUD1_zhou_udg_independent_sample")
G, MSUN, KPC = 6.674e-11, 1.989e30, 3.0857e19
A0 = dict(canonical=9.3603e-11, alt=1.1312e-10)
INST = 11.0 / 2.3548
def _imp(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
M = _imp("raw10_measure", os.path.join(R10, "raw10_measure.py"))
def nu(y): return 0.5 + np.sqrt(0.25 + 1.0 / np.maximum(y, 1e-30))
def phi(x): return special.ndtr(x)

# ---------------------------------------------------------------- gas profile (HIW1: middle of FRIDA's twelve)
def hiw1():
    cwd = os.getcwd(); d = os.path.join(REPO, "closure_2026_11_19", "HIW1_udg_hi_width_red_team"); os.chdir(d)
    src = open("hiw1.py").read().split("# tables T(cos i, log s)")[0]                    # definitions only, unedited
    ns = dict(__name__="hiw1_defs", __file__=os.path.join(d, "hiw1.py"))
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(src, "hiw1_defs", "exec"), ns)
    os.chdir(cwd); return ns
H = hiw1(); PX, PW, PXX = H["PROF_MED"]["x"], H["PROF_MED"]["w"], H["PROF_MED"]["X"]; RR = H["RATIO_R50_RHI"]
KP = float(np.sum(PW * PXX))                                  # mass-weighted -dlnSigma/dlnR
def r50hi(MHI): return 0.5 * 10 ** (0.506 * np.log10(MHI) - 3.293) * RR

# ---------------------------------------------------------------- line templates, unit flux, on a 1 km/s grid
UG = np.geomspace(1.5, 330.0, 60); LU = np.log10(UG); DLU = LU[1] - LU[0]
SG = np.arange(4.0, 12.5, 1.0); TG = np.array([0.02, .1, .2, .3, .4, .5, .6, .7, .8])      # nodes of the fits (D1)
SF = np.linspace(4, 12, 33); TF = np.linspace(.02, .8, 33)                                 # splined to these (D1)
VG = np.arange(-480, 481.0)
def templates(inst):
    th = (np.arange(180) + 0.5) * math.pi / 180; c = np.cos(th)
    T0 = np.empty((len(UG), len(SG), len(TG), len(VG))); T1 = np.empty_like(T0)
    from scipy.ndimage import gaussian_filter1d
    fine = np.arange(-480.5, 481.0, 0.5); fc = 0.5 * (fine[1:] + fine[:-1])
    for a, uu in enumerate(UG):
        for t, rt in enumerate(TG):
            v = (uu * (1 - np.exp(-PX / rt)))[:, None] * c[None, :]
            w = np.repeat(PW, len(c)) / len(c); cc = np.tile(c, len(PX))
            h0, _ = np.histogram(v.ravel(), fine, weights=w); h1, _ = np.histogram(v.ravel(), fine, weights=w * cc)
            for s, sg in enumerate(SG):
                st = math.sqrt(sg * sg + inst * inst) / 0.5
                T0[a, s, t] = np.interp(VG, fc, gaussian_filter1d(h0, st, mode="constant")) * 2
                T1[a, s, t] = np.interp(VG, fc, gaussian_filter1d(h1, st, mode="constant")) * 2
    return T0, T1
def width_table(T0, frac):
    W = np.empty(T0.shape[:3]); m = VG >= 0; vg = VG[m]
    for i in np.ndindex(W.shape):
        p = T0[i][m]; k = np.where(p >= frac * p.max())[0][-1]
        W[i] = 2 * (vg[k] + (p[k] - frac * p.max()) / (p[k] - p[k + 1]))
    return W
_c = os.path.join(REPO, "_external_data", "hbm1"); os.makedirs(_c, exist_ok=True); _f = os.path.join(_c, "templates.npz")
if os.path.exists(_f):
    _z = np.load(_f); TA0, TA1, W50A, W50B, W20B = (_z[k] for k in ("TA0", "TA1", "W50A", "W50B", "W20B"))
else:
    TA0, TA1 = templates(INST); _b0, _ = templates(0.0)
    W50A, W50B, W20B = width_table(TA0, .5), width_table(_b0, .5), width_table(_b0, .2)
    np.savez(_f, TA0=TA0, TA1=TA1, W50A=W50A, W50B=W50B, W20B=W20B)

# ---------------------------------------------------------------- line fit: log L[u, sigma, rt]
V0G = np.arange(-40, 41, 4.0); AG = np.array([-.5, -.25, 0, .25, .5]); AW = np.exp(-.5 * (AG / .25) ** 2); AW = AW / AW.sum()
def line_like(v, f, rms, cz, half=250.0, corr=(1, .668, .168)):
    k = np.abs(v - cz) <= half; x = v[k] - cz; y = f[k]; n = len(x)
    c = np.zeros(n); c[:3] = corr; C = toeplitz(c) + 0.02 * np.eye(n)
    L = cholesky(C, lower=True) * rms; iL = solve_triangular(L, np.eye(n), lower=True)
    B = iL @ np.stack([np.ones(n), x / half], 1); Q, _ = np.linalg.qr(B); P = iL - Q @ (Q.T @ iL)
    yw = P @ y; dv = float(np.median(np.diff(v)))
    off = (x[None, :] - V0G[:, None]) - VG[0]; i0 = np.clip(off.astype(int), 0, len(VG) - 2); fr = np.clip(off - i0, 0, 1)
    S0 = TA0.reshape(-1, len(VG)); S1 = TA1.reshape(-1, len(VG)); out = np.full((len(S0), len(V0G)), -np.inf)
    for j in range(len(V0G)):
        a = (S0[:, i0[j]] * (1 - fr[j]) + S0[:, i0[j] + 1] * fr[j]) @ P.T; b = (S1[:, i0[j]] * (1 - fr[j]) + S1[:, i0[j] + 1] * fr[j]) @ P.T
        aa = np.einsum("ij,ij->i", a, a); ab = np.einsum("ij,ij->i", a, b); bb = np.einsum("ij,ij->i", b, b); ya = a @ yw; yb = b @ yw
        A = aa[:, None] + 2 * AG * ab[:, None] + AG ** 2 * bb[:, None]; r = (ya[:, None] + AG * yb[:, None]) / np.sqrt(A)
        lt = 0.5 * r * r - 0.5 * np.log(A) + special.log_ndtr(r) + np.log(AW)          # flux > 0, flat, integrated
        out[:, j] = special.logsumexp(lt, axis=1)
    o = special.logsumexp(out, axis=1).reshape(TA0.shape[:3]); return o - o.max()
def width_like(W, eW, tab):
    e = max(eW, 0.05 * W); o = -0.5 * ((W - tab) / e) ** 2; return o - o.max()

# ---------------------------------------------------------------- samples
def vtab(p):
    hdr = None; rows = []
    for l in open(p):
        if l.startswith("#") or not l.strip(): continue
        q = [x.strip() for x in l.rstrip("\n").split("\t")]
        if hdr is None: hdr = q; continue
        if q[0] and set(q[0]) <= set("-"): continue
        if len(q) == len(hdr): rows.append(dict(zip(hdr, q)))
    return rows
def sample_A():
    from astropy.coordinates import SkyCoord
    import astropy.units as U
    ME = json.load(open(os.path.join(R10, "raw10_meas.json"))); OB = {o["name"]: o for o in json.load(open(os.path.join(R10, "samples.json")))}
    LE = {"AGC " + r["AGC"]: r for r in vtab(os.path.join(REPO, "real_research", "data", "alfalfa_huds_leisman2017.tsv"))}
    TB = {r["name"]: r for r in csv.DictReader(open(os.path.join(R10, "raw10_table.csv")))}
    out = []
    for t, m in ME.items():
        if m["kind"] != "hud" or not m["img"].get("ok") or not np.isfinite(m["ebv"]): continue
        p = os.path.join(R10, "raw", "ned_alfalfa", t + ".fits.gz")
        if not os.path.exists(p): continue
        o, s, im, le = OB[m["name"]], m["spec"], m["img"], LE[m["name"]]; weak = not s.get("ok")
        S = float(le["SdV"]) if weak else s["S"]; cz = float(le["cz"]) if weak else s["cen"]; W = float(le["W50"]) if weak else s["W50"]
        g = SkyCoord(ra=o["ra"] * U.deg, dec=o["dec"] * U.deg).galactic; l, b = g.l.rad, g.b.rad; bd, ld = math.radians(48.253), math.radians(264.021)
        D = (cz + 369.82 * (math.sin(b) * math.sin(bd) + math.cos(b) * math.cos(bd) * math.cos(l - ld))) / 70.0
        E = m["ebv"]; mr = 22.5 - 2.5 * math.log10(im["fr"]) - 2.165 * E; Lr = 10 ** (-0.4 * (mr - 5 * math.log10(D * 1e5) - 4.65))
        Ms = 0.77 * Lr; Mg = 1.33 * 2.356e5 * D * D * S; R = 3 * im["ah_px"] * im["pix"] / 206265 * D * 1e3
        v, f = M.read_spec(p); far = (np.abs(v - cz) > 300) & np.isfinite(f); z = f[far] - np.median(f[far]); sd = 1.4826 * np.median(np.abs(z)); rms = float(np.std(z[np.abs(z) < 5 * sd]))
        dv = float(np.median(np.diff(v))); r = dict(name=m["name"], q=im["q"], S=S, W=W, D=D, Ms=Ms, Mg=Mg, Mb=Ms + Mg, R=R, rh=R / 3, cz=cz, rms=rms, dv=dv, weak=weak, v=v, f=f)
        r["snc"] = 1000 * S / math.sqrt(20) / (rms * math.sqrt(dv / 10)); r["thr"] = min(6.5, r["snc"] / math.sqrt(W))      # S/N(W) = snc / sqrt(W)
        if m["name"] in TB: r["Mb10"] = float(TB[m["name"]]["Mb"]); r["R10"] = float(TB[m["name"]]["R_kpc"])
        out.append(r)
    return out
def sample_B():
    sys.path.insert(0, ZD); src = open(os.path.join(ZD, "zud1.py")).read(); ZT = _imp("zud1_table", os.path.join(ZD, "zud1_table.py"))
    p = os.path.join(ZD, "raw", "iop", "apjae99dct2_mrt.txt"); out = []
    cols = dict(Name=(0, 18), Type=(19, 30), ba=(157, 162), W20=(177, 183), eW20=(184, 189), W50=(190, 196), eW50=(197, 202), D=(217, 223), lH=(230, 234), lS=(240, 245), Re=(258, 264))
    for l in open(p):
        if not l.startswith("SMDG"): continue
        r = {k: l[a:b].strip() for k, (a, b) in cols.items()}
        if not r["Type"].startswith("UDG"): continue
        MHI, Ms, D, R = 10 ** float(r["lH"]), 10 ** float(r["lS"]), float(r["D"]), 3 * float(r["Re"]); S = MHI / (2.356e5 * D * D); W = float(r["W50"])
        out.append(dict(name=r["Name"], q=float(r["ba"]), W=W, eW=float(r["eW50"]), W20=float(r["W20"]), eW20=float(r["eW20"]), S=S, D=D, Ms=Ms, Mg=1.33 * MHI, Mb=Ms + 1.33 * MHI, R=R, rh=R / 3,
                        survey=r["Type"][4:], Wmax=max(W, 10 ** (2 * (math.log10(S) + 1.207)))))
    return out

# ---------------------------------------------------------------- population likelihood
NCI = 64; CI = (np.arange(NCI) + .5) / NCI; SI = np.sqrt(1 - CI ** 2); LSI = np.log10(SI)
class Sample:
    def __init__(s, rows, LL, kind):
        s.n = len(rows); s.kind = kind; s.LL = None if LL is None else up(np.maximum(LL, -60.0)); s.R = np.array([r["R"] for r in rows]); s.Mb = np.array([r["Mb"] for r in rows]); s.e = 1 - np.minimum(np.array([r["q"] for r in rows]), 0.995)
        s.xR = s.R / r50hi(np.array([r["Mg"] for r in rows]) / 1.33)
        if kind == "A": s.snc = np.array([r["snc"] for r in rows]); s.own = np.array([r["snc"] / math.sqrt(r["W"]) for r in rows])
        else: s.lS = np.log10(np.array([r["S"] for r in rows])); s.own = s.lS - .5 * np.log10(np.array([r["W"] for r in rows])) + 1.207; s.fast = np.array([r["survey"] == "FASHI" for r in rows])
        s.V = {}
    def setV(s, key, logg): s.V[key] = 0.5 * (np.asarray(logg) + np.log10(s.R * KPC)) - 3        # log10 km/s
    def take(s, m):
        o = object.__new__(Sample); o.__dict__.update(s.__dict__); o.n = int(np.sum(m)); o.V = {k: v[m] for k, v in s.V.items()}
        o.LL = s.LL[:, :, m]
        for k in ("R", "Mb", "e", "xR", "snc", "own", "lS", "fast"):
            if hasattr(s, k): setattr(o, k, getattr(s, k)[m])
        return o
def lawg(Mb, R, a0): gN = G * Mb * MSUN / (R * KPC) ** 2; return np.log10(gN * nu(gN / a0))
def _w(x, g): i = int(np.clip(np.searchsorted(g, x) - 1, 0, len(g) - 2)); return i, float(np.clip((x - g[i]) / (g[i + 1] - g[i]), 0, 1))
def up(T):
    """spline the last two axes (sigma, rt) from the nodes to the fine grid and put them first (D1)"""
    from scipy.interpolate import CubicSpline
    T = CubicSpline(TG, CubicSpline(SG, T, axis=-2)(SF), axis=-1)(TF); return np.ascontiguousarray(np.moveaxis(T, (-2, -1), (0, 1)))
def bil(T, sig, rt):
    a, fa = _w(sig, SF); b, fb = _w(rt, TF)
    return (1 - fa) * ((1 - fb) * T[a, b] + fb * T[a, b + 1]) + fa * ((1 - fb) * T[a + 1, b] + fb * T[a + 1, b + 1])
F50A, F50B = up(W50A), up(W50B)
def pdet(S, sig, rt, lim):
    """chance to be found at each u, and at the source's own width; survey limits are free (D3)"""
    if S.kind == "A": return phi(S.snc[:, None] / np.sqrt(bil(F50A, sig, rt))[None] - lim[0]), phi(S.own - lim[0])
    d = np.where(S.fast, lim[1], lim[2])
    return phi((S.lS[:, None] - .5 * np.log10(bil(F50B, sig, rt))[None] + 1.207 + d[:, None]) / lim[3]), phi((S.own + d) / lim[3])
OPT0 = dict(adc=True, det=True)
def veff(S, key, D, sig, rt, adc):
    V2 = 10 ** (2 * S.V[key] + D) / (1 - np.exp(-S.xR / rt)) ** 2
    return 0.5 * np.log10(np.maximum(V2 - (KP * sig * sig if adc else 0), 1.0))
def rice(e, e0, s): x = e * e0 / s ** 2; return np.log(e / s ** 2) - (e - e0) ** 2 / (2 * s * s) + np.log(special.i0e(x))
def loglike(S, key, D, s, f, g, sig, rt, q0, eq, lim=(6.5, 0, 0, .05), opt=OPT0):
    LV = veff(S, key, D, sig, rt, opt["adc"])
    K = np.exp(-.5 * ((LU[:, None] - LU[None, :]) / max(s / 2, 0.4 * DLU)) ** 2); K /= K.sum(0, keepdims=True)
    Lc = np.exp(bil(S.LL, sig, rt)) @ K
    x = np.clip((LV[:, None] + LSI[None] - LU[0]) / DLU, 0, len(LU) - 1.001); i = x.astype(int); t = x - i; r = np.arange(S.n)[:, None]
    Li = Lc[r, i] * (1 - t) + Lc[r, i + 1] * t
    q = np.sqrt(CI ** 2 * (1 - q0 ** 2) + q0 ** 2); w = q ** g; w = w / w.sum()
    pe = np.exp(rice(S.e[:, None], 1 - q[None], eq))
    num = f * (w * pe * Li).sum(1) + (1 - f) * (w * pe).sum(1) * Li.mean(1)
    if opt["det"]:
        Pu, Po = pdet(S, sig, rt, lim); num = num * Po; Pc = Pu @ K; Pi = Pc[r, i] * (1 - t) + Pc[r, i + 1] * t; den = f * (w * Pi).sum(1) + (1 - f) * Pi.mean(1)
    else: den = 1.0
    return float(np.sum(np.log(np.maximum(num, 1e-300)) - np.log(np.maximum(den, 1e-12))))

# ---------------------------------------------------------------- posterior and sampler
NM = ["D", "s", "f", "sig", "rt", "q0", "gA", "eA", "gB", "eB", "tA", "dF", "dA", "wB"]
LO = np.array([-1.6, .02, 0, 4, .02, .15, -1, .02, -1, .02, 3.0, -.2, -.2, .03]); HI = np.array([.8, .8, 1, 12, .8, .5, 3, .2, 3, .2, 7.0, .8, .8, .3])
ONLY = dict(A=("gA", "eA", "tA"), B=("gB", "eB", "dF", "dA", "wB")); MID = np.array([-.4, .25, .5, 7.5, .3, .3, 1, .1, 1, .1, 5.5, .2, .2, .08])
def make_lp(SA, SB, key, fix=None, sigp=(7.5, 1.5), opt=None):
    opt = {**OPT0, **(opt or {})}; fix = fix or {}; free = [k for k in range(len(NM)) if NM[k] not in fix and not (SA is None and NM[k] in ONLY["A"]) and not (SB is None and NM[k] in ONLY["B"])]
    if not opt["det"]: free = [k for k in free if NM[k] not in ("tA", "dF", "dA", "wB")]
    base = MID.copy(); [base.__setitem__(NM.index(k), v) for k, v in fix.items()]
    def lp(p):
        if np.any(p < LO[free]) or np.any(p > HI[free]): return -np.inf
        t = base.copy(); t[free] = p; D, s, f, sig, rt, q0, gA, eA, gB, eB = t[:10]; lim = t[10:]
        l = -.5 * (s / .2) ** 2 - .5 * ((sig - sigp[0]) / sigp[1]) ** 2
        if SA is not None: l += loglike(SA, key, D, s, f, gA, sig, rt, q0, eA, lim, opt)
        if SB is not None: l += loglike(SB, key, D, s, f, gB, sig, rt, q0, eB, lim, opt)
        return l
    return lp, free
def sample(lp, free, nw=40, nstep=1500, burn=500, seed=1):
    """affine-invariant stretch moves (Goodman & Weare), half of the walkers against the other half."""
    rg = np.random.default_rng(seed); d = len(free); lo, hi = LO[free], HI[free]
    c = MID[free]; X = np.clip(c + .15 * (hi - lo) * rg.standard_normal((nw, d)), lo + 1e-3 * (hi - lo), hi - 1e-3 * (hi - lo)); L = np.array([lp(x) for x in X]); ch = []; acc = 0
    for it in range(nstep):
        for h in (0, 1):
            me = np.arange(h, nw, 2); ot = np.arange(1 - h, nw, 2)
            for k in me:
                z = (1 + rg.random()) ** 2 / 2; y = X[rg.choice(ot)]; p = y + z * (X[k] - y); lq = lp(p)
                if math.log(rg.random()) < (d - 1) * math.log(z) + lq - L[k]: X[k], L[k] = p, lq; acc += 1
        if it >= burn: ch.append(X.copy())
    ch = np.array(ch); h = len(ch) // 2; m = ch[:, :, 0]; drift = float(abs(np.median(m[:h]) - np.median(m[h:])) / max(m.std(), 1e-9))
    return ch.reshape(-1, d), dict(acc=acc / (nw * nstep), drift=drift)
def summ(c, free):
    o = {}
    for j, k in enumerate(free): q = np.percentile(c[:, j], [2.5, 16, 50, 84, 97.5]); o[NM[k]] = [round(float(x), 4) for x in q]
    return o
