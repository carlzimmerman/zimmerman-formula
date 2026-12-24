"""LWT1 library: hydrogen lines built disc by disc and read the way FASHI reads them, to see whether line widths or tilts fake the gas-share trend.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, csv; sys.dont_write_bytecode = True
for k_ in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k_, "1")
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); C22 = os.path.join(REPO, "closure_2026_12_22"); EX = os.path.join(REPO, "_external_data"); G1 = os.path.join(C22, "GSH1_gas_share_of_equal_discs")
sys.path[:0] = [G1] + [os.path.join(C22, d) for d in ("APF1_apertif_fresh_outer_speeds", "DSC2_line_width_ladder", "DSC1_disc_ladder_fair_halos")]
import numpy as np, apf1 as P, dsc2_build as B2
from scipy.ndimage import gaussian_filter
from scipy.interpolate import RegularGridInterpolator as RG
from scipy.optimize import least_squares
from scipy.special import ellipe, ellipk, i0e, i1e, k0e, k1e
END = "LWT1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."
L10 = np.log10; HE = math.log10(1.33); G = P.G; A0 = P.A0; J = json.load(open(os.path.join(G1, "gsh1_width.json"))); MID = np.poly1d(J["mid"]); KD = json.load(open(os.path.join(C22, "APF1_apertif_fresh_outer_speeds", "apf1_light.json")))["size"]["k"]
RH = lambda lmhi: 10 ** (0.506 * lmhi - 3.293) / 2                                  # hydrogen radius in kpc from hydrogen mass
xof = lambda ms, mg: (L10(10 ** ms + 10 ** mg), mg - ms - MID(np.clip(L10(10 ** ms + 10 ** mg), 8.5, 11.5)))
# ---------------------------------------------------------------- discs of FASHI
def table():
    """every FASHI disc that passes GSH1's cuts at any tilt; seen = ALFALFA lists it too"""
    T = dict(np.load(os.path.join(EX, "gsh1", "fashi.npz"))); a = dict(np.load(os.path.join(EX, "car1", "atlas.npz"))); g = T["sga"]; zl = np.load(os.path.join(EX, "gsh1", "zlight.npy")) + 2 * L10(T["D"])
    t = dict(n=T["n"], ra=T["ra"], dec=T["dec"], W=T["W"], eW=T["eW"], W20=T["W20"], snr=T["snr"], D=T["D"], ba=T["sba"], inc=B2.tilt(T["sba"]), ms=T["msS"], m0=T["msS"], mg=T["mhi"] + HE, eg=np.hypot(np.clip(np.nan_to_num(T["emhi"], nan=.05), 0, .3), .05), seen=T["seen"], comp=T["comp"], Rd=KD * a["a50"][g] * T["D"] * 1e3 / 206265, a50=a["a50"][g], sersic=np.nan_to_num(a["n"][g], nan=1.4), gr=T["gr"], mz=zl, mw=zl + a["bands"][g], ebv=T["ebv"])
    t["mb"], t["x"] = xof(t["ms"], t["mg"]); k = np.isfinite(t["ms"]) & np.isfinite(t["Rd"]) & (t["Rd"] > 0) & ~np.isin(T["n"], J["used"]) & (T["D"] > 15) & (T["mhi"] > 7) & (T["snr"] >= 15) & (T["eW"] < .1 * T["W"]) & (T["ebv"] < .15) & np.isfinite(t["inc"]) & (t["inc"] >= 30) & (t["mb"] >= 8.6) & (t["mb"] < 11.8)
    return cut(t, k)
cut = lambda t, k: {a: (b[k] if isinstance(b, np.ndarray) and len(b) == len(k) else b) for a, b in t.items()}
TB = (30, 45, 60, 70, 80, 90.01)
def level(t, light="ms", on=True):
    """a disc's star mass, size and light profile cannot depend on the angle we see it from: at like hydrogen mass (then like star and gas mass) every tilt bin is put on the middle and spread of the discs at 45 to 60 degrees. Takes out dust and projection. No width enters."""
    t = dict(t); t["ms"] = t[light].copy(); k0 = np.isfinite(t["ms"]) & (t["ms"] > 5); t = cut(t, k0)
    if light != "ms": r = (t["comp"] == 0); t["ms"] = t["ms"] - np.median((t["ms"] - k0_ms(t))[r])
    def rob(A, y):
        w = np.ones(len(y))
        for _ in range(30): p = np.linalg.solve((A.T * w) @ A, (A.T * w) @ y); r = y - A @ p; s = 1.4826 * np.median(abs(r)); w = np.minimum(1, 1.5 * s / np.maximum(abs(r), 1e-9))
        return p, s
    if on:
        b = np.digitize(t["inc"], TB) - 1; cl = t["comp"] == 0; g = t["mg"] - 9.8; A = np.stack([np.ones(len(g)), g, g * g], 1); F = [rob(A[cl & (b == q)], t["ms"][cl & (b == q)]) for q in range(5)]; ms = t["ms"].copy(); p0, s0 = F[1]
        for q in (0, 2, 3, 4): k = b == q; ms[k] = A[k] @ p0 + (t["ms"][k] - A[k] @ F[q][0]) * s0 / F[q][1]
        t["ms"] = ms; t["mb"], t["x"] = xof(t["ms"], t["mg"]); X = np.stack([np.ones(len(ms)), t["mb"] - 10.3, (t["mb"] - 10.3) ** 2, t["x"], t["x"] * (t["mb"] - 10.3)], 1)
        for c in ("Rd", "sersic"):
            y = L10(np.clip(t[c], 1e-3, None)); P_ = [rob(X[cl & (b == q)], y[cl & (b == q)])[0] for q in range(5)]
            t[c] = 10 ** (y + np.einsum("ij,ij->i", X, P_[1] - np.array(P_)[b]))
    else: t["mb"], t["x"] = xof(t["ms"], t["mg"])
    return cut(t, (t["mb"] >= 9) & (t["mb"] < 11.5))
k0_ms = lambda t: t["m0"]
def density(t):
    """d ln(number) / d mass in both masses, from the density of the discs themselves (GSH1's way)"""
    h = .05; ex, ey = np.arange(5.5, 13, h), np.arange(6.5, 12.5, h); a, b = np.gradient(np.log(gaussian_filter(np.histogram2d(t["ms"], t["mg"], (ex, ey))[0], 3) + 1e-3), h); c = (ex[1:] - h / 2, ey[1:] - h / 2)
    f = [RG(c, z, bounds_error=False, fill_value=0) for z in (a, b)]; return lambda ms, mg: tuple(np.clip(q(np.stack([ms, mg], 1)), -10, 10) for q in f)
def beta(y, x, mb, w0=None, step=.25, need=20, extra=None):
    """GSH1's robust slope of y on x: own level per 0.25 dex of ordinary mass, one slope with mass inside the steps; extra = more columns"""
    j = np.floor((mb - 9) / step + 1e-9).astype(int); j -= j.min(); n = np.bincount(j); k = n[j] >= need; y, x, j, m = y[k], x[k], j[k], mb[k]; E = [] if extra is None else [e[k] for e in extra]; w0 = np.ones(len(y)) if w0 is None else w0[k]; w = w0.copy(); p = np.zeros(2 + len(E))
    for _ in range(40):
        c = np.maximum(np.bincount(j, w), 1e-12); q = lambda a: a - (np.bincount(j, w * a) / c)[j]; yy = q(y); A = np.stack([q(x), q(m)] + [q(e) for e in E], 1); new = np.linalg.solve((A.T * w) @ A, (A.T * w) @ yy); r = yy - A @ new; sc = 1.4826 * np.median(abs(r)); w = w0 * np.minimum(1, 1.5 * sc / np.maximum(abs(r), 1e-9))
        if abs(new - p).max() < 1e-6: break
        p = new
    return new if len(E) else float(new[0])
# ---------------------------------------------------------------- gas layouts, in units of the hydrogen radius expected at that mass
U = np.linspace(.03, 2.2, 44); DU = U[1] - U[0]
def ringpull(u, a, z=.08):
    """V^2 = r g at radius u from a ring of unit mass and radius a (G = 1), looked at from height z (a layer of finite thickness)"""
    D2 = (u + a) ** 2 + z * z; m = 4 * a * u / D2; return (ellipk(m) + (u * u - a * a - z * z) / ((u - a) ** 2 + z * z) * ellipe(m)) / (math.pi * np.sqrt(D2))
def _pull(z=.04, sub=40):
    """pull at every U from the gas of every ring, the gas spread smoothly between the rings"""
    f = (np.arange(int(2.25 / DU * sub)) + .5) * DU / sub; H = np.stack([np.interp(f, np.r_[0, U, U[-1] + DU], np.r_[0, np.eye(len(U))[i], 0]) for i in range(len(U))], 1); H /= H.sum(0); return ringpull(U[:, None], f[None, :], z) @ H
PULL = _pull()
def gasshape(p, u=U):
    """gas per area: exponential outside, thinner in the middle (Wang et al. 2014 form); p = log10 length, strength of the hole, log10 its size over the length"""
    h = 10 ** p[0]; b = max(p[1], 0); hc = h * 10 ** p[2]; return np.exp(-u / h) / (1 + b * np.exp(-u / hc))
def donors(which="SPARC"):
    """gas layouts of measured galaxies: SPARC, from the gas's own part of the curve; Apertif, from the density table"""
    f = os.path.join(EX, "lwt1", f"donors_{which}.npz")
    if os.path.exists(f): return dict(np.load(f))
    O = []; L = []
    if which == "SPARC":
        for n, m in P.meta().items():
            q = os.path.join(P.DATA, "sparc_data", n + "_rotmod.dat")
            if not os.path.exists(q) or m["Q"] > 2 or m["MHI"] <= 0: continue
            d = np.loadtxt(q, ndmin=2); d = d[d[:, 0] > 0]
            if len(d) < 6: continue
            rh = RH(L10(m["MHI"])); u = d[:, 0] / rh; k = (u > .05) & (u < 2.1); v2 = (d[:, 3] * abs(d[:, 3]))[k] * rh / (G * 1.33 * m["MHI"])
            if k.sum() < 5: continue
            def res(p):
                w = gasshape(p) * U; w = w / w.sum(); return np.r_[np.interp(u[k], U, PULL @ w) - v2, .02 * (p[0] + .35), .02 * (p[1] - 2) / 3, .02 * (p[2] + .3)]
            s = min((least_squares(res, p0, bounds=((-1.2, 0, -1.2), (.5, 60, .0))) for p0 in ((-.4, 1., -.3), (-.4, 8., -.3))), key=lambda s: s.cost); e = float(np.sqrt(np.mean(res(s.x)[:-3] ** 2)) / np.mean(abs(v2)))
            ms, mg = L10(.5 * m["L"]), L10(1.33 * m["MHI"]); w = gasshape(s.x); w = w * U; O.append(w / w.sum()); L.append((ms, mg, e, *s.x))
    else:
        g = {q["AWES"]: q for q in P.tsv(os.path.join(EX, "apf1_apertif", "galaxies.tsv"))}; d = {}; A = json.load(open(os.path.join(EX, "dsc1_cache", "apertif_1.0000.json")))
        for q in P.tsv(os.path.join(EX, "apf1_apertif", "density.tsv")): d.setdefault(q["AWES"], []).append((P.num(q["rad-kpc"]), P.num(q["SigmaHI"])))
        for n, Ms, Mg in zip(A["n"], A["Ms"], A["Mg"]):
            r, s = np.array(d[n]).T; k = np.isfinite(s) & (s > 0); r, s = r[k], s[k]
            if len(r) < 4 or not (Ms > 0 and Mg > 0): continue
            rh = RH(L10(Mg / 1.33)); u = r / rh; ls = np.interp(U, u, np.log(s)); t = U > u[-1]; sl = min((np.log(s[-1]) - np.log(s[-2])) / (u[-1] - u[-2]), -.8); ls[t] = np.log(s[-1]) + sl * (U[t] - u[-1]); w = np.exp(ls) * U; O.append(w / w.sum()); L.append((L10(Ms), L10(Mg), 0., 0., 0., 0.))
    L = np.array(L); o = dict(w=np.array(O), ms=L[:, 0], mg=L[:, 1], err=L[:, 2], p=L[:, 3:]); o["mb"], o["x"] = xof(o["ms"], o["mg"]); os.makedirs(os.path.dirname(f), exist_ok=True); np.savez(f, **o); return o
def pick(don, mb, x, K=6, use=None):
    """the K measured galaxies nearest in ordinary mass (0.4 dex counts as one) and gas share (0.2 dex)"""
    use = np.arange(len(don["mb"])) if use is None else use; d = ((mb[:, None] - don["mb"][None, use]) / .4) ** 2 + ((x[:, None] - don["x"][None, use]) / .2) ** 2; return use[np.argpartition(d, K, 1)[:, :K]]
# ---------------------------------------------------------------- speeds and lines
def exp_v2(M, Rd, r): y = np.clip(r / (2 * Rd), 1e-6, 300); return 2 * G * M / Rd * y * y * np.maximum(i0e(y) * k0e(y) - i1e(y) * k1e(y), 0)
HALO = ("count", "moster", "behroozi", "lensing"); _D = []
def halo_v2(model, ms, mg, r, dm=0., dc=0.):
    """V^2 of an ordinary halo: DSC1's four recipes, unchanged (star masses for Moster, Behroozi, lensing; all ordinary mass for count)"""
    if not _D: import dsc1; _D.append(dsc1)
    D = _D[0]
    if model == "count": l = L10(10 ** ms + 10 ** mg); b = np.zeros_like(r); return P.halo(b, r, 10 ** l[:, None], dm, dc) ** 2
    M = 10 ** (np.interp(ms, *D.TAB[model]) + dm)[:, None]; c = D.Q.CC[D.CONC](M) * 10 ** dc; Rv = (3 * M / (800 * math.pi * P.RHOC)) ** (1 / 3); return P.G * P.X5 / (1 + P.X5) * M * P.mn(np.minimum(r, Rv) * c / Rv) / P.mn(c) / r
def curve(ms, mg, Rd, rh, w, a0, bulge=None):
    """circular V^2 at U rh; a0 a number: the law on ordinary matter; a0 = (name, shift of halo mass, shift of concentration): ordinary matter in a halo of that recipe"""
    r = U[None] * rh[:, None]; M = 10 ** ms[:, None]; st = exp_v2(M, Rd[:, None], r)
    if bulge is not None: b = bulge[:, None]; ab = .2 * Rd[:, None]; st = (1 - b) * st + b * G * M * r / (r + ab) ** 2
    b = np.maximum(st + G * 10 ** mg[:, None] / rh[:, None] * (w @ PULL.T), 1e-3)
    if isinstance(a0, tuple): return b + halo_v2(a0[0], ms, mg, r, *a0[1:])
    return .5 * (b + np.sqrt(b * b + 4 * a0 * r * b))
NV, DV = 512, 3.; VG = (np.arange(NV) - NV // 2) * DV; FQ = np.fft.rfftfreq(NV, DV); NP = 40; GOLD = (np.arange(len(U)) * .6180339887) % 1
COS = np.cos(np.pi * ((np.arange(NP)[None] + GOLD[:, None]) / NP))                     # azimuths, shifted from ring to ring so that no steps line up
def line(vr, w, sin, sig=9., inst=6.4 / 2.3548, lop=0.):
    """the disc's line: gas in every ring and azimuth put at its speed, smeared by the gas's own motion and the instrument; lop = share by which one side is brighter"""
    N = len(vr); out = np.zeros((N, NV)); s = np.asarray(sig) * np.ones(N)
    for lo in range(0, N, 1500):
        q = slice(lo, min(lo + 1500, N)); n = q.stop - lo; v = vr[q][:, :, None] * sin[q][:, None, None] * COS[None]; f = np.clip(v / DV + NV // 2, 0, NV - 2); i = f.astype(np.int32); f = f - i; W = np.broadcast_to(w[q][:, :, None] * (1 + lop * np.sign(COS)[None]), v.shape); i = i + (np.arange(n) * NV)[:, None, None]; i = i.ravel(); W = W.ravel(); f = f.ravel(); out[q] = (np.bincount(i, W * (1 - f), n * NV) + np.bincount(i + 1, W * f, n * NV)[:n * NV]).reshape(n, NV)
    return np.maximum(np.fft.irfft(np.fft.rfft(out, axis=1) * np.exp(-2 * (np.pi * FQ[None]) ** 2 * (s[:, None] ** 2 + inst ** 2)), NV, axis=1), 0)
def width(S, lev=.5):
    """width at a share lev of the highest point, from the outside in"""
    t = lev * S.max(1, keepdims=True); a = S >= t; i = a.argmax(1); j = NV - 1 - a[:, ::-1].argmax(1); n = np.arange(len(S)); i = np.clip(i, 1, NV - 2); j = np.clip(j, 1, NV - 2); t = t[:, 0]; lo = i - 1 + (t - S[n, i - 1]) / np.maximum(S[n, i] - S[n, i - 1], 1e-12); hi = j + (S[n, j] - t) / np.maximum(S[n, j] - S[n, j + 1], 1e-12); return (hi - lo) * DV
def turn(v2, w, sig):
    """what the gas turns at: circular speed less the support of its own random motion"""
    s = np.log(np.maximum(w / U[None], 1e-12)); d = np.gradient(s, DU, axis=1) * U[None]; return np.sqrt(np.maximum(v2 + (np.asarray(sig) * np.ones(len(w)))[:, None] ** 2 * np.minimum(d, 0), .05 * v2))
GH = ((-math.sqrt(3), 1 / 6), (0., 2 / 3), (math.sqrt(3), 1 / 6))
def logw(t, a0, slp, don, picks, e=.12, s=0., sm=0., g=0., size=0., slean=0., rh=0., rlean=0., sig=9., lop=0., lev=.5, bulge=True, sin=None, shrink=True, ms=None):
    """mean log10 width the law asks of every disc, over the errors of its star and gas mass and over its donors' gas layouts"""
    m0 = t["ms"] if ms is None else ms; a, b = slp(m0, t["mg"]) if shrink else (0., 0.); mg = t["mg"] + (t["eg"] ** 2 * b if shrink else 0) + g; Rd = t["Rd"] * 10 ** (size + slean * t["x"]); r = RH(mg - g - HE) * 10 ** (rh + rlean * t["x"]); sin = np.sin(np.radians(t["inc"])) if sin is None else sin; o = 0.; bu = np.clip((t["sersic"] - 1) / 5, 0, .5) if bulge else None
    for z, wt in (GH if e > 1e-4 else ((0., 1.),)):
        mm = m0 + e * e * a + e * z + s + sm * (m0 - 10.5)
        for k in range(picks.shape[1]): w = don["w"][picks[:, k]]; o = o + wt / picks.shape[1] * L10(width(line(turn(curve(mm, mg, Rd, r, w, a0, bu), w, sig), w, sin, sig, lop=lop), lev))
    return o
