"""OPR11 blind, step 2: the light bending of the threshold clock's halos against CLF5's lone galaxies. Taken from CLF5 as data: its loader (signal, errors, star mass weights, calibration) and its company profile. Halo, projection, fit and rows are written here.
Halo, x = r/r_M, cold over ordinary mass: q(x) = -1/2 + sqrt(1/4 + x^2) to the rim x = sqrt(1+y0)/y0 (there q = 1/y0), then D0 x^2, until q = X. python3 b_light.py"""
import os, sys, json, math; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); C5 = os.path.join(os.path.dirname(os.path.dirname(HERE)), "CLF5_lone_galaxies_weigh_the_clock")
sys.path.insert(0, C5); import numpy as np; import clf5_fit as DATA            # used only for Data (loader), CP (company), LMg, DN, ED
from concurrent.futures import ProcessPoolExecutor
GM = 6.6743e-11 * 1.98892e30; KPC = 3.0856776e19; A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); FT = tuple(A0); YV = (.05, .08, .10, .13, .16, .185); YG = (.01, .03) + YV
ED, LM, DL = DATA.ED, DATA.LMg, DATA.DN; NR, NM = len(ED) - 1, len(LM); NN = 33; NG = .7 * 10 ** (DL * np.arange(NN)); LB = LM[0] + math.log10(.7) + DL * np.arange(NM + NN - 1)
XG = np.unique(np.r_[np.geomspace(3, 90, 57), 1 / np.array(YG[1:])]); XG = XG[(XG >= 3) & (XG <= 90.0001)]; CO = DATA.CP["CO"]; RV12 = float(DATA.CP["RV12"]); LG = []; BAD = 0
gx, gw = np.polynomial.legendre.leggauss(12); PN = np.array([ED[r] + (ED[r + 1] - ED[r]) * (gx + 1) / 2 for r in range(NR)]); WN = gw * PN; WN /= WN.sum(1)[:, None]          # area weighted ring means
ux, uw = np.polynomial.legendre.leggauss(48)
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
def q_of(x, y0): D0 = y0 / (1 + y0); xr = math.sqrt(1 + y0) / y0; return np.where(x < xr, np.sqrt(.25 + x * x) - .5, D0 * x * x)
def x_end(X, y0): return math.sqrt(X * (X + 1)) if X <= 1 / y0 else math.sqrt(X * (1 + y0) / y0)
def excess(p, X, y0):
    """cylinder mass less pi p^2 surface density, cold part, ordinary mass = 1, at p (any shape). Shells s = p cosh t; each law piece summed by itself"""
    xe = x_end(X, y0); xr = min(math.sqrt(1 + y0) / y0, xe); D0 = y0 / (1 + y0); p = np.asarray(p, float); out = np.where(p < xe, q_of(np.minimum(p, xe), y0), X)
    for lo, hi, dq in ((0, xr, lambda s: s / np.sqrt(.25 + s * s)), (xr, xe, lambda s: 2 * D0 * s)):
        a = np.arccosh(np.maximum(lo / p, 1)); b = np.arccosh(np.maximum(hi / p, 1)); t = a[..., None] + (b - a)[..., None] * (ux + 1) / 2; w = (b - a)[..., None] * uw / 2; s = p[..., None] * np.cosh(t)
        out = out + (w * dq(s) * p[..., None] * (np.sinh(t) * (1 - np.tanh(t)) - .5 / np.cosh(t))).sum(-1)
    return out
def table(a):
    """ring means for every ordinary mass and share, Msun/pc^2"""
    ft, y0 = a; o = np.zeros((len(LB), len(XG), NR))
    for i, l in enumerate(LB):
        M = 10 ** l; rm = math.sqrt(GM * M / A0[ft]) / KPC
        for j, X in enumerate(XG): o[i, j] = (WN * (1 + excess(PN / rm, X, y0)) * M / np.pi / PN ** 2 / 1e6).sum(1)
    return o
def nfwG(y):
    y = np.where(abs(y - 1) < 1e-5, 1 + 1e-5, y); s = np.sqrt(abs(y * y - 1)); f = np.where(y < 1, np.arccosh(np.maximum(1 / y, 1)), np.arccos(np.minimum(1 / y, 1))) / s; return np.log(y / 2) + f - .5 * y * y * (1 - f) / (y * y - 1)
YH = np.geomspace(1, 3000, 110)
def ordinary():
    o = np.zeros((NM, len(YH), NR))
    for i, l in enumerate(LM):
        M = 10 ** l * YH; c = 9 * (M / 1e12) ** -.1; rs = RV12 * (M / 1e12) ** (1 / 3) / c; m0 = M / (np.log1p(c) - c / (1 + c)); o[i] = (WN * m0[:, None, None] * nfwG(PN / rs[:, None, None]) / np.pi / PN ** 2 / 1e6).sum(-1)
    return o
def bins(D, o): return [D.bin(b, 0, o.get("sel"), o.get("src", "0.2"), o.get("scat", .15)) for b in range(4)]
def models(B, T, kind):
    if kind == "ORD": st = (WN / np.pi / PN ** 2 / 1e6).sum(1); return [np.einsum("rm,mxr->xr", x["h"], T)[None] + NG[:, None, None] * ((x["h"] * 10 ** LM).sum(1) * st) for x in B]
    return [np.array([np.einsum("rm,mxr->xr", x["h"], T[k:k + NM]) for k in range(NN)]) for x in B]
AG = np.arange(.3, 1.7001, .01)
def best(B, mods, rg, comp, xmax=None, sA=.15):
    """least chi-square over N, X in each bin and one company amplitude A"""
    tot = ((AG - 1) / sA) ** 2; K = []
    for b in range(4):
        x = B[b]; W = np.linalg.inv(x["C"][np.ix_(rg, rg)]) * (x["n"] - len(rg) - 2) / (x["n"] - 1); L = np.linalg.cholesky(W).T; m = mods[b][:, :, rg]; m = m if xmax is None else m[:, :xmax]
        d = (x["y"][rg] - m) @ L.T; k = L @ comp[b][rg]; c = (d ** 2).sum(-1)[..., None] - 2 * (d @ k)[..., None] * AG + (k @ k) * AG ** 2; f = c.reshape(-1, len(AG)); K.append((f.argmin(0), m.shape[1], f.min(0))); tot = tot + f.min(0)
    a = int(tot.argmin()); return float(tot[a]), dict(A=float(AG[a]), N=[float(NG[k[0][a] // k[1]]) for k in K], j=[int(k[0][a] % k[1]) for k in K], bin=[float(k[2][a]) for k in K])
if __name__ == "__main__":
    p = np.array([.5, 3., 12., 40.]); s = np.linspace(0, x_end(30., .1), 400001); m = .5 * (s[1:] + s[:-1]); dm = np.diff(q_of(s, .1)); h = 1e-3
    cyl = lambda q: float((dm * np.where(m < q, 1, 1 - np.sqrt(np.maximum(1 - (q / np.maximum(m, q)) ** 2, 0)))).sum()); br = np.array([cyl(q) - (cyl(q * (1 + h)) - cyl(q * (1 - h))) / (4 * h) for q in p]); e = excess(p, 30., .1); w = max(abs(br - e) / np.maximum(abs(e), .1))
    ck(w < .01, f"projection against a sum over 400,000 thin shells, surface density by difference: largest difference {w:.4f}")
    D = DATA.Data(); c = D.c; V = list(range(11)); J = [(f, y) for f in FT for y in (1e-4,) + YG]
    with ProcessPoolExecutor(3) as ex: T = dict(zip(J, ex.map(table, J)))
    TO = ordinary(); ref = json.load(open(os.path.join(C5, "clf5_real.json")))["rows"]["main"]
    ROWS = {"main": {}, "without rings inside 84 kpc": dict(r=V[2:]), "without rings beyond 400 kpc": dict(r=V[:10]), "lone rule 0.6 dex": dict(sel=c["l6"], co=1), "sources behind z + 0.3": dict(src="0.3"), "scatter 0.25 dex": dict(scat=.25)}
    R = {}; mN = lambda M: [x[8:18] for x in M]
    for nm, o in ROWS.items():
        B = bins(D, o); rg = o.get("r", V); k = CO[o.get("co", 0)]; mo = models(B, TO, "ORD"); od, info = best(B, mo, rg, k); od1 = best(B, mN(mo), rg, k)[0]; r = R[nm] = dict(ORD=od)
        if nm == "main": P(f"ordinary halos, main row: chi-square {od:.1f} (CLF5 {ref['canonical']['ORD']['chi2']:.1f}); A {info['A']:.2f}, N {np.round(info['N'], 2).tolist()}; with N held to 1 to 1.5 {od1:.1f}")
        for f in FT:
            r[f] = {}
            for y in (1e-4,) + YG:
                M = models(B, T[f, y], "ONE"); v, i = best(B, M, rg, k); r[f][y] = dict(chi2=v, A=i["A"], N=i["N"], X=[float(XG[j]) for j in i["j"]], bin=i["bin"], N1=best(B, mN(M), rg, k)[0], cap=best(B, M, rg, k, int((XG <= 1 / y + 1e-9).sum()))[0])
            q = min([od] + [r[f][y]["chi2"] for y in YG]); r[f]["S"] = [math.sqrt(max(r[f][y]["chi2"] - q, 0)) for y in YG]; r[f]["So"] = [math.sqrt(max(r[f][y]["chi2"] - od, 0)) for y in YG]
            P(f"{nm}, {f}: chi-square " + " ".join(f"{r[f][y]['chi2']:.1f}" for y in YG) + f"; ordinary {od:.1f}; S " + " ".join(f"{x:.2f}" for x in r[f]["S"]))
        if nm == "main":
            for f in FT:
                g, t = r[f][1e-4]["chi2"], ref[f]["chi2"][0]; ck(abs(g - t) < .5, f"{f}: y0 = 1e-4 gives chi-square {g:.2f}, CLF5's stiffness 0 {t:.2f}")
                for y in YG: q = r[f][y]; P(f"   {f} y0 {y:g}: chi-square by bin {np.round(q['bin'], 1).tolist()}, N {np.round(q['N'], 2).tolist()}, X {np.round(q['X'], 1).tolist()}, A {q['A']:.2f}; with N held to 1 to 1.5 {q['N1']:.1f}; halo ending at the rim (X to 1/y0) {q['cap']:.1f}")
    P("\ny0: " + " ".join(f"{y:g}" for y in YG)); O = {}
    for f in FT:
        A = np.array([R[n][f]["S"] for n in ROWS]); w = A.argmin(0); P(f"{f} LIGHT weakest row " + " ".join(f"{x:.2f}" for x in A.min(0)) + " | main " + " ".join(f"{x:.2f}" for x in A[0]) + " | rows " + ", ".join(list(ROWS)[i] for i in w)); P(f"{f} counted from ordinary halos only, main " + " ".join(f"{x:.2f}" for x in R["main"][f]["So"]))
        O[f] = dict(weak=A.min(0).tolist(), main=A[0].tolist(), row=[list(ROWS)[i] for i in w], X={f"{y:g}": R["main"][f][y]["X"] for y in YG}, N={f"{y:g}": R["main"][f][y]["N"] for y in YG})
    json.dump(dict(y0=YG, light=O), open(HERE + "/b_light.json", "w"), indent=0); P("ALL PASS" if not BAD else f"{BAD} FAIL"); open(HERE + "/b_light.out", "w").write("\n".join(LG) + "\n")
