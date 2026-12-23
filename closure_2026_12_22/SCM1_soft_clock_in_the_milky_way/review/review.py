"""Hostile recount of SCM1. Own data reader, covariance, count, halo sampling. Only the halo solver (kwh1_lib) is shared.
  python3 -W ignore -B review.py [NPROC]      information only"""
import sys, os, math, json, csv, importlib.util
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.dirname(os.path.dirname(HERE)); REPO = os.path.dirname(CL)
sys.path.insert(0, CL + "/KWH1_whole_halo_of_the_soft_clock")
import kwh1_lib as K, numpy as np
from scipy.optimize import minimize
from multiprocessing import Pool
K.STORE = os.environ.get("REVIEW_STORE", "/tmp"); assert os.path.isdir(K.STORE)
G = 4.30091e-6                                     # kpc (km/s)^2 / Msun
AK = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; AU = {k: v * 3.0856776e19 / 1e6 for k, v in AK.items()}   # (km/s)^2 per kpc
R13 = np.arange(20, 81, 5.); MW = REPO + "/closure_2026_11_14/MWM1_desi_dr2_mw_mass"
s = importlib.util.spec_from_file_location("raw1", REPO + "/closure_2026_11_12/RAW1_halo_stars_direct/raw1_model.py"); RM = importlib.util.module_from_spec(s); s.loader.exec_module(RM)
_t = [np.asarray(a) / RM.MSUN for a in RM._tab()]
def Mb(r): return sum(np.interp(np.log(r), np.log(RM.RTAB), a) for a in _t)
M80 = float(Mb(80.))
# data
J = json.load(open(MW + "/mwm1_results.json"))["data"]; T4 = {}
for x in csv.DictReader(open(MW + "/mwm1_published_numbers.csv")):
    if x["source"] == "DESI_DR2_III" and x["quantity"] == "log10M_all": T4[int(float(x["r_kpc"]))] = (float(x["err_minus"]) + float(x["err_plus"])) / 2 * math.log(10)
cur = np.log(np.array([list(J[str(int(r))]["nimble"].values()) for r in R13])); D13 = cur.mean(1); ss = cur.std(1, ddof=1); sD = np.array([T4[int(r)] for r in R13]); s13 = np.sqrt(sD ** 2 + ss ** 2)
C13 = np.array([[s13[i] * s13[j] * math.exp(-abs(math.log(R13[i] / R13[j])) / math.log(2)) for j in range(13)] for i in range(13)])
ramp = lambda r: np.clip(np.log(np.asarray(r) / 30) / math.log(80 / 30), 0, 1)
PL = json.load(open(REPO + "/closure_2026_11_12/PLT1_outer_mass_vs_literature/plt1_results.json"))["rows"]
ROUT = np.array(sorted({float(q["r"]) for c in "HS" for q in PL[c]})); RALL = np.r_[R13, ROUT]
def outer(common=.2):
    d, W, e = [], [], []
    for c in "HS":
        for far in (0, 1):
            g = [q for q in PL[c] if (q["r"] >= 150) == bool(far)]; v = np.log([q["M"] for q in g]); p = np.array([(q["lo"] + q["hi"]) / 2 / q["M"] for q in g]); d.append(v.mean()); e.append((v.var(ddof=1) + (p ** 2).mean()) / len(g))
            w = np.zeros(len(RALL)); [w.__setitem__(13 + list(ROUT).index(q["r"]), w[13 + list(ROUT).index(q["r"])] + 1 / len(g)) for q in g]; W.append(w)
    B = np.diag(e); B[:2, :2] += common ** 2; B[2:, 2:] += common ** 2
    return np.array(d), B, np.array(W)
def mk(kind):
    """explicit c and t: solved as linear nuisance, not folded into the covariance"""
    if kind == "in": d, C, W, f = D13, C13, np.eye(13, len(RALL)), ramp(R13)
    else:
        od, oC, oW = outer(); d = np.r_[D13, od]; C = np.zeros((17, 17)); C[:13, :13] = C13; C[13:, 13:] = oC; W = np.vstack([np.eye(13, len(RALL)), oW]); f = np.r_[ramp(R13), np.ones(4)]
    Vi = np.linalg.inv(C); X = np.c_[np.ones(len(d)), f]; A = X.T @ Vi @ X + np.diag([1 / .1 ** 2, 1 / .15 ** 2]); return d, Vi, W, X, np.linalg.inv(A)
SET = {k: mk(k) for k in ("in", "out")}
def chi(k, lnM):
    """minimum over c and t, explicit"""
    d, Vi, W, X, Ai = SET[k]; q = d - lnM @ W.T; h = q @ Vi @ X; return np.einsum("...i,ij,...j->...", q, Vi, q) - np.einsum("...i,ij,...j->...", h, Ai, h)
def lawM(foot, m, r): gN = G * m / r ** 2; return (gN / 2 + np.sqrt(gN ** 2 / 4 + gN * AU[foot])) * r ** 2 / G    # g^2/(a0+g) = gN
def law_ln(foot, y, r=RALL): return np.log(lawM(foot, Mb(r) * math.exp(y), r) / 1e11)
def ref():
    out = {}; h = 67.4e-3; rc = 3 * h * h / (8 * math.pi * G); nf = lambda x: np.log1p(x) - x / (1 + x); pr = lambda y: (y / .1) ** 2
    for k in SET:
        for f in AK: out[k, f, "law"] = min(chi(k, law_ln(f, y)) + pr(y) for y in np.arange(-.4, .4, .002))
        def g(p): y, l, lc = p; M = 10 ** l; c = math.exp(min(lc, 5)); Rv = (3 * M / 800 / math.pi / rc) ** (1 / 3); return chi(k, np.log((Mb(RALL) * math.exp(y) + M * nf(RALL * c / Rv) / nf(c)) / 1e11)) + pr(y)
        z = min((minimize(g, (0, a, b), method="Nelder-Mead", options=dict(maxiter=6000, xatol=1e-6, fatol=1e-8)) for a in (11.6, 12, 12.4) for b in (1.5, 2.5, 3.5)), key=lambda z: z.fun); out[k, "nfw"] = float(z.fun); out[k, "nfwp"] = [math.exp(z.x[0]), 10 ** z.x[1] / 1e12, math.exp(z.x[2])]
    return out
def sample(foot, mu, th, y, fine):
    M = M80 * math.exp(y); rM = math.sqrt(G * M / AU[foot]); m = mu * rM / 1000; lr = np.log(RALL / rM); prof, info = [], []
    W0 = 1 / .03 + np.exp(np.linspace(math.log(.004), math.log(400), 800 if fine else 420)); FR = np.arange(.4, 1.001, .1) if fine else (1, .9, .8, .65, .5); h = .01
    for fr in FR:
        for w in W0:
            K._buf[:, 0] = 0; e = K.ends(w, m, th, fr, h); n = int((K._buf[:, 0] > 0).sum())
            for X, Rend, rc, sh, *_ in e:
                if X > 150: continue
                prof.append(np.where(lr < math.log(Rend), np.minimum(np.interp(lr, np.log(K._buf[:n, 0]), K._buf[:n, 1]), 1 + X), 1 + X)); info.append((X, rc * rM, sh * rM if sh > 0 else -1, Rend * rM, fr))
    return M, np.log(np.array(prof) * M / 1e11), np.array(info)
def fixes(foot, y, M, L):
    """readings of the ordinary matter's profile"""
    b = Mb(RALL) * math.exp(y); mult = np.log(lawM(foot, b, RALL) / lawM(foot, M, RALL)); S = np.exp(L) * 1e11
    return {"page": L + mult, "none (point)": L, "only the ordinary mass itself": np.log(np.maximum(S - (M - b), 1e9) / 1e11), "whole law difference, added": np.log(np.maximum(S + lawM(foot, b, RALL) - lawM(foot, M, RALL), 1e9) / 1e11)}
def job(a):
    foot, mu, th, y, fine = a; M, L, I = sample(foot, mu, th, y, fine); o = {}
    for nm, q in fixes(foot, y, M, L).items():
        for k in SET:
            c = chi(k, q) + (y / .1) ** 2
            for cut, ok in (("", np.ones(len(I), bool)), (" one piece", I[:, 2] < 0), (" shell", I[:, 2] > 0), (" X>=15", I[:, 0] >= 15), (" X<=5.41", I[:, 0] <= 5.41)):
                if ok.any(): i = np.flatnonzero(ok)[c[ok].argmin()]; o[k, nm + cut] = (float(c[i]), y, *I[i], *(float(np.exp(q[i][j])) for j in (6, 12)))
    j = np.flatnonzero((abs(I[:, 0] / 20 - 1) < .03) & (I[:, 4] == 1)); o["X20"] = [(float(I[i, 0]), float(I[i, 1]), float(np.exp(fixes(foot, y, M, L)["page"][i, 12]))) for i in j[:3]]
    return (foot, mu, th, fine), o
if __name__ == "__main__":
    P = lambda *a: print(*a, flush=True); rf = ref()
    P("D", np.round(np.exp(D13), 2), "\ns", np.round(s13, 3)); P("outer", np.round(np.exp(outer()[0]), 2), np.round(np.sqrt(np.diag(outer(0)[1])), 3)); P("references", {" ".join(k): np.round(v, 2).tolist() for k, v in rf.items()})
    page = {("canonical", 6.3, .95): (.73, 1.41), ("canonical", 6.3, .5): (1.60, 2.87), ("canonical", 8, .5): (2.13, 3.27), ("canonical", 10, .8): (2.05, 3.18), ("alt", 6.3, .95): (.56, 1.30), ("alt", 6.3, .5): (1.50, 2.82), ("alt", 8, .5): (2.11, 3.25), ("alt", 10, .8): (2.02, 3.17)}
    for t in (.95, .5, .8, .25): K.outside(t)
    sets = list(page) + [(f, 10, .25) for f in AK]
    todo = [(*k, float(y), 0) for k in sets for y in np.arange(-.28, .29, .04)] + [(*k, float(y), 1) for k in page for y in np.arange(-.12, .17, .02)]
    best = {}
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 3) as p:
        for key, o in p.imap_unordered(job, todo, chunksize=1):
            b = best.setdefault(key, {})
            for k, v in o.items():
                if k == "X20": b.setdefault(k, []).extend(v if v and abs(v[0][0]) else []); continue
                if k not in b or v[0] < b[k][0]: b[k] = v
    for foot in AK:
        P("\n==", foot)
        for key in [k for k in sets if k[0] == foot]:
            for fine in (0, 1):
                if (*key, fine) not in best: continue
                b = best[(*key, fine)]
                for k, i in (("in", 0), ("out", 1)):
                    z = min(rf[k, "nfw"], rf[k, foot, "law"]); S = lambda v: math.sqrt(max(v[0] - z, 0)); q = b[k, "page"]
                    P("mu %g th %g %s %s: S %.2f (page %s) | y %.2f X %.1f core %.0f shell %.0f end %.0f fr %.2f M(50) %.2f M(80) %.2f" % (*key[1:], "fine" if fine else "same grid", "20-80" if k == "in" else "20-273", S(q), page.get(key, ("5 (.25)",) * 2)[i], *q[1:]))
                    P("      ", "; ".join("%s %.2f" % (n, S(b[k, n])) for n in ("none (point)", "only the ordinary mass itself", "whole law difference, added", "page one piece", "page shell", "page X>=15", "page X<=5.41") if (k, n) in b))
            P("       halos with X near 20: (X, core, M80)", [tuple(np.round(v, 2)) for v in best[(*key, 0)]["X20"][:3]])
