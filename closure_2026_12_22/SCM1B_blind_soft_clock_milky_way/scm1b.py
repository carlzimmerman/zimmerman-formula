#!/usr/bin/env python3
"""SCM1B: blind second count of SCM1. Can the clock that is soft where it is held be the Milky Way's halo, 20 to 80 kpc?
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.  Usage: scm1b.py [--sabotage]"""
import sys, os, csv, json, pickle, importlib.util, time, numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize
import solver as sv
ROOT = os.path.dirname(os.path.dirname(sv.HERE)); MW = os.path.join(ROOT, "closure_2026_11_14/MWM1_desi_dr2_mw_mass")
sp = importlib.util.spec_from_file_location("raw1", os.path.join(ROOT, "closure_2026_11_12/RAW1_halo_stars_direct/raw1_model.py"))
raw = importlib.util.module_from_spec(sp); sp.loader.exec_module(raw)
G, MS, K = raw.G, raw.MSUN, raw.KPC
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
TH = (0.95, 0.8, 0.5, 0.4, 0.25); MU = (3.5, 5, 6.3, 7, 8, 10, 16); ASK = (6.3, 7, 8, 10)
R = np.r_[np.arange(20, 81, 5), 82.].astype(float)          # 13 radii and the independent survey's 82 kpc
Y = np.arange(-0.28, 0.281, 0.04)
RS = np.exp(np.arange(-0.7, 4.1, 0.01))
CEN = ("census", "rc", "hot")

def bary(cen, foot):                                        # ordinary mass inside R, and inside 80 kpc (Msun)
    s, g = np.array([raw.M_parts(r) for r in R]).T / MS
    if cen == "rc": s = s * raw.MSTAR_RC[foot] / raw.MSTAR_CENSUS
    m = s + g + (4.3e10 * (R / 250) ** 1.5 if cen == "hot" else 0)
    return m, m[12]
def lawmass(mb, a0):                                        # g^2/(a0+g) = g_N, mass seen inside R
    gn = G * mb * MS / (R * K) ** 2 / a0; return (gn + np.sqrt(gn**2 + 4 * gn)) / 2 * a0 * (R * K) ** 2 / G / MS

def solve(cen, foot, th, mu, y, rs=RS, h=0.005):
    """all halos: columns fraction, core end, shell start, shell end (kpc), X, dip, ln mass at R, y"""
    sv.use(th); a0 = A0[foot]; mb, m80 = bary(cen, foot); M = m80 * np.exp(y); rM = np.sqrt(G * M * MS / a0) / K
    o = sv.halos(mu * rM / 1000, R / rM, rs, h=h); o[:, 1:4] *= rM
    o[:, 6:] = np.log(o[:, 6:] * M * lawmass(mb * np.exp(y), a0) / lawmass(np.full(R.size, M), a0))
    return np.c_[o, np.full(len(o), y)]
def job(a): return a, np.vstack([solve(*a, y) for y in Y])

# ---- data
DJ = json.load(open(os.path.join(MW, "mwm1_results.json")))
T4 = {}
for q in csv.DictReader(open(os.path.join(MW, "mwm1_published_numbers.csv"))):
    if q["quantity"].startswith("log10M_") and q["r_kpc"].isdigit(): T4[q["quantity"][7:], int(q["r_kpc"])] = (float(q["err_minus"]) + float(q["err_plus"])) / 2
l10 = np.log(10)
def data(kind="main"):
    """index into R, ln mass, error"""
    tr = {"RRL": "RRL", "BHB": "BHB"}.get(kind, ""); D, s = [], []
    for r in range(20, 81, 5):
        v = np.log([x * 1e11 for k, x in DJ["data"][str(r)]["nimble"].items() if k.endswith(tr)])
        D.append(v.mean()); s.append(np.hypot(T4[tr or "all", r] * l10, v.std(ddof=1)))
    ix, D, s = np.arange(13), np.array(D), np.array(s)
    if kind == "LMC": D = D + np.where(R[:13] >= 50, np.log(0.8), 0)
    if kind == "LAMOST":
        m, e = np.array([5.23, 4.69, 4.51, 4.72]), np.array([.66, .25, .67, .41]); k = R[:13] <= 60
        ix = np.r_[ix[k], 13]; D = np.r_[D[k], np.log(4.78e11)]; s = np.r_[s[k], np.hypot((e / m).mean(), np.log(m).std(ddof=1))]
    if kind == "40-80": k = R[:13] >= 40; ix, D, s = ix[k], D[k], s[k]
    return ix, D, s
T = np.where(R > 30, np.log(R / 30) / np.log(80 / 30), 0)
class Count:
    def __init__(o, ix, D, s, sc=0.10, st=0.15):
        o.ix, o.D, o.s, o.sc, o.st = ix, D, s, sc, st; r = R[ix]
        o.C0 = np.outer(s, s) * np.exp(-np.abs(np.log(r[:, None] / r)) / np.log(2)); t = T[ix]
        o.iC = np.linalg.inv(o.C0 + sc**2 + st**2 * np.outer(t, t))     # c and t taken at their best = added to the covariance
    def chi(o, lnM, y):
        d = o.D - lnM[..., o.ix]; return np.einsum("...i,ij,...j", d, o.iC, d) + (y / 0.10) ** 2
    def ct(o, lnM):                                          # best c, t: measured masses times exp(c + t T) = predicted
        d = o.D - lnM[o.ix]; z = o.iC @ d; return -o.sc**2 * z.sum(), -o.st**2 * (T[o.ix] @ z)

def law_ref(C, cen, foot):
    mb, _ = bary(cen, foot); f = lambda y: C.chi(np.log(lawmass(mb * np.exp(y[0]), A0[foot])), y[0]); q = minimize(f, [0.], method="Nelder-Mead"); return q.fun, q.x[0]
def nfw_ref(C, cen, foot):
    mb, _ = bary(cen, foot); h = 0.6777; rc = 3 * (100 * h * 1e3 / (1e3 * K)) ** 2 / (8 * np.pi * G); fm = lambda x: np.log1p(x) - x / (1 + x)
    def lnM(p):
        M2, c = np.exp(p[0]), np.exp(p[1]); rs = (3 * M2 * MS / (800 * np.pi * rc)) ** (1 / 3) / K / c; return np.log(mb * np.exp(p[2]) + M2 * fm(R / rs) / fm(c))
    best = None
    for c0 in (3, 10, 25):
        q = minimize(lambda p: C.chi(lnM(p), p[2]) + 1e3 * max(0, abs(p[1] - 1.9) - 1.9) ** 2, [np.log(1e12), np.log(c0), 0.], method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-5, fatol=1e-6))
        if best is None or q.fun < best.fun: best = q
    return best.fun, np.exp(best.x[0]), np.exp(best.x[1]), best.x[2]

def grade(C, H, foot, cen="census", Xmax=150):
    chi = np.full((len(TH), len(MU)), np.inf); arg = {}
    for i, th in enumerate(TH):
        for j, mu in enumerate(MU):
            o = H[cen, foot, th, mu]; o = o[o[:, 4] <= Xmax]
            if not len(o): continue
            x = C.chi(o[:, 6:20], o[:, 20]); k = x.argmin(); chi[i, j] = x[k]; arg[th, mu] = o[k]
    return chi, arg
def word(S):
    a = S[:, [MU.index(m) for m in ASK]]; return "SHUT" if (a >= 5).all() else "OPEN" if (a < 3).any() else "STRAINED"
def score(C, H, foot, cen="census", Xmax=150):
    chi, arg = grade(C, H, foot, cen, Xmax); L, N = law_ref(C, cen, foot), nfw_ref(C, cen, foot); ref = min(L[0], N[0], chi.min())
    return np.sqrt(np.maximum(chi - ref, 0)), chi, arg, L, N, ref
def table(S):
    print("   theta \\ mu " + "".join("%7g" % m for m in MU))
    for i, th in enumerate(TH): print("   %10g " % th + "".join("%7.2f" % v for v in S[i]))

def main(sab):
    t0 = time.time(); fn = os.path.join(sv.W, "halos.pkl")
    if os.path.exists(fn): H = pickle.load(open(fn, "rb"))
    else:
        jobs = [(c, f, th, mu) for th in TH for c in CEN for f in A0 for mu in MU]
        with Pool(3) as p:
            p.map(sv.outside_table, TH, chunksize=1); H = dict(p.imap(job, jobs, chunksize=7))
        pickle.dump(H, open(fn, "wb"))
    ix, D, s = data(); C = Count(ix, D, s)
    if sab:                                                  # the clock's own halo as data: must not read SHUT
        for foot in A0:
            o = solve("census", foot, 0.5, 6.3, 0.); o = o[o[:, 0] == 1]; p = o[np.abs(o[:, 4] - 20).argmin()]
            S = score(Count(ix, p[6:19], s), H, foot)[0]; print("SABOTAGE", foot, "own setting S %.2f, word" % S[2, 2], word(S))
        sys.exit(1)
    print("SCM1B  data (13 radii): r, mass 1e11, error (ln)"); print("  ", " ".join("%g:%.2f:%.3f" % (r, np.exp(d) / 1e11, e) for r, d, e in zip(R, D, s)))
    print("CHECK b, core ends (53.1, 80.5, 60.0):", end=" "); sv.use(0.8)
    for M, mu in ((1e10, 6.3), (1e11, 6.3), (1e11, 10)):
        rM = np.sqrt(G * M * MS / A0["canonical"]) / K; o = sv.halos(mu * rM / 1000, np.ones(1), np.exp(np.arange(0, 4, .002))); print("%.1f" % (o[o[:, 0] == 0, 1].max() * rM), end=" ")
    print()
    for foot in A0:
        print("\n==== FOOTING", foot, " a0 %.4e" % A0[foot]); mb, m80 = bary("census", foot); law = lawmass(mb, A0[foot])[:13]
        ml = np.array([q["M_line"] for q in DJ["cases"]["FW_census/" + foot]["primary"]])
        print("CHECK a, law without edge / MWM1's line:", " ".join("%.3f" % v for v in law / 1e11 / ml), "; census inside 80 kpc %.3e" % m80)
        S, chi, arg, L, N, ref = score(C, H, foot); w = word(S)
        print("REFERENCES chi2: law without edge %.2f (y %+.3f); NFW %.2f (M200 %.2e, c %.1f, y %+.2f); least of the clock %.2f; reference %.2f" % (*L, *N, chi.min(), ref))
        print("WORD (6.3 to 10 per Mpc, all theta):", w); print("S:"); table(S); print("chi2:"); table(chi)
        ask = [MU.index(m) for m in ASK]; i, j = np.unravel_index(S[:, ask].argmin(), (len(TH), 4)); th, mu = TH[i], ASK[j]
        near = arg[th, mu]; fine = np.vstack([solve("census", foot, th, mu, y, np.exp(np.arange(-0.7, 4.1, .004)), h=0.0025) for y in near[20] + np.arange(-.03, .031, .01)])
        x = C.chi(fine[:, 6:20], fine[:, 20]); p = fine[x.argmin()]; c, t = C.ct(p[6:20])
        print("KINDEST asked setting: theta %g mu %g, S %.3f (finer grid, half the step: %.3f)" % (th, mu, S[i, ask[j]], np.sqrt(max(x.min() - ref, 0))))
        print("   core fraction %g (0 = core alone), core end %.1f, shell %.1f to %.1f kpc, X %.1f, y %+.3f, c %+.3f, t %+.3f, least pull in the gap / law %.2f" % (*p[:5], p[20], c, t, p[5]))
        print("   r        ", " ".join("%5g" % r for r in R[:13])); print("   predicted", " ".join("%5.2f" % v for v in np.exp(p[6:19]) / 1e11))
        print("   measured ", " ".join("%5.2f" % v for v in np.exp(D) / 1e11)); print("   measured, moved by c, t", " ".join("%5.2f" % v for v in np.exp(D + c + t * T[:13]) / 1e11))
        print("   missing against the measured mass", " ".join("%5.2f" % v for v in (np.exp(D) - np.exp(p[6:19])) / 1e11))
        print("   the same at y = c = t = 0, best halo of each asked mu (theta 0.5), chi2 with errors only:", end=" ")
        iC0 = np.linalg.inv(C.C0)
        for m in ASK: o = H["census", foot, .5, m]; o = o[np.abs(o[:, 20]) < 1e-9]; d = D - o[:, 6:19]; print("%g: %.1f" % (m, np.einsum("ai,ij,aj->a", d, iC0, d).min()), end="; ")
        d = D - np.log(law); print("law: %.1f" % (d @ iC0 @ d))
        print("ROWS (word, least S of the asked settings and where, refs law / NFW):")
        rows = [("RR Lyrae only", data("RRL"), {}, {}), ("horizontal-branch only", data("BHB"), {}, {}), ("masses x 0.80 from 50 kpc", data("LMC"), {}, {}), ("independent survey beyond 60", data("LAMOST"), {}, {}),
                ("stars as rotation curve", data(), {}, dict(cen="rc")), ("hot gas added", data(), {}, dict(cen="hot")), ("t +- 0.25", data(), dict(st=.25), {}), ("c +- 0.20", data(), dict(sc=.20), {}),
                ("40 to 80 kpc only", data("40-80"), {}, {}), ("X up to 60", data(), {}, dict(Xmax=60)),
                ("(no vote) no shells", None, None, None), ("(no vote) cores only at 1.0 with shell", None, None, None)]
        turned = []
        for nm, dd, k1, k2 in rows:
            if dd is None: h2 = {k: v[v[:, 0] == (0 if "no shells" in nm else 1)] for k, v in H.items() if k[:2] == ("census", foot)}; q = score(C, h2, foot)
            else: q = score(Count(*dd, **k1), H, foot, **k2)
            SS = q[0][:, ask]; a, b = np.unravel_index(SS.argmin(), SS.shape); ww = word(q[0]); turned += [nm] if ww != w and dd else []
            print("   %-40s %-9s %.2f at theta %g mu %g ; %.2f / %.2f" % (nm, ww, SS.min(), TH[a], ASK[b], q[3][0], q[4][0]))
        print("LANE WORD", foot + ":", w + (", FRAGILE" if turned else ""), "; turned by:", ", ".join(turned) or "none")
        o = solve("census", foot, 0.5, 6.3, 0.); o = o[o[:, 0] == 1]; p = o[np.abs(o[:, 4] - 20).argmin()]; q = score(Count(ix, p[6:19], s), H, foot)
        print("CHECK c, planted halo (theta 0.5, mu 6.3, X %.0f, core %.0f kpc): S at its own setting %.2f, word %s" % (p[4], p[1], q[0][2, 2], word(q[0])))
        q = score(Count(ix, np.log(law), s), H, foot); print("CHECK d, power: S if the measured masses were the law's:"); table(q[0]); print("   word", word(q[0]))
    print("\n%.0f s" % (time.time() - t0))
if __name__ == "__main__": main("--sabotage" in sys.argv)
