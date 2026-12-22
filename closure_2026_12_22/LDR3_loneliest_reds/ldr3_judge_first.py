"""LDR3 the judge: one law level for all sizes against simulated halos. No speed is read here. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import json, os; import numpy as np; from scipy.stats import chi2
H3 = os.path.dirname(os.path.abspath(__file__)); T3 = os.path.join(H3, "tmp"); EB = np.array([10.3, 10.6, 10.9, 11.1, 11.3, 11.8]); NE = 5; USE = dict(A=range(5), B=range(5), C=range(1, 5)); FT = ("canonical", "alt")
SYS, LEV, LO, HI = .08, .15, np.log(.65), np.log(1.05)      # per-size error common to the samples; the halos' level; the law's level from stars alone to stars and 0.9 of gas
def halos(f, no="0", ar="2650", cut="-11"):
    o = {}
    for n in "ABC":
        p = os.path.join(T3, f"q_sim_{n}_{no}_{ar}_{cut}.json")
        if os.path.exists(p): q = np.array(json.load(open(p))[f]["q"]); o[n] = (q[:, 0], q[:, 1:].std(1))
    return o
def cov(er, names, extra=None):
    ix = [b for n in names for b in USE[n]]; e = np.concatenate([er[n] for n in names]); C = np.diag(e ** 2) + SYS ** 2 * np.equal.outer(ix, ix); return C if extra is None else C + extra
def judge(y, er, f, no=("0", "0.1"), ar="2650", cut="-11"):
    """chi-square of the law at its best level inside [0.65, 1.05], and of the halos with a level known to 15 per cent, the better of two amounts of noise in the star masses"""
    names = [n for n in "ABC" if n in y]; v = np.concatenate([y[n] for n in names]); C = np.linalg.inv(cov(er, names)); u = np.ones(len(v)); L = float(np.clip((u @ C @ v) / (u @ C @ u), LO, HI)); free = float((u @ C @ v) / (u @ C @ u)); a = float((v - L) @ C @ (v - L)); best = None
    for n_ in no:
        H = halos(f, n_, ar, cut); m = np.concatenate([H[n][0] for n in names]); s = np.concatenate([H[n][1] for n in names]); ix = np.array([b for n in names for b in USE[n]]); K = np.linalg.inv(cov(er, names, np.outer(s, s) * np.equal.outer(ix, ix) + LEV ** 2)); b = float((v - m) @ K @ (v - m)); best = (b, n_) if best is None or b < best[0] else best
    d = best[0] - a; pa, pb = float(chi2.sf(a, len(v) - 1)), float(chi2.sf(best[0], len(v))); w = "NEITHER FITS" if pa < .01 and pb < .01 else "LAW'S LEVEL" if d >= 9 and pa > .01 else "ORDINARY HALOS" if d <= -9 and pb > .01 else "CANNOT TELL"; return dict(word=w, D=d, law=a, halo=best[0], noise=best[1], level=float(np.exp(L)), free=float(np.exp(free)), efree=float((u @ C @ u) ** -.5), pl=pa, ph=pb, n=len(v))
