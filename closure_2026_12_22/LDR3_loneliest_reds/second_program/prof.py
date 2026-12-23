"""Number profile: smooth break at 200 kpc between two powers, fitted to chance-free, completeness-corrected counts from 30 kpc to 1 Mpc; or one power inside 300 kpc."""
from core import *
RB, SB = 200., 2.; WIDE = np.r_[np.exp(np.linspace(np.log(30), np.log(300), 11)), 400, 550, 750, 1000]
_R = np.exp(np.linspace(np.log(29.), np.log(1050.), 60)); G1, G2 = np.arange(.8, 3.41, .1), np.arange(1.4, 4.61, .1)
def ringmodel(p, edges):
    n = dens(p); x = np.linspace(0, 1, 401); S = []
    for R in _R: tm = np.arccosh(1e5/R); t = tm*x**2; r = R*np.cosh(t); S.append(np.trapz(n(r)*r*2*x*tm, x))
    q = np.array(S)*_R**2; lr = np.log(_R); cum = np.r_[0, np.cumsum((q[1:] + q[:-1])/2*np.diff(lr))]; return np.diff(np.interp(np.log(edges), lr, cum))
_T = None
def fitbreak(y, e, edges=WIDE):
    global _T
    if _T is None: _T = np.array([[ringmodel((a, b, RB, SB), edges) for b in G2] for a in G1])
    A = (_T*y/e**2).sum(2)/(_T**2/e**2).sum(2); c2 = (((A[..., None]*_T - y)/e)**2).sum(2); i, j = np.unravel_index(c2.argmin(), c2.shape); w = np.exp(-(c2 - c2.min())/2); w /= w.sum()
    m1, m2 = (w.sum(1)*G1).sum(), (w.sum(0)*G2).sum(); return (float(m1), float(m2), RB, SB), (np.sqrt((w.sum(1)*(G1 - m1)**2).sum()), np.sqrt((w.sum(0)*(G2 - m2)**2).sum())), c2.min()
if __name__ == "__main__":
    import s5_profile as s5
    P = Log("prof"); out = {}
    for nm in "BCAOWM":
        w = s5.pick(nm, limit="p90", window=False, rr=(30., 1000.)); y, e, _, _ = s5.counts(w, WIDE); p, dp, c2 = fitbreak(y, e); out[nm] = np.array(p); P("%s: 3-D slopes %.2f +- %.2f inside, %.2f +- %.2f outside 200 kpc, chi2 %.1f for %d" % (nm, p[0], dp[0], p[1], dp[1], c2, len(y) - 3))
        for t, (lo, hi) in enumerate(((10.3, s5.CUT[nm][0]), s5.CUT[nm], (s5.CUT[nm][1], 11.8))):
            y, e, _, _ = s5.counts(w, WIDE, (w["m"] >= lo) & (w["m"] < hi)); p, dp, c2 = fitbreak(y, e); out["%s%d" % (nm, t)] = np.array(p); P("     star mass %.2f-%.2f: %.2f +- %.2f, %.2f +- %.2f, chi2 %.1f" % (lo, hi, p[0], dp[0], p[1], dp[1], c2))
        g = s5.powfit(*s5.counts(s5.pick(nm, limit="p90", window=False), s5.FE)[:2], s5.FE)[0] + 1; out["one_" + nm] = np.array([g]); a0 = A0["canonical"]
        for q, t in (((g,), "one power %.2f" % g), (tuple(out[nm]), "break")): T = table(q, a0); P("     %s: law's speed for 3e11 suns at 60, 120, 240 kpc" % t, np.round([np.exp(np.interp(np.log10(3e11), LM, r)) for r in rows(T, np.array([60., 120., 240.]))], 1))
    np.savez(os.path.join(CACHE, "prof.npz"), **out)
