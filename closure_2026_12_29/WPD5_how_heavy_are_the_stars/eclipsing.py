"""WPD5 B: eclipsing binaries of DEBCat (Southworth, Keele) against our mass formula, by FROZEN_CRITERIA.md. argv: check | read | wpd3
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; from pathlib import Path
sys.dont_write_bytecode = True; HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parent / "WPD3_the_masses_of_the_widest_pairs"))
import wpd3 as X
from wpd3 import np, P, REPO
EDGES = np.array([3., 4, 5, 6, 7, 8, 9]); MID = (EDGES[1:] + EDGES[:-1]) / 2; NB = len(MID)         # BMS1's bins; the rules keep M_G 3.5 to 8.5, so the first and last are half filled
W = [l.split() for l in open(REPO / "_external_data" / "wpd5" / "debcat" / "debs.dat") if l.strip() and not l.startswith("#")]; assert {len(w) for w in W} == {28}
NAME = np.array([w[0] for w in W]); A = np.array([[float(x) for x in w[3:]] for w in W]); PDAY = A[:, 0]
c = lambda k: A[:, [k, k + 2]]; LM, EM, LR, LG, LT, LL = c(3), c(4), c(7), c(11), c(15), c(19); SYS = np.repeat(np.arange(len(A))[:, None], 2, 1); PP = np.repeat(PDAY[:, None], 2, 1)


def bc(T):
    """Andrae et al. 2018, BC_G"""
    d = T - 5772.; hot = .06 + 6.731e-5 * d - 6.647e-8 * d ** 2 + 2.859e-11 * d ** 3 - 7.197e-15 * d ** 4; cool = 1.749 + 1.977e-3 * d + 3.737e-7 * d ** 2 - 8.966e-11 * d ** 3 - 4.183e-14 * d ** 4
    return np.where(T >= 4000, hot, cool)


def stars(L, ok):
    T = 10. ** LT; ok = ok & (LT > 0) & (LM > -5) & (EM > 0) & (EM * np.log(10) <= .03) & (T >= 3300) & (T <= 8000) & (L > -5); MG = 4.74 - 2.5 * L - bc(np.clip(T, 3300, 8000)); ok &= (MG >= 3.5) & (MG <= 8.5)
    return MG[ok], (LM[ok] * np.log(10) - np.log(P.mass_of_MG(MG[ok]))), SYS[ok]


def middles(mg, y):
    b = np.digitize(mg, EDGES) - 1; return np.array([np.median(y[b == k]) if (b == k).sum() >= 4 else np.nan for k in range(NB)]), np.bincount(b, minlength=NB)


def factor(m):
    """each widest pair's true mass over ours, by r(M_G) straight between the middles of the bins and level beyond"""
    q = np.isfinite(m); r = np.exp(np.interp(X.MG, MID[q], m[q])); return (r * X.M).sum(1) / X.M.sum(1)


def read(t, L, ok, word=False):
    mg, y, s = stars(L, ok); m, n = middles(mg, y); u = np.unique(s); rng = np.random.default_rng(5); S = []
    for _ in range(2000): i = np.concatenate([np.flatnonzero(s == k) for k in rng.choice(u, len(u))]); S.append(middles(mg[i], y[i])[0])
    S = np.array(S); e = np.nanstd(S, 0); g = factor(m).mean() if np.isfinite(m).any() else np.nan; G = [factor(x).mean() for x in S if np.isfinite(x).any()]
    print("\n%s: %d stars of %d systems" % (t, len(mg), len(u)))
    for k in range(NB): print("  M_G %.0f to %.0f  %3d stars   ln r %s   (Gaia's binaries %+.3f)" % (EDGES[k], EDGES[k + 1], n[k], "%+.3f +- %.3f" % (m[k], e[k]) if np.isfinite(m[k]) else "     --      ", X.B[k + 1, 1]))
    print("  mean factor of the 772 widest pairs %.3f +- %.3f" % (g, np.std(G)))
    if word: k = np.isfinite(m).sum(); print("  WORD: %s" % ("NOT EVALUABLE" if k < 4 else "BACKS THE BINARIES" if g < .97 else "BACKS THE FORMULA" if g > .985 else "BETWEEN"))
    return m


if __name__ == "__main__":
    a = sys.argv[1]; yes = np.ones(LM.shape, bool); LRT = 2 * LR + 4 * (LT - np.log10(5772.))
    if a == "check":
        print("%d systems; Sun: BC %.3f, M_G %.3f, formula %.3f" % (len(A), bc(5772.), 4.74 - bc(5772.), P.mass_of_MG(4.74 - bc(5772.))))
        d = LG - (LM - 2 * LR + 4.438); q = np.abs(d) > .05; print("log g not as mass and radius say (over 0.05):", [(NAME[i], j + 1, round(d[i, j], 3)) for i, j in np.argwhere(q)])
        q = (LL > -5) & (LT > 0); d = np.where(q, LL - LRT, 0); print("log L not as radius and temperature say (over 0.05):", [(NAME[i], j + 1, round(d[i, j], 3)) for i, j in np.argwhere(np.abs(d) > .05)])
        print("Gaia's binaries through this program's factor() (WPD3: 0.951): %.3f" % (np.exp(np.interp(X.MG, X.B[:, 0], X.B[:, 1])) * X.M).sum(1).__truediv__(X.M.sum(1)).mean())
    elif a == "read":
        read("MAIN, as in the rules", LL, yes, True); read("row: log g over 4.2", LL, LG > 4.2); read("row: periods over 2 days", LL, PP > 2)
        L = np.where(LL > -5, LL, np.where((LR > -5) & (LT > 0), LRT, -9.99)); read("beside, NOT in the rules: missing luminosities from radius and temperature", L, yes); read("beside, NOT in the rules: the same, log g over 4.2", L, LG > 4.2)
    elif a == "wpd3":
        m, _ = middles(*stars(LL, yes)[:2]); T = X.tables(); X.row("known answer: Gaia's binaries", X.f_of(X.B[:, 1]), T); X.row("eclipsing binaries, main", factor(m), T)
