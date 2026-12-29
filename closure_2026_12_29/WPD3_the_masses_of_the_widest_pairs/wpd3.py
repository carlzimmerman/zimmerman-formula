"""WPD3: WPD2's test with each star weighed by BMS1's scale of Gaia DR4's double-lined binaries. argv: SEED (50 draws) | rows | sum
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; from pathlib import Path
sys.dont_write_bytecode = True; HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE.parent / "WPD2_hidden_stars_left_free"))
from wpd2 import *
B = np.array([[1.8, -.098, .062], [3.5, -.143, .039], [4.5, -.118, .021], [5.5, -.077, .019], [6.5, -.098, .027], [7.5, -.001, .026], [8.5, .090, .024]])      # BMS1: M_G, ln r, error
Z = np.load(REPO / "_external_data" / "wbm33" / "table.npz"); assert np.array_equal(Z["id1"], D["id1"]); MG = Z["MG"]; M = np.stack([Z["M1"], Z["M2"]], 1); assert np.allclose(M.sum(1), D["M"])
V = np.load(REPO / "_external_data" / "wbm33" / "locked_motion.npz")["dv"]; ALL = np.arange(N)


def f_of(lr, faint=False):
    """each pair's true mass over ours"""
    r = np.exp(np.interp(MG, B[:, 0], lr)); r = np.where(MG > 7.5, 1., r) if faint else r; return (r * M).sum(1) / M.sum(1)


def go(f, T, full=False):
    c = cells(V, ALL, K2, 1 / np.sqrt(f)); n = np.bincount(c[c >= 0], minlength=NC).astype(float)
    if full: C, law = ceiling(n, T); return C, law["can"], law["alt"]
    S = T["strangers"][None]; b = lnl(n, np.r_[T["newton"], S])[0]; return [2 * (b - lnl(n, np.r_[T[x], S])[0]) for x in ("can", "alt")]


def row(t, f, T): print("%-34s mean mass factor %.3f (10 to 90 per cent %.3f to %.3f) | ceiling %.2f | misfit %.1f / %.1f" % (t, f.mean(), *np.quantile(f, [.1, .9]), *go(f, T, True)), flush=True)


if __name__ == "__main__":
    a = sys.argv[1]; one = np.ones(N)
    if a == "rows":
        T = tables(); row("as WPD2 (must be 1.21, 26.9 / 35.6)", one, T); row("main", f_of(B[:, 1]), T); row("faint as before", f_of(B[:, 1], True), T); row("Sun only", one / 1.039, T); row("main, steep sizes", f_of(B[:, 1]), tables("steep"))
    elif a == "sum":
        X = np.concatenate([np.load(OUT2 / ("wpd3_%d.npy" % s)) for s in range(4)])
        for i, t in enumerate(("main", "faint as before")):
            for j, l in enumerate(("canonical", "alt")): x = X[:, i, j]; print("%-16s %-9s %d draws: misfit 5/50/95 per cent %s, over 9 in %.3f" % (t, l, len(x), np.round(np.quantile(x, [.05, .5, .95]), 1), (x > 9).mean()))
    else:
        T = tables(); rng = np.random.default_rng([33, int(a)]); L = B[:, 1] + B[:, 2] * rng.standard_normal((50, 7)); np.save(OUT2 / ("wpd3_%s.npy" % a), np.array([[go(f_of(q), T), go(f_of(q, True), T)] for q in L]))
