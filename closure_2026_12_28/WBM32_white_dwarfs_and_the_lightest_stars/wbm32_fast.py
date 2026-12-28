"""WBM32 part 1: are pairs with a white dwarf less often too fast? No model of hidden stars, no made-up sky: strong pairs only (over 6 a0, where Newton and the law agree), white-dwarf pairs against the most alike ordinary pairs.
No cut on any sign of a companion here (RUWE, images, Gaia's lists), since these would take out what is asked for.
argv: make    the table; prints counts, no speed | read   the question (refuses unless FROZEN_CRITERIA.md is committed and unchanged)
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm32_table import *
import subprocess
from scipy.spatial import cKDTree
KIND = ("white dwarf + ordinary", "white dwarf + white dwarf or very light", "ordinary + ordinary"); NN = 12


def make():
    A = np.load(B.SIDE / "stage_A.npz"); S = {k: A[k] for k in I.STAR}; F = np.load(REPO / "real_research/data/widebinaries/dr4cs1_shell/stage_F/stage_F.npz"); av = np.load(B.SIDE / "AV_sfd98.npz")["av"]; a, b, th, R = F["a"], F["b"], F["th"], F["R"]; q = th / S["parallax"][a]; m = (q > .28) & (q < 32) & (th >= ANG) & (S["parallax"][a] > 1000 / 310); a, b, th, R = a[m], b[m], th[m], R[m]; rd = ridge(S)
    G, c, p, e = [np.stack([S[k][a], S[k][b]], 1).astype(float) for k in ("phot_g_mean_mag", "bp_rp", "parallax", "parallax_error")]; d = (1e3 / p).mean(1); MG = G - 5 * np.log10(d / 10)[:, None]; k = np.isfinite(c).all(1) & ((p / e).min(1) > 20) & (d < 300) & (abs(p[:, 0] - p[:, 1]) < 4 * np.hypot(e[:, 0], e[:, 1])) & (abs(S["b"][a]) > 10) & (av[a] < .5) & (av[b] < .5) & ~(R >= .01) & ~((MG < 4) & (c > .95)).any(1); a, b = a[k], b[k]
    use = np.unique(np.r_[a, b]); T = {x: A[x][use] for x in COLS}; T["source_id"] = A["source_id"][use]; T["bias"] = L.bias(T); a, b = np.searchsorted(use, a), np.searchsorted(use, b); sw = T["phot_g_mean_mag"][a] > T["phot_g_mean_mag"][b]; a, b = np.where(sw, b, a), np.where(sw, a, b); D = B.build(T, a, b, np.full(len(a), np.nan)); g = lambda x: np.stack([T[x][a], T[x][b]], 1).astype(float)
    G, c = g("phot_g_mean_mag"), g("bp_rp"); MG = G - 5 * np.log10(D["d"] / 10)[:, None]; wd = is_wd(MG, c); lt = (MG > 11.1) & ~wd; M = np.where(wd, wd_mass(MG, c, rd), L.mass(MG)); Mt = M.sum(1); vc = B.vc_kms(Mt, D["s"]); err = 4.74047e-3 * D["d"] * np.sqrt(.5 * (D["ca"] + D["cd"])) / vc; gN = P.G * Mt * P.MSUN / (D["s"] * P.KAU) ** 2; kind = np.where(wd.sum(1) == 0, np.where(lt.any(1), 9, 2), np.where((wd.sum(1) == 1) & ~lt.any(1), 0, 1))
    k = (err < .10) & (gN > 6 * L.W.A0["alt"]) & (D["s"] > .3) & (D["s"] < 30) & (~wd | ((M > .45) & (M < 1.25))).all(1) & (kind < 9) & (D["hasrv"] | (40 * D["th"] / 206264.8 / vc < .1)); host = np.where(wd[:, 0], MG[:, 1], MG[:, 0])                   # brightness of the ordinary star (of the brighter one in ordinary pairs)
    o = dict(kind=kind, s=D["s"], d=D["d"], err=err, M=Mt, host=host, ruwe=np.where(wd, 0, g("ruwe")).max(1), u=np.hypot(*D["dv"].T) / vc, lim=np.sqrt(10 / Mt)); np.savez(OUT / "locked_fast.npz", **{x: v[k] for x, v in o.items()}); [print("   %-42s %6d strong pairs, middle %3.0f pc, %.2f kAU, error %.3f, RUWE over 1.1 in %.3f" % (nm, (kind[k] == j).sum(), np.median(D["d"][k][kind[k] == j]), np.median(D["s"][k][kind[k] == j]), np.median(err[k][kind[k] == j]), (o["ruwe"][k][kind[k] == j] > 1.1).mean())) for j, nm in enumerate(KIND)]


def match(z, w, q=None, by_light=1):
    """the NN most alike ordinary pairs of every white-dwarf pair: distance, separation, brightness of the ordinary star (steps of 25 and 40 per cent and 0.7 mag). Pairs without an ordinary star have no such brightness: distance and separation only. NOT the stated error: a bright star with a large one hides a companion, so that would pick out what is asked for"""
    X = lambda k: np.stack([np.log(z["d"][k]) / .25, np.log(z["s"][k]) / .4, z["host"][k] / .7 * by_light], 1); o = np.flatnonzero((z["kind"] == 2) & (q if q is not None else True)); r, i = cKDTree(X(o)).query(X(w), NN); return o[i], r


def noisy(z, m, w, rng):
    """the twins' speeds with the white-dwarf pair's larger error put on top"""
    x = np.sqrt(np.maximum(z["err"][w][:, None] ** 2 - z["err"][m] ** 2, 0)); return np.hypot(z["u"][m] + x * rng.standard_normal(m.shape), x * rng.standard_normal(m.shape))


def read():
    g = lambda *a: subprocess.run(["git", "-C", str(HERE), *a, "--", "FROZEN_CRITERIA.md"], capture_output=True, text=True).stdout.strip(); assert g("log", "--oneline", "-1") and not g("status", "--porcelain"), "rules not committed"
    z = dict(np.load(OUT / "locked_fast.npz")); rng = np.random.default_rng(32); W_ = {}
    for j in (0, 1):
        for nm, xf, q in (("main", 1.3, None), ("from 1.2", 1.2, None), ("from 1.5", 1.5, None), ("from 1.7", 1.7, None), ("RUWE of ordinary stars under 1.4", 1.3, z["ruwe"] < 1.4), ("RUWE of ordinary stars under 1.1", 1.3, z["ruwe"] < 1.1), ("nearer than 120 pc", 1.3, z["d"] < 120), ("120 pc and farther", 1.3, z["d"] >= 120), ("separation under 1 kAU", 1.3, z["s"] < 1), ("1 kAU and over", 1.3, z["s"] >= 1)):
            w = np.flatnonzero((z["kind"] == j) & (q if q is not None else True)); m, r = match(z, w, q, j == 0); um = noisy(z, m, w, rng); s = np.median(z["u"][w]) / np.median(um); n = int((z["u"][w] / s > xf).sum()); t = um > xf; e = t.mean(1).sum(); use, cnt = np.unique(m, return_counts=True); ee = np.sqrt((cnt[z["u"][use] > xf] ** 2.).sum()) / NN; ratio = n / max(e, 1e-9); er = np.sqrt(max(n, 1) / e ** 2 + (ratio * ee / e) ** 2); lo = np.sqrt(e + ee ** 2)
            print("%-40s %-34s %5d pairs: too fast %3d, their twins foretell %.1f +- %.1f | ratio %.2f +- %.2f | from 1: %.1f errors, from 1/2: %.1f | middle speed over the twins' %.3f" % (KIND[j], nm, len(w), n, e, ee, ratio, er, (n - e) / lo, (n - e / 2) / np.sqrt(e / 2 + ee ** 2 / 4), s)); W_[j, nm] = (n, e, ee)
    n, e, ee = W_[0, "main"]; a, h = (n - e) / np.sqrt(e + ee ** 2), (n - e / 2) / np.sqrt(e / 2 + ee ** 2 / 4); print("WORD of part 1:", "THE FAST PAIRS GO WITH THE HIDDEN STARS" if a <= -3 and abs(h) < 2.5 else "THE FAST PAIRS DO NOT GO WITH THE HIDDEN STARS" if a > -2 and h >= 3 else "CANNOT TELL")


if __name__ == "__main__": {"make": make, "read": read}[sys.argv[1]]()
