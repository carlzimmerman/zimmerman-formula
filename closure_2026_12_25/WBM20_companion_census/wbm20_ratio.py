"""WBM20 step 7: how much a hidden star adds to the ordinary-looking pairs (under 1.7 times circular) for each pair it lifts to 1.9 to 2.6, by the size of the hidden orbit. Made-up orbits only; Newton's orbits underneath (WBM5's pool). argv: U|R
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm20_hide import *
smp = sys.argv[1]; Z = np.load(REPO / "_external_data" / "wbm6" / "signs.npz"); W_ = np.load(REPO / "_external_data" / "wbm_shared" / "pairs.npz"); pre = {k: W_["%s_main|%s" % (smp, k)] for k in ("sep_kAU", "d_pc", "M1_msun", "M2_msun")}; G = Z[smp + "_phot_g_mean_mag"]; n = len(G); d, s, Mt = pre["d_pc"], pre["sep_kAU"], pre["M1_msun"] + pre["M2_msun"]; vc = B.vc_kms(Mt, s); fz = np.load(OUT / "fit.npz"); p0 = fz["p"]; g = np.random.default_rng([20, 7]); R = 24 if smp == "U" else 14
D, S, GG = np.tile(np.repeat(d, 2), R), np.tile(np.repeat(s, 2), R), np.tile(G.ravel(), R); O = library(D, S, GG - 5 * np.log10(D / 10), GG, g); i = np.tile(np.repeat(np.arange(n), 2), R); core = np.full(len(D), 1.01)
pool = np.load(REPO / "_external_data" / "wbm5" / "sky_nohidden.npz")[smp + "|N"].astype(float); k = g.integers(0, len(pool), len(D)); th = g.uniform(0, 2 * np.pi, len(D)); kick = O["mu"] * 4.74047e-3 * D[:, None] / vc[i][:, None]; b0 = pool[k, i]; b = b0 * np.sqrt(1 + (O["up"] - 1) * .5); x = np.hypot(b * np.cos(th) + kick[:, 0], b * np.sin(th) + kick[:, 1]); base = (b0[b0 < 1.7] ** 2).mean()
AE = (1, 3, 10, 30, 100, 300, 1000); SE = (2, 4, 8, 30)


def row(tag, w):
    o = "  %-26s" % tag
    for a, c in zip(SE[:-1], SE[1:]): q = (S >= a) & (S < c); u = w[q]; lo = x[q] < 1.7; E = (u * lo * (x[q] ** 2 - base)).sum() / base; T = (u * (x[q] > 1.9) * (x[q] < 2.6)).sum(); M = (u * (x[q] > 1.4) * (x[q] < 1.7)).sum(); o += " | %5.2f %5.2f %5.2f" % (E / T, E / u.sum(), M / T)
    print(o)


print(smp, "columns for the pair's separation 2-4, 4-8, 8-30 kAU: added sum per pair lifted to 1.9-2.6 | added sum per hidden star | pairs lifted to 1.4-1.7 per pair at 1.9-2.6")
w0 = rate(O, p0); ps, ru = passes(O, p0, core); w1 = w0 * ps
for a, c in zip(AE[:-1], AE[1:]): row("orbits %g-%g au" % (a, c), w1 * (O["a"] >= a) * (O["a"] < c))
row("census x response", w1); row("census, nothing taken out", w0); q = p0.copy(); q[:7] = .3, .4, 0, 5.03, 2.28, 0, 0; row("record's population", rate(O, q) * ps); row("a third left at 3-100 au", w1 * np.where((O["a"] > 3) & (O["a"] < 100), .33, 1)); row("a third left at 3-30 au", w1 * np.where((O["a"] > 3) & (O["a"] < 30), .33, 1)); row("a third left over 30 au", w1 * np.where(O["a"] > 30, .33, 1)); row("no mass ratio under 0.3", w1 * (O["q"] > .3)); row("only mass ratio under 0.4", w1 * (O["q"] < .4))
