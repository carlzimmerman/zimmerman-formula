"""WBM20 step 5: what the companions of the census do where Gaia does not see them. For each star of a list one made-up companion, drawn evenly in ln a and q; its orbit is followed over 66 (DR4) and 34 months (DR3) of visits.
Kept: is it seen as a star of its own, is the image double, how much is the one-star fit disturbed (RUWE), what false motion, how much does the motion change from DR3 to DR4, how much heavier is the star. The population is put on as weights, so one library serves every population.
argv: signs U|R  the census's population against the real signs of hidden stars (RUWE 1.1 to 1.4, changed motions, too fast pairs). Real speeds enter only as the share of pairs above 1.2 and 1.5 times circular, on record since WBM6.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm20_fit import *
SC = RC1.Scale(); T4, T3, NV = 5.5, 34 / 12, 40; ALO, AHI = .5, 6000.
_mg = np.linspace(0, 17, 1701); _lm = np.interp(_mg, *(lambda x: (RC1.mg_of_mass_ext(x)[::-1], np.log(x[::-1])))(np.geomspace(.076, 3, 3000))); mass = lambda M: np.exp(np.interp(M, _mg, _lm))


def orbit(a, q, m, g):
    """the companion's place around the star, orbit size 1 (east, north) at visits; straight paths through both spans: left-over variance per visit, motion per year in DR4 and in DR3; distance on the sky at the middle"""
    n = len(a); P = np.sqrt(a ** 3 / (m * (1 + q))); e = np.where(P < 12 / 365.25, 0, .95 * g.random(n) ** .7); ci, Om, om, M0 = g.uniform(-1, 1, n), *g.uniform(0, 2 * np.pi, (3, n)); c, s, C, S = np.cos(om), np.sin(om), np.cos(Om), np.sin(Om); A, B_, F, G = c * C - s * S * ci, c * S + s * C * ci, -s * C - c * S * ci, -s * S + c * C * ci
    t, psi = np.sort(g.uniform(0, T4, (n, NV)), 1), g.uniform(0, np.pi, (n, NV))

    def at(t):
        M = np.mod(M0[:, None] + 2 * np.pi * t / P[:, None] + np.pi, 2 * np.pi) - np.pi; E = M + .85 * e[:, None] * np.sign(M)
        for _ in range(8): E = E - (E - e[:, None] * np.sin(E) - M) / (1 - e[:, None] * np.cos(E))
        x, y = np.cos(E) - e[:, None], np.sqrt(1 - e[:, None] ** 2) * np.sin(E); return B_[:, None] * x + G[:, None] * y, A[:, None] * x + F[:, None] * y
    x, y = at(t); sn, cs = np.sin(psi), np.cos(psi); w = x * sn + y * cs; X = np.stack([sn, cs, (t - T4 / 2) * sn, (t - T4 / 2) * cs], -1); out = []
    for span in (T4, T3): k = (t < span)[..., None] * 1.; Y = X * k; z = np.linalg.solve(np.einsum("nki,nkj->nij", Y, X) + 1e-9 * np.eye(4), np.einsum("nki,nk->ni", Y, w)[..., None])[..., 0]; out.append(z[:, 2:]); r = w - np.einsum("nki,ni->nk", X, z) if span == T4 else r
    u, v = at(np.full((n, 1), T4 / 2)); return (r ** 2).sum(1) / (NV - 4), out[0], out[1], np.hypot(u[:, 0], v[:, 0]), P


def library(d, s, MG, G, g, chunk=60000):
    """one companion for each star: d (pc), s (kAU) of its pair, MG and G as seen (light of both)"""
    n = len(d); O = {k: np.empty(n) for k in ("lP", "q", "a", "rho", "dG", "G2", "w2", "up", "m")}; O["mu"], O["dmu"] = np.empty((n, 2)), np.empty((n, 2))
    for c in range(0, n, chunk):
        k = slice(c, c + chunk); N = len(d[k]); a = np.exp(g.uniform(np.log(ALO), np.log(AHI), N)); q = g.uniform(.1, 1, N); M1 = MG[k].copy(); ml = mass(M1); var, m4, m3, r, P = orbit(a, q, ml, g); am = a * 1e3 / d[k]; rho = r * am / 1e3; far = rho > .4  # farther than this the companion's light lies outside the star's own image
        for _ in range(12): l = np.where(far, 0, 10 ** (-.4 * (RC1.mg_of_mass_ext(q * mass(M1)) - M1))); l = np.where(np.isfinite(l), l, 0); M1 = MG[k] + 2.5 * np.log10(1 + l)
        m1 = mass(M1); mg2 = RC1.mg_of_mass_ext(q * m1); f = am * (l / (1 + l) - q / (1 + q)); O["w2"][k] = var * f ** 2 / SC.sig_eff(G[k]) ** 2; O["mu"][k] = m4 * f[:, None]; O["dmu"][k] = (m3 - m4) * f[:, None]; O["up"][k] = m1 * (1 + q) / ml
        for nm, v in (("lP", np.log10(P * 365.25)), ("q", q), ("a", a), ("rho", rho), ("dG", mg2 - M1), ("G2", mg2 + 5 * np.log10(d[k] / 10)), ("m", ml)): O[nm][k] = v
    O["s"] = s; return O


def rate(O, p):
    """expected number of companions each draw stands for (a, q, mass and separation as in wbm20_fit.Sky.rate)"""
    F0, al, c, mu, sd, ga, tw = p[:7]; f = F0 * (O["m"] / .6) ** al * (O["s"] / 5) ** c * np.exp(-.5 * ((O["lP"] - mu) / sd) ** 2) / (sd * np.sqrt(2 * np.pi)) * 1.5 / np.log(10); g = (1 - tw) * (ga + 1) * O["q"] ** ga / (1 - .1 ** (ga + 1)); return np.log(AHI / ALO) * .9 * f * (g + tw * 10 * (O["q"] > .9)) * (O["a"] < STAB * O["s"] * 1e3)


def passes(O, p, core, KR=1.5, ipd=(.15, 4.)):
    """chance that such a star stays in our lists: not seen as two, image not double, RUWE below 1.4; and its RUWE"""
    ru = np.sqrt(core ** 2 + KR * O["w2"]); seen = ndtr((p[7] + p[8] * np.log2(np.maximum(O["rho"], 1e-3)) - O["dG"]) / p[9]) * (O["G2"] < 20.5); return (1 - seen) * ~((O["rho"] > ipd[0]) & (O["dG"] < ipd[1])) * (ru < 1.4), ru


if __name__ == "__main__":
    smp = sys.argv[2]; Z = np.load(REPO / "_external_data" / "wbm6" / "signs.npz"); W_ = np.load(REPO / "_external_data" / "wbm_shared" / "pairs.npz"); pre = {k: W_["%s_main|%s" % (smp, k)] for k in ("sep_kAU", "d_pc", "M1_msun", "M2_msun", "v_perp_kms")}; G = Z[smp + "_phot_g_mean_mag"]; n = len(G); real = Z[smp + "_ruwe"]; cv = Z[smp + "_covchange"]; d, s = pre["d_pc"], pre["sep_kAU"]; vc = B.vc_kms(pre["M1_msun"] + pre["M2_msun"], s); fit_ = np.load(OUT / "fit.npz"); p0, C0 = fit_["p"], fit_["C"]; g = np.random.default_rng([20, 5]); R = 24 if smp == "U" else 14
    D, S, GG = np.tile(np.repeat(d, 2), R), np.tile(np.repeat(s, 2), R), np.tile(G.ravel(), R); O = library(D, S, GG - 5 * np.log10(D / 10), GG, g); i = np.tile(np.repeat(np.arange(n), 2), R); core = g.choice(real[real < np.quantile(real, .97)], len(D)); good = np.isfinite(cv).all((1, 2)) & (np.linalg.det(np.nan_to_num(cv)) > 0); cv = np.where(good[:, None, None], cv, 1e6 * np.eye(2)); print('pairs with a usable error of the change', round(good.mean(), 4)); L_ = np.linalg.inv(cv)[i]; chi = np.einsum("ni,nij,nj->n", O["dmu"], L_, O["dmu"]); from_noise = lambda c, line: 1 - __import__("scipy.stats", fromlist=["ncx2"]).ncx2.cdf(line, 2, np.maximum(c, 1e-6))
    pool = np.load(REPO / "_external_data" / "wbm5" / "sky_nohidden.npz")[smp + "|N"].astype(float); k = g.integers(0, len(pool), len(D)); th = g.uniform(0, 2 * np.pi, len(D)); kick = O["mu"] * (K_ := 4.74047e-3) * D[:, None] / vc[i][:, None]; base = pool[k, i] * np.sqrt((1 + (O["up"] - 1) * .5)); x = np.hypot(base * np.cos(th) + kick[:, 0], base * np.sin(th) + kick[:, 1]); lim = 1.9 * np.sqrt(5 / (pre["M1_msun"] + pre["M2_msun"]))[i] ; keep_v = x < np.maximum(lim, 2.)
    P1, P2 = from_noise(chi, 11.83), from_noise(chi, 19.33); xr = pre["v_perp_kms"] / vc; print(smp, "pairs", n, "| real shares: RUWE over 1.1, 1.2, 1.3 per star", np.round([(real > z).mean() for z in (1.1, 1.2, 1.3)], 4), "| motion changed by 3, 4 errors per pair", np.round([(Z[smp + "_chi"] > z).mean() for z in (11.83, 19.33)], 4), "| faster than 1.2, 1.5 times circular per pair", np.round([(xr > z).mean() for z in (1.2, 1.5)], 4), "; orbits and errors alone", np.round([(pool > z).mean() for z in (1.2, 1.5)], 4))

    def out(p, tag, **kw):
        # w and h are summed over both stars of every pair already, so the share of pairs that stays is 1 - (w - h) / n
        w = rate(O, p) / R; ps, ru = passes(O, p, core, **kw); ps = ps * keep_v; h = w * ps; keep = 1 - (w.sum() - h.sum()) / n; f = lambda z: z.sum() / (2 * n) / keep; F = lambda z: z.sum() / n / keep
        print("  %-34s companions per star %.2f, hidden left per pair %.3f | RUWE %.4f %.4f %.4f | changed %.4f %.4f | fast %.4f %.4f" % (tag, w.sum() / (2 * n), h.sum() / n / keep, *[f(h * (ru > z)) for z in (1.1, 1.2, 1.3)], *[F(h * z) for z in (P1, P2)], *[F(h * (x > z)) for z in (1.2, 1.5)])); return h / n / keep
    h = out(p0, "census"); print("   left per pair by orbit size (0.5-3, 3-10, 10-30, 30-100, 100-300, 300+ au)", np.round([h[(O["a"] >= a) & (O["a"] < b)].sum() for a, b in ((.5, 3), (3, 10), (10, 30), (30, 100), (100, 300), (300, 9e3))], 3), "| fast ones by size", np.round([h[(O["a"] >= a) & (O["a"] < b) & (x > 1.2)].sum() for a, b in ((.5, 3), (3, 10), (10, 30), (30, 100), (100, 300), (300, 9e3))], 4))
    out(p0, "RUWE climbs less (1.0)", KR=1.); out(p0, "RUWE climbs more (2.5)", KR=2.5); out(p0, "double images only to 2.5 mag", ipd=(.15, 2.5)); out(p0, "double images only from 0.25 arcsec", ipd=(.25, 4.)); q = p0.copy(); q[3] -= .34; q[4] += .2; out(q, "shorter, wider orbits"); q = p0.copy(); q[3] += .34; q[4] -= .2; out(q, "longer, narrower")
    c = RC1.CENTRAL; print("  record's population for comparison: normal law 5.03, 2.28, flat q"); q = p0.copy(); q[[0, 1, 2, 3, 4, 5, 6]] = .3, .4, 0, 5.03, 2.28, 0, 0; out(q, "record")
