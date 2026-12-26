"""WBM20: the record's assumed population of companions (DR4RW1 'central', used in WBM11 to WBM16) against the census. Same pairs, distances, masses; made-up companions on random orbits. Positions and brightness only.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm20_rate import *
sys.path.insert(0, str(REPO / "closure_2026_12_05" / "DR4RW1_ruwe_model_recalibrated_on_dr4")); import rw1_comp as RC1


def draw(m, sep_au, g, pop, reps=1):
    """companions of stars of mass m: projected distance (au), mass ratio, brightness of the companion (absolute), has or not"""
    C = RC1.draw_companions(np.tile(m, reps), np.tile(sep_au, reps), g, pop); n = len(C["e"]); E = C["M0"].copy()
    for _ in range(30): E = E - (E - C["e"] * np.sin(E) - C["M0"]) / (1 - C["e"] * np.cos(E))
    x, y = C["a"] * (np.cos(E) - C["e"]), C["a"] * np.sqrt(1 - C["e"] ** 2) * np.sin(E); co, so = np.cos(C["om"]), np.sin(C["om"]); r = np.hypot(x * co - y * so, (x * so + y * co) * C["ci"]); return r, C["q"], RC1.mg_of_mass_ext(C["q"] * np.tile(m, reps)), C["has"], C


if __name__ == "__main__":
    pop = RC1.CENTRAL; D, C = load(); D, T, DG = once(D, C); a, q, mh, MG = qs(D, T, DG); d = np.repeat(D["d"], 2); s = np.repeat(D["s"], 2); m = np.stack([D["M1"], D["M2"]], 1).ravel(); a, DG, T, MG = a.ravel(), DG.ravel(), T.ravel(), MG.ravel(); g = np.random.default_rng(20); R = 20; r, qq, mg2, has, _ = draw(m, s * 1e3, g, pop, R); dd, G2 = np.tile(d, R), mg2 + 5 * np.log10(np.tile(d, R) / 10); dG = mg2 - np.tile(MG, R); rho = r / dd; print("stars with a companion in the assumed population: %.3f" % has.mean())
    AB = np.array([20, 50, 100, 200, 300, 500, 1000]); print("share of stars with a companion brighter than G = 20 and at most 3 mag fainter than the star, farther than 0.8 arcsec: census / assumed")
    for lo, hi in ((0, 60), (60, 100), (100, 150), (150, 200), (200, 250), (250, 350), (350, 500)):
        k, K = (d >= lo) & (d < hi), (dd >= lo) & (dd < hi); u, U = k & (T > .8) & (DG < 3) & (DG + MG + 5 * np.log10(d / 10) < 20), K & has & (rho > .8) & (dG < 3) & (G2 < 20); print("%3d-%3d pc" % (lo, hi), " ".join("%3.0f-%3.0f au: %.4f+-%.4f/%.4f" % (x, y, (u & (a * 1e3 > x) & (a * 1e3 < y)).sum() / k.sum(), max(1, (u & (a * 1e3 > x) & (a * 1e3 < y)).sum()) ** .5 / k.sum(), (U & (r > x) & (r < y)).sum() / K.sum()) for x, y in zip(AB[:-1], AB[1:]) if y / lo > .8 or not lo))
