"""WFI4 rehearsal, why the old sky reads lower than DESI's catalogue did: numbers per volume (places only, both skies) and speeds on the OLD sky only. No speed of the fresh sky is touched. kappa = 1/2, 5.41 and L* FITTED"""
from wfi4_lib import *
from astropy.io import fits
if __name__ == "__main__":
    out = []; say = lambda s: (print(s, flush=True), out.append(s)); D = fits.open(os.environ["WFI4_DESI"], memmap=True)[1].data; g = {k: np.array(D[k], float) for k in ("RA", "DEC", "Z", "LOGMSTAR", "Z_ASSIGNED_FLAG")}; ms = g["Z_ASSIGNED_FLAG"] <= 0
    say("number per 1000 cubic Mpc (H0 70) above 10.3 / 10.6 / 10.9 / 11.2 / 11.5"); T = (10.3, 10.6, 10.9, 11.2, 11.5); V = lambda a, b, A: (dc(b) ** 3 - dc(a) ** 3) * A / 41252.96 * 4 * np.pi / 3
    for a, b in ((.02, .05), (.05, .08), (.08, .11), (.02, .09), (.09, .15), (.15, .20)):
        k = (g["Z"] > a) & (g["Z"] < b); n = [np.sqrt((k & (g["LOGMSTAR"] > x)).sum() * (k & ms & (g["LOGMSTAR"] > x)).sum() / .804) / V(a, b, 2720) * 1e3 for x in T]; say(f"DESI, area 2720, redshift {a} to {b}: " + " ".join(f"{x:.4f}" for x in n))
        if b < .12:
            for nm in ("old", "fresh"): S = skycat(nm, BASE); k = (S["z"] > a) & (S["z"] < b); say(f"   SDSS {nm}: " + " ".join(f"{(k & (S['lm'] > x)).sum() / .94 / V(a, b, AREA[nm]) * 1e3:.4f}" for x in T))
    S = skycat("old", BASE); u = U(S["ra"], S["dec"]); t = cKDTree(U(g["RA"], g["DEC"])); e, i = t.query(u); m = (e * 206265 < 1.5) & (np.abs(g["Z"][i] - S["z"]) < .002); k = m & (S["z"] < .11) & (S["z"] > .02)
    for a, b in ((10.3, 10.6), (10.6, 10.9), (10.9, 11.2), (11.2, 11.7)):
        for c, nm in ((S["red"], "red"), (~S["red"], "blue")): q = k & c & (g["LOGMSTAR"][i] > a) & (g["LOGMSTAR"][i] < b); x = (S["lm"] - g["LOGMSTAR"][i])[q]; p = np.percentile(x, [16, 50, 84]); say(f"same galaxies, DESI mass {a} to {b}, {nm} ({q.sum()}): SDSS less DESI median {p[1]:+.3f}, half width {(p[2] - p[0]) / 2:.3f}")
    # share of DESI's galaxies on this sky that SDSS has, by star mass and redshift: how complete is the main sample here?
    dd = np.degrees(np.arcsin(np.clip(U(g["RA"], g["DEC"])[:, 2], -1, 1))); ts = cKDTree(u); far = ts.query(U(g["RA"], g["DEC"]))[0]; inn = np.array(ts.query_ball_point(U(g["RA"], g["DEC"]), np.radians(.3), return_length=True)) > 12; es, js = ts.query(U(g["RA"], g["DEC"])); hit = (es * 206265 < 1.5) & (np.abs(S["z"][js] - g["Z"]) < .003)
    for a, b in ((.02, .05), (.05, .08), (.08, .11)): say(f"share of DESI's measured galaxies inside the SDSS area that SDSS has, redshift {a} to {b}, star mass 10.0 / 10.3 / 10.6 / 10.9 / 11.2 / 11.5: " + " ".join(f"{hit[q].mean():.3f}" for q in [inn & ms & (g['Z'] > a) & (g['Z'] < b) & (g['LOGMSTAR'] > x) & (g['LOGMSTAR'] < x + .3) for x in (10., 10.3, 10.6, 10.9, 11.2, 11.5)]))
    k = np.isin(np.arange(len(g["Z"])), i[m]); say(f"galaxies of DESI's catalogue inside the SDSS area by neighbours: {inn.mean():.3f} of all; implied overlap {inn.mean() * 2720:.0f} square degrees (area taken for the old sky 2200)")
    open(os.path.join(HERE, "wfi4_why.out"), "w").write("\n".join(out) + "\n")
