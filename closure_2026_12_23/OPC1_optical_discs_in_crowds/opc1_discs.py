"""OPC1 step 1: the DESI optical discs (DTF1's rebuilt speeds at 0.3 to 0.5 of the disc's edge) and how many big SDSS galaxies lie round each. Places and counts only are printed; speeds are stored, never set beside a count here.
python3 -B opc1_discs.py -> _external_data/opc1/discs.npz. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, io, contextlib, numpy as np; from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(HERE, "..", "..", "_external_data"); D1 = os.path.join(HERE, "..", "..", "closure_2026_11_19", "DTF1_desi_dr1_tully_fisher"); CC = 299792.458
def dc(z, om=.3, h=.7): g = np.linspace(0, .5, 5001); f = 1 / np.sqrt(om * (1 + g) ** 3 + 1 - om); return CC / 100 / h * np.interp(z, g, np.r_[0, np.cumsum(.5 * (f[1:] + f[:-1]) * np.diff(g))])
def u(a, b): a, b = np.radians(a), np.radians(b); return np.c_[np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)]
def cmb(z, a, b): l0, b0 = np.radians(264.021), np.radians(48.253); T = np.array([[-0.0548755604, -0.8734370902, -0.4838350155], [0.4941094279, -0.4448296300, 0.7469822445], [-0.8676661490, -0.1980763734, 0.4559837762]]); v = T.T @ np.array([np.cos(b0) * np.cos(l0), np.cos(b0) * np.sin(l0), np.sin(b0)]); return (1 + z) * (1 + 369.82 / CC * (u(a, b) @ v)) - 1
def rebuild():
    """run DTF1's own program down to its samples, writing nothing"""
    s = open(os.path.join(D1, "dtf1.py")).read(); s = s[:s.index("SAMPLES = {")]; a = sys.argv; sys.argv = ["dtf1.py", D1, os.path.join(X, "dtf1_desi_tf"), "canonical"]; n = {"__name__": "dtf1"}
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(s, "dtf1.py", "exec"), n)
    sys.argv = a; assert all(v[0] for v in n["KA"].values()); return n
if __name__ == "__main__":
    n = rebuild(); S, g = n["S"], n["gi"]; t = {k: S[k][g] for k in ("ra", "dec", "ba", "sma_sb26", "r_sma50", "g_mag_sb26", "r_mag_sb26", "group_mult", "sersic", "ebv", "flux_w1", "sga_id")}; t.update(V=n["Vobs"], eV=n["eVobs"], Ras=n["Ras"], z=n["zz"], nf=n["nfib"], inc=n["inc_g"]); k = (t["sersic"] < 2) & (t["inc"] >= 45) & (t["z"] > .012) & (t["z"] < .105); t = {q: v[k] for q, v in t.items()}; print("discs with a speed, Sersic below 2, tilt 45 and up, z .012 to .105:", len(t["V"]), "; alone in the atlas", int((t["group_mult"] == 1).sum()))
    s = np.load(X + "/sup2/sdss.npz"); D = dc(cmb(s["z"], s["ra"], s["dec"])); U = u(s["ra"], s["dec"]); BIG = 10.75; big = (s["lm"] > BIG) & (s["z"] < .125); T = cKDTree(U[big] * D[big, None]); zz = cmb(t["z"], t["ra"], t["dec"]); d = dc(zz); p = u(t["ra"], t["dec"]) * d[:, None]
    # footprint: a place counts as covered if at least 6 SDSS galaxies lie within 0.6 degrees
    F = cKDTree(U); cov = lambda q: F.query_ball_point(q, 2 * np.sin(np.radians(.6) / 2), return_length=True) >= 6; rng = np.random.default_rng(1); b = rng.normal(size=(300, 3)); b *= (rng.random(300) ** (1 / 3) / np.linalg.norm(b, axis=1))[:, None]; fr = {}
    for R in (2., 8., 16.): q = (p[:, None] + R * b[None]).reshape(-1, 3); q /= np.linalg.norm(q, axis=1)[:, None]; fr[R] = cov(q).reshape(len(p), -1).mean(1)
    # the disc's own entry: within 3 arcsec-like 6 arcsec and 300 km/s
    own = lambda i, j: (np.linalg.norm(U[big][j] - u(t["ra"][i:i + 1], t["dec"][i:i + 1]), axis=1) < 6 / 206265) & (np.abs(s["z"][big][j] - t["z"][i]) * CC < 300); N = {}
    for R in (2., 4., 8., 16.):
        L = T.query_ball_point(p, R); N[R] = np.array([len(j) - own(i, np.array(j, int)).sum() if len(j) else 0 for i, j in enumerate(L)])
    vol = lambda a, c: 4 / 3 * np.pi * (dc(c) ** 3 - dc(a) ** 3); area = cov(u(rng.uniform(0, 360, 200000), np.degrees(np.arcsin(rng.uniform(-1, 1, 200000))))).mean(); zb = np.array([.02, .04, .055, .07, .085, .1, .115]); dens = np.histogram(cmb(s["z"], s["ra"], s["dec"])[big], zb)[0] / vol(zb[:-1], zb[1:]) / area; print(f"SDSS covers {area * 41253:.0f} square degrees; big galaxies (log star mass above {BIG}) per cubic Mpc by z {zb.tolist()}:", (dens * 1e3).round(2).tolist(), "e-3")
    t.update(zc=zz, D=d, **{f"N{int(R)}": N[R] for R in N}, **{f"f{int(R)}": fr[R] for R in fr}); os.makedirs(X + "/opc1", exist_ok=True); np.savez(X + "/opc1/discs.npz", dens=dens, zb=zb, **t); k = fr[8.] > .7; print("discs with 0.7 of the 8 Mpc ball covered:", int(k.sum()), "; alone", int((k & (t["group_mult"] == 1)).sum()), "; by z .012 .02 .04 .06 .08 .105", np.histogram(t["z"][k], [.012, .02, .04, .06, .08, .105])[0].tolist(), "; big galaxies within 8 Mpc, tenths", np.percentile(N[8.][k], [10, 25, 50, 75, 90]).tolist(), "; within 2 Mpc", np.percentile(N[2.][k], [50, 75, 90]).tolist())
def lone():
    """no big SDSS galaxy heavier than the disc within 1 Mpc across and 1,000 km/s; places and star masses only -> _external_data/opc1/lone.npy"""
    from opc1_lib import mstar; d = np.load(X + "/opc1/discs.npz"); s = np.load(X + "/sup2/sdss.npz"); ms, _ = mstar(d["g_mag_sb26"], d["r_mag_sb26"], d["ebv"], d["D"], d["z"]); k = (s["lm"] > 10.75) & (s["z"] < .125); U, z, lm = u(s["ra"], s["dec"])[k], s["z"][k], s["lm"][k]; T = cKDTree(U); p = u(d["ra"], d["dec"]); o = np.ones(len(p), bool)
    for i, L in enumerate(T.query_ball_point(p, 1. * (1 + d["z"]) / d["D"])):
        if L: L = np.array(L); own = np.linalg.norm(U[L] - p[i], axis=1) < 6 / 206265; o[i] = not (~own & (np.abs(z[L] - d["z"][i]) / (1 + d["z"][i]) * CC < 1000) & (lm[L] > ms[i])).any()
    np.save(X + "/opc1/lone.npy", o); print("alone", round(o[d["f8"] > .7].mean(), 3), "of", int((d["f8"] > .7).sum()))
