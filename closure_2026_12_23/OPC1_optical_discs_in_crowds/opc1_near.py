"""OPC1: where the nearest big galaxy heavier than each disc lies: for each disc the list of (distance across in Mpc, speed difference) kept as shares within steps. Places and counts only.
python3 -B -W ignore opc1_near.py sky|um|tng -> _external_data/opc1/near_*.npz"""
import sys, os; NM = sys.argv[1]; sys.argv = ["x"]; from opc1_lib import *; from scipy.spatial import cKDTree
RR, VV = (.25, .5, .75, 1.), (300, 500, 1000)
def shares(tag, near, w): print(tag, "share with a heavier big galaxy within", "; ".join(f"{r} Mpc: " + " ".join(f"{np.average((near[k] < r), weights=w):.3f}" for k in range(3)) for r in RR), "(300, 500, 1000 km/s)")
if NM == "sky":
    from opc1_discs import u, cmb, CC; a = np.genfromtxt(os.path.join(HERE, "..", "..", "real_research", "data", "2mrs_catalog.csv"), delimiter=",", names=True); f = np.load(X + "/opc1/radio.npz"); D = cmb(a["cz"] / CC, a["RAJ2000"], a["DEJ2000"]) * CC / 70; k = (D > 5) & (D < 140); k[k] &= a["Ktmag"][k] - 5 * np.log10(D[k] * 1e5) < -24; U, Dk = u(a["RAJ2000"], a["DEJ2000"])[k], D[k]; mk = -.4 * (a["Ktmag"][k] - 5 * np.log10(Dk * 1e5) - 3.28) - .2; T = cKDTree(U); o = {}
    for src in ("fashi", "alfalfa"):
        d, ms, p = f[src + "_D"], f[src + "_ms"], u(f[src + "_ra"], f[src + "_dec"]); near = np.full((3, len(d)), 9.)
        for i, L in enumerate(T.query_ball_point(p, 1.05 / d)):
            if L:
                L = np.array(L); s = np.linalg.norm(U[L] - p[i], axis=1); dv = np.abs(Dk[L] - d[i]) * 70; g = ~((s < 60 / 206265) & (dv < 300)) & (mk[L] > ms[i])
                for q, v in enumerate(VV): j = g & (dv < v); near[q, i] = (s[j] * d[i]).min() if j.any() else 9.
        o[src] = near; q = f[src + "_use"]; shares(src, near[:, q], np.ones(q.sum()))
    np.savez(X + "/opc1/near_radio.npz", **o); s = np.load(X + "/sup2/sdss.npz"); d = np.load(X + "/opc1/discs.npz"); k = (s["lm"] > 10.75) & (s["z"] < .125); U, z, lm = u(s["ra"], s["dec"])[k], s["z"][k], s["lm"][k]; T = cKDTree(U); p = u(d["ra"], d["dec"]); ms, _ = mstar(d["g_mag_sb26"], d["r_mag_sb26"], d["ebv"], d["D"], d["z"]); da = d["D"] / (1 + d["z"]); near = np.full((3, len(da)), 9.)
    for i, L in enumerate(T.query_ball_point(p, 1.05 / da)):
        if L:
            L = np.array(L); s_ = np.linalg.norm(U[L] - p[i], axis=1); dv = np.abs(z[L] - d["z"][i]) / (1 + d["z"][i]) * CC; g = ~((s_ < 6 / 206265) & (dv < 300)) & (lm[L] > ms[i])
            for q, v in enumerate(VV): j = g & (dv < v); near[q, i] = (s_[j] * da[i]).min() if j.any() else 9.
    np.savez(X + "/opc1/near_optical.npz", near=near, sga_id=d["sga_id"]); k = d["f8"] > .7; shares("optical", near[:, k], np.ones(k.sum()))
else:
    src_ = open(HERE + "/opc1_halos.py").read(); sys.argv = ["x", NM]; exec(compile(src_[:src_.index("for fr, dens, mix")], "h", "exec")); RD_ = {"radio": (float(RD["dens"].mean()), np.histogram(u_, np.arange(8.5, 11.51, .25))[0]), "optical": (ND, mix)}
    for fr, (dens, mx) in RD_.items():
        nb = int(dens * LL ** 3); lim = np.sort(mo)[-nb]; big = mo > lim; k = (mo > 8.55) & (mo < 11.45) & sf & (rng.random(len(mo)) < .25); i = np.flatnonzero(k); m = mo[i]; sb, mb, P0 = s[big], mo[big], s[i]; near = np.full((3, len(i)), 9.)
        for q, L in enumerate(cKDTree(sb[:, :2], boxsize=LL).query_ball_point(P0[:, :2], 1.05 / a)):
            if L:
                L = np.array(L); dx = np.abs(sb[L] - P0[q]); dx = np.minimum(dx, LL - dx); R_ = np.hypot(dx[:, 0], dx[:, 1]) * a; dv = dx[:, 2] * H * a; g = mb[L] > m[q] + 1e-9
                for c_, v in enumerate(VV): j_ = g & (dv < v); near[c_, q] = R_[j_].min() if j_.any() else 9.
        jj = np.floor((m - 8.5) / .25).astype(int); w0 = (mx / np.maximum(np.bincount(jj, minlength=12)[:12], 1))[jj]; c = cen[i]; np.savez(X + f"/opc1/near_{NM}_{fr}.npz", i=i, near=near); shares(NM + " " + fr + " own masters  ", near[:, c], w0[c]); shares(NM + " " + fr + " satellites   ", near[:, ~c], w0[~c]); print("   satellites among all", round(float(np.average(~c, weights=w0)), 3))
