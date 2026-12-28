"""WBM33 step 1: pairs 30 to 60 thousand au apart, wider than any reading of ours went. Ordinary stars only, no star used before.
argv: make     table without motions; the motions go to a locked file which only wbm33_read.py opens. Prints counts and places.
      chance   how many pairs could be two strangers: stars 200 to 600 thousand au from the same stars that would pass the finder's cuts. No motion of a pair is read.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
from pathlib import Path
HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]; OUT = REPO / "_external_data" / "wbm33"; sys.path.insert(0, str(HERE.parent / "WBM32_white_dwarfs_and_the_lightest_stars"))
from wbm32_table import np, I, L, B, P, COLS, is_wd, used_stars
SMIN, SMAX, ERR, RUMAX = 30., 60., .15, 1.10


def make():
    OUT.mkdir(exist_ok=True); A = np.load(B.SIDE / "stage_A.npz"); S = {k: A[k] for k in I.STAR}; F = np.load(REPO / "real_research/data/widebinaries/dr4cs1_shell/stage_F/stage_F.npz"); av = np.load(B.SIDE / "AV_sfd98.npz")["av"]; a, b, th = F["a"], F["b"], F["th"]
    n = np.bincount(np.r_[a, b], minlength=len(S["parallax"])); q = th / S["parallax"][a]; k = (q > .9 * SMIN) & (q < 1.1 * SMAX); a, b, th = a[k], b[k], th[k]; say = lambda t, k: print("%-78s %6d" % (t, k.sum())); k = np.ones(len(a), bool); say("finder's pairs near 30 to 60 kAU", k)
    G, c, p, e = [np.stack([S[x][a], S[x][b]], 1).astype(float) for x in ("phot_g_mean_mag", "bp_rp", "parallax", "parallax_error")]; d = (1e3 / p).mean(1); MG = G - 5 * np.log10(d / 10)[:, None]
    for t, x in (("no other partner in the finder's list, out to 206 kAU", (n[a] == 1) & (n[b] == 1)), ("RUWE under 1.10, one image, both stars", (np.maximum(S["ruwe"][a], S["ruwe"][b]) < RUMAX) & (np.maximum(S["ipd_frac_multi_peak"][a], S["ipd_frac_multi_peak"][b]) <= 2)), ("parallax over error 20, under 550 pc, parallaxes agree to 4 errors", ((p / e).min(1) > 20) & (d < 550) & (abs(p[:, 0] - p[:, 1]) < 4 * np.hypot(e[:, 0], e[:, 1]))), ("10 degrees from the plane, dust under 0.5", (abs(S["b"][a]) > 10) & (av[a] < .5) & (av[b] < .5)), ("ordinary stars: no white dwarf, no giant, M_G 3.5 to 11.1", ~(is_wd(MG, c) | ((MG < 4) & (c > .95))).any(1) & ((MG > 3.5) & (MG < 11.1)).all(1) & np.isfinite(c).all(1))): k &= x; say(t, k)
    us = used_stars(); k &= ~np.isin(S["source_id"][a], us) & ~np.isin(S["source_id"][b], us); say("no star in any pair a reading of ours has used", k); k[k] = ~I.nss_flags(S["source_id"][a[k]], S["source_id"][b[k]]); say("not in Gaia's lists of double stars", k); a, b = a[k], b[k]
    use = np.unique(np.r_[a, b]); T = {x: A[x][use] for x in COLS}; T["source_id"] = A["source_id"][use]; T["bias"] = L.bias(T); a, b = np.searchsorted(use, a), np.searchsorted(use, b); sw = T["phot_g_mean_mag"][a] > T["phot_g_mean_mag"][b]; a, b = np.where(sw, b, a), np.where(sw, a, b); D = B.build(T, a, b, np.full(len(a), np.nan))
    G = np.stack([T["phot_g_mean_mag"][a], T["phot_g_mean_mag"][b]], 1).astype(float); MG = G - 5 * np.log10(D["d"] / 10)[:, None]; M = L.mass(MG); Mt = M.sum(1); D["vc0"] = D["vc0"] * np.sqrt(Mt / D["M"]); D["vt0"] = D["vt0"] * np.sqrt(D["M"] / Mt); D.update(M=Mt, M1=M[:, 0], M2=M[:, 1], G=G, c=np.stack([T["bp_rp"][a], T["bp_rp"][b]], 1).astype(float), MG=MG, wd=np.zeros(MG.shape, bool), ru=np.stack([T["ruwe"][a], T["ruwe"][b]], 1).astype(float), ra=T["ra"][a], dec=T["dec"][a])
    vc = B.vc_kms(Mt, D["s"]); D["err"] = 4.74047e-3 * D["d"] * np.sqrt(.5 * (D["ca"] + D["cd"])) / vc; rv, re = [np.stack([T[x][a], T[x][b]], 1) for x in ("radial_velocity", "radial_velocity_error")]; dr = abs(rv[:, 0] - rv[:, 1]); se = np.hypot(re[:, 0], re[:, 1]); bad = np.isfinite(dr) & (dr > 3 * np.maximum(se, vc)); g = np.isfinite(dr) & (se < 2)
    k = (D["s"] > SMIN) & (D["s"] < SMAX) & (D["err"] < ERR); say("30 to 60 kAU with the mended distance, error of the motion under 0.15", k); print("   of these both line-of-sight speeds known to 2 km/s: %d; apart by over 3 errors: %d" % ((k & g).sum(), (k & g & bad).sum())); print("   line-of-sight speed used for the perspective: known for %d; error it could make without: middle %.3f of circular" % ((k & D["hasrv"]).sum(), np.median((40 * D["th"] / 206264.8 / vc)[k & ~D["hasrv"]])))
    k &= ~bad; say("line-of-sight speeds agree or are missing", k); k &= D["hasrv"] | (30 * D["th"] / 206264.8 / vc < .25); say("perspective known, or under a quarter of circular at 30 km/s", k)
    D = {x: v[k] for x, v in D.items()}; D["prs"] = np.where(D["hasrv"], 0., 30 * D["th"] / 206264.8 / vc[k]); D["grp"] = np.zeros(k.sum(), int); np.savez(OUT / "locked_motion.npz", dv=D.pop("dv"), raw=D.pop("raw"), vt0=D.pop("vt0")); D.pop("Vp"); np.savez(OUT / "table.npz", **D); gN = P.G * D["M"] * P.MSUN / (D["s"] * P.KAU) ** 2 / L.W.A0["can"]
    f = lambda x: np.round(np.quantile(x, [.1, .5, .9]), 3); print("10, 50, 90 per cent: distance", f(D["d"]), "separation", f(D["s"]), "mass", f(D["M"]), "error", f(D["err"]), "pull over a0 canonical", f(gN), "| finder's limit over circular", f(.44428 * D["p1"] ** 1.5 * D["th"] ** -.5 * 4.74047e-3 * D["d"] / B.vc_kms(D["M"], D["s"])))


def chance():
    from scipy.spatial import cKDTree
    A = np.load(B.SIDE / "stage_A.npz"); D = np.load(OUT / "table.npz"); S = {k: A[k] for k in ("ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error", "ruwe", "phot_g_mean_mag", "bp_rp", "ipd_frac_multi_peak")}; p, e = S["parallax"], S["parallax_error"]
    MG = S["phot_g_mean_mag"] + 5 * np.log10(p / 100); q = (p > 1.7) & (p / e > 20) & (S["ruwe"] < RUMAX) & (S["ipd_frac_multi_peak"] <= 2) & (MG > 3.5) & (MG < 11.1); S = {k: v[q].astype(float) for k, v in S.items()}; ids = A["source_id"][q]; r, t = np.radians(S["ra"]), np.radians(S["dec"]); X = np.stack([np.cos(t) * np.cos(r), np.cos(t) * np.sin(r), np.sin(t)], 1); tree = cKDTree(X)
    o = np.argsort(ids); j = o[np.clip(np.searchsorted(ids[o], D["id1"]), 0, len(ids) - 1)]; ok = ids[j] == D["id1"]; print("good stars", q.sum(), "| first stars found", ok.sum(), "of", len(j)); E = np.stack([-np.sin(r), np.cos(r), 0 * r], 1); N = np.stack([-np.sin(t) * np.cos(r), -np.sin(t) * np.sin(r), np.cos(t)], 1); V = S["pmra"][:, None] * E + S["pmdec"][:, None] * N
    lim = .44428 * D["p1"] ** 1.5 * D["th"] ** -.5; edges = np.array([60, 100, 200, 300, 450, 600.]); C = np.zeros((len(j), 5)); n0 = np.zeros((len(j), 5))
    for i in np.flatnonzero(ok):
        a = j[i]; k = np.array(tree.query_ball_point(X[a], 600 * S["parallax"][a] / 206264.8), int); k = k[k != a]
        if not len(k): continue
        s = 206264.8 * np.linalg.norm(X[k] - X[a], axis=1) / S["parallax"][a]; g = abs(S["parallax"][k] - S["parallax"][a]) < 4 * np.hypot(S["parallax_error"][k], S["parallax_error"][a]); dv = V[k] - V[a]; dv = np.hypot(np.sum(dv * E[k], 1), np.sum(dv * N[k], 1)); se = np.sqrt(.5 * (S["pmra_error"][k] ** 2 + S["pmra_error"][a] ** 2 + S["pmdec_error"][k] ** 2 + S["pmdec_error"][a] ** 2)); b = np.digitize(s, edges) - 1; h = (b >= 0) & (b < 5) & g; n0[i] = np.bincount(b[h], minlength=5); h &= dv < lim[i] + 2 * se; C[i] = np.bincount(b[h], minlength=5)
    ar = np.pi * np.diff(edges ** 2); m = np.log(SMAX / SMIN); own = 2 * np.pi * D["s"] ** 2 * m                            # a pair at s stands for the ring s^2 dln s
    print("rings (kAU)", edges); print("neighbours at a like distance", n0.sum(0)); print("moving alike within the pair's own limit", C.sum(0)); R = C.sum(0) / ar; print("so strangers in the pairs' rings, counted from each ring: ", np.round([np.mean(C[:, x] / ar[x] * np.pi * (SMAX ** 2 - SMIN ** 2)) * ok.sum() for x in range(5)], 1), "of", len(j))
    np.savez(OUT / "chance.npz", C=C, n0=n0, edges=edges, ok=ok)


if __name__ == "__main__": {"make": make, "chance": chance}[sys.argv[1]]()
