"""WBM19 step 2: the table of (centre of the inner pair, outer star). Prints counts, separations and expected errors; the motions go to locked_motion.npz, which only the reading opens.
The centre's motion is the mass-weighted mean of its two stars' motions; the error of that weight (7 per cent on the ratio of the two masses) times the inner pair's own measured motion is added to Gaia's errors.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm19_find import *
QERR = .07                                                             # error of the inner mass ratio (two masses of 5 per cent)
KEYS = {}


def base(S, R):
    """cuts that know nothing of the outer star's motion; every star clean as in the lanes before, but the inner two may show each other's light in their images"""
    i, j, c = R["i"], R["j"], R["c"]; p, e, G = S["parallax"], S["parallax_error"], S["phot_g_mean_mag"]; D = 1e3 / p[c]; best = np.maximum(p[i] / e[i], p[j] / e[j])
    steps = (("inner pair 1 arcsec or more apart", R["ti"] > 1), ("inner under a fifth of outer", R["so"] > 5 * R["si"]), ("RUWE under 1.4, all three", (S["ruwe"][i] < 1.4) & (S["ruwe"][j] < 1.4) & (S["ruwe"][c] < 1.4)), ("outer star one image", S["ipd_frac_multi_peak"][c] <= 2),
             ("parallax 1 in 40", (best > 40) & (p[c] > 40 * e[c])), ("under 550 pc", D < 550), ("|b| > 15", abs(S["b"][c]) > 15), ("dust", (S["av"][i] < .5) & (S["av"][c] < .5)))
    q = np.ones(len(c), bool); o = []
    for nm, x in steps: q &= x; o.append((nm, int(q.sum())))
    return q, o


def lonely(R, q):
    """one outer star only, up to 60 kAU, and no star in two systems (both counted before the cuts on quality)"""
    k = np.bincount(R["pair"], minlength=int(R["pair"].max()) + 1); al = np.r_[R["i"], R["j"]]; m = np.unique(np.stack([R["pair"], R["i"], R["j"]], 1), axis=0); cnt = np.bincount(np.r_[m[:, 1], m[:, 2]], minlength=int(max(al.max(), R["c"].max())) + 1); out = np.bincount(R["c"], minlength=len(cnt)); return q & (k[R["pair"]] == 1) & (cnt[R["i"]] == 1) & (cnt[R["j"]] == 1) & (cnt[R["c"]] == 0) & (out[R["c"]] == 1)


def table(S, R, q):
    i, j, c = R["i"][q], R["j"][q], R["c"][q]; n = len(c); f = R["f"][q]; use = np.unique(np.r_[i, j, c]); T = {k: S[k][use] for k in COLS + ("source_id",)}; A = np.load(B.SIDE / "corr_extract.npz"); at = np.searchsorted(A["source_id"], T["source_id"])
    for k in ("parallax_pmra_corr", "parallax_pmdec_corr"): T[k] = np.nan_to_num(A[k][at].astype(float))
    T["bias"] = L.bias(T); i, j, c = [np.searchsorted(use, x) for x in (i, j, c)]; n1, E1, N1 = B.triad(T["ra"][i], T["dec"][i]); n2, E2, N2 = B.triad(T["ra"][j], T["dec"][j]); C = f[:, None] * n1 + (1 - f)[:, None] * n2; C /= np.linalg.norm(C, axis=1)[:, None]
    ra, de = np.degrees(np.arctan2(C[:, 1], C[:, 0])) % 360, np.degrees(np.arcsin(C[:, 2])); _, E, N = B.triad(ra, de); v = f[:, None] * (T["pmra"][i][:, None] * E1 + T["pmdec"][i][:, None] * N1) + (1 - f)[:, None] * (T["pmra"][j][:, None] * E2 + T["pmdec"][j][:, None] * N2)
    w1, w2 = T["parallax_error"][i].astype(float) ** -2, T["parallax_error"][j].astype(float) ** -2; Q = {k: T[k][c].copy() for k in T}; z = lambda k, new: np.r_[np.asarray(new, T[k].dtype if T[k].dtype.kind == "f" else float), T[k][c]]; mis = QERR * f * (1 - f) * np.sqrt(2) * R["dmi"][q]
    U = dict(ra=z("ra", ra), dec=z("dec", de), parallax=z("parallax", (w1 * T["parallax"][i] + w2 * T["parallax"][j]) / (w1 + w2)), parallax_error=z("parallax_error", (w1 + w2) ** -.5), pmra=z("pmra", (v * E).sum(1)), pmdec=z("pmdec", (v * N).sum(1)), bias=np.r_[(w1 * T["bias"][i] + w2 * T["bias"][j]) / (w1 + w2), T["bias"][c]])
    for k in ("pmra_error", "pmdec_error"): U[k] = np.r_[np.sqrt((f * T[k][i]) ** 2 + ((1 - f) * T[k][j]) ** 2 + .5 * mis ** 2), T[k][c]].astype(float)
    cx = f ** 2 * T["pmra_pmdec_corr"][i] * T["pmra_error"][i] * T["pmdec_error"][i] + (1 - f) ** 2 * T["pmra_pmdec_corr"][j] * T["pmra_error"][j] * T["pmdec_error"][j]; U["pmra_pmdec_corr"] = np.r_[cx / (U["pmra_error"][:n] * U["pmdec_error"][:n]), T["pmra_pmdec_corr"][c]]
    r1, r2 = [T["radial_velocity"][x].astype(float) for x in (i, j)]; both = np.isfinite(r1) & np.isfinite(r2); U["radial_velocity"] = np.r_[np.where(both, f * r1 + (1 - f) * r2, np.where(np.isfinite(r1), r1, r2)), T["radial_velocity"][c]]; U["radial_velocity_error"] = np.r_[np.full(n, 1.), T["radial_velocity_error"][c]]
    U.update(phot_g_mean_mag=np.r_[T["phot_g_mean_mag"][i], T["phot_g_mean_mag"][c]], b=np.r_[T["b"][i], T["b"][c]], source_id=np.r_[T["source_id"][i], T["source_id"][c]])
    D = B.build(U, np.arange(n), n + np.arange(n), np.full(n, np.nan)); m = [L.mass(T["phot_g_mean_mag"][x] - 5 * np.log10(D["d"] / 10)) for x in (i, j, c)]; D["M1"], D["M2"] = m[0] + m[1], m[2]; M = D["M1"] + D["M2"]; D["vc0"] = D["vc0"] * np.sqrt(M / D["M"]); D["vt0"] = D["vt0"] * np.sqrt(D["M"] / M); D["M"] = M
    D.update(si=R["si"][q], ti=R["ti"][q], fin_in=f, id3=T["source_id"][j], z=(U["parallax"][:n] - U["parallax"][n:]) / np.hypot(U["parallax_error"][:n], U["parallax_error"][n:]), mis=mis, ruwe=np.maximum(np.maximum(T["ruwe"][i], T["ruwe"][j]), T["ruwe"][c]), ipd=np.maximum(T["ipd_frac_multi_peak"][i], T["ipd_frac_multi_peak"][j]), Gmax=np.maximum(np.maximum(T["phot_g_mean_mag"][i], T["phot_g_mean_mag"][j]), T["phot_g_mean_mag"][c]))
    D["err"] = 4.74047e-3 * D["d"] * np.sqrt(.5 * (D["ca"] + D["cd"])) / B.vc_kms(D["M"], D["s"]); return D


def known():
    """stars of every pair that a wide-pair lane of ours has read"""
    o = [np.load(REPO / "_external_data/wbm8/pairs8.npz")[k] for k in ("U|p|id1", "U|p|id2", "R|p|id1", "R|p|id2", "cU|p|id1", "cU|p|id2", "cR|p|id1", "cR|p|id2")]; z = np.load(REPO / "_external_data/wbm7/pairs7.npz"); o += [z[k] for k in z.files if "main|source_id" in k]; z = np.load(REPO / "_external_data/wbm17/table.npz"); o += [z["id1"], z["id2"]]; return np.unique(np.concatenate(o))


if __name__ == "__main__":
    S = stars(); R = dict(np.load(OUT / "triples.npz")); q, st = base(S, R); print("inner pair and a third star", len(q)); [print("   %-36s %5d" % x) for x in st]; l = lonely(R, q); print("   %-36s %5d" % ("no fourth star, no star twice", l.sum()))
    D = table(S, R, l); kn = known(); new = ~(np.isin(D["id1"], kn) | np.isin(D["id2"], kn) | np.isin(D["id3"], kn)); print("   %-36s %5d" % ("no star in a list read before", new.sum())); D["new"] = new
    np.savez(OUT / "locked_motion.npz", id1=D["id1"], id2=D["id2"], dv=D.pop("dv"), raw=D.pop("raw"), vt0=D.pop("vt0")); np.savez(OUT / "table.npz", **D); y = P.G * D["M"] * P.MSUN / (D["s"] * P.KAU) ** 2 / W.A0["can"]
    for e in (.10, .15, .20): k = (D["err"] < e) & (D["s"] < 30); print("expected error under %.2f, 0.6 to 30 kAU: %d pairs; pull over a0 (canonical) under 0.4, 1, 2.5, 6, 20, 100, more:" % (e, k.sum()), np.histogram(y[k], [0, .4, 1, 2.5, 6, 20, 100, 1e9])[0], "never read before:", int((k & new).sum()), "of them under a0", int((k & new & (y < 1)).sum()))
    k = (D["err"] < .15) & (D["s"] < 30); print("medians: M %.2f, s %.1f, d %.0f, error %.3f, of it from the inner mass ratio %.3f" % tuple(np.median(x[k]) for x in (D["M"], D["s"], D["d"], D["err"], 4.74047e-3 * D["d"] * D["mis"] * np.sqrt(.5) / B.vc_kms(D["M"], D["s"]))))
    print("parallaxes of centre and outer star differ by (over the error): scatter %.2f" % (np.median(abs(D["z"][k] - np.median(D["z"][k]))) / .6745)); ed = np.exp(np.linspace(np.log(.6), np.log(60), 11)); n = np.histogram(R["so"][q], ed)[0]; print("separations of outer stars after the quality cuts, by bin", np.round(ed, 1), n)
    for x in range(4):
        f = OUT / ("chance_%d.npz" % x)
        if f.exists(): C = dict(np.load(f)); qc, _ = base(S, C); print("   chance companions, place moved (%d)" % x, np.histogram(C["so"][qc], ed)[0])
