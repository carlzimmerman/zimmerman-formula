"""WBM32 step 1: wide pairs no reading of ours has used, with a white dwarf (W) or a star too light for our mass relation (L, M_G over 11.1).
Writes the table (no motion in it) and, apart from it, the motions, which only wbm32_read.py opens. Prints counts and places, no speed and no direction of motion.
argv: make | sizes
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
from pathlib import Path
HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]; C25 = REPO / "closure_2026_12_25"; OUT = REPO / "_external_data" / "wbm32"
sys.path[:0] = [str(REPO / "closure_2026_12_24" / "WBM7_pairs_never_used"), str(C25 / "WBM17_pairs_with_a_solved_star")]
import numpy as np
import wbm7_inventory as I, wbm17_lib as L
B, P = L.B, L.P; ANG, RUMAX, ERR = 4., 1.10, .15
COLS = ("ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "bp_rp", "radial_velocity", "radial_velocity_error", "b", "ruwe")
is_wd = lambda MG, c: MG > 3.25 * c + 9.625


def ridge(A):
    """middle brightness of single-looking white dwarfs near us by colour: taken as 0.60 suns"""
    p = A["parallax"]; q = (p > 5) & (p / A["parallax_error"] > 20) & (A["ruwe"] < 1.4) & np.isfinite(A["bp_rp"]); c, MG = A["bp_rp"][q].astype(float), A["phot_g_mean_mag"][q] + 5 * np.log10(p[q] / 100); w = is_wd(MG, c); c, MG = c[w], MG[w]
    e = np.arange(-.6, 1.71, .1); m = .5 * (e[1:] + e[:-1]); y = np.array([np.median(MG[(c >= a) & (c < b)]) if ((c >= a) & (c < b)).sum() > 15 else np.nan for a, b in zip(e[:-1], e[1:])]); g = np.isfinite(y); print("white dwarfs within 200 pc for the ridge:", len(c), "| colour", np.round(m[g][::3], 2), "M_G", np.round(y[g][::3], 2)); return m[g], y[g]


_m = np.linspace(.15, 1.38, 400); _r = np.sqrt((1.44 / _m) ** (2 / 3) - (_m / 1.44) ** (2 / 3))
def wd_mass(MG, c, R):
    """weight from the size: fainter than the ridge at its colour = smaller = heavier (cold mass-radius relation)"""
    lr = -.2 * (MG - np.interp(c, *R)); r = np.interp(.6, _m, _r) * 10 ** lr; return np.interp(-r, -_r, _m)


def used_stars():
    U = [np.load(L.OUT / "table.npz"), np.load(REPO / "_external_data/wbm19/table.npz")]; s = [z[k] for z in U for k in z.files if k in ("id1", "id2", "ida", "idb", "id3", "ido", "idi1", "idi2") or k.startswith("id")]; Z = np.load(REPO / "_external_data/wbm7/pairs7.npz"); s += [Z[k] for k in Z.files if k.endswith("_main|source_id1") or k.endswith("_main|source_id2")]
    X = np.load(REPO / "_external_data/wbm_shared/pairs.npz"); s += [X[k] for k in X.files if "source_id" in k]
    for n in ("U", "R", "cU", "cR"): D = L.W.load(n); s += [D["id1"], D["id2"]]
    return np.unique(np.concatenate([np.asarray(x, np.int64).ravel() for x in s]))


def make():
    OUT.mkdir(exist_ok=True); A = np.load(B.SIDE / "stage_A.npz"); S = {k: A[k] for k in I.STAR}; F = np.load(REPO / "real_research/data/widebinaries/dr4cs1_shell/stage_F/stage_F.npz"); av = np.load(B.SIDE / "AV_sfd98.npz")["av"]; a, b, th, R = F["a"], F["b"], F["th"], F["R"]; q = th / S["parallax"][a]; m = (q > .28) & (q < 32) & (th >= ANG); a, b, th, R = a[m], b[m], th[m], R[m]
    rd = ridge(S); G, c, p, e = [np.stack([S[k][a], S[k][b]], 1).astype(float) for k in ("phot_g_mean_mag", "bp_rp", "parallax", "parallax_error")]; d = (1e3 / p).mean(1); MG = G - 5 * np.log10(d / 10)[:, None]; wd = is_wd(MG, np.nan_to_num(c, nan=99.)); lt = (MG > 11.1) & ~wd; ok = np.isfinite(c).all(1); n0 = len(a); say = lambda t, k: print("   %-62s %7d" % (t, k.sum()))
    k = ok & (wd | lt).any(1); print("finder's pairs 0.3 to 30 kAU, 4 arcsec or more apart:", n0); say("with a white dwarf or a very light star", k)
    for t, x in (("RUWE under 1.10, one image, both stars", (np.maximum(S["ruwe"][a], S["ruwe"][b]) < RUMAX) & (np.maximum(S["ipd_frac_multi_peak"][a], S["ipd_frac_multi_peak"][b]) <= 2)), ("parallax over error 20, under 550 pc, parallaxes agree to 4 errors", ((p / e).min(1) > 20) & (d < 550) & (abs(p[:, 0] - p[:, 1]) < 4 * np.hypot(e[:, 0], e[:, 1]))), ("10 degrees from the plane, dust under 0.5, not marked unrelated", (abs(S["b"][a]) > 10) & (av[a] < .5) & (av[b] < .5) & ~(R >= .01)), ("no giant", ~((MG < 4) & (c > .95)).any(1))): k &= x; say(t, k)
    us = used_stars(); x = ~np.isin(S["source_id"][a], us) & ~np.isin(S["source_id"][b], us); k &= x; say("no star in any pair a reading of ours has used (%d stars)" % len(us), k); k[k] = ~I.nss_flags(S["source_id"][a[k]], S["source_id"][b[k]]); say("not in Gaia's lists of double stars", k); a, b, wd = a[k], b[k], wd[k]
    use = np.unique(np.r_[a, b]); T = {x: A[x][use] for x in COLS}; T["source_id"] = A["source_id"][use]; T["bias"] = L.bias(T); a, b = np.searchsorted(use, a), np.searchsorted(use, b); sw = T["phot_g_mean_mag"][a] > T["phot_g_mean_mag"][b]; a, b = np.where(sw, b, a), np.where(sw, a, b); D = B.build(T, a, b, np.full(len(a), np.nan))
    G = np.stack([T["phot_g_mean_mag"][a], T["phot_g_mean_mag"][b]], 1).astype(float); c = np.stack([T["bp_rp"][a], T["bp_rp"][b]], 1).astype(float); MG = G - 5 * np.log10(D["d"] / 10)[:, None]; wd = is_wd(MG, c); M = np.where(wd, wd_mass(MG, c, rd), L.mass(MG)); Mt = M.sum(1); D["vc0"] = D["vc0"] * np.sqrt(Mt / D["M"]); D["vt0"] = D["vt0"] * np.sqrt(D["M"] / Mt); D.update(M=Mt, M1=M[:, 0], M2=M[:, 1], G=G, c=c, wd=wd, MG=MG, ru=np.stack([T["ruwe"][a], T["ruwe"][b]], 1).astype(float), ra=T["ra"][a], dec=T["dec"][a])
    D["err"] = 4.74047e-3 * D["d"] * np.sqrt(.5 * (D["ca"] + D["cd"])) / B.vc_kms(Mt, D["s"]); rv, re = [np.stack([T[x][a], T[x][b]], 1) for x in ("radial_velocity", "radial_velocity_error")]; vc = B.vc_kms(Mt, D["s"]); dr = abs(rv[:, 0] - rv[:, 1]); bad = np.isfinite(dr) & (dr > 3 * np.maximum(np.hypot(re[:, 0], re[:, 1]), vc)); lt = (MG > 11.1) & ~wd
    k = ~bad & (D["hasrv"] | (40 * D["th"] / 206264.8 / vc < .1)); say("line-of-sight speeds agree, or are missing and harmless", k); k &= (D["s"] > .3) & (D["s"] < 30) & (lt | wd).any(1); w = (~wd | ((M > .45) & (M < 1.25))).all(1); say("0.3 to 30 kAU", k); k &= w; say("white dwarfs of 0.45 to 1.25 suns (lighter ones look like two)", k); D["free_err"] = k.copy()
    i, n = np.unique(np.r_[D["id1"][k], D["id2"][k]], return_counts=True); k &= ~(np.isin(D["id1"], i[n > 1]) | np.isin(D["id2"], i[n > 1])); say("each star in one pair only", k); D.pop("free_err")
    D = {x: v[k] for x, v in D.items()}; D["grp"] = np.where(D["wd"].any(1), 0, 1); np.savez(OUT / "locked_motion.npz", id1=D["id1"], id2=D["id2"], dv=D.pop("dv"), raw=D.pop("raw"), vt0=D.pop("vt0")); D.pop("Vp"); np.savez(OUT / "table.npz", **D); k = D["err"] < ERR; say("error of the motion under %.2f of the circular speed" % ERR, k); gN = P.G * D["M"] * P.MSUN / (D["s"] * P.KAU) ** 2
    lt = (D["MG"] > 11.1) & ~D["wd"]; kind = np.where(D["wd"].all(1), 0, np.where(D["wd"].any(1), np.where(lt.any(1), 1, 2), np.where(lt.all(1), 3, 4)))
    for j, nm in enumerate(("two white dwarfs", "white dwarf + very light", "white dwarf + ordinary", "two very light", "very light + ordinary")): x = k & (kind == j); print("   %-26s %5d pairs, under a0 %4d / %4d, over 6 a0 %5d | middle: %3.0f pc, %.2f suns, error %.3f, weak ones %.3f" % (nm, x.sum(), (x & (gN < L.W.A0["can"])).sum(), (x & (gN < L.W.A0["alt"])).sum(), (x & (gN > 6 * L.W.A0["can"])).sum(), np.median(D["d"][x]), np.median(D["M"][x]), np.median(D["err"][x]), np.median(D["err"][x & (gN < L.W.A0["alt"])])))
    w = D["wd"] & k[:, None]; m = np.where(D["wd"][:, 0], D["M1"], D["M2"])[w.any(1)]; print("weights of the white dwarfs: middle %.2f, 5 to 95 per cent %.2f to %.2f" % (np.median(m), *np.quantile(m, [.05, .95])))


def sizes():
    """law of orbit sizes of each group from the separations alone (WBM19's likelihood); a pair could have been seen from max(0.3 kAU, 4 arcsec) to where its error would pass the line, at most 30 kAU"""
    sys.path.insert(0, str(C25 / "WBM19_wide_companions_of_resolved_pairs")); import wbm19_sizes as Z; from scipy.optimize import minimize
    D = dict(np.load(OUT / "table.npz")); D = {k: v[D["err"] < ERR] for k, v in D.items()}; o = {}; X8, E8 = np.array([1.48, 1.83, 1.99]), np.array([.05, .07, .15])
    def nll(x, s, lo, hi): d = np.maximum(Z.H(x), 1e-300); g = Z.g; c = np.r_[0, np.cumsum(d)]; return -np.sum(np.interp(np.log(s), Z.mid, np.log(d)) - np.log(np.interp(np.log(hi), g, c) - np.interp(np.log(lo), g, c)))
    for j, nm in enumerate(("white dwarf", "very light")):
        q = D["grp"] == j; s = D["s"][q]; lo = np.maximum(np.exp(Z.g[0]), ANG * D["d"][q] / 1e3); hi = np.minimum(30., s * (ERR / D["err"][q]) ** 2); k = (s > lo) & (hi > lo * 1.02) & (s < hi); s, lo, hi = s[k], lo[k], hi[k]; f = lambda x: nll(x, s, lo, hi) + .5 * ((x[2] - X8[2]) / E8[2]) ** 2; x = minimize(f, X8, method="Nelder-Mead", options=dict(maxiter=800, xatol=1e-3, fatol=1e-3)).x; h = .1; F = np.zeros((3, 3)); E = np.eye(3) * h
        for a in range(3):
            for b in range(3): F[a, b] = (f(x + E[a] + E[b]) - f(x + E[a] - E[b]) - f(x - E[a] + E[b]) + f(x - E[a] - E[b])) / 4 / h / h
        V = np.linalg.inv(F); d = x - X8; c2 = d @ np.linalg.inv(V + np.diag(E8 ** 2)) @ d; o[nm] = x; print("%-12s %5d pairs: x under 5, 5 to 15, over 15 kAU" % (nm, len(s)), np.round(x, 2), "+-", np.round(np.sqrt(np.diag(V)), 2), "| ordinary pairs 1.48, 1.83, 1.99: chi2 %.1f for 3" % c2); np.savez(OUT / ("sizes_%d.npz" % j), x=x, V=V)


if __name__ == "__main__": {"make": make, "sizes": sizes}[sys.argv[1]]()
