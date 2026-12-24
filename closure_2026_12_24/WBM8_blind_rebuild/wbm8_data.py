#!/usr/bin/env python3
"""WBM8 step 1: the pairs with every repair, from the star tables. Prints counts only, no speed and no angle of a real pair.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys
sys.dont_write_bytecode = True
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "prep_2026" / "gaia_dr4_prep"))
import wide_binary_pipeline as P                                        # the registered pipeline, unchanged
W = REPO / "real_research" / "data" / "widebinaries"
SIDE = W / "dr4cs1_shell" / "side" / "real_research" / "data" / "widebinaries" / "dr4_extract"
SH = REPO / "_external_data" / "wbm_shared"
OUT = REPO / "_external_data" / "wbm8"
K = 4.74047
NSS = ["nss_two_body_orbit", "nss_two_body_orbit_supp", "nss_acceleration_astro", "nss_acceleration_astro_supp", "nss_non_linear_spectro",
       "rvs_two_body_orbit", "nss_multiple_orbits", "nss_vim_fl", "bh_two_body_orbit"]


def vc_kms(M, s_kau):
    return np.sqrt(P.G * M * P.MSUN / (s_kau * P.KAU)) / 1e3


def triad(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    n = np.stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)], 1)
    e = np.stack([-np.sin(r), np.cos(r), 0 * r], 1)
    return n, e, np.cross(n, e)


def sigma_vt(T, a, b, n_trials=1000, seed=0):
    """my copy of the builder's error of the scaled speed (Banik eq. 10), standard deviation over n_trials"""
    rng = np.random.default_rng(seed)
    n = len(a)

    def chol(k):
        e = np.stack([T["parallax_error"][k], T["pmra_error"][k], T["pmdec_error"][k]], 1).astype(float)
        C = np.zeros((n, 3, 3))
        for i in range(3):
            C[:, i, i] = e[:, i] ** 2
        for i, j, c in ((0, 1, "parallax_pmra_corr"), (0, 2, "parallax_pmdec_corr"), (1, 2, "pmra_pmdec_corr")):
            C[:, i, j] = C[:, j, i] = T[c][k] * e[:, i] * e[:, j]
        return np.linalg.cholesky(C + 1e-18 * np.eye(3))
    L1, L2 = chol(a), chol(b)
    m1, m2 = [np.stack([T["parallax"][k], T["pmra"][k], T["pmdec"][k]], 1) for k in (a, b)]
    w1, w2 = T["parallax_error"][a].astype(float) ** -2, T["parallax_error"][b].astype(float) ** -2
    n1, _, _ = triad(T["ra"][a], T["dec"][a]); n2, _, _ = triad(T["ra"][b], T["dec"][b])
    th = 2 * np.arcsin(0.5 * np.linalg.norm(n1 - n2, axis=1))
    xs = np.concatenate([1 + np.logspace(-8, 0, 4000), np.logspace(np.log10(2.0), 4, 4000)[1:]])
    pdf = xs ** -2.6 / np.sqrt(xs ** 2 - 1)
    cdf = np.concatenate([[0], np.cumsum(0.5 * (pdf[1:] + pdf[:-1]) * np.diff(xs))]); cdf /= cdf[-1]
    s1 = np.zeros(n); s2 = np.zeros(n)
    for _ in range(n_trials):
        o1 = m1 + np.einsum("nij,nj->ni", L1, rng.standard_normal((n, 3)))
        o2 = m2 + np.einsum("nij,nj->ni", L2, rng.standard_normal((n, 3)))
        db = 1e3 * (w1 + w2) / (w1 * o1[:, 0] + w2 * o2[:, 0])
        x = np.interp(rng.random(n), cdf, xs)
        dl = th * db * np.sqrt(np.maximum(x * x - 1, 0)) * rng.choice([-0.5, 0.5], n)
        d1, d2 = db + dl, db - dl
        M = (P.mass_of_MG(T["phot_g_mean_mag"][a] - 5 * np.log10(d1 / 10)) * (1 + 0.055 * rng.standard_normal(n))
             + P.mass_of_MG(T["phot_g_mean_mag"][b] - 5 * np.log10(d2 / 10)) * (1 + 0.055 * rng.standard_normal(n)))
        v = K * np.hypot(o1[:, 1] * d1 - o2[:, 1] * d2, o1[:, 2] * d1 - o2[:, 2] * d2) / 1e3
        v /= vc_kms(M, th * db * 206264.806 / 1e3)
        s1 += v; s2 += v * v
    return np.sqrt(np.maximum(s2 / n_trials - (s1 / n_trials) ** 2, 0))


def build(T, a, b, S):
    """all the columns of the pairs (a brighter); S = error of the scaled speed as published (or nan)"""
    f = lambda c, k: T[c][k].astype(float)
    p1, p2 = f("parallax", a), f("parallax", b)
    q1, q2 = p1 - T["bias"][a], p2 - T["bias"][b]
    n1, E1, N1 = triad(T["ra"][a], T["dec"][a]); n2, E2, N2 = triad(T["ra"][b], T["dec"][b])
    nm = n1 + n2; nm /= np.linalg.norm(nm, axis=1)[:, None]
    Em = np.stack([-nm[:, 1], nm[:, 0], 0 * nm[:, 0]], 1); Em /= np.linalg.norm(Em, axis=1)[:, None]
    Nm = np.cross(nm, Em)
    dot = lambda x, y: np.sum(x * y, axis=1)
    th = 2 * np.arcsin(0.5 * np.linalg.norm(n1 - n2, axis=1)) * 206264.806
    d = 0.5 * (1e3 / q1 + 1e3 / q2); d0 = 0.5 * (1e3 / p1 + 1e3 / p2)
    s = th / q1; s0 = th / p1                                            # kAU
    g1, g2 = f("phot_g_mean_mag", a), f("phot_g_mean_mag", b)
    M1, M2 = [P.mass_of_MG(g - 5 * np.log10(d / 10)) for g in (g1, g2)]
    M10, M20 = [P.mass_of_MG(g - 5 * np.log10(d0 / 10)) for g in (g1, g2)]
    kd = (K * d / 1e3)[:, None]
    v1 = kd * (f("pmra", a)[:, None] * E1 + f("pmdec", a)[:, None] * N1)
    v2 = kd * (f("pmra", b)[:, None] * E2 + f("pmdec", b)[:, None] * N2)
    r1, r2 = f("radial_velocity", a), f("radial_velocity", b)
    e1, e2 = [np.maximum(f("radial_velocity_error", k), 0.1) for k in (a, b)]
    h1, h2 = np.isfinite(r1) & np.isfinite(e1), np.isfinite(r2) & np.isfinite(e2)
    w1, w2 = np.where(h1, e1 ** -2, 0), np.where(h2, e2 ** -2, 0)
    w1, w2 = np.nan_to_num(w1), np.nan_to_num(w2)
    vr = (w1 * np.nan_to_num(r1) + w2 * np.nan_to_num(r2)) / np.maximum(w1 + w2, 1e-30)
    Vc = 0.5 * (v1 + v2) + vr[:, None] * nm
    res = lambda v, n: v - (Vc - n * dot(n, Vc)[:, None])
    D = res(v2, n2) - res(v1, n1)
    raw = kd[:, 0:1] * np.stack([f("pmra", b) - f("pmra", a), f("pmdec", b) - f("pmdec", a)], 1)
    dv = np.stack([dot(D, Em), dot(D, Nm)], 1)
    sep = np.stack([dot(n2 - n1, Em), dot(n2 - n1, Nm)], 1); sep /= np.linalg.norm(sep, axis=1)[:, None]
    ca, cd = f("pmra_error", a) ** 2 + f("pmra_error", b) ** 2, f("pmdec_error", a) ** 2 + f("pmdec_error", b) ** 2
    cx = (T["pmra_pmdec_corr"][a] * f("pmra_error", a) * f("pmdec_error", a) + T["pmra_pmdec_corr"][b] * f("pmra_error", b) * f("pmdec_error", b))
    x1, x2 = f("parallax_error", a) / p1, f("parallax_error", b) / p2
    v0 = K * d0 / 1e3 * np.hypot(f("pmra", b) - f("pmra", a), f("pmdec", b) - f("pmdec", a))
    vt0 = v0 / vc_kms(M10 + M20, s0)
    fr2 = (0.5 * 0.055) ** 2 * (M1 ** 2 + M2 ** 2) / (M1 + M2) ** 2 + (1.3 ** 2) / (x1 ** -2 + x2 ** -2)
    return dict(id1=T["source_id"][a], id2=T["source_id"][b], s=s, d=d, M=M1 + M2, M1=M1, M2=M2, dv=dv, raw=raw, pers=raw - dv, u=sep,
                Vp=np.stack([dot(Vc, Em), dot(Vc, Nm)], 1), hasrv=h1 | h2, ca=ca, cd=cd, cx=cx, eps=0.5 * np.hypot(x1, x2),
                th=th, p1=p1, vt0=vt0, vc0=vc_kms(M10 + M20, s0), d0=d0, S=S, fr2=fr2, G2=np.maximum(g1, g2), babs=np.abs(T["b"][a]))


def main():
    OUT.mkdir(exist_ok=True)
    z = np.load(SIDE / "stage_A.npz"); ids = z["source_id"]
    order = np.argsort(ids); sid = ids[order]
    find = lambda x: order[np.searchsorted(sid, x)]
    c = np.load(SIDE / "corr_extract.npz")
    assert np.array_equal(c["source_id"], sid)
    cols = ["ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "bp_rp",
            "ruwe", "ipd_frac_multi_peak", "radial_velocity", "radial_velocity_error", "b"]
    F = {k: z[k] for k in cols}
    av = np.load(SIDE / "AV_sfd98.npz")["av"]
    st = np.load(W / "dr4cs1_shell" / "stage_F" / "stage_F.npz")
    fa, fb, fth, fR = st["a"], st["b"], st["th"], st["R"]
    # the finder's near chance numbers from the near build
    zn = np.load(W / "dr4_extract" / "stage_A.npz")["source_id"]; sn = np.load(W / "dr4_extract" / "stage_F.npz")
    na, nb, nR = zn[sn["a"]], zn[sn["b"]], sn["R"]

    def geom(a, b, th):
        p1, p2 = F["parallax"][a], F["parallax"][b]
        d1, d2 = 1e3 / p1, 1e3 / p2
        sd = np.hypot(1e3 * F["parallax_error"][a] / p1 ** 2, 1e3 * F["parallax_error"][b] / p2 ** 2)
        d = 0.5 * (d1 + d2); g1, g2 = F["phot_g_mean_mag"][a], F["phot_g_mean_mag"][b]
        M = P.mass_of_MG(g1 - 5 * np.log10(d / 10)) + P.mass_of_MG(g2 - 5 * np.log10(d / 10))
        ok = ((np.abs(F["b"][a]) > 15) & (g1 < 17) & (g2 < 17) & (p1 / F["parallax_error"][a] >= 40) & (p2 / F["parallax_error"][b] >= 40)
              & (F["ruwe"][a] < 1.4) & (F["ruwe"][b] < 1.4) & (F["ipd_frac_multi_peak"][a] <= 2) & (F["ipd_frac_multi_peak"][b] <= 2)
              & (M > 0.464) & (M < 4.31) & (np.abs(d1 - d2) < np.minimum(4 * sd, 8)))
        zp = np.abs(p1 - p2) / np.hypot(F["parallax_error"][a], F["parallax_error"][b])
        return ok, d, th / p1, M, zp, np.minimum(3.0, 8 / sd), np.maximum(g1, g2)

    lists = {}
    cnt = {}
    for smp, lo, hi in (("U", 0, 250), ("R", 250, 500)):
        if smp == "U":
            A_, B_ = find(na), find(nb); th_, R_ = sn["th"], nR
        else:
            A_, B_, th_, R_ = fa, fb, fth, fR
        ok, d, s, M, zp, zmax, G2 = geom(A_, B_, th_)
        ok &= (d >= lo) & (d < hi) & (d > 0)
        m = ok & (s > 2) & (s < 60)
        cnt.update({f"{smp}|s": s[m], f"{smp}|R": R_[m], f"{smp}|z": zp[m], f"{smp}|zmax": zmax[m], f"{smp}|G": G2[m], f"{smp}|b": np.abs(F["b"][A_[m]]), f"{smp}|d": d[m]})
        print(smp, "pairs for the sizes", int(m.sum()), "; no R:", int((~np.isfinite(R_[m])).sum()), "of them under 30 kAU", int((~np.isfinite(R_[m]) & (s[m] < 30)).sum()))
        # wide candidates before the last cut
        t = np.load(SH / f"trials_{smp}.npz"); a, b = find(t["i1"]), find(t["i2"])
        assert np.array_equal(ids[a], t["i1"]) and np.array_equal(ids[b], t["i2"])
        sw = F["phot_g_mean_mag"][a] > F["phot_g_mean_mag"][b]; print("  brighter star second:", int(sw.sum()))
        n1, _, _ = triad(F["ra"][a], F["dec"][a]); n2, _, _ = triad(F["ra"][b], F["dec"][b])
        th = 2 * np.arcsin(0.5 * np.linalg.norm(n1 - n2, axis=1)) * 206264.806
        ok1, d1, s1, M_, *_ = geom(a, b, th)
        good = ok1 & (d1 >= lo) & (d1 < hi) & (s1 > 2) & (s1 < 30) & (av[a] < 0.5) & (av[b] < 0.5)
        key = {(x, y) for x, y in zip(t["i1"].tolist(), t["i2"].tolist())}
        mine = ok & (s > 2) & (s < 30) & (R_ < 0.01) & (av[A_] < 0.5) & (av[B_] < 0.5)
        inl = np.array([(x, y) in key or (y, x) in key for x, y in zip(ids[A_[mine]].tolist(), ids[B_[mine]].tolist())])
        print("  candidates", len(a), "pass my copy of the other cuts:", int(good.sum()), "; my list before the known-double, third-star and radial-speed cuts", int(mine.sum()), "holds", int(inl.sum()), "of them")
        print("  registered pairs in the candidates", int(t["reg"].sum()), "passing my copy", int((t["reg"] & good).sum()), "; dust alone removes", int((ok1 & ~((av[a] < 0.5) & (av[b] < 0.5))).sum()))
        lists[smp] = (a[good], b[good])
        # close pairs
        mc = ok & (s > 0.3) & (s < 2) & (av[A_] < 0.5) & (av[B_] < 0.5)
        lists["c" + smp] = (A_[mc], B_[mc])
    # known doubles for the close pairs
    bad = [np.load(W / "dr4cs1_shell" / "w2" / "rows" / f"{n}.npz")["source_id"] for n in NSS]
    bad = np.unique(np.concatenate(bad))
    for k in ("cU", "cR"):
        a, b = lists[k]; m = ~(np.isin(ids[a], bad) | np.isin(ids[b], bad))
        rv1, rv2 = F["radial_velocity"][a], F["radial_velocity"][b]
        print(k, "close pairs", len(a), "without known doubles", int(m.sum()))
        lists[k] = (a[m], b[m])
    # small star table
    use = np.unique(np.concatenate([x for v in lists.values() for x in v]))
    T = {k: v[use] for k, v in F.items()}; T["source_id"] = ids[use]
    i = np.searchsorted(sid, T["source_id"])
    for k in ("parallax_pmra_corr", "parallax_pmdec_corr"):
        T[k] = np.nan_to_num(c[k][i].astype(float))
    # Gaia's parallax offset
    tab = np.genfromtxt(REPO / "closure_2026_12_22/PZA1_star_by_star_parallax/pza1_bias.csv", delimiter=",", skip_header=1, dtype=[("i", "i8"), ("p", "f8"), ("z", "f8")])
    tab = tab[np.isfinite(tab["z"])]; tab = tab[np.argsort(tab["i"])]
    pos = np.minimum(np.searchsorted(tab["i"], T["source_id"]), len(tab) - 1); has = tab["i"][pos] == T["source_id"]
    eps = np.radians(23.4392911); r, dd = np.radians(T["ra"]), np.radians(T["dec"])
    sb = np.sin(dd) * np.cos(eps) - np.cos(dd) * np.sin(eps) * np.sin(r)
    X = np.stack([T["phot_g_mean_mag"], np.where(np.isfinite(T["bp_rp"]), T["bp_rp"], np.nanmedian(T["bp_rp"])), sb], 1).astype(float)
    X /= X[has].std(0)
    zz = tab["z"][pos[has]]; tree = cKDTree(X[has])
    _, nn = tree.query(X, 8); T["bias"] = np.where(has, tab["z"][pos], zz[nn].mean(1))
    _, nn = tree.query(X[has], 9); loo = zz[nn[:, 1:]].mean(1) - zz
    print("offset: stars on file", int(has.sum()), "median %.4f, leave-one-out mean %.5f scatter %.5f mas" % (np.median(zz), loo.mean(), loo.std()))
    out = dict(cnt)
    inv = {k: (np.searchsorted(use, v[0]), np.searchsorted(use, v[1])) for k, v in lists.items()}
    for smp in ("U", "R"):
        a, b = inv[smp]
        S8 = np.array([sigma_vt(T, a, b, 1000, 100 + j) for j in range(8)])
        S = S8.mean(0); C = build(T, a, b, S)
        keep = S <= 0.1 * np.maximum(1, C["vt0"] / 2)
        flip = (S8 <= 0.1 * np.maximum(1, C["vt0"] / 2)).mean(0); print(smp, "kept", int(keep.sum()), "of", len(a), "; undecided between the 8:", int(((flip > 0) & (flip < 1)).sum()), "; with a radial speed %.3f" % C["hasrv"][keep].mean())
        out.update({f"{smp}|p|{k}": v[keep] for k, v in C.items()})
        a, b = inv["c" + smp]; C = build(T, a, b, np.full(len(a), np.nan))
        out.update({f"c{smp}|p|{k}": v for k, v in C.items()})
    np.savez(OUT / "pairs8.npz", **out)


if __name__ == "__main__":
    main()
