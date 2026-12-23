"""WFI17 part 5: clusters whose mass is known from their members' speeds (HeCS-omnibus, Sohn et al. 2020), and eRASS1 clusters, through the same loop and the same distance factors as the lone lenses.
python3 -W ignore -B wfi17_anchor.py <kids|new> -> WFI17_STORE/anchor_<sky>.npz (counts only are printed), with a planted run; ... checks; ... real -> wfi17_anchor_<mode>.out"""
from wfi17_others import *; HERE = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P_(s=""): print(s, flush=True); OUT.append(s)
EA = np.geomspace(300, 2000, 9); MA = np.sqrt((EA[1:] ** 2 + EA[:-1] ** 2) / 2); NA, NRA = len(MA), 30
G_ = 4.30091e-9; rhoc = lambda z: 3 * (70. ** 2 * (.3 * (1 + z) ** 3 + .7)) / (8 * np.pi * G_)                      # Msun / Mpc^3
c200 = lambda M: np.interp(np.log10(M), [13, 14, 15, 16], [6., 5., 4., 3.])
def nfw(M, z, R, c=None):
    """excess and surface density of an NFW halo of M200c [Msun] at R [kpc], Msun/pc^2"""
    c = c200(M) if c is None else c; r2 = (3 * M / (800 * np.pi * rhoc(z))) ** (1 / 3); rs = r2 / c; x = np.asarray(R) / 1e3 / rs; k = M / (4 * np.pi * rs ** 2 * (np.log(1 + c) - c / (1 + c))) / 1e12; lo = x < 1; a = np.where(lo, np.arccosh(1 / np.where(lo, x, .5)) / np.sqrt(np.abs(1 - x * x)), np.arccos(1 / np.where(lo, 2., x)) / np.sqrt(np.abs(x * x - 1))); S = 2 * (1 - a) / (x * x - 1); return k * (4 * (np.log(x / 2) + a) / x ** 2 - S), k * S
def m200(M5, z):
    """M200c of an NFW halo of M500c"""
    M = M5 * 1.45
    for _ in range(40): c = c200(M); r2 = (3 * M / (800 * np.pi * rhoc(z))) ** (1 / 3); r5 = (3 * M5 / (2000 * np.pi * rhoc(z))) ** (1 / 3); x = c * r5 / r2; M = .5 * M + .5 * M5 * (np.log(1 + c) - c / (1 + c)) / (np.log(1 + x) - x / (1 + x))
    return M
def clusters():
    T = [l.split("\t") for l in open(os.path.join(os.path.dirname(REPO), "_external_data", "hecs_omnibus_2026_11_10", "table2.tsv")) if l.strip() and l[0] != "#"]; i = {n: k for k, n in enumerate(T[0])}; T = [t for t in T[3:] if t[i["M200"]].strip()]; g = lambda n: np.array([float(t[i[n]]) for t in T]); a = dict(ra=g("RAJ2000"), de=g("DEJ2000"), z=g("zspec"), M=g("M200") * 1e14, eM=g("e_M200") * 1e14, s=g("sigmaCl"), nm=np.array([t[i["ID"]].strip() for t in T]), src=np.zeros(len(T), int))
    d = fits.open(os.path.join(EXT, "erass1_clusters_bulbul2024", "erass1cl_primary_v3.2.fits"))[1].data; q = (d["M500"] > 0) & (d["PCONT"] < .05); z = np.array(d["BEST_Z"][q], float); M5 = np.array(d["M500"][q], float) * 1e13; ok = (z > .05) & (z < .30); z, M5 = z[ok], M5[ok]; b = dict(ra=np.array(d["RA"][q], float)[ok], de=np.array(d["DEC"][q], float)[ok], z=z, M=np.array([m200(m, y) for m, y in zip(M5, z)]), eM=np.zeros(ok.sum()), s=np.zeros(ok.sum()), nm=np.array([str(x) for x in d["NAME"][q][ok]]), src=np.ones(ok.sum(), int)); o = {k: np.concatenate([a[k], b[k]]) for k in a}; k = (o["z"] > .05) & (o["z"] < .30); return {n: x[k] for n, x in o.items()}
def load(nm):
    if nm == "kids":
        S = {n: np.load(os.path.join(BL, f"s_{n}.npy"), mmap_mode="r") for n in ("ra", "de", "e1", "e2", "w", "zb", "tb")}; S["ST"] = np.load(os.path.join(BL, "s_start.npy")); LOW = np.array([.1, .42, .58, .71, .90, 1.14]); K = np.load(os.path.join(EXT, "fsk1", "sky.npz")); H = K["FRESH"] | K["OLD"]
        def on(ra, de): i, j = np.floor((ra - 120) / .1).astype(int), np.floor((de + 7) / .1).astype(int); o = (i >= 0) & (i < 1250) & (j >= 0) & (j < 140); o[o] = H[i[o], j[o]]; return o
        return S, (.1, 120., -8., 1260, 160), LOW, on, WS.kids_points(np.random.default_rng(271), 400000), lambda r: r
    x, nf = N.sources(float(open(os.path.join(STORE, "sign.txt")).read())); M, F, D0, A = N.sky(x); pts = N.points(F, D0, np.random.default_rng(271), 400000); C_ = .1; R0 = N.R0; dd0 = x[1].min() - .01; NX = 3601; NY = int((x[1].max() - dd0) / C_) + 2; q = ((x[1] - dd0) / C_).astype(int) * NX + ((x[0] - R0) / C_).astype(int); o = np.argsort(q, kind="stable").astype("i4"); S = dict(ST=np.searchsorted(q[o], np.arange(NX * NY + 1)).astype("i8")); del q; S["ra"], S["de"] = x[0][o], x[1][o]
    for n, k in (("e1", 2), ("e2", 3), ("w", 4), ("zb", 5)): S[n] = x[k][o].astype("f4")
    del x, o; S["tb"] = (np.searchsorted((N.ZM[1:] + N.ZM[:-1]) / 2, S["zb"]) + 1).astype("i4"); return S, (C_, R0, dd0, NX, NY), N.ZM, lambda ra, de: N.on(M, D0, ra, de), pts, N.con
def planted(S, geo, NZ, zz, ra, de, z, M, mb):
    """shapes bent by NFW halos alone: every source gets a redshift drawn from its bin's distribution, no noise"""
    C_, R0, D0, NX, NY = geo; e1, e2 = np.zeros(len(S["ra"]), "f4"), np.zeros(len(S["ra"]), "f4"); rng = np.random.default_rng(5); cdf = [np.cumsum(n) / n.sum() for n in NZ]
    for a, d, zl, m in zip(ra, de, z, M):
        DA_ = DCX(zl) / (1 + zl); th = np.degrees(2.05 / DA_); i0, i1 = [int(np.clip((a + s * th / np.cos(np.radians(d)) - R0) // C_, 0, NX - 1)) for s in (-1, 1)]
        for j in range(max(int((d - th - D0) // C_), 0), min(int((d + th - D0) // C_), NY - 1) + 1):
            s = slice(int(S["ST"][j * NX + i0]), int(S["ST"][j * NX + i1 + 1])); q = np.arange(s.start, s.stop)
            if not len(q): continue
            dd = np.array(S["de"][s]) - d; dr = (np.array(S["ra"][s]) - a) * np.cos(np.radians(.5 * (np.array(S["de"][s]) + d))); r2 = dr ** 2 + dd ** 2; R = np.sqrt(r2) * np.pi / 180 * DA_ * 1e3; k = (R > 250) & (R < 2050) & (np.array(S["tb"][s]) > 0); tb = np.array(S["tb"][s])[k] - 1; zs = np.zeros(k.sum())
            for b in range(len(NZ)): w = tb == b; zs[w] = np.interp(rng.random(w.sum()), cdf[b], zz)
            D, Su = nfw(m, zl, R[k]); B = PF * DCX(zl) / (1 + zl) * np.clip(1 - DCX(zl) / DCX(np.maximum(zs, 1e-3)), 0, None); g = D * B / (1 - Su * B) * (1 + mb[tb]); e1[q[k]] += -g * ((dr ** 2 - dd ** 2) / r2)[k]; e2[q[k]] += g * (2 * dr * dd / r2)[k]
    return e1, e2
def nzof(nm):
    o = Oth(nm)
    if nm == "kids": d = fits.open(os.path.join(REPO, "..", "_external_data", "kl1_kids_legacy_2026_11_10", "KiDS_Legacy_cosmic_shear_data_release", "data", "KiDS_Legacy_xipm.fits"))["NZ_SOURCE"].data; return np.array(d["Z_MID"], float), [np.array(d[f"BIN{b}"], float) for b in range(1, 7)], o.m
    zz, q = N.nz(); return zz, [q[b, 0] for b in range(4)], o.m
def make(nm):
    t0 = time.time(); S, geo, LOW, on, pts, con = load(nm); T = clusters(); ra = con(T["ra"]); k = on(T["ra"], T["de"]); T = {n: x[k] for n, x in T.items()}; ra = ra[k]; n = len(ra); L = lib(); print(nm, "clusters on the sky", n, "with speeds", (T["src"] == 0).sum(), f"{time.time() - t0:.0f} s", flush=True); g = np.arange(n); a = (geo, ra, T["de"], T["z"], g, n, LOW, EA); O = run(L, S, *a); R = 0.; rng = np.random.default_rng(272)
    for _ in range(NRA): t = rng.integers(0, len(pts[0]), n); R = R + run(L, S, geo, pts[0][t], pts[1][t], T["z"], g, n, LOW, EA)
    print(f"sky and random points {time.time() - t0:.0f} s", flush=True); zz, NZ, mb = nzof(nm); h = T["src"] == 0; S = dict(S); S["e1"], S["e2"] = planted(S, geo, NZ, zz, ra[h], T["de"][h], T["z"][h], T["M"][h], mb); Q = run(L, S, geo, ra[h], T["de"][h], T["z"][h], np.arange(h.sum()), int(h.sum()), LOW, EA); np.savez(os.path.join(ST17, f"anchor_{nm}.npz"), O=O, R=R, Q=Q, **T); print(f"planted {time.time() - t0:.0f} s", flush=True)
class An:
    def __init__(s, nm):
        F = np.load(os.path.join(ST17, f"anchor_{nm}.npz")); s.F, s.nm = F, nm; zz, NZ, s.m = nzof(nm); s.nb = len(NZ); z = F["z"]; s.B = np.array([PF * DCX(z) / (1 + z) * np.interp(z, ZG, betas(zz, a)[25]) for a in NZ]).T; s.O, s.R, s.Q = F["O"][:, 3:], F["R"][:, 3:], F["Q"][:, 3:]; s.z, s.M = z, F["M"]; s.fr = s.O[..., 3].sum((1, 2)) / np.maximum(s.R[..., 3].sum((1, 2)) / NRA, 1e-9)
        s.T, s.Su = [np.array([nfw(m, a, MA)[i] for m, a in zip(s.M, z)]) for i in (0, 1)]
    def ratio(s, k, O=None, col=0, count=True, rings=slice(0, NA), bins=None, sub=True, T=None, Su=None):
        """per cluster: numerator and denominator of the amplitude over the forecast (reduced shear), weights of shape noise"""
        O = s.O[k] if O is None else O; B = s.B[k][:, :, None]; w = O[..., 2]; W = np.maximum(w, 1e-30); T, Su = [(x if y is None else y)[k][:, None] if y is None else y[:, None] for x, y in ((s.T, T), (s.Su, Su))]; F = T * B / np.maximum(1 - Su * B, .2) * (1 + s.m)[None, :, None]
        R = s.R[k]; f = np.maximum(O[..., 2].sum(0) / np.maximum(R[..., 2].sum(0) / NRA / 1., 1e-30), 1.)[None] if count else 1.; y = O[..., col] / W * f - (R[..., col] / np.maximum(R[..., 2], 1e-30) if sub else 0.); u = w.copy(); u[:, [b for b in range(s.nb) if bins is not None and b not in bins]] = 0; return (u * F * y)[..., rings].sum((1, 2)), (u * F * F)[..., rings].sum((1, 2)), (u * F * y).sum(1), (u * F * F).sum(1), f
def boot(n, d, rng, B=2000): i = rng.integers(0, len(n), (B, len(n))); return float((n[i].sum(1) / d[i].sum(1)).std())
def mass_factor(s, k, rings=slice(0, NA), **a):
    """the one factor on every known mass for which the forecast fits best"""
    X = np.geomspace(.3, 2.5, 45); r = []
    for x in X:
        T, Su = [np.array([nfw(m * x, z, MA)[i] for m, z in zip(s.M[k], s.z[k])]) for i in (0, 1)]; n, d, *_ = s.ratio(k, rings=rings, T=T, Su=Su, **a); r.append(n.sum() / d.sum())
    return float(np.exp(np.interp(0, np.log(r)[::-1] if r[0] > r[-1] else np.log(r), np.log(X)[::-1] if r[0] > r[-1] else np.log(X))))
if __name__ == "__main__":
    mode = sys.argv[1]; del OUT[:]; fm = lambda x, d=2: " ".join(f"{v:.{d}f}" for v in np.atleast_1d(x)); rng = np.random.default_rng(3)
    if mode in ("kids", "new"): make(mode); sys.exit()
    S = [An(n) for n in ("kids", "new")]; NMS = {"kids": "KiDS-Legacy", "new": "DECADE"}
    if mode == "checks":
        bad = 0
        for s in S:
            k = np.flatnonzero((s.F["src"] == 0) & (s.fr > .5)); h = np.flatnonzero(s.F["src"] == 0); q = np.isin(h, k); n, d, *_ = s.ratio(k, O=s.Q[q], count=False, sub=False); r = n.sum() / d.sum(); ok = abs(r - 1) < .02; bad += not ok; P_(f"{'PASS' if ok else 'FAIL'} (d) {NMS[s.nm]}: planted NFW halos of {len(k)} clusters with speeds come back at {r:.4f}; each: {fm(n / d, 3)}")
            for lab, kk in (("speeds", k), ("eRASS1", np.flatnonzero((s.F["src"] == 1) & (s.fr > .5)))): n, d, *_ = s.ratio(kk, col=1); r, e = n.sum() / d.sum(), boot(n, d, rng); ok = abs(r) < 3 * e; bad += not ok; P_(f"{'PASS' if ok else 'FAIL'} (d) {NMS[s.nm]}, {lab}: cross shear over the forecast {r:+.3f} +- {e:.3f}")
        P_("ALL PASS" if not bad else f"{bad} FAIL")
    if mode == "real":
        assert "ALL PASS" in open(os.path.join(HERE, "wfi17_anchor_checks.out")).read(); J = {}
        for src, lab in ((0, "clusters with members' speeds (HeCS-omnibus)"), (1, "eRASS1 clusters, chance of being false below 0.05")):
            P_(f"== {lab}: tangential shear over the NFW forecast of the known mass, 300 kpc to 2 Mpc")
            al = {}
            for tag, kw, cut in (("main", {}, None), ("members not counted out", dict(count=False), None), ("300 kpc to 1 Mpc", dict(rings=slice(0, 5)), None), ("beyond 1 Mpc", dict(rings=slice(5, NA)), None), ("far source bins only", dict(bins="far"), None), ("near source bins only", dict(bins="near"), None), ("without A1689 and A1835", {}, ("A1689", "A1835"))):
                a = []
                for s in S:
                    k = np.flatnonzero((s.F["src"] == src) & (s.fr > .5) & (~np.isin(s.F["nm"], cut) if cut else True)); kk = dict(kw); half = {"kids": 4, "new": 2}[s.nm]
                    if "bins" in kk: kk["bins"] = range(half, s.nb) if kk["bins"] == "far" else range(half)
                    n, d, nr, dr, f = s.ratio(k, **kk); r, e = n.sum() / d.sum(), boot(n, d, rng); a.append((r, e)); x = ""
                    if tag == "main":
                        x = f"; {len(k)} clusters, median mass {np.median(s.M[k]) / 1e14:.1f}e14, z {np.median(s.z[k]):.2f}; by ring {fm(nr.sum(0) / dr.sum(0))}; sources over random {fm(s.O[k][..., 3].sum((0, 1)) / (s.R[k][..., 3].sum((0, 1)) / NRA))}; one factor on the masses {mass_factor(s, k):.2f}"
                        if src == 0: P_("   each: " + "; ".join(f"{s.F['nm'][i]} (z {s.z[i]:.2f}, {s.F['s'][i]:.0f} km/s, {s.M[i] / 1e14:.1f}e14) {p / q:.2f}+-{math.sqrt((s.O[i][..., 4] * (s.T[i][None] * s.B[i][:, None]) ** 2).sum()) / q:.2f}" for i, p, q in zip(k, n, d)))
                    P_(f"  [{tag}] {NMS[s.nm]} {r:.3f} +- {e:.3f}{x}")
                a = np.array(a); w = a[:, 1] ** -2.; J[f"{src}|{tag}"] = al[tag] = (float((w * a[:, 0]).sum() / w.sum()), float(w.sum() ** -.5)); P_(f"  [{tag}] both joined {al[tag][0]:.3f} +- {al[tag][1]:.3f}")
        json.dump(J, open(os.path.join(HERE, "wfi17_anchor_real.json"), "w"), indent=0)
    open(os.path.join(HERE, f"wfi17_anchor_{mode}.out"), "w").write("\n".join(OUT) + "\n")
