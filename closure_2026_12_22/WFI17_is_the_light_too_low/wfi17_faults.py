"""WFI17 part 1c (amendment A2): redshifts off by s, a share d of sources at or before the lens, a shape error e at 100 kpc: measured on other galaxies three ways, joined, and put as priors into the fit of the lone lenses.
python3 -W ignore -B wfi17_faults.py <checks|real> -> wfi17_faults_<mode>.out, .json"""
from wfi17_others import *
OUT = []; HERE = os.path.dirname(os.path.abspath(__file__)); GGL = os.path.join(os.path.dirname(REPO), "_external_data", "desi_dr1_lensing", "extracted")
def P_(s=""): print(s, flush=True); OUT.append(s)
GR = {1: np.linspace(-.24, .24, 97), 2: np.linspace(-1., .95, 131), 3: np.linspace(-.012, .012, 121)}
class Data:
    """any set of signals per source bin: Y, v, iB [group, bin, ring] in Msun/pc^2, g [group, bin, s], zm per bin, radii in kpc"""
    def __init__(s, Y, v, iB, g, zm, R): s.Y, s.v, s.iB, s.g, s.zm, s.R = Y, v, iB, g, np.array(zm), R
    def gain(s, m, x):
        if m == 1: i = np.clip((x - SG[0]) / (SG[1] - SG[0]), 0, len(SG) - 1.001); a = int(i); return ((1 - (i - a)) * s.g[..., a] + (i - a) * s.g[..., a + 1])[..., None]
        return (1 - x * .5 / s.zm)[None, :, None] if m == 2 else np.ones((1, len(s.zm), 1))
    def chi(s, m, x, r, Y=None):
        Y = s.Y if Y is None else Y; g = s.gain(m, x); y = Y[..., r] + (x * s.iB[..., r] * 100 / s.R[..., r] if m == 3 else 0.); w = 1 / s.v[..., r]; T = (w * g * y).sum(1, keepdims=True) / np.maximum((w * g * g).sum(1, keepdims=True), 1e-300); return float((w * (y - g * T) ** 2).sum())
    def best(s, m, r, Y=None):
        X = GR[m]; q = np.array([s.chi(m, x, r, Y) for x in X]); i = int(np.clip(q.argmin(), 2, len(X) - 3)); a = np.polyfit(X[i - 2:i + 3], q[i - 2:i + 3], 2); a0 = max(a[0], 1e-12); lo, hi = [np.interp(q.min() + 1, *z) if len(z[0]) > 1 else np.nan for z in ((q[:i + 1][::-1], X[:i + 1][::-1]), (q[i:], X[i:]))]; e = np.nanmax([a0 ** -.5, np.nanmean([X[i] - lo, hi - X[i]])]); return float(np.clip(-a[1] / (2 * a0), X[0], X[-1])), float(e), float(q.min()), float(s.chi(0, 0., r, Y))
    def plant(s, m, x, rng):
        T = 60 * (100 / s.R) ** .9 * np.ones(s.Y.shape); return T * s.gain(m, x) - (x * s.iB * 100 / s.R if m == 3 else 0.) + rng.normal(size=s.Y.shape) * np.sqrt(np.minimum(s.v, 1e10))
MIDS = np.sqrt((ED[1:] ** 2 + ED[:-1] ** 2) / 2)
def own(nm, suf, pw=None, ms=slice(0, 5)):
    o = Oth(nm, suf); Y, v, iB, n, cn = o.tab(ms, pw); k = Y.shape[0] * Y.shape[1]; g = np.moveaxis(o.g[:, :, ms], 1, -1)
    return Data(Y.reshape(k, o.nb, NR), v.reshape(k, o.nb, NR), (iB * np.ones(Y.shape)).reshape(k, o.nb, NR), np.moveaxis(g, 0, 2).reshape(k, o.nb, len(SG)), o.zm, MIDS * np.ones(Y.shape[-1:]))
LENS = (("BGS_BRIGHT", .1, .2), ("BGS_BRIGHT", .2, .3), ("BGS_BRIGHT", .3, .4), ("LRG", .4, .6))
def published(sv, tag, nb):
    """Heydenreich et al. 2025, lensing of DESI DR1 per source bin, in physical units with H0 70"""
    NZ = [np.loadtxt(os.path.join(GGL, "covariances", f"pzwei_sources_{tag}_tom{b + 1}_zmax3.dat"), skiprows=1) for b in range(nb)]; zm = [float((q[:, 0] * q[:, 1]).sum() / q[:, 1].sum()) for q in NZ]; Y, v, iB, g, R, use = [], [], [], [], [], []
    for nm, z0, z1 in LENS:
        y_, v_, i_, g_, u_ = [], [], [], [], []; r_ = None
        for b in range(nb):
            f = os.path.join(GGL, "ggl", sv, f"deltasigma_{nm}_zmin_{z0}_zmax_{z1}_lenszbin_{b}_blindA_boost_False.fits"); ok = os.path.exists(f); d = fits.open(f)[1].data if ok else None; zl = float(np.nanmean(d["z_l"])) if ok else .5 * (z0 + z1); ok = ok and zm[b] > zl + .2
            if not ok: y_.append(np.zeros(11)); v_.append(np.full(11, 1e30)); i_.append(np.ones(11)); g_.append(np.ones(len(SG))); continue
            f_ = .7 * (1 + zl) ** 2; r_ = (d["rp"] * 1e3 / .7 / (1 + zl))[:11]; bt = betas(NZ[b][:, 0], NZ[b][:, 1])[:, :]; bz = np.array([np.interp(zl, ZG, x) for x in bt]); y_.append(np.array(d["ds"][:11], float) * f_); v_.append((np.array(d["ds_err"][:11], float) * f_) ** 2); i_.append(np.full(11, 1 / (PF * DCX(zl) / (1 + zl) * bz[25]))); g_.append(bz / bz[25]); u_.append((b + 1, zl))
        Y.append(y_); v.append(v_); iB.append(i_); g.append(g_); R.append(r_ if r_ is not None else np.full(11, 1e3)); use.append(u_)
    return Data(np.array(Y), np.array(v), np.array(iB), np.array(g), zm, np.array(R)[:, None, :]), use
def sets(nm):
    tw = {"kids": ("KiDS", "kids1000", 5), "new": ("DES", "desy3", 4)}[nm]; return own(nm, ""), own(nm, "_high"), published(*tw)
if __name__ == "__main__":
    mode = sys.argv[1]; NM2 = {"kids": "KiDS-Legacy", "new": "DECADE"}; TW = {"kids": "KiDS-1000", "new": "DES Y3"}; IN_, ALL = slice(0, IN), slice(0, NR); SM = {1: slice(0, 11), 2: slice(0, 11), 3: slice(0, 5)}; fm = lambda x, d=3: " ".join(f"{q:.{d}f}" for q in np.atleast_1d(x)); J = {}
    if mode == "checks":
        bad, SC = [], {}; PL = {1: (-.05, 0.), 2: (.2, 0.), 3: (.003, 0.)}
        for nm in ("kids", "new"):
            lo, hi, (pu, use) = sets(nm); P_(f"{TW[nm]} source bins used per lens sample: " + "; ".join(f"{l[0]} {l[1]} to {l[2]}: " + " ".join(f"{b} (lens {z:.2f})" for b, z in u) for l, u in zip(LENS, use)))
            for lab, D, r in (("low", lo, {1: IN_, 2: IN_, 3: IN_}), ("high", hi, {1: IN_, 2: IN_, 3: IN_}), ("pub", pu, SM)):
                for m in (1, 2, 3):
                    def draws(x, seed): g = np.random.default_rng(seed); return np.array([(lambda a: ((a[0] - x) / a[1], a[1]))(D.best(m, r[m], D.plant(m, x, g))) for _ in range(100)])
                    k = SC[f"{nm}|{lab}|{m}"] = float(max(1., *(draws(x, 77)[:, 0].std() for x in PL[m])))
                    for x in PL[m]:
                        q = draws(x, 78); q[:, 0] /= k; ok = abs(q[:, 0].mean()) < .7 and .6 < q[:, 0].std() < 1.5
                        if not ok: bad.append(f"{nm}|{lab}|{m}")
                        P_(f"{'PASS' if ok else 'FAIL'} {nm}, {lab}: planted {NM[m][:2]} {x}: errors times {k:.2f}; 100 fresh draws {q[:, 0].mean():+.2f} +- {q[:, 0].std():.2f} errors off, error {k * q[:, 1].mean():.4f}")
        json.dump(dict(scale=SC, out=sorted(set(bad))), open(os.path.join(HERE, "wfi17_faults_scale.json"), "w"), indent=0); P_("ALL PASS" if not bad else f"{len(bad)} FAIL, left out of the joining: {sorted(set(bad))}")
    if mode == "real":
        sc = json.load(open(os.path.join(HERE, "wfi17_faults_scale.json"))); SC, LEFT = sc["scale"], sc["out"]; fr = json.load(open(os.path.join(HERE, "wfi17_others_real.json")))["front|all other galaxies|0"]; PRIOR = {}; S = {n: Survey(n) for n in ("kids", "new")}; A = {n: S[n].amps() for n in S}
        def jk(nm, suf, m, r): D = own(nm, suf); v, e, c1, c0 = D.best(m, r); e *= SC[f"{nm}|{'high' if suf else 'low'}|{m}"]; q = np.array([own(nm, suf, (np.arange(NPT) != p).astype(float)).best(m, r)[0] for p in range(NPT)]); return v, max(e, math.sqrt((NPT - 1) / NPT * ((q - q.mean()) ** 2).sum())), c1, c0
        def join(L): v, e = np.array(L).T; w = e ** -2.; a = (w * v).sum() / w.sum(); c = ((v - a) ** 2 * w).sum(); return float(a), float(w.sum() ** -.5 * max(1., math.sqrt(c / max(len(v) - 1, 1)))), float(c)
        for nm in ("kids", "new"):
            pu = published(*{"kids": ("KiDS", "kids1000", 5), "new": ("DES", "desy3", 4)}[nm])[0]
            for m in (1, 2, 3):
                a, b, a1, b1 = jk(nm, "", m, IN_), jk(nm, "_high", m, IN_), jk(nm, "", m, ALL), jk(nm, "_high", m, ALL); c = pu.best(m, SM[m]); c = (c[0], c[1] * SC[f"{nm}|pub|{m}"]) + c[2:]; gone = {k: f"{nm}|{k}|{m}" in LEFT for k in ("low", "high", "pub")}; fx = [(-fr[0], fr[1])] if nm == "kids" and m == 3 else []; L = {"main": [a[:2], b[:2], c[:2]] + fx, "to 1 Mpc": [a1[:2], b1[:2], c[:2]] + fx, "without published": [a[:2], b[:2]] + fx, "without z 0.3 to 0.5": [a[:2], c[:2]] + fx}
                drop = [t[:2] for k, tt in (("low", (a, a1)), ("high", (b, b1)), ("pub", (c,))) if gone[k] for t in tt]; L = {k: [t for t in x if t not in drop] for k, x in L.items()}
                for k in L: PRIOR[k, m, nm] = join(L[k])
                P_(f"{NM2[nm]}, {NM[m]}: other galaxies below z 0.3 {a[0]:+.4f} +- {a[1]:.4f}; z 0.3 to 0.5 {b[0]:+.4f} +- {b[1]:.4f}; (to 1 Mpc {a1[0]:+.4f} +- {a1[1]:.4f}; {b1[0]:+.4f} +- {b1[1]:.4f}); published {TW[nm]} {c[0]:+.4f} +- {c[1]:.4f} (chi-square {c[2]:.1f} against {c[3]:.1f} without)" + (f"; sources in front {-fr[0]:+.4f} +- {fr[1]:.4f}" if fx else "") + f" -> joined {PRIOR['main', m, nm][0]:+.4f} +- {PRIOR['main', m, nm][1]:.4f} (spread {PRIOR['main', m, nm][2]:.1f} for {len(L['main']) - 1})"); J[f"fault|{nm}|{m}"] = PRIOR["main", m, nm]
        h = published("HSCY3", "hscy3", 4); P_("information, HSC Y3 published: " + "; ".join(f"{NM[m][:2]} {v:+.4f} +- {e:.4f}" for m in (1, 2, 3) for v, e, *_ in (h[0].best(m, SM[m]),)))
        for lab, nn in (("KiDS", ("kids",)), ("DECADE", ("new",)), ("both, one f per class", ("kids", "new"))):
            sv, aa = [S[n] for n in nn], [A[n] for n in nn]; r0 = fit(sv, aa, 0)
            for k in ("main", "to 1 Mpc", "without published", "without z 0.3 to 0.5"):
                R = [fit(sv, aa, m, pri={n: PRIOR[k, m, n] for n in nn}) for m in (1, 2, 3)]; f = np.array([r["f0"] for r in R]); e = np.array([r["e"] for r in R]); ex = np.sqrt(np.maximum(e ** 2 - r0["e"] ** 2, 0)); cz = f.mean() / r0["f0"]; ez = math.hypot(ex.mean(), (f.max() - f.min()) / 2) / r0["f0"]; cc = np.mean([r["f"] for r in R], 0) / r0["f"]; J[f"cz|{lab}|{k}"] = dict(cz=cz, e=ez, byclass=cc.tolist(), f=f.tolist(), ef=e.tolist(), f0=r0["f0"], e0=r0["e"])
                P_(f"{lab} [{k}]: f without a fault {r0['f0']:.3f} +- {r0['e']:.3f}; with M1, M2, M3 as measured elsewhere {fm(f)} +- {fm(e)} (faults {'; '.join(fm(r['x'], 4) for r in R)}) -> c_z {cz:.3f} +- {ez:.3f}; by class {fm(cc, 2)}")
        json.dump(J, open(os.path.join(HERE, "wfi17_faults_real.json"), "w"), indent=0)
    open(os.path.join(HERE, f"wfi17_faults_{mode}.out"), "w").write("\n".join(OUT) + "\n")
