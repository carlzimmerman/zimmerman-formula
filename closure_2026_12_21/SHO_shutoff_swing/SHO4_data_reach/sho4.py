"""SHO4: can data see an end of the law x mu(x) = y at X = 28..61 a0?  See PLAN.md.  Information only.
Run:  OMP_NUM_THREADS=1 python3 sho4.py > sho4.out          (normal)
      OMP_NUM_THREADS=1 python3 sho4.py MUTATE > sho4_MUTATE.out   (end removed from the fitted model; must fail)"""
import csv, glob, json, os, sys
import numpy as np

MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.normpath(os.path.join(HERE, "..", "..", "..", "real_research", "data"))
KPC, GSI, MSUN, PC = 3.0857e19, 6.6743e-11, 1.98892e30, 3.0857e16
AU, C = 1.495978707e11, 2.99792458e8
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
XQ = [28., 40., 54., 61.]
GRID = np.array([8, 10, 12, 14, 16, 18, 20, 22, 25, 28, 31, 34, 37, 40, 45, 50, 54, 61, 70, 80, 100.])
SD_UP, SD_GR = 0.25, 0.20
NMOCK = 300
RES, OK = {}, []


def chk(name, cond, detail=""):
    OK.append(bool(cond))
    print(("PASS " if cond else "FAIL ") + name + (f"   ({detail})" if detail else ""), flush=True)


# ---------------------------------------------------------------- the law
def simple(y):
    return 0.5 * (y + np.sqrt(y * y + 4 * y))


_xt = np.logspace(-5, 4, 60001)
_tab = {}


def law(y, X, shape):
    """x(y) and dx/dy"""
    x = simple(y)
    d = (1 + x) ** 2 / (x * (2 + x))
    if np.isinf(X):
        return x, d
    if shape == "sharp":
        x = np.where(y >= X, y, np.minimum(x, X))
        d = np.where(y >= X, 1.0, np.where(x >= X, 0.0, d))
        return x, d
    if X not in _tab:
        yt = _xt * (1 - np.exp(-(_xt / X) ** 2) / (1 + _xt))
        assert np.all(np.diff(yt) > 0)
        _tab[X] = (np.log(yt), np.gradient(np.log(_xt), np.log(yt)))
    ly, sl = _tab[X]
    q = np.log(y)
    x = np.exp(np.interp(q, ly, np.log(_xt)))
    return x, np.interp(q, ly, sl) * x / y


def fitlaw(y, X, shape):
    return law(y, np.inf if MUT else X, shape)


# ---------------------------------------------------------------- data
def load():
    meta = {}
    for ln in open(os.path.join(DATA, "SPARC_Lelli2016c.mrt")):
        p = ln.split()
        if len(p) >= 18 and p[1].lstrip("-").isdigit():
            try:
                meta[p[0]] = dict(D=float(p[2]), eD=float(p[3]), inc=float(p[5]), einc=float(p[6]), Q=int(p[17]))
            except ValueError:
                pass
    gal, miss = [], []
    for fn in sorted(glob.glob(os.path.join(DATA, "sparc_data", "*_rotmod.dat"))):
        n = os.path.basename(fn)[:-11]
        d = np.atleast_2d(np.loadtxt(fn, comments="#"))
        if n not in meta:
            miss.append(n)
            continue
        m = (d[:, 0] > 0) & (d[:, 1] > 0)
        d = d[m]
        r = d[:, 0] * KPC
        sq = lambda v: v * np.abs(v) * 1e6 / r
        gal.append(dict(name=n, **meta[n], rk=d[:, 0], r=r, V=d[:, 1], eV=d[:, 2], gas=sq(d[:, 3]), disk=sq(d[:, 4]), bul=sq(d[:, 5])))
    return gal, miss


def model(g, a0, th, X, shape, lawf):
    """V (km/s) and Jacobian; th (m,4) = ln Up_d/0.5, ln Up_b/0.7, gradient per decade, ln acceleration scale"""
    yd = 0.5 * np.exp(th[:, :1]) * g["disk"] / a0
    lr = np.log10(g["rk"])
    yb = 0.7 * np.exp(th[:, 1:2] + th[:, 2:3] * lr) * g["bul"] / a0
    y0 = g["gas"] / a0 + yd + yb
    y = np.maximum(y0, 1e-4)
    x, dx = lawf(y, X, shape)
    dx = np.where(y0 > 1e-4, dx, 0.0)
    V = np.sqrt(a0 * x * g["r"] * np.exp(th[:, 3:4])) / 1e3
    f = V / (2 * x) * dx
    return V, np.stack([f * yd, f * yb, f * yb * lr, V / 2], axis=-1)


def fit(g, a0, X, shape, Vd, err, cen, sd, starts, nit=40):
    """batch Levenberg-Marquardt. Vd (m,n), cen (m,4), starts list of (m,4). returns chi2 (m,), theta"""
    m = Vd.shape[0]
    k = len(starts)
    th = np.concatenate(starts)
    Vd, cen = np.tile(Vd, (k, 1)), np.tile(cen, (k, 1))
    lam = np.full(m * k, 1e-3)

    def c2(t, jac=False):
        V, J = model(g, a0, t, X, shape, fitlaw)
        res = (Vd - V) / err
        pr = (cen - t) / sd
        return (res ** 2).sum(1) + (pr ** 2).sum(1), res, pr, J
    c, res, pr, J = c2(th)
    I = np.eye(4)
    for _ in range(nit):
        Jw = J / err[None, :, None]
        H = np.einsum("mni,mnj->mij", Jw, Jw) + np.diag(1 / sd ** 2)
        b = np.einsum("mni,mn->mi", Jw, res) + pr / sd
        dg = np.einsum("mii->mi", H)
        st = np.linalg.solve(H + lam[:, None, None] * dg[:, :, None] * I, b[..., None])[..., 0]
        t2 = th + np.clip(st, -0.5, 0.5)
        n2, r2, p2, J2 = c2(t2)
        good = n2 < c
        gain = np.max(np.where(good, c - n2, 0))
        th = np.where(good[:, None], t2, th)
        res = np.where(good[:, None], r2, res)
        pr = np.where(good[:, None], p2, pr)
        J = np.where(good[:, None, None], J2, J)
        c = np.where(good, n2, c)
        lam = np.clip(np.where(good, lam / 5, lam * 6), 1e-9, 1e9)
        if gain < 1e-5 and _ > 8:
            break
    c = c.reshape(k, m)
    i = c.argmin(0)
    return c[i, np.arange(m)], th.reshape(k, m, 4)[i, np.arange(m)]


def sds(g):
    s = np.hypot(g["eD"] / g["D"], 2 / np.tan(np.radians(g["inc"])) * np.radians(g["einc"]))
    return np.array([SD_UP, SD_UP, SD_GR, max(s, 0.01)])


OFF = [np.zeros(4), np.array([.2, .2, 0, 0]), np.array([-.2, -.2, 0, 0]), np.array([0, .25, .1, 0]), np.array([0, -.25, -.1, 0])]


def scan(g, a0, shape, Vd, err, cen, sd, light=False):
    """chi2 for X=inf and every GRID value, (m, 1+len(GRID))"""
    ci, ti = fit(g, a0, np.inf, shape, Vd, err, cen, sd, [cen])
    out, ths = [ci], [ti]
    prev = ti
    for X in GRID[::-1]:
        st = [ti, prev, cen] if light else [ti, prev] + [cen + o for o in OFF]
        c, prev = fit(g, a0, X, shape, Vd, err, cen, sd, st)
        out.append(c)
        ths.append(prev)
    return np.stack([out[0]] + out[:0:-1], 1), [ths[0]] + ths[:0:-1]


# ================================================================ controls on the law
print("== controls on the law" + ("  [MUTATED MODEL: the end is removed]" if MUT else ""))
y = np.logspace(-3, 3, 4001)
for X in XQ:
    x, _ = fitlaw(y, X, "sharp")
    off = np.abs(x - X) > 1e-9
    mu = np.where(x < X, x / (1 + x), 1.0)
    chk(f"C1 sharp X={X:.0f}: x mu(x) = y away from the jump", np.max(np.abs(x * mu / y - 1)[off]) < 1e-9)
for X in [54.278]:
    t = np.linspace(0, X, 2000001)
    num = 2 * np.trapz(t / (1 + t), t)
    chk("C2 Delta(54.278) = 2[X - ln(1+X)] = 32 pi", abs(num - 2 * (X - np.log(1 + X))) < 1e-6 and abs(num - 32 * np.pi) < 2e-3, f"{num:.4f} vs {32*np.pi:.4f}")

GAL, miss = load()
print(f"\n== SPARC: {len(GAL)} galaxies, {sum(len(g['r']) for g in GAL)} points; no table row for {miss}")
chk("D1 all 175 mass models matched to the table", len(GAL) == 175)
RES["counts"] = {}


def cuts(g):
    return g["Q"] <= 2 and g["inc"] >= 30 and len(g["r"]) >= 5


CC = np.zeros(4)
for foot, a0 in A0.items():
    xo = [g["V"] ** 2 * 1e6 / g["r"] / a0 for g in GAL]
    xb = [np.maximum(g["gas"] + .5 * g["disk"] + .7 * g["bul"], 0) / a0 for g in GAL]
    cu = [cuts(g) for g in GAL]
    xe = [np.where(g["eV"] / g["V"] < 0.1, v, 0) for g, v in zip(GAL, xo)]
    if foot == "canonical":
        print("  points with g_obs above 54 a0:", [(g["name"], round(float(rk), 2), round(float(V), 1), float(eV), round(float(v), 1)) for g, a in zip(GAL, xo) for rk, V, eV, v in zip(g["rk"], g["V"], g["eV"], a) if v > 54])
    d = {}
    for lab, arr, sel in [("g_obs, cuts and velocity error < 10%", xe, cu), ("g_obs, all", xo, [True] * 175), ("g_obs, quality cuts", xo, cu), ("g_N (0.5, 0.7), quality cuts", xb, cu)]:
        a = np.concatenate([v for v, s in zip(arr, sel) if s])
        d[lab] = dict(max=round(float(a.max()), 2), galaxies28=int(sum((v > 28).any() for v, s in zip(arr, sel) if s)),
                      **{f"above{int(X)}": int((a > X).sum()) for X in XQ})
        print(f"  {foot:9s} {lab:30s}", d[lab])
    RES["counts"][foot] = d

# ================================================================ the fit
rng = np.random.default_rng(20261221)
iq = {X: 1 + int(np.where(GRID == X)[0][0]) for X in XQ}
RES["sparc"] = {}
STORE = {}
for foot, a0 in A0.items():
    use = [g for g in GAL if cuts(g) and max((g["V"] ** 2 * 1e6 / g["r"]).max(), (g["gas"] + .5 * g["disk"] + .7 * g["bul"]).max()) > 5 * a0]
    for shape in ["sharp", "smooth"]:
        for floor in ([5., 0., 10.] if not MUT else [5.]):
            tot = np.zeros(1 + len(GRID))
            per, best = {}, []
            for g in use:
                sd = sds(g)
                err0 = np.hypot(g["eV"], floor)
                c0, _ = scan(g, a0, shape, g["V"][None], err0, CC[None], sd)
                f = max(1.0, np.sqrt(c0.min() / len(g["r"])))
                err = err0 * f
                c, th = scan(g, a0, shape, g["V"][None], err, CC[None], sd)
                tot += c[0]
                per[g["name"]] = c[0] - c[0, 0]
                best.append((g, sd, err, th[0], f))
            dchi = tot - tot[0]
            key = f"{foot}/{shape}/floor{int(floor)}"
            ib = int(dchi[1:].argmin())
            R = dict(n_galaxies=len(use), chi2_inf=float(tot[0]), n_points=int(sum(len(g["r"]) for g in use)),
                     dchi2={f"{X:.0f}": round(float(dchi[iq[X]]), 3) for X in XQ},
                     scan={f"{X:.0f}": round(float(v), 3) for X, v in zip(GRID, dchi[1:])},
                     best_X=float(GRID[ib]), best_dchi2=round(float(dchi[1 + ib]), 3))
            top = sorted(per.items(), key=lambda kv: -abs(kv[1][iq[54.]]))[:4]
            R["top_galaxies_X54"] = {k: round(float(v[iq[54.]]), 3) for k, v in top}
            print(f"\n{key}: {len(use)} galaxies, {R['n_points']} points, chi2(inf) {tot[0]:.1f}")
            print("  Delta chi2:", R["dchi2"], " best X", R["best_X"], "Delta", R["best_dchi2"], " top at 54:", R["top_galaxies_X54"])
            RES["sparc"][key] = R
            if floor == 5.:
                STORE[(foot, shape)] = best
                ub = [b[3][0, 1] for b in best if (b[0]["bul"] > 0).any()]
                x54 = 0
                for b in best:
                    yy = model(b[0], a0, b[3], np.inf, shape, law)[0][0] ** 2 * 1e6 / b[0]["r"] / np.exp(b[3][0, 3]) / a0
                    x54 += int((yy > 54).sum())
                R["model_points_above54"] = x54
                R["median_ln_upsilon_bulge_shift"] = round(float(np.median(ub)), 3)
                print(f"  fitted-curve points above 54 a0: {x54}; median ln(Upsilon_b/0.7) {np.median(ub):+.3f}")

# ================================================================ mocks
if not MUT:
    worst = {k: max(abs(v) for v in R["dchi2"].values()) for k, R in RES["sparc"].items()}
    chk("S0 no X among 28, 40, 54, 61 is preferred or disfavoured by 9 on SPARC, any footing, shape or floor", max(worst.values()) < 9, f"largest {max(worst.values()):.2f}")
print("\n== mocks (5 km/s floor)")
RES["mocks"] = {}
for (foot, shape), best in STORE.items():
    a0 = A0[foot]
    if MUT:
        continue
    tn, ti = np.zeros((NMOCK, 1 + len(GRID))), np.zeros((NMOCK, 1 + len(GRID)))
    for g, sd, err, th, f in best:
        for arr, Xt in [(tn, np.inf), (ti, 54.)]:
            V0 = model(g, a0, th, Xt, shape, law)[0]
            Vd = V0 + err * rng.standard_normal((NMOCK, len(err)))
            cen = th + sd * rng.standard_normal((NMOCK, 4))
            arr += scan(g, a0, shape, Vd, err, cen, sd, light=True)[0]
    Tn = tn[:, 0] - tn[:, 1:].min(1)
    d54 = ti[:, 0] - ti[:, iq[54.]]
    n54 = tn[:, 0] - tn[:, iq[54.]]
    obs = -RES["sparc"][f"{foot}/{shape}/floor5"]["best_dchi2"]
    M = dict(null_T_median=float(np.median(Tn)), null_T_99p7=float(np.quantile(Tn, .997)), observed_T=obs,
             p_value=float((1 + (Tn >= obs).sum()) / (NMOCK + 1)),
             **{f"null_mean_dchi2_{X:.0f}": float((tn[:, iq[X]] - tn[:, 0]).mean()) for X in XQ},
             inject54_median_dchi2=float(np.median(d54)), inject54_mean=float(d54.mean()), null_mean_54=float(n54.mean()),
             forecast_expected_dchi2=float((d54.mean() - n54.mean()) / 2), inject54_frac_ge9=float((d54 >= 9).mean()))
    M["forecast_sigma"] = float(np.sqrt(max(M["forecast_expected_dchi2"], 0)))
    M = {k: round(v, 4) for k, v in M.items()}
    RES["mocks"][f"{foot}/{shape}"] = M
    print(f"  {foot}/{shape}:", M)
    chk(f"S1 {foot}/{shape}: SPARC power against X = 54 is below 3 sigma", M["inject54_median_dchi2"] < 9)

# ================================================================ injected control
N1 = 60
print("\n== M1 control: X = 28 injected, errors and priors shrunk by 50, 60 draws (see DEPARTURES.md)")
RES["inject28"] = {}
for (foot, shape), best in STORE.items():
    a0 = A0[foot]
    tot = np.zeros((N1, 1 + len(GRID)))
    for g, sd, err, th, f in best:
        V0 = model(g, a0, th, 28., shape, law)[0]
        e, s = err / 50, sd / 50
        Vd = V0 + e * rng.standard_normal((N1, len(e)))
        tot += scan(g, a0, shape, Vd, e, th + s * rng.standard_normal((N1, 4)), s, light=True)[0]
    Xr = GRID[tot[:, 1:].argmin(1)]
    gain = tot[:, 0] - tot[:, 1:].min(1)
    hit = float(((abs(Xr / 28 - 1) <= 0.1) & (gain >= 9)).mean())
    RES["inject28"][f"{foot}/{shape}"] = dict(median_recovered_X=float(np.median(Xr)), median_dchi2=round(float(np.median(gain)), 1), fraction_within_10_percent=round(hit, 3))
    chk(f"M1 {foot}/{shape}: recovered X within 10% of 28 with Delta chi2 >= 9 in at least 90% of draws", hit >= 0.9, f"{100*hit:.0f}% of draws, median X {np.median(Xr):.0f}, median Delta chi2 {np.median(gain):.1f}")

# ================================================================ other tables on disk, forecasts
if not MUT:
    print("\n== other systems on disk: where g/a0 lies")
    RES["other"] = {}
    rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(DATA, "atlas3d_fj_table.tsv")) if not l.startswith("#")]
    h = rows[0]
    A = np.array([[float(r[h.index(k)]) for k in ("logL", "logML_JAM", "logr12", "Dist_Mpc", "qual")] for r in rows[1:] if "--" not in r])
    rr = 10 ** A[:, 2] / 206265 * A[:, 3] * 1e6 * PC
    gA = GSI * MSUN * 10 ** (A[:, 0] + A[:, 1]) / 2 / rr ** 2
    L = [l.rstrip("\n").split("\t") for l in open(os.path.join(DATA, "slacs_auger2009_lenses.tsv")) if l.strip() and not l.startswith("#")]
    h = L[0]
    S = []
    for r in L[3:]:
        try:
            S.append((float(r[h.index("RE")]), float(r[h.index("Mass")])))
        except (ValueError, IndexError):
            pass
    S = np.array(S)
    gS = 2 * GSI * MSUN * 10 ** S[:, 1] / np.pi / (S[:, 0] * KPC) ** 2
    for foot, a0 in A0.items():
        o = {}
        for lab, v in [("ATLAS3D at the 3D half-light radius", gA / a0), ("SLACS at the Einstein radius (isothermal)", gS / a0)]:
            o[lab] = dict(n=len(v), median=round(float(np.median(v)), 2), max=round(float(v.max()), 2), above28=int((v > 28).sum()), above54=int((v > 54).sum()))
            print(f"  {foot:9s}", lab, o[lab])
        RES["other"][foot] = o
    print("  SLACS median Einstein radius %.2f kpc" % np.median(S[:, 0]))

    print("\n== forecast table: (name, mass Msun, radius pc)")
    T = [("M32 at half light", 4e8, 110), ("relic compact galaxy at Re (NGC 1277-like)", 6e10, 1200),
         ("inner Milky Way, 100 pc (nuclear disc 3.9e8)", 3.9e8, 100), ("globular cluster, massive, half-mass", 3e5, 4),
         ("one solar mass at 1000 AU", 1., 1000 * AU / PC)]
    RES["forecast"] = {}
    for n, M, R in T:
        o = {}
        for foot, a0 in A0.items():
            yy = GSI * M * MSUN / (R * PC) ** 2 / a0
            x = float(simple(yy))
            rX = {f"{X:.0f}": round(float(R * np.sqrt(yy / X)), 4) for X in (28., 54.)}
            o[foot] = dict(x=round(x, 1), signal_percent=round(100 / (1 + x), 2), need3sigma_percent=round(100 / (1 + x) / 3, 2), point_mass_radius_pc_where_gN_is_X=rX)
            print(f"  {n:48s} {foot:9s}", o[foot])
        RES["forecast"][n] = o
    for foot, a0 in A0.items():
        rau = [float(np.sqrt(GSI * MSUN / X / a0) / AU) for X in (28., 54., 61.)]
        # unscreened X = infinity: a constant sunward pull a0 turns Saturn's perihelion at a0/(n a)
        v = 9.64e3
        prec = a0 / v * 100 * 3.15576e7 * 206265e3
        print(f"  {foot}: 1 Msun has g_N = 28, 54, 61 a0 at {rau[0]:.0f}, {rau[1]:.0f}, {rau[2]:.0f} AU; no screen, no end: Saturn perihelion shift ~ {prec:.0f} mas per century")
        RES["forecast"]["sun_" + foot] = dict(AU_at_28_54_61=[round(q) for q in rau], saturn_mas_per_century_unscreened=round(prec))
    print("  mass-to-light change that mimics the extra pull: 1/x = " + ", ".join(f"{100/X:.2f}% ({np.log10(1+1/X):.4f} dex) at {X:.0f}" for X in XQ))

    print("\n== forecast: one cold nuclear disc, 1.2e11 Msun, Re 1.2 kpc (Hernquist), rings of 50 pc from 0.1 to 3 kpc")
    r = np.arange(0.1, 3.0001, 0.05) * KPC
    ah = 1.2 / 1.8153 * KPC
    M = 1.2e11 * MSUN
    gN = GSI * M / (r + ah) ** 2
    RES["disc"] = {}
    for foot, a0 in A0.items():
        for shape in ("sharp", "smooth"):
            for X in (28., 54.):
                V = lambda yy, XX: np.sqrt(a0 * law(yy, XX, shape)[0] * r) / 1e3
                y0 = gN / a0
                s = V(y0, np.inf) - V(y0, X)
                lr = np.log(r / KPC)
                e = 1e-4
                tem = [(V(y0 * (1 + e * t), np.inf) - V(y0, np.inf)) / e for t in (np.ones_like(lr), lr, lr ** 2)]
                tem.append((V(y0 + e * GSI * 1e9 * MSUN / r ** 2 / a0, np.inf) - V(y0, np.inf)) / e)
                B = np.linalg.qr(np.stack(tem, 1) / np.linalg.norm(np.stack(tem, 1), axis=0))[0]
                left = s - B @ (B.T @ s)
                o = dict(peak_dV=round(float(s.max()), 2), V_there=round(float(V(y0, np.inf)[s.argmax()]), 1), r_end_kpc=round(float(r[np.argmin(np.abs(y0 - X))] / KPC), 2),
                         sigmaV_per_ring_3sigma_fixed_mass=round(float(np.linalg.norm(s) / 3), 2), sigmaV_per_ring_3sigma_free_mass=round(float(np.linalg.norm(left) / 3), 3))
                RES["disc"][f"{foot}/{shape}/X{X:.0f}"] = o
                print(f"  {foot}/{shape}/X={X:.0f}", o)

RES["checks"] = dict(passed=sum(OK), total=len(OK))
print(f"\n{sum(OK)}/{len(OK)} checks pass")
json.dump(RES, open(os.path.join(HERE, "sho4_results" + ("_MUTATE" if MUT else "") + ".json"), "w"), indent=1)
sys.exit(0 if all(OK) else 1)
