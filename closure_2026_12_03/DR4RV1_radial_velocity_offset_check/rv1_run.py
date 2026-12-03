#!/usr/bin/env python3
"""DR4RV1 main run (criteria FROZEN_CRITERIA.md, committed alone first).  POST HOC, information only.

k_RV and k_PM: one velocity scale factor each, fitted on the same pairs by matching a robust width (median of the normalised
absolute velocity difference) to a Newtonian forward model (no a0; no footing enters).  Bootstrap over pairs.  Twins on mock
pairs.  Writes rv1_results.json / .out.
kappa = 1/2 FITTED; footings never pooled; adopts nothing.  No line here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import json, os, socket, time
import multiprocessing as mp
import numpy as np


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (DR4RV1)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rv1_precount as PC  # noqa: E402

GM_SUN, AU = 1.32712440018e20, 1.495978707e11
R_MOCK, R_BOOT, NLIB = 100, 64, 2_000_000
B_BOOT = int(os.environ.get("RV1_BOOT", "80"))
VTCAP = 6.0
SEED = 20261203
HDR = "kappa = 1/2 FITTED; footings never pooled (Newton only, no a0); adopts nothing. No line here says data confirm, support or rule out a theory."


# ---------------------------------------------------------------- orbit library (dimensionless, scale free)
def orbit_library(alpha, n=NLIB, seed=SEED):
    rng = np.random.default_rng([seed, int(round(alpha * 1000))])
    p = -0.6
    lo, hi = 0.01 ** p, 1000.0 ** p
    a = rng.uniform(hi, lo, n) ** (1 / p)
    e = rng.uniform(0, 1, n) ** (1.0 / (alpha + 1.0))
    Ma = rng.uniform(0, 2 * np.pi, n); E = Ma.copy()
    for _ in range(60):
        E -= (E - e * np.sin(E) - Ma) / (1 - e * np.cos(E))
    nmo = np.sqrt(1.0 / a ** 3)
    b_ = a * np.sqrt(1 - e ** 2)
    xo, yo = a * (np.cos(E) - e), b_ * np.sin(E)
    Ed = nmo / (1 - e * np.cos(E))
    vxo, vyo = -a * np.sin(E) * Ed, b_ * np.cos(E) * Ed
    Om, w = rng.uniform(0, 2 * np.pi, n), rng.uniform(0, 2 * np.pi, n)
    ci = rng.uniform(-1, 1, n); si = np.sqrt(1 - ci ** 2)
    cO, sO, cw, sw = np.cos(Om), np.sin(Om), np.cos(w), np.sin(w)
    P = np.stack([cO * cw - ci * sO * sw, sO * cw + ci * cO * sw, si * sw])
    Q = np.stack([-cO * sw - ci * sO * cw, -sO * sw + ci * cO * cw, si * cw])
    r3 = xo * P + yo * Q; v3 = vxo * P + vyo * Q
    vv = np.sum(v3[:, :2000] ** 2, axis=0); rr = np.linalg.norm(r3[:, :2000], axis=0)
    assert np.allclose(vv, 2 / rr - 1 / a[:2000], rtol=1e-8)
    s = np.hypot(r3[0], r3[1])
    keep = (s > 0.3) & (s < 30.0)
    u = v3[:, keep] / np.sqrt(1.0 / s[keep])
    return u.T.copy()  # (n, 3): sky x, sky y, line of sight


def line_shift(M):
    """PROVISIONAL, from memory: gravitational redshift 0.636 M^0.2 km/s + convective blueshift -0.35 M^3 km/s."""
    return 0.636 * M ** 0.2 - 0.35 * M ** 3


# ---------------------------------------------------------------- data
def unit(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    n = np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], -1)
    ea = np.stack([-np.sin(a), np.cos(a), np.zeros_like(a)], -1)
    ed = np.stack([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)], -1)
    return n, ea, ed


def build_data():
    u, A, ia, ib = PC.load_pairs()
    assert np.max(u["d_pc"]) < 250.0
    s = u["sep_kAU"]; M1, M2 = u["M1_msun"], u["M2_msun"]
    vc = np.sqrt(GM_SUN * (M1 + M2) / (s * 1e3 * AU)) / 1e3
    f = lambda k, i: A[k][i].astype(float)
    both = np.isfinite(f("radial_velocity", ia)) & np.isfinite(f("radial_velocity", ib))
    win = (s > 0.3) & (s < 30.0) & both
    idx = np.where(win)[0]
    ia, ib = ia[idx], ib[idx]
    D = dict(s=s[idx], M1=M1[idx], M2=M2[idx], vc=vc[idx], d=u["d_pc"][idx], theta=u["theta_arcsec"][idx],
             ruwe=u["ruwe_max"][idx], vperp_csv=u["v_perp_kms"][idx])
    e1, e2 = f("radial_velocity_error", ia), f("radial_velocity_error", ib)
    D["erv"] = np.hypot(e1, e2); D["emax"] = np.maximum(e1, e2)
    rv1, rv2 = f("radial_velocity", ia), f("radial_velocity", ib)
    dk = D["d"] / 1000.0
    n1, ea1, ed1 = unit(f("ra", ia), f("dec", ia)); n2, ea2, ed2 = unit(f("ra", ib), f("dec", ib))
    V1 = 4.74 * dk[:, None] * (f("pmra", ia)[:, None] * ea1 + f("pmdec", ia)[:, None] * ed1) + rv1[:, None] * n1
    V2 = 4.74 * dk[:, None] * (f("pmra", ib)[:, None] * ea2 + f("pmdec", ib)[:, None] * ed2) + rv2[:, None] * n2
    dV = V2 - V1
    nm = n1 + n2; nm /= np.linalg.norm(nm, axis=1)[:, None]
    ram, decm = np.degrees(np.arctan2(nm[:, 1], nm[:, 0])), np.degrees(np.arcsin(nm[:, 2]))
    _, eam, edm = unit(ram, decm)
    D["drv"] = np.sum(dV * nm, 1)
    D["dsa"], D["dsd"] = np.sum(dV * eam, 1), np.sum(dV * edm, 1)
    D["drv_raw"] = rv2 - rv1
    D["sa"] = 4.74 * dk * np.hypot(f("pmra_error", ia), f("pmra_error", ib))
    D["sd"] = 4.74 * dk * np.hypot(f("pmdec_error", ia), f("pmdec_error", ib))
    D["sys"] = line_shift(D["M2"]) - line_shift(D["M1"])
    D["L"] = np.maximum(3 * D["erv"], 3 * D["vc"])        # the frozen builder's RV screen
    D["n_screen_viol"] = int(np.sum(np.abs(D["drv_raw"]) > D["L"] * (1 + 1e-6)))
    return D


def make_mocks(D, lib, seed, R=R_MOCK):
    n = len(D["vc"])
    rng = np.random.default_rng(seed)
    j = rng.integers(0, len(lib), size=(n, R))
    vct = D["vc"][:, None] / np.sqrt(np.clip(1 + 0.05 * rng.standard_normal((n, R)), 0.2, None))
    return dict(Arv=lib[j, 2] * vct, Aa=lib[j, 0] * vct, Ad=lib[j, 1] * vct,
                zrv=rng.standard_normal((n, R)), za=rng.standard_normal((n, R)), zd=rng.standard_normal((n, R)))


# ---------------------------------------------------------------- the fit
def _median_rv(Mk, D, rows, k, ferr, csys, R):
    A = Mk["Arv"][rows, :R]; z = Mk["zrv"][rows, :R]
    erv = D["erv"][rows][:, None]
    d = k * A + ferr * erv * z + csys * D["sys"][rows][:, None]
    ok = np.abs(d) <= D["L"][rows][:, None]
    t = np.abs(d) / np.sqrt(D["vc"][rows][:, None] ** 2 + erv ** 2)
    return np.median(t[ok])


def _median_pm(Mk, D, rows, k, R):
    xa = k * Mk["Aa"][rows, :R] + D["sa"][rows][:, None] * Mk["za"][rows, :R]
    xd = k * Mk["Ad"][rows, :R] + D["sd"][rows][:, None] * Mk["zd"][rows, :R]
    v = np.hypot(xa, xd); vc = D["vc"][rows][:, None]
    ok = v / vc < VTCAP
    t = v / np.sqrt(vc ** 2 + D["sa"][rows][:, None] ** 2 + D["sd"][rows][:, None] ** 2)
    return np.median(t[ok])


def obs_stats(D, rows, drv=None, dsa=None, dsd=None):
    drv = D["drv"] if drv is None else drv
    dsa = D["dsa"] if dsa is None else dsa
    dsd = D["dsd"] if dsd is None else dsd
    trv = np.abs(drv[rows]) / np.sqrt(D["vc"][rows] ** 2 + D["erv"][rows] ** 2)
    v = np.hypot(dsa[rows], dsd[rows])
    ok = v / D["vc"][rows] < VTCAP
    tpm = v / np.sqrt(D["vc"][rows] ** 2 + D["sa"][rows] ** 2 + D["sd"][rows] ** 2)
    return np.median(trv), np.median(tpm[ok])


def solve(fun, target, lo=0.02, hi=4.0, it=18):
    flo, fhi = fun(lo) - target, fun(hi) - target
    if flo > 0 or fhi < 0:
        return np.nan
    for _ in range(it):
        mid = 0.5 * (lo + hi)
        if fun(mid) - target > 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def fit_k(D, Mk, rows, ferr=1.0, csys=1.0, R=R_MOCK, obs=None):
    mrv, mpm = obs_stats(D, rows, *obs) if obs else obs_stats(D, rows)
    krv = solve(lambda k: _median_rv(Mk, D, rows, k, ferr, csys, R), mrv)
    kpm = solve(lambda k: _median_pm(Mk, D, rows, k, R), mpm)
    return krv, kpm


def fit_ferr(D, Mk, rows, R=R_MOCK):
    mrv, _ = obs_stats(D, rows)
    return solve(lambda f: _median_rv(Mk, D, rows, 1.0, f, 1.0, R), mrv, lo=0.3, hi=3.0)


G = {}


def task(spec):
    D, Mk = G["D"], G["M"][spec.get("lib", "a139")]
    obs = None
    if "twin" in spec:
        obs = G["twins"][spec["twin"]]
    rows = spec["rows"]
    if obs is not None:
        rows = rows[obs[3][rows]]          # twin pairs that pass the screen
        obs = obs[:3]
    ferr, csys = spec.get("ferr", 1.0), spec.get("csys", 1.0)
    if spec.get("calib") is not None:
        ferr = fit_ferr(D, Mk, spec["calib"])
    krv, kpm = fit_k(D, Mk, rows, ferr, csys, obs=obs)
    rng = np.random.default_rng([SEED, 7, spec["id"]])
    bk = []
    for _ in range(B_BOOT):
        rr = rng.choice(rows, len(rows))
        bk.append(fit_k(D, Mk, rr, ferr, csys, R=R_BOOT, obs=obs))
    bk = np.array(bk)
    good = np.all(np.isfinite(bk), 1)
    bk = bk[good]
    out = dict(name=spec["name"], n=int(len(rows)), ferr=float(ferr), csys=csys, lib=spec.get("lib", "a139"),
               k_rv=float(krv), k_pm=float(kpm), s_rv=float(np.std(bk[:, 0], ddof=1)), s_pm=float(np.std(bk[:, 1], ddof=1)),
               s_diff=float(np.std(bk[:, 1] - bk[:, 0], ddof=1)), ratio=float(krv / kpm),
               s_ratio=float(np.std(bk[:, 0] / bk[:, 1], ddof=1)), n_boot_ok=int(good.sum()))
    return out


def word(r, r12=None, r08=None):
    k, s, kp, sd = r["k_rv"], r["s_rv"], r["k_pm"], r["s_diff"]
    seen = lambda x: (x["k_rv"] - 1 >= 3 * x["s_rv"]) and (abs(x["k_pm"] - x["k_rv"]) < 2 * x["s_diff"])
    notseen = lambda x: (abs(x["k_rv"] - 1) < 2 * x["s_rv"]) and (x["k_pm"] - x["k_rv"] >= 2 * x["s_diff"])
    if r["n"] < 300 or (kp - 1) < 2 * s:
        return "NO POWER"
    if r08 is not None and r12 is not None and seen(r08) and notseen(r12):
        return "NO POWER"
    if seen(r) and (r12 is None or r12["k_rv"] - 1 >= 2 * r12["s_rv"]):
        return "OFFSET SEEN IN RADIAL VELOCITIES"
    if notseen(r):
        return "OFFSET NOT SEEN IN RADIAL VELOCITIES"
    return "UNDECIDED"


def twin_data(D, lib, rows_all, krv, kpm, ferr_true=1.0, seed=0, close_mult=None):
    n = len(D["vc"])
    rng = np.random.default_rng([SEED, 99, seed])
    j = rng.integers(0, len(lib), n)
    vct = D["vc"] / np.sqrt(np.clip(1 + 0.05 * rng.standard_normal(n), 0.2, None))
    drv = krv * lib[j, 2] * vct + ferr_true * D["erv"] * rng.standard_normal(n) + D["sys"]
    if close_mult is not None:
        drv = np.where(D["s"] < 2.0, close_mult * drv, drv)
    dsa = kpm * lib[j, 0] * vct + D["sa"] * rng.standard_normal(n)
    dsd = kpm * lib[j, 1] * vct + D["sd"] * rng.standard_normal(n)
    ok = np.abs(drv) <= D["L"]
    return drv, dsa, dsd, ok


def pm_only_info(lib):
    """information (DEPARTURES D2): k_PM with the same code on every sample U pair at 0.3-30 kAU (RVs not required), using sample U's
    v_perp magnitude (equal to the common-frame sky speed to 0.01 % where both RVs exist) and the pairs' own pm errors."""
    u, A, ia, ib = PC.load_pairs()
    s = u["sep_kAU"]; win = (s > 0.3) & (s < 30.0)
    vc = np.sqrt(GM_SUN * (u["M1_msun"] + u["M2_msun"]) / (s * 1e3 * AU)) / 1e3
    dk = u["d_pc"] / 1000.0
    f = lambda k, i: A[k][i].astype(float)
    sa = 4.74 * dk * np.hypot(f("pmra_error", ia), f("pmra_error", ib)); sd = 4.74 * dk * np.hypot(f("pmdec_error", ia), f("pmdec_error", ib))
    both = (u["n_rv"] == 2)
    out = []
    for name, m in (("close any-RV", win & (s < 2)), ("mid any-RV", win & (s >= 2)), ("all any-RV", win),
                    ("all no-RV-pairs-only", win & ~both), ("all both-RV, no erv cut", win & both)):
        i = np.where(m)[0]
        Dp = dict(vc=vc[i], sa=sa[i], sd=sd[i])
        Mk = make_mocks(dict(vc=vc[i]), lib, [SEED, 5])
        v = u["v_perp_kms"][i]
        def med_obs(rows):
            ok = v[rows] / Dp["vc"][rows] < VTCAP
            return np.median((v[rows] / np.sqrt(Dp["vc"][rows] ** 2 + Dp["sa"][rows] ** 2 + Dp["sd"][rows] ** 2))[ok])
        rows = np.arange(len(i))
        k = solve(lambda kk: _median_pm(Mk, Dp, rows, kk, R_MOCK), med_obs(rows))
        rng = np.random.default_rng([SEED, 11, len(out)])
        bk = []
        for _ in range(B_BOOT):
            rr = rng.choice(rows, len(rows))
            bk.append(solve(lambda kk: _median_pm(Mk, Dp, rr, kk, R_BOOT), med_obs(rr)))
        out.append(dict(name=name, n=int(len(i)), k_pm=float(k), s_pm=float(np.nanstd(bk, ddof=1))))
        del Mk
    return out


def main():
    t0 = time.time()
    L = ["DR4RV1 run (POST HOC, information only). " + HDR]
    D = build_data()
    lib139, lib1 = orbit_library(1.39), orbit_library(1.0)
    L.append(f"  both-RV pairs at 0.3-30 kAU {len(D['vc']):,d}; orbit library alpha 1.39: {len(lib139):,d}, thermal: {len(lib1):,d}")
    L.append(f"  library check: median |u_z| alpha 1.39 {np.median(np.abs(lib139[:, 2])):.4f}, thermal {np.median(np.abs(lib1[:, 2])):.4f}; "
             f"median |u_sky| {np.median(np.hypot(lib139[:, 0], lib139[:, 1])):.4f} / {np.median(np.hypot(lib1[:, 0], lib1[:, 1])):.4f}")
    vs = np.hypot(D["dsa"], D["dsd"])
    L.append(f"  common-frame sky speed vs sample U's v_perp: median ratio {np.median(vs / D['vperp_csv']):.4f}, "
             f"16/84 % {np.percentile(vs / D['vperp_csv'], 16):.4f} / {np.percentile(vs / D['vperp_csv'], 84):.4f}")
    L.append(f"  data pairs outside the screen as recomputed here (should be 0): {D['n_screen_viol']}")
    L.append(f"  line shift s(M2)-s(M1) (PROVISIONAL): median |.| {np.median(np.abs(D['sys'])):.3f} km/s, 90 % {np.percentile(np.abs(D['sys']), 90):.3f}")
    s, erv, vc = D["s"], D["erv"], D["vc"]
    P = erv < vc
    pools = dict(close=s < 2.0, mid=s >= 2.0, all=np.ones(len(s), bool))
    specs, sid = [], 0

    def add(name, mask, **kw):
        nonlocal sid
        specs.append(dict(id=sid, name=name, rows=np.where(mask)[0], **kw)); sid += 1

    for pn, pm in pools.items():
        sel = P & pm
        q = D["emax"] > np.percentile(D["emax"][sel], 66.67)
        r = D["ruwe"] > 1.0386
        for f_ in (1.0, 0.8, 1.2):
            add(f"{pn}|P|ferr{f_}", sel, ferr=f_)
        add(f"{pn}|Q", sel & ~q); add(f"{pn}|R", sel & ~r); add(f"{pn}|QR", sel & ~q & ~r)
        add(f"{pn}|P|thermal", sel, lib="a1")
        add(f"{pn}|P|csys0", sel, csys=0.0); add(f"{pn}|P|csys2", sel, csys=2.0)
        add(f"{pn}|info erv<2kms", pm & (erv < 2.0)); add(f"{pn}|info erv<2vc", pm & (erv < 2 * vc))
        add(f"{pn}|info theta>=4", sel & (D["theta"] >= 4.0))
        add(f"{pn}|P|ferr calibrated", sel, calib=np.where(erv > 2 * vc)[0])
    G["D"] = D
    G["M"] = dict(a139=make_mocks(D, lib139, [SEED, 1]), a1=make_mocks(D, lib1, [SEED, 2]))
    G["twins"] = dict(TW1=twin_data(D, lib139, None, 1.05, 1.05, seed=1),
                      TW2=twin_data(D, lib139, None, 1.00, 1.07, seed=2),
                      TW3=twin_data(D, lib139, None, 1.00, 1.00, ferr_true=1.2, seed=3),
                      TW4=twin_data(D, lib139, None, 1.00, 1.00, seed=4, close_mult=1.15))
    allP, cl, mi = np.where(P)[0], P & (s < 2), P & (s >= 2)
    add("TW1|all", P, twin="TW1"); add("TW2|all", P, twin="TW2")
    add("TW2|all|ferr0.8", P, twin="TW2", ferr=0.8); add("TW2|all|ferr1.2", P, twin="TW2", ferr=1.2)
    add("TW3|all|ferr1.0", P, twin="TW3"); add("TW3|all|ferr1.2", P, twin="TW3", ferr=1.2)
    add("TW4|close", cl, twin="TW4"); add("TW4|mid", mi, twin="TW4")
    del lib139, lib1
    with mp.get_context("fork").Pool(3) as pool:
        res = pool.map(task, specs, chunksize=1)
    R = {r["name"]: r for r in res}
    lib_info = orbit_library(1.39)
    pmo = pm_only_info(lib_info)
    del lib_info
    L.append(f"  fits done in {time.time() - t0:.0f} s; bootstrap B = {B_BOOT}, R = {R_MOCK} mocks per pair ({R_BOOT} inside the bootstrap)")
    L.append("")
    L.append("  row                         |    n | f_err |  k_RV            |  k_PM            | k_RV/k_PM        | k_PM-k_RV (sig)")
    for r in res:
        L.append(f"  {r['name']:27s} | {r['n']:4d} | {r['ferr']:.3f} | {r['k_rv']:.4f} +- {r['s_rv']:.4f} | {r['k_pm']:.4f} +- {r['s_pm']:.4f} | "
                 f"{r['ratio']:.4f} +- {r['s_ratio']:.4f} | {(r['k_pm'] - r['k_rv']) / r['s_diff']:+.2f}")
    L.append("")
    L.append("  information (DEPARTURES D2): k_PM, same code, sample U's v_perp, no RV requirement")
    for r in pmo:
        L.append(f"    {r['name']:26s} | {r['n']:5d} | k_PM {r['k_pm']:.4f} +- {r['s_pm']:.4f}")
    L.append("")
    words = {}
    for pn in pools:
        w = word(R[f"{pn}|P|ferr1.0"], R[f"{pn}|P|ferr1.2"], R[f"{pn}|P|ferr0.8"])
        words[pn] = w
        L.append(f"  WORD {pn:5s} (primary, f_err 1, alpha 1.39, c_sys 1): {w}")
    # twins
    tw = {}
    a = R["TW1|all"]
    tw["TW1"] = bool(abs(a["k_rv"] - 1.05) < 2 * a["s_rv"] and abs(a["k_pm"] - 1.05) < 2 * a["s_pm"])
    a = R["TW2|all"]
    w2 = word(a, R["TW2|all|ferr1.2"], R["TW2|all|ferr0.8"])
    tw["TW2"] = bool(abs(a["k_pm"] - 1.07) < 2 * a["s_pm"] and abs(a["k_rv"] - 1) < 2 * a["s_rv"] and w2 != "OFFSET SEEN IN RADIAL VELOCITIES")
    a, b = R["TW3|all|ferr1.0"], R["TW3|all|ferr1.2"]
    tw["TW3"] = bool(a["k_rv"] - 1 > 2 * a["s_rv"] and abs(b["k_rv"] - 1) < 2 * b["s_rv"])
    a, b = R["TW4|close"], R["TW4|mid"]
    tw["TW4"] = bool(a["k_rv"] - 1 >= 3 * a["s_rv"] and abs(b["k_rv"] - 1) < 2 * b["s_rv"])
    L.append(f"  TW2 word on its mock: {w2}")
    for k_, v_ in tw.items():
        L.append(f"  twin {k_}: {'PASS' if v_ else 'FAIL'}")
    L.append(HDR)
    out = dict(rows=res, pm_only_info=pmo, words=words, twins=tw, TW2_word=w2, n_pairs=int(len(s)), n_primary=int(P.sum()))
    json.dump(out, open(os.path.join(HERE, "rv1_results.json"), "w"), indent=1)
    open(os.path.join(HERE, "rv1_results.out"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
